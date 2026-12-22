#include "TifGrid.h"
#include "Defines.h"
#include "Messages.h"
#include "geotiffio.h"
#include "xtiffio.h"
#include <algorithm>
#include <cstdio>
#include <limits>
#include <stdint.h>
#include <stdlib.h>
#include <vector>
#if _OPENMP
#include <omp.h>
#endif
#ifndef _WIN32
#include <mutex>
#endif

#define TIFFTAG_GDAL_METADATA 42112
#define TIFFTAG_GDAL_NODATA 42113

static const TIFFFieldInfo xtiffFieldInfo[] = {
    {TIFFTAG_GDAL_METADATA, -1, -1, TIFF_ASCII, FIELD_CUSTOM, true, false,
     (char *)"GDALMetadata"},
    {TIFFTAG_GDAL_NODATA, -1, -1, TIFF_ASCII, FIELD_CUSTOM, true, false,
     (char *)"GDALNoDataValue"}};

static TIFFExtendProc TIFFParentExtender = NULL;
static void TIFFExtenderInit();
static void TIFFDefaultDirectory(TIFF *tif);

static void TIFFExtenderInit() {
  static int first_time = 1;

  if (!first_time) {
    return; /* Been there. Done that. */
  }
  first_time = 0;

  /* Grab the inherited method and install */
  TIFFParentExtender = TIFFSetTagExtender(TIFFDefaultDirectory);

  TIFFSetErrorHandler(NULL);
}

static void TIFFDefaultDirectory(TIFF *tif) {
  /* Install the extended Tag field info */
  TIFFMergeFieldInfo(tif, xtiffFieldInfo,
                     sizeof(xtiffFieldInfo) / sizeof(xtiffFieldInfo[0]));

  /* Since an XTIFF client module may have overridden
   *      * the default directory method, we call it now to
   *           * allow it to set up the rest of its own methods.
   *                */

  if (TIFFParentExtender) {
    (*TIFFParentExtender)(tif);
  }
}

#ifndef _WIN32
// GridWriterFull writes TIFFs on a background thread. Opening a file runs the
// one-time global setup of TIFFExtenderInit and libgeotiff, so opens are
// serialized; open files are independent of each other.
static std::mutex openLock;
#endif

static TIFF *OpenTif(const char *file, const char *mode) {
#ifndef _WIN32
  std::lock_guard<std::mutex> guard(openLock);
#endif
  TIFFExtenderInit();
  return XTIFFOpen(file, mode);
}

// Most threads that decode one file; more only adds open files
static const int maxReadThreads = 8;

// Reads rows [first, last) of a float grid, setting unreadable rows to noData
static void ReadRows(TIFF *tif, FloatGrid *grid, long first, long last) {
  for (long i = first; i < last; i++) {
    if (TIFFReadScanline(tif, grid->data[i], (unsigned int)i, 1) == -1) {
      for (long j = 0; j < grid->numCols; j++) {
        grid->data[i][j] = grid->noData;
      }
    }
  }
}

// Reads every row of a float grid. Strips are compressed independently, so
// threads decode different strips, each through its own handle because a TIFF
// handle can't be shared.
static void ReadAllRows(TIFF *tif, const char *file, FloatGrid *grid) {
#if _OPENMP
  uint32_t rowsPerStrip = 0;
  TIFFGetFieldDefaulted(tif, TIFFTAG_ROWSPERSTRIP, &rowsPerStrip);
  long stripRows = grid->numRows;
  if (rowsPerStrip > 0 && (long)rowsPerStrip < grid->numRows) {
    stripRows = rowsPerStrip;
  }
  long numStrips = (grid->numRows + stripRows - 1) / stripRows;
  int threads = omp_get_max_threads();
  if (threads > maxReadThreads) {
    threads = maxReadThreads;
  }
  if (threads > numStrips) {
    threads = (int)numStrips;
  }
  if (threads > 1 && !omp_in_parallel()) {
    std::vector<char> done(numStrips, 0);
#pragma omp parallel num_threads(threads)
    {
      TIFF *own = (omp_get_thread_num() == 0) ? tif : OpenTif(file, "r");
#pragma omp for schedule(static)
      for (long s = 0; s < numStrips; s++) {
        if (own) {
          long first = s * stripRows;
          ReadRows(own, grid, first, std::min(first + stripRows, grid->numRows));
          done[s] = 1;
        }
      }
      if (own && own != tif) {
        XTIFFClose(own);
      }
    }
    // A thread that couldn't open the file leaves its strips to this one
    for (long s = 0; s < numStrips; s++) {
      if (!done[s]) {
        long first = s * stripRows;
        ReadRows(tif, grid, first, std::min(first + stripRows, grid->numRows));
      }
    }
    return;
  }
#endif
  ReadRows(tif, grid, 0, grid->numRows);
}

FloatGrid *ReadFloatTifGrid(const char *file) {
  return ReadFloatTifGrid(file, NULL);
}

FloatGrid *ReadFloatTifGrid(const char *file, FloatGrid *incGrid) {

  FloatGrid *grid = incGrid;
  TIFF *tif = NULL;
  GTIF *gtif = NULL;

  tif = OpenTif(file, "r");
  if (!tif) {
    return NULL;
  }

  gtif = GTIFNew(tif);
  if (!gtif) {
    XTIFFClose(tif);
    return NULL;
  }

  unsigned short sampleFormat, samplesPerPixel, bitsPerSample;
  TIFFGetField(tif, TIFFTAG_SAMPLESPERPIXEL, &samplesPerPixel);
  TIFFGetField(tif, TIFFTAG_BITSPERSAMPLE, &bitsPerSample);
  TIFFGetField(tif, TIFFTAG_SAMPLEFORMAT, &sampleFormat);

  if (sampleFormat != SAMPLEFORMAT_IEEEFP || bitsPerSample != 32 ||
      samplesPerPixel != 1) {
    WARNING_LOGF("%s is not a supported Float32 GeoTiff", file);
    GTIFFree(gtif);
    XTIFFClose(tif);
    return NULL;
  }

  if (TIFFIsTiled(tif)) {
    WARNING_LOGF("%s is an unsupported tiled GeoTiff", file);
    GTIFFree(gtif);
    XTIFFClose(tif);
    return NULL;
  }

  int width, height;
  TIFFGetField(tif, TIFFTAG_IMAGEWIDTH, &width);
  TIFFGetField(tif, TIFFTAG_IMAGELENGTH, &height);

  short tiepointsize, pixscalesize;
  double *tiepoints; //[6];
  double *pixscale;  //[3];
  TIFFGetField(tif, TIFFTAG_GEOTIEPOINTS, &tiepointsize, &tiepoints);
  TIFFGetField(tif, TIFFTAG_GEOPIXELSCALE, &pixscalesize, &pixscale);

  if (!grid || grid->numCols != width || grid->numRows != height) {
    if (grid) {
      delete grid;
    }
    grid = new FloatGrid();
    grid->numCols = width;
    grid->numRows = height;
    grid->data = new float *[grid->numRows]();
    if (!grid->data) {
      WARNING_LOGF("TIF file %s too large (out of memory) with %li rows", file,
                   grid->numRows);
      delete grid;
      GTIFFree(gtif);
      XTIFFClose(tif);
      return NULL;
    }
    for (long i = 0; i < grid->numRows; i++) {
      grid->data[i] = new float[grid->numCols]();
      if (!grid->data[i]) {
        WARNING_LOGF("TIF file %s too large (out of memory) with %li columns",
                     file, grid->numCols);
        delete grid;
        GTIFFree(gtif);
        XTIFFClose(tif);
        return NULL;
      }
    }
  }

  char *noData = NULL;
  if (TIFFGetField(tif, TIFFTAG_GDAL_NODATA, &noData)) {
    grid->noData = atof(noData);
  } else {
    grid->noData = std::numeric_limits<float>::quiet_NaN();
  }
  grid->cellSize = pixscale[0];
  grid->extent.top = tiepoints[4];
  grid->extent.left = tiepoints[3];
  grid->extent.bottom = tiepoints[4] - (pixscale[1] * float(height));
  grid->extent.right = tiepoints[3] + (pixscale[0] * float(width));

  GTIFKeyGet(gtif, GTModelTypeGeoKey, &grid->modelType, 0, 1);
  GTIFKeyGet(gtif, GeographicTypeGeoKey, &grid->geographicType, 0, 1);
  GTIFKeyGet(gtif, GeogGeodeticDatumGeoKey, &grid->geodeticDatum, 0, 1);
  grid->geoSet = true;

  ReadAllRows(tif, file, grid);

  GTIFFree(gtif);
  XTIFFClose(tif);

  return grid;
}

void WriteFloatTifGrid(const char *file, FloatGrid *grid, const char *artist,
                       const char *datetime, const char *copyright) {

  TIFF *tif = NULL;
  GTIF *gtif = NULL;

  tif = OpenTif(file, "w");
  if (!tif) {
    return;
  }

  gtif = GTIFNew(tif);
  if (!gtif) {
    XTIFFClose(tif);
    return;
  }

  TIFFSetField(tif, TIFFTAG_SAMPLESPERPIXEL, 1);
  TIFFSetField(tif, TIFFTAG_BITSPERSAMPLE, 32);
  TIFFSetField(tif, TIFFTAG_SAMPLEFORMAT, SAMPLEFORMAT_IEEEFP);
  TIFFSetField(tif, TIFFTAG_COMPRESSION, COMPRESSION_DEFLATE);

  TIFFSetField(tif, TIFFTAG_IMAGEWIDTH, grid->numCols);
  TIFFSetField(tif, TIFFTAG_IMAGELENGTH, grid->numRows);
  TIFFSetField(tif, TIFFTAG_ROWSPERSTRIP, 1);
  TIFFSetField(tif, TIFFTAG_PHOTOMETRIC, PHOTOMETRIC_MINISBLACK);
  char buf[100];
  sprintf(buf, "%f", grid->noData);
  TIFFSetField(tif, TIFFTAG_GDAL_NODATA, buf);
  sprintf(buf, "EF5 v%s", EF5_VERSION);
  TIFFSetField(tif, TIFFTAG_SOFTWARE, buf);
  if (artist) {
    TIFFSetField(tif, TIFFTAG_ARTIST, artist);
  }
  if (datetime) {
    TIFFSetField(tif, TIFFTAG_DATETIME, datetime);
  }
  if (copyright) {
    TIFFSetField(tif, TIFFTAG_COPYRIGHT, copyright);
  }

  double tiepoints[6];
  double pixscale[3];

  pixscale[0] = grid->cellSize;
  pixscale[1] = grid->cellSize;
  pixscale[2] = 0.0;
  tiepoints[0] = 0;
  tiepoints[1] = 0;
  tiepoints[2] = 0;
  tiepoints[5] = 0;
  tiepoints[4] = grid->extent.top;
  tiepoints[3] = grid->extent.left;
  // grid->extent.bottom = tiepoints[4]-(pixscale[1] * float(height));
  // grid->extent.right = tiepoints[3]+(pixscale[0] * float(width));*/

  TIFFSetField(tif, TIFFTAG_GEOTIEPOINTS, 6, tiepoints);
  TIFFSetField(tif, TIFFTAG_GEOPIXELSCALE, 3, pixscale);

  if (grid->geoSet) {
    GTIFKeySet(gtif, GTModelTypeGeoKey, TYPE_SHORT, 1, grid->modelType);
    GTIFKeySet(gtif, GTRasterTypeGeoKey, TYPE_SHORT, 1, RasterPixelIsArea);
    GTIFKeySet(gtif, GeographicTypeGeoKey, TYPE_SHORT, 1, grid->geographicType);
    GTIFKeySet(gtif, GeogGeodeticDatumGeoKey, TYPE_SHORT, 1,
               grid->geodeticDatum);
    GTIFKeySet(gtif, GeogAngularUnitsGeoKey, TYPE_SHORT, 1, Angular_Degree);
  } else {
    GTIFKeySet(gtif, GTModelTypeGeoKey, TYPE_SHORT, 1, ModelGeographic);
    GTIFKeySet(gtif, GTRasterTypeGeoKey, TYPE_SHORT, 1, RasterPixelIsArea);
    GTIFKeySet(gtif, GeographicTypeGeoKey, TYPE_SHORT, 1, GCS_WGS_84);
    GTIFKeySet(gtif, GeogGeodeticDatumGeoKey, TYPE_SHORT, 1, Datum_WGS84);
    GTIFKeySet(gtif, GeogAngularUnitsGeoKey, TYPE_SHORT, 1, Angular_Degree);
  }

  for (long i = 0; i < grid->numRows; i++) {
    if (TIFFWriteScanline(tif, grid->data[i], (unsigned int)i, 0) == -1) {
      printf("eek!\n");
    }
  }

  GTIFWriteKeys(gtif);
  GTIFFree(gtif);
  XTIFFClose(tif);
}

LongGrid *ReadLongTifGrid(const char *file) {

  LongGrid *grid = NULL;
  TIFF *tif = NULL;
  GTIF *gtif = NULL;

  tif = OpenTif(file, "r"); // Also silences libtiff errors
  if (!tif) {
    return NULL;
  }

  gtif = GTIFNew(tif);
  if (!gtif) {
    XTIFFClose(tif);
    return NULL;
  }

  unsigned short sampleFormat, samplesPerPixel, bitsPerSample;
  TIFFGetField(tif, TIFFTAG_SAMPLESPERPIXEL, &samplesPerPixel);
  TIFFGetField(tif, TIFFTAG_BITSPERSAMPLE, &bitsPerSample);
  TIFFGetField(tif, TIFFTAG_SAMPLEFORMAT, &sampleFormat);

  if (sampleFormat != SAMPLEFORMAT_INT || bitsPerSample != 32 ||
      samplesPerPixel != 1) {
    WARNING_LOGF("%s is not a supported Int GeoTiff", file);
    GTIFFree(gtif);
    XTIFFClose(tif);
    return NULL;
  }

  int width, height;
  TIFFGetField(tif, TIFFTAG_IMAGEWIDTH, &width);
  TIFFGetField(tif, TIFFTAG_IMAGELENGTH, &height);

  short tiepointsize, pixscalesize;
  double *tiepoints; //[6];
  double *pixscale;  //[3];
  TIFFGetField(tif, TIFFTAG_GEOTIEPOINTS, &tiepointsize, &tiepoints);
  TIFFGetField(tif, TIFFTAG_GEOPIXELSCALE, &pixscalesize, &pixscale);

  grid = new LongGrid();

  grid->numCols = width;
  grid->numRows = height;
  grid->cellSize = pixscale[0];
  grid->extent.top = tiepoints[4];
  grid->extent.left = tiepoints[3];
  grid->extent.bottom = tiepoints[4] - (pixscale[1] * float(height));
  grid->extent.right = tiepoints[3] + (pixscale[0] * float(width));

  grid->data = new long *[grid->numRows];
  for (long i = 0; i < grid->numRows; i++) {
    grid->data[i] = new long[grid->numCols];
    if (TIFFReadScanline(tif, grid->data[i], (unsigned int)i, 1) == -1) {
      printf("eek!\n");
    }
  }

  GTIFFree(gtif);
  XTIFFClose(tif);

  return grid;
}
