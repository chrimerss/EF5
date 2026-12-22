#include "PrecipReader.h"
#include "AscGrid.h"
#include "BifGrid.h"
#include "MRMSGrid.h"
#include "Messages.h"
#include "TRMMRTGrid.h"
#include "TRMMV6Grid.h"
#include "TifGrid.h"
#include <cstdio>
#include <cstring>
#ifndef _WIN32
#include <system_error>
#endif

static FloatGrid *LoadGrid(char *file, SUPPORTED_PRECIP_TYPES type) {
  switch (type) {
  case PRECIP_ASCII:
    return ReadFloatAscGrid(file);
  case PRECIP_BIF:
    return ReadFloatBifGrid(file);
  case PRECIP_TIF:
    return ReadFloatTifGrid(file);
  case PRECIP_MRMS:
    return ReadFloatMRMSGrid(file);
  case PRECIP_TRMMRT:
    return ReadFloatTRMMRTGrid(file, NULL);
    // case PRECIP_TRMMV7:
    //	return ReadFloatTRMMV6Grid(file);
  default:
    ERROR_LOG("Unsupported precip format!");
  }
  return NULL;
}

#ifndef _WIN32
static void LoadPrefetch(std::string file, SUPPORTED_PRECIP_TYPES type,
                         FloatGrid **grid) {
  *grid = LoadGrid(&file[0], type);
}

PrecipReader::PrecipReader() : prefetchGrid(NULL) { lastPrecipFile[0] = 0; }

PrecipReader::~PrecipReader() { delete TakePrefetched(""); }

void PrecipReader::Prefetch(const char *file, SUPPORTED_PRECIP_TYPES type) {
  // Only for MRMS files. Each is one gzip stream, so nothing else speeds it up,
  // while a TIFF decodes faster on all threads once it is needed.
  if (type != PRECIP_MRMS || prefetchFile == file ||
      !strcmp(lastPrecipFile, file)) {
    return;
  }
  delete TakePrefetched("");
  try {
    prefetcher = std::thread(LoadPrefetch, std::string(file), type,
                             &prefetchGrid);
    prefetchFile = file;
  } catch (const std::system_error &) {
    // No threads available, Read reads the file itself
  }
}

// Ends the prefetch and returns its grid if it was of this file, else NULL
FloatGrid *PrecipReader::TakePrefetched(const char *file) {
  if (!prefetcher.joinable()) {
    return NULL;
  }
  prefetcher.join();
  FloatGrid *grid = prefetchGrid;
  bool wanted = prefetchFile == file;
  prefetchGrid = NULL;
  prefetchFile.clear();
  if (!wanted) {
    delete grid;
    return NULL;
  }
  return grid;
}
#else
PrecipReader::PrecipReader() { lastPrecipFile[0] = 0; }
PrecipReader::~PrecipReader() {}
void PrecipReader::Prefetch(const char *, SUPPORTED_PRECIP_TYPES) {}
FloatGrid *PrecipReader::TakePrefetched(const char *) { return NULL; }
#endif

bool PrecipReader::Read(char *file, SUPPORTED_PRECIP_TYPES type,
                        std::vector<GridNode> *nodes,
                        std::vector<float> *currentPrecip, float precipConvert,
                        std::vector<float> *prevPrecip, bool hasQPF) {
  if (!strcmp(lastPrecipFile, file)) {
    if (prevPrecip) {
      for (size_t i = 0; i < nodes->size(); i++) {
        currentPrecip->at(i) = prevPrecip->at(i);
      }
    }
    return true; // This is the same precip file that we read last time, we
                 // assume currentPrecip is still valid!
  }

  if (!hasQPF) {
    // Update this here so we recheck for missing files & don't recheck for
    // forecast precip
    strcpy(lastPrecipFile, file);
  }

  FloatGrid *precipGrid = TakePrefetched(file);
  if (!precipGrid) {
    // Not prefetched, or it couldn't be read then but may have arrived since
    precipGrid = LoadGrid(file, type);
  }

  if (!precipGrid) {
    // The precip file was not found! We return zeros if there is no qpf.
    if (!hasQPF) {
      for (size_t i = 0; i < nodes->size(); i++) {
        currentPrecip->at(i) = 0;
      }
    }
    return false;
  }

  if (hasQPF) {
    // Update this here so we recheck for missing files & don't recheck for
    // forecast precip
    strcpy(lastPrecipFile, file);
  }

  // We have two options now... Either the precip grid & the basic grids are the
  // same Or they are different!

  if (g_DEM->IsSpatialMatch(precipGrid)) {
// The grids are the same! Our life is easy!
#pragma omp parallel for
    for (size_t i = 0; i < nodes->size(); i++) {
      GridNode *node = &(nodes->at(i));
      if (precipGrid->data[node->y][node->x] != precipGrid->noData &&
          precipGrid->data[node->y][node->x] > 0.0) {
        currentPrecip->at(i) =
            precipGrid->data[node->y][node->x] * precipConvert;
      } else {
        currentPrecip->at(i) = 0;
      }
    }

  } else {
// The grids are different, we must do some resampling fun.
#pragma omp parallel for
    for (size_t i = 0; i < nodes->size(); i++) {
      GridLoc pt;
      GridNode *node = &(nodes->at(i));
      if (precipGrid->GetGridLoc(node->refLoc.x, node->refLoc.y, &pt) &&
          precipGrid->data[pt.y][pt.x] != precipGrid->noData &&
          precipGrid->data[pt.y][pt.x] > 0.0) {
        currentPrecip->at(i) = precipGrid->data[pt.y][pt.x] * precipConvert;
      } else {
        currentPrecip->at(i) = 0;
      }
    }
  }

  delete precipGrid;

  return true;
}
