#include "GridWriterFull.h"
#include "BasicConfigSection.h"
#include <algorithm>
#include <climits>
#ifndef _WIN32
#include <system_error>
#endif

extern LongGrid *g_DEM;

// Grids allowed to wait for the writers before WriteGrid blocks
static const size_t maxQueuedGrids = 8;

// Writers compress, which takes cores from the model, and the routing slows down
// a lot when its threads have to share. So one writer does all of the work
// while it keeps up. The others, each with a raster of its own, only help when
// this many grids are waiting, or in Flush, when the model is idle.
static const unsigned int maxWriters = 4;
static const size_t backlog = 5;

GridWriterFull::GridWriterFull() {
  initialized = false;
  ownRaster = NULL;
  indexedNodes = NULL;
#ifndef _WIN32
  busy = 0;
  flushing = false;
  stopping = false;
#endif
}

GridWriterFull::GridWriterFull(const GridWriterFull &other)
    : GridWriterFull() {}

GridWriterFull::~GridWriterFull() {
#ifndef _WIN32
  {
    std::lock_guard<std::mutex> guard(lock);
    stopping = true;
  }
  wake.notify_all();
  for (size_t i = 0; i < writers.size(); i++) {
    writers[i].join(); // The writers drain the queue before they stop
  }
#endif
  delete ownRaster;
}

FloatGrid *GridWriterFull::NewRaster() {
  FloatGrid *grid = new FloatGrid();

  // Initialize everything in the new grid

  grid->extent.left = g_DEM->extent.left;
  grid->extent.bottom = g_DEM->extent.bottom;
  grid->extent.right = g_DEM->extent.right;
  grid->extent.top = g_DEM->extent.top;
  grid->numCols = g_DEM->numCols;
  grid->numRows = g_DEM->numRows;
  grid->cellSize = g_DEM->cellSize;
  // 2019-04: output gridded surface runoff ---------------------------------
  //grid.noData = -9999.0f;
  grid->noData = -9.0f;
  // --------------------------------- 
  grid->geoSet = g_DEM->geoSet;
  grid->modelType = g_DEM->modelType;
  grid->geographicType = g_DEM->geographicType;
  grid->geodeticDatum = g_DEM->geodeticDatum;

  // Grid is setup! Copy over no data values everywhere
  size_t numCells = (size_t)grid->numRows * grid->numCols;
  grid->backingStore = new float[numCells];
  std::fill(grid->backingStore, grid->backingStore + numCells, grid->noData);
  grid->data = new float *[grid->numRows];
  for (long i = 0; i < grid->numRows; i++) {
    grid->data[i] = grid->backingStore + i * grid->numCols;
  }
  return grid;
}

void GridWriterFull::Initialize() {
  if (initialized) {
    return; // Already set up
  }
  initialized = true;

#ifndef _WIN32
  unsigned int count = std::thread::hardware_concurrency();
  count = std::max(1u, std::min(count, maxWriters));
  try {
    for (unsigned int i = 0; i < count; i++) {
      writers.push_back(std::thread(&GridWriterFull::WriterLoop, this, i == 0));
    }
  } catch (const std::system_error &) {
    // Use the threads there are; without any, WriteGrid writes synchronously
  }
#endif
}

void GridWriterFull::WriteGrid(std::vector<GridNode> *nodes,
                               std::vector<float> *data, const char *file,
                               bool ascii) {
  Job *job = new Job;
  job->values = *data;
  job->file = file;
  job->ascii = ascii;
  Submit(nodes, job);
}

void GridWriterFull::WriteGrid(std::vector<GridNode> *nodes,
                               std::vector<double> *data, const char *file,
                               bool ascii) {
  Job *job = new Job;
  job->values.assign(data->begin(), data->end());
  job->file = file;
  job->ascii = ascii;
  Submit(nodes, job);
}

void GridWriterFull::Flush() {
#ifndef _WIN32
  std::unique_lock<std::mutex> guard(lock);
  flushing = true;
  wake.notify_all();
  while (busy > 0) {
    done.wait(guard);
  }
  flushing = false;
#endif
}

void GridWriterFull::Submit(std::vector<GridNode> *nodes, Job *job) {
  Initialize();
  if (nodes != indexedNodes) {
    Flush(); // The writers must be idle before the cell map changes
    IndexNodes(nodes);
  }

#ifndef _WIN32
  if (!writers.empty()) {
    std::unique_lock<std::mutex> guard(lock);
    while (busy >= maxQueuedGrids) {
      done.wait(guard);
    }
    jobs.push_back(job);
    busy++;
    wake.notify_all(); // Each writer decides whether it is needed
    return;
  }
#endif

  if (!ownRaster) {
    ownRaster = NewRaster();
  }
  Write(job, ownRaster);
  delete job;
}

void GridWriterFull::IndexNodes(std::vector<GridNode> *nodes) {
  // The nodes are fixed for a simulation, so their raster cells are looked up
  // once
  size_t numNodes = nodes->size();
  cells.assign(numNodes, -1);
  for (size_t i = 0; i < numNodes; i++) {
    GridNode *node = &(nodes->at(i));
    if (node->gauge) {
      cells[i] = node->y * g_DEM->numCols + node->x;
    }
  }
  indexedNodes = nodes;
}

void GridWriterFull::Write(Job *job, FloatGrid *raster) {
  size_t numNodes = cells.size();
  for (size_t i = 0; i < numNodes; i++) {
    if (cells[i] >= 0) {
      raster->backingStore[cells[i]] = job->values.at(i);
    }
  }

  if (job->ascii) {
    WriteFloatAscGrid(job->file.c_str(), raster);
  } else {
    char *artist = NULL;
    char *copyright = NULL;
    char *datetime = NULL;
    if (g_basicConfig->GetArtist()[0]) {
      artist = g_basicConfig->GetArtist();
    }
    if (g_basicConfig->GetCopyright()[0]) {
      copyright = g_basicConfig->GetCopyright();
    }
    WriteFloatTifGrid(job->file.c_str(), raster, artist, datetime, copyright);
  }
}

#ifndef _WIN32
// Takes the oldest job whose file no writer has open, NULL if there is none
GridWriterFull::Job *GridWriterFull::NextJob() {
  for (size_t i = 0; i < jobs.size(); i++) {
    Job *job = jobs[i];
    if (std::find(writing.begin(), writing.end(), job->file) ==
        writing.end()) {
      jobs.erase(jobs.begin() + i);
      writing.push_back(job->file);
      return job;
    }
  }
  return NULL;
}

void GridWriterFull::WriterLoop(bool first) {
  FloatGrid *raster = NULL; // Made when first needed, since it is large
  std::unique_lock<std::mutex> guard(lock);
  while (true) {
    bool needed = first || flushing || stopping || jobs.size() >= backlog;
    Job *job = needed ? NextJob() : NULL;
    if (!job) {
      if (stopping && jobs.empty()) {
        break; // Nothing left to write
      }
      wake.wait(guard);
      continue;
    }
    guard.unlock();
    if (!raster) {
      raster = NewRaster();
    }
    Write(job, raster);
    guard.lock();
    writing.erase(std::find(writing.begin(), writing.end(), job->file));
    delete job;
    busy--;
    done.notify_all();
    wake.notify_all(); // A job for the same file may have been waiting
  }
  guard.unlock();
  delete raster;
}
#endif
