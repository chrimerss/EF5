#ifndef PRECIP_READER_H
#define PRECIP_READER_H

#include "BasicGrids.h"
#include "Defines.h"
#include "PrecipType.h"
#include <string>
#include <vector>
#ifndef _WIN32
#include <thread>
#endif

class PrecipReader {
public:
  PrecipReader();
  ~PrecipReader();
  bool Read(char *file, SUPPORTED_PRECIP_TYPES type,
            std::vector<GridNode> *nodes, std::vector<float> *currentPrecip,
            float precipConvert, std::vector<float> *prevPrecip = NULL,
            bool hasQPF = false);
  // Starts reading an MRMS file on a background thread, so that it is in memory
  // when Read asks for it. A wrong guess costs time but never changes a result.
  void Prefetch(const char *file, SUPPORTED_PRECIP_TYPES type);

private:
  PrecipReader(const PrecipReader &);
  PrecipReader &operator=(const PrecipReader &);
  FloatGrid *TakePrefetched(const char *file);

  char lastPrecipFile[CONFIG_MAX_LEN * 2];
#ifndef _WIN32
  std::thread prefetcher;
  std::string prefetchFile;
  FloatGrid *prefetchGrid; // Belongs to the thread until it is joined
#endif
};

#endif
