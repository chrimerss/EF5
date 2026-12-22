// A C++ version of the Rattle port, with the same algorithm, data layout and
// arithmetic. Comparing the port with this shows what the language costs, and
// comparing this with EF5 shows what the algorithm gains. It covers CRESTPHYS
// with kinematic wave routing on GeoTIFF grids; see ../README.md.
//
// Usage: twin <control file> [--threads N] [--io overlap|parallel|serial]
//             [--level 0-9]
#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <functional>
#include <map>
#include <string>
#include <strings.h>
#include <thread>
#include <vector>
#include <zlib.h>

typedef uint32_t u32;
typedef std::vector<unsigned char> Bytes;
typedef std::vector<std::function<void()> > Tasks;

static const u32 NONE = 0xffffffffu;

static void Fail(const std::string &why) {
  fprintf(stderr, "ERROR: %s\n", why.c_str());
  exit(1);
}

static double Now() {
  return std::chrono::duration<double>(
             std::chrono::steady_clock::now().time_since_epoch())
      .count();
}

// Runs the tasks in order on `threads` threads, each taking the next one
static void Run(const Tasks &tasks, int threads) {
  std::atomic<size_t> next(0);
  auto work = [&] {
    for (size_t t; (t = next++) < tasks.size();) {
      tasks[t]();
    }
  };
  std::vector<std::thread> helpers;
  for (int t = 1; t < threads; t++) {
    helpers.emplace_back(work);
  }
  work();
  for (auto &helper : helpers) {
    helper.join();
  }
}

// Splits 0..count into about `parts` ranges and adds a task for each
template <class F>
static void Split(Tasks *tasks, size_t count, size_t parts, F work) {
  size_t size = std::max<size_t>(1, (count + parts - 1) / parts);
  for (size_t a = 0; a < count; a += size) {
    size_t b = std::min(count, a + size);
    tasks->push_back([=] { work(a, b); });
  }
}

// ---------------------------------------------------------------- GeoTIFF

struct Shape {
  size_t cols = 0, rows = 0;
  double cell = 0, left = 0, top = 0, right = 0, bottom = 0;
  float noData = NAN;
  std::vector<unsigned char> keys; // the GeoKeyDirectory, as it was read
};

struct Tif {
  Shape shape;
  Bytes file;
  bool deflated = false;
  size_t stripRows = 0;
  std::vector<uint64_t> offsets, counts;
};

static bool ReadFile(const std::string &name, Bytes *out) {
  FILE *f = fopen(name.c_str(), "rb");
  if (!f) {
    return false;
  }
  fseek(f, 0, SEEK_END);
  out->resize(ftell(f));
  fseek(f, 0, SEEK_SET);
  size_t got = fread(out->data(), 1, out->size(), f);
  fclose(f);
  return got == out->size();
}

template <class T> static T At(const Bytes &b, size_t at) {
  if (at + sizeof(T) > b.size()) {
    Fail("a TIFF is cut short");
  }
  T v;
  memcpy(&v, &b[at], sizeof(T));
  return v;
}

static void ParseTif(const std::string &name, Tif *tif) {
  const Bytes &b = tif->file;
  Shape &s = tif->shape;
  s = Shape();
  if (At<u32>(b, 0) != 0x002a4949) {
    Fail(name + " is not a little-endian TIFF");
  }
  size_t dir = At<u32>(b, 4);
  int entries = At<uint16_t>(b, dir);
  int bits = 1, samples = 1, format = 1, compression = 1, predictor = 1;
  double scale[2] = {0, 0}, tie[2] = {0, 0};
  size_t stripRows = 0;
  for (int e = 0; e < entries; e++) {
    size_t at = dir + 2 + 12 * e;
    int tag = At<uint16_t>(b, at), type = At<uint16_t>(b, at + 2);
    size_t count = At<u32>(b, at + 4);
    size_t width = type == 3 ? 2 : type == 4 ? 4 : type == 12 ? 8 : 1;
    size_t data = count * width <= 4 ? at + 8 : At<u32>(b, at + 8);
    auto number = [&](size_t i) -> size_t {
      return type == 3 ? At<uint16_t>(b, data + 2 * i)
                       : At<u32>(b, data + 4 * i);
    };
    switch (tag) {
    case 256: s.cols = number(0); break;
    case 257: s.rows = number(0); break;
    case 258: bits = number(0); break;
    case 259: compression = number(0); break;
    case 277: samples = number(0); break;
    case 278: stripRows = number(0); break;
    case 317: predictor = number(0); break;
    case 339: format = number(0); break;
    case 322: Fail(name + " is tiled"); break;
    case 273:
    case 279: {
      std::vector<uint64_t> &list = tag == 273 ? tif->offsets : tif->counts;
      list.resize(count);
      for (size_t i = 0; i < count; i++) {
        list[i] = number(i);
      }
      break;
    }
    case 33550:
      scale[0] = At<double>(b, data);
      scale[1] = At<double>(b, data + 8);
      break;
    case 33922:
      tie[0] = At<double>(b, data + 24);
      tie[1] = At<double>(b, data + 32);
      break;
    case 34735:
      s.keys.assign(b.begin() + data, b.begin() + data + 2 * count);
      break;
    case 42113:
      s.noData = atof(
          std::string(b.begin() + data, b.begin() + data + count).c_str());
      break;
    }
  }
  if (bits != 32 || format != 3 || samples != 1 || predictor != 1 ||
      (compression != 1 && compression != 8 && compression != 32946)) {
    Fail(name + " is not a plain or Deflate-compressed Float32 TIFF");
  }
  tif->deflated = compression != 1;
  tif->stripRows = std::min(stripRows ? stripRows : s.rows, s.rows);
  if (!s.cols || !s.rows || tif->offsets.size() != tif->counts.size() ||
      tif->offsets.size() !=
          (s.rows + tif->stripRows - 1) / tif->stripRows) {
    Fail(name + " has the wrong number of strips");
  }
  s.cell = scale[0];
  s.left = tie[0];
  s.top = tie[1];
  s.right = tie[0] + scale[0] * float(s.cols);
  s.bottom = tie[1] - scale[1] * float(s.rows);
}

// Decodes strips first..last into the raster; a bad strip becomes no data
static void Decode(const Tif &tif, size_t first, size_t last, float *raster) {
  size_t cols = tif.shape.cols;
  for (size_t s = first; s < last; s++) {
    size_t row = s * tif.stripRows;
    size_t rows = std::min(tif.stripRows, tif.shape.rows - row);
    float *out = raster + row * cols;
    uLongf size = rows * cols * 4;
    uint64_t at = tif.offsets[s], count = tif.counts[s];
    bool good = at + count <= tif.file.size();
    if (good && tif.deflated) {
      good = uncompress((Bytef *)out, &size, &tif.file[at], count) == Z_OK &&
             size == rows * cols * 4;
    } else if (good) {
      good = count >= size;
      if (good) {
        memcpy(out, &tif.file[at], size);
      }
    }
    if (!good) {
      std::fill(out, out + rows * cols, tif.shape.noData);
    }
  }
}

static void DecodeTasks(Tasks *tasks, const Tif &tif, float *raster,
                        size_t parts) {
  Split(tasks, tif.offsets.size(), parts,
        [&tif, raster](size_t a, size_t b) { Decode(tif, a, b, raster); });
}

// ----------------------------------------------------------- Control file

typedef std::vector<std::pair<std::string, std::string> > Section;

static std::string Lower(std::string s) {
  for (auto &c : s) {
    c = tolower(c);
  }
  return s;
}

struct Control {
  // "kind name" in lower case, such as "gauge g0"
  std::vector<std::pair<std::string, Section> > sections;

  void Read(const char *name) {
    Bytes text;
    if (!ReadFile(name, &text)) {
      Fail(std::string("can't read ") + name);
    }
    std::string word;
    auto flush = [&] {
      size_t eq = word.find('=');
      if (eq != std::string::npos && !sections.empty()) {
        sections.back().second.push_back(
            {Lower(word.substr(0, eq)), word.substr(eq + 1)});
      }
      word.clear();
    };
    for (size_t i = 0; i < text.size(); i++) {
      char c = text[i];
      if (c == '#') { // a comment, to the end of the line
        while (i < text.size() && text[i] != '\n') {
          i++;
        }
        flush();
      } else if (c == '[') {
        flush();
        size_t from = ++i;
        while (i < text.size() && text[i] != ']') {
          i++;
        }
        sections.push_back({Lower(std::string(text.begin() + from,
                                              text.begin() + i)),
                            Section()});
      } else if (isspace((unsigned char)c)) {
        flush();
      } else {
        word += c;
      }
    }
    flush();
  }

  const Section &Find(const std::string &name) const {
    for (auto &s : sections) {
      if (s.first == name) {
        return s.second;
      }
    }
    Fail("the control file has no [" + name + "]");
    static Section none;
    return none;
  }
};

static std::string Get(const Section &s, const char *key) {
  for (auto &entry : s) {
    if (entry.first == key) {
      return entry.second;
    }
  }
  return "";
}

static float Number(const Section &s, const char *key) {
  std::string v = Get(s, key);
  if (v.empty()) {
    Fail(std::string("the parameter ") + key + " is missing");
  }
  return atof(v.c_str());
}

// ------------------------------------------------------------------ Time

struct Every {
  int count;
  char unit;
};

static Every ParseEvery(const std::string &text) {
  Every e = {1, 0};
  size_t used = 0;
  while (used < text.size() && isdigit((unsigned char)text[used])) {
    used++;
  }
  if (used) {
    e.count = atoi(text.substr(0, used).c_str());
  }
  e.unit = used < text.size() ? text[used] : 0;
  if (!strchr("ymdhus", e.unit) || !e.unit) {
    Fail("bad time step " + text);
  }
  return e;
}

static float Seconds(Every e) {
  double unit = e.unit == 'y'   ? 31536000
                : e.unit == 'm' ? 2592000
                : e.unit == 'd' ? 86400
                : e.unit == 'h' ? 3600
                : e.unit == 'u' ? 60
                                : 1;
  return e.count * unit;
}

static time_t Next(time_t t, Every e) {
  struct tm at;
  gmtime_r(&t, &at);
  switch (e.unit) {
  case 'y': at.tm_year += e.count; break;
  case 'm': at.tm_mon += e.count; break;
  case 'd': at.tm_mday += e.count; break;
  case 'h': at.tm_hour += e.count; break;
  case 'u': at.tm_min += e.count; break;
  case 's': at.tm_sec += e.count; break;
  }
  return timegm(&at);
}

static time_t ParseTime(const std::string &text) {
  struct tm at;
  memset(&at, 0, sizeof(at));
  if (sscanf(text.c_str(), "%4d%2d%2d%2d%2d%2d", &at.tm_year, &at.tm_mon,
             &at.tm_mday, &at.tm_hour, &at.tm_min, &at.tm_sec) < 5) {
    Fail("bad time " + text);
  }
  at.tm_year -= 1900;
  at.tm_mon -= 1;
  return timegm(&at);
}

// Replaces the first YYYY, MM, DD, HH, UU and SS
static std::string Dated(std::string name, time_t t) {
  struct tm at;
  gmtime_r(&t, &at);
  const char *marks[] = {"YYYY", "MM", "DD", "HH", "UU", "SS"};
  int values[] = {at.tm_year + 1900, at.tm_mon + 1, at.tm_mday,
                  at.tm_hour,        at.tm_min,     at.tm_sec};
  size_t places[6];
  for (int i = 0; i < 6; i++) {
    places[i] = name.find(marks[i]);
  }
  for (int i = 0; i < 6; i++) {
    if (places[i] != std::string::npos) {
      char digits[16];
      snprintf(digits, sizeof(digits), i ? "%02d" : "%04d", values[i]);
      name.replace(places[i], strlen(marks[i]), digits);
    }
  }
  return name;
}

// ----------------------------------------------------------------- Model

// What doesn't change while the model runs. Nodes are in post-order: a node
// comes right after everything upstream of it, so its subtree is the `size`
// nodes that end with it.
struct Node {
  double drain;     // fraction of the soil water that drains in a step
  double flowWidth; // cell area over flow length (m)
  // The soil: capacity, that times 1+b, 1+b, 1/(1+b), 1-im
  float wm, wmMax, bPlus, bInverse, pervious;
  float ke, fc, hmaxaq, gwc, gwe;
  float alpha, beta, alpha0, leaki;
  float horLen, area, contribArea;
  // Interflow goes to two cells; `split` is the share of the lower one
  float split, areaLower, areaUpper;
  u32 size;
  u32 leakStart; // where its interflow sources start in Net::leaks
  u32 channel;
};

struct State {
  float sm, gw, pq, po, ir;
};

struct Leak {
  double lower, upper;
};

struct Flows {
  float fast, inter, base;
};

// x, but at least 0 and at most `most`; 0 for a NaN
static inline double Within(double x, double most) {
  return x > 0.0 ? (x < most ? x : most) : 0.0;
}

static inline Flows Water(const Node &p, State *s, float hours, float precipIn,
                          float petIn) {
  double rain = precipIn * hours; // mm
  double demand = (double)(petIn * hours) * p.ke;
  // Water that was routed in earlier, and doesn't fit
  float held = s->sm;
  double overland = 0.0;
  if (s->sm > p.wm) {
    held = p.wm;
    overland = s->sm - p.wm;
  }

  double soil, toGround = 0.0, toInter = 0.0;
  float gw = s->gw;
  if (rain > demand) {
    double net = rain - demand;
    double reaches = Within(net * p.pervious, net);
    double runoff = reaches;
    soil = held;
    if (held < p.wm) {
      double wmMax = p.wmMax;
      double a = wmMax * (1 - powf(1 - held / p.wm, p.bInverse));
      if (reaches + a >= wmMax) {
        double room = p.wm - held;
        if (reaches < room) { // only by rounding
          soil = held + reaches;
          runoff = 0.0;
        } else {
          soil = p.wm;
          runoff = reaches - room;
        }
      } else {
        double b = p.bPlus;
        double curve =
            pow(1 - a / wmMax, b) - pow(1 - (a + reaches) / wmMax, b);
        double into = Within(p.wm * curve, reaches);
        soil = held + into;
        runoff = reaches - into;
      }
    }
    double can = ((held + soil) / p.wm / 2) * (p.fc * hours);
    toGround = Within(can, runoff);
    toInter = runoff - toGround;
    overland = (net - reaches) + overland;
  } else {
    double fromSoil = Within((demand - rain) * held / p.wm, held);
    double fromGround =
        Within((demand - fromSoil - rain) * gw / p.hmaxaq, gw);
    soil = held - fromSoil;
    gw = gw - fromGround;
  }

  double drained = Within(soil * p.drain, soil);
  s->sm = soil - drained;
  gw = gw + (toGround + drained);

  // The aquifer spills what doesn't fit, and then drains
  double spill = 0.0;
  if (gw > p.hmaxaq) {
    spill = gw - p.hmaxaq;
    gw = p.hmaxaq;
  }
  double base = p.gwc * (expf(p.gwe * gw / p.hmaxaq) - 1) * hours;
  base = Within(base, gw);
  s->gw = gw - base;

  double seconds = hours * 3600.0f;
  Flows out;
  out.fast = overland / seconds;
  out.inter = toInter / seconds;
  out.base = (spill + base) / seconds;
  return out;
}

// Solves d * q + alpha * q^beta = rhs for q >= 0, as SolveKW does in EF5
static float Solve(float d, float alpha, float beta, float rhs, float guess) {
  if (!(rhs > 0.0f)) {
    return 0.0f;
  }
  double lo = 0.0, hi = rhs / d;
  if (!(alpha > 0.0f)) {
    return hi;
  }
  double q = (guess > lo && guess < hi) ? guess : 0.5 * hi;
  for (int i = 0; i < 60; i++) {
    double power = pow(q, (double)beta);
    double error = d * q + alpha * power - rhs;
    if (fabs(error) <= 1e-6 * rhs || hi - lo <= 1e-12 * hi) {
      break;
    }
    if (error > 0.0) {
      hi = q;
    } else {
      lo = q;
    }
    double next = q - error / (d + alpha * beta * power / q);
    q = (next > lo && next < hi) ? next : 0.5 * (lo + hi);
  }
  return q;
}

// One implicit step of the kinematic wave over one cell
static float Wave(float d, float alpha, float beta, double in, float before,
                  float lateral) {
  float slope = 0.0;
  if (in + before > 0.0) {
    slope = pow((in + before) / 2.0, beta - 1.0);
    if (!std::isfinite(slope)) {
      slope = 0.0;
    }
  }
  float a = d * in;
  float b = alpha * beta * before * slope;
  float e = alpha * beta * slope;
  float guess = (a + b + lateral) / (d + e);
  float rhs = a + alpha * powf(before, beta) + lateral;
  return Solve(d, alpha, beta, rhs, guess);
}

struct Step {
  float hours;
  const float *precip; // raster
  float precipConvert, precipNoData;
};

struct Net {
  std::vector<Node> nodes;
  std::vector<u32> cells;   // the raster cell of each node
  std::vector<u32> leaks;   // 2 * source + (1 if its upper share)
  std::vector<u32> places;  // where each node's precipitation is, or NONE
  std::vector<float> pet;
  std::vector<State> state;
  std::vector<Leak> leaked;
  std::vector<size_t> cuts; // chunk c is cuts[c]..cuts[c + 1]
  std::vector<u32> trunk;   // nodes whose subtree crosses a cut
};

// Runs a step for node i, which needs all nodes upstream of it done
static inline void Cell(Net *net, const Step &step, size_t i, float *smOut,
                        float *qOut) {
  const Node &p = net->nodes[i];
  State *s = &net->state[i];
  u32 place = net->places[i];
  float rain = 0;
  if (place != NONE) {
    float v = step.precip[place];
    if (v != step.precipNoData && v > 0.0) {
      rain = v * step.precipConvert;
    }
  }
  Flows flow = Water(p, s, step.hours, rain, net->pet[i]);
  smOut[i] = s->sm * 100.0 / p.wm;

  // Inflow from the nodes that drain straight into this one
  double inOverland = 0.0, inChannel = 0.0, inLeak = 0.0;
  size_t at = i, left = p.size - 1;
  while (left > 0) {
    at -= 1;
    const Node &up = net->nodes[at];
    if (up.channel) {
      inChannel += net->state[at].pq;
    } else {
      inOverland += net->state[at].pq * up.flowWidth;
    }
    left -= up.size;
    at -= up.size - 1;
  }

  float seconds = step.hours * 3600.0f;
  float d = seconds / p.horLen;
  float q;
  Leak mine = {0.0, 0.0};
  if (!p.channel) {
    float fast = flow.fast / 1000.0;
    s->pq = Wave(d, p.alpha0, 0.6f, inOverland / p.flowWidth, s->pq,
                 seconds * fast);
    s->ir += flow.inter + flow.base;
    double leak = s->ir * p.leaki;
    s->ir -= leak;
    if (s->ir < 0) {
      s->ir = 0;
    }
    if (p.areaLower > 0) {
      mine.lower = leak * (double)p.split * p.area / p.areaLower;
    }
    mine.upper = leak * (1.0 - p.split) * p.area / p.areaUpper;
  }
  net->leaked[i] = mine; // it may leak into itself
  u32 end = net->nodes[i + 1].leakStart;
  for (u32 e = p.leakStart; e < end; e++) {
    const Leak &from = net->leaked[net->leaks[e] / 2];
    inLeak += net->leaks[e] % 2 ? from.upper : from.lower;
  }
  if (!p.channel) {
    q = s->pq * p.flowWidth;
    q += inLeak * p.area / 3.6;
    s->ir = s->ir + inLeak;
  } else {
    float inter = flow.inter + inLeak;
    float fast = flow.fast / 1000.0;
    float base = flow.base / 1000.0;
    inter /= 1000.0;
    float lateral = seconds * (fast + inter + base);
    s->po = Wave(d, p.alpha0, 0.6f, inOverland / p.flowWidth, s->po, lateral);
    float side = s->po * p.flowWidth / p.horLen;
    s->pq = Wave(d, p.alpha, p.beta, inChannel, s->pq, seconds * side);
    q = s->pq;
  }
  float unit = q / p.contribArea;
  qOut[i] = floorf(unit * 10.0f + 0.5f) / 10.0f;
}

// ------------------------------------------------------------ Grid output

struct Output {
  std::string name;
  std::vector<float> values; // one for each node
  std::vector<Bytes> blocks; // its strips, compressed
  std::vector<std::vector<u32> > counts;
};

static const float OUT_NO_DATA = -9.0f;

static void Encode(Output *out, size_t block, size_t first, size_t last,
                   size_t cols, const std::vector<u32> &nodeAt, int level) {
  std::vector<float> row(cols);
  Bytes &bytes = out->blocks[block];
  std::vector<u32> &counts = out->counts[block];
  bytes.clear();
  counts.clear();
  size_t bound = compressBound(cols * 4);
  for (size_t r = first; r < last; r++) {
    for (size_t c = 0; c < cols; c++) {
      u32 node = nodeAt[r * cols + c];
      row[c] = node == NONE ? OUT_NO_DATA : out->values[node];
    }
    size_t at = bytes.size();
    bytes.resize(at + bound);
    uLongf size = bound;
    if (compress2(&bytes[at], &size, (const Bytef *)row.data(), cols * 4,
                  level) != Z_OK) {
      Fail("compression failed");
    }
    bytes.resize(at + size);
    counts.push_back(size);
  }
}

static const size_t BLOCK_ROWS = 64;

static void EncodeTasks(Tasks *tasks, Output *out, const Shape &shape,
                        const std::vector<u32> &nodeAt, int level) {
  size_t blocks = (shape.rows + BLOCK_ROWS - 1) / BLOCK_ROWS;
  out->blocks.resize(blocks);
  out->counts.resize(blocks);
  for (size_t b = 0; b < blocks; b++) {
    size_t first = b * BLOCK_ROWS;
    size_t last = std::min(shape.rows, first + BLOCK_ROWS);
    size_t cols = shape.cols;
    tasks->push_back([=, &nodeAt] {
      Encode(out, b, first, last, cols, nodeAt, level);
    });
  }
}

template <class T> static void Put(Bytes *b, T v) {
  const unsigned char *p = (const unsigned char *)&v;
  b->insert(b->end(), p, p + sizeof(T));
}

// Writes the header, the strips and then the directory
static void WriteTif(const Output &out, const Shape &shape) {
  u32 rows = shape.rows;
  std::vector<u32> counts, offsets;
  u32 at = 8;
  for (auto &list : out.counts) {
    for (u32 count : list) {
      offsets.push_back(at);
      counts.push_back(count);
      at += count;
    }
  }
  at += at % 2;
  Bytes extra; // what doesn't fit in a directory entry
  u32 extraAt = at;
  auto place = [&](const void *data, size_t size) {
    u32 where = extraAt + extra.size();
    extra.insert(extra.end(), (const unsigned char *)data,
                 (const unsigned char *)data + size);
    extra.resize((extra.size() + 7) / 8 * 8);
    return where;
  };
  Bytes dir;
  uint16_t entries = 0;
  auto entry = [&](int tag, int type, u32 count, u32 value) {
    Put<uint16_t>(&dir, tag);
    Put<uint16_t>(&dir, type);
    Put<u32>(&dir, count);
    Put<u32>(&dir, value);
    entries++;
  };
  double scale[3] = {shape.cell, shape.cell, 0};
  double tie[6] = {0, 0, 0, shape.left, shape.top, 0};
  const char software[] = "EF5 v1.3.3", noData[] = "-9.000000";
  entry(256, 3, 1, shape.cols);
  entry(257, 3, 1, rows);
  entry(258, 3, 1, 32);
  entry(259, 3, 1, 32946);
  entry(262, 3, 1, 1);
  entry(273, 4, rows, rows == 1 ? offsets[0] : place(&offsets[0], 4 * rows));
  entry(277, 3, 1, 1);
  entry(278, 3, 1, 1);
  entry(279, 4, rows, rows == 1 ? counts[0] : place(&counts[0], 4 * rows));
  entry(305, 2, sizeof(software), place(software, sizeof(software)));
  entry(339, 3, 1, 3);
  entry(33550, 12, 3, place(scale, sizeof(scale)));
  entry(33922, 12, 6, place(tie, sizeof(tie)));
  if (!shape.keys.empty()) {
    entry(34735, 3, shape.keys.size() / 2,
          place(shape.keys.data(), shape.keys.size()));
  }
  entry(42113, 2, sizeof(noData), place(noData, sizeof(noData)));
  Bytes head;
  Put<u32>(&head, 0x002a4949);
  Put<u32>(&head, extraAt + extra.size());
  FILE *f = fopen(out.name.c_str(), "wb");
  if (!f) {
    Fail("can't write " + out.name);
  }
  bool good = fwrite(head.data(), 1, head.size(), f) == head.size();
  u32 written = 8;
  for (auto &block : out.blocks) {
    good &= fwrite(block.data(), 1, block.size(), f) == block.size();
    written += block.size();
  }
  if (written < extraAt) {
    good &= fputc(0, f) == 0;
  }
  Bytes last(extra);
  Put<uint16_t>(&last, entries);
  last.insert(last.end(), dir.begin(), dir.end());
  Put<u32>(&last, 0);
  good &= fwrite(last.data(), 1, last.size(), f) == last.size();
  good &= fclose(f) == 0;
  if (!good) {
    Fail("can't write " + out.name);
  }
}

// ----------------------------------------------------------------- Setup

struct Place {
  float x, y;
};

static Place RefLoc(const Shape &g, u32 cell) {
  size_t x = cell % g.cols, y = cell / g.cols;
  Place p;
  p.x = (float)x * g.cell + g.left;
  p.y = g.top - (float)y * g.cell;
  return p;
}

// The cell of `to` that holds the centre of the DEM's cell, or NONE
static u32 Locate(const Shape &dem, const Shape &to, u32 cell) {
  if (dem.cols == to.cols && dem.rows == to.rows) {
    return cell;
  }
  Place p = RefLoc(dem, cell);
  if (to.left > p.x || to.right < p.x || to.bottom > p.y || to.top < p.y) {
    return NONE;
  }
  float xDiff = p.x - to.left, yDiff = to.top - p.y;
  float xLoc = xDiff / to.cell, yLoc = yDiff / to.cell;
  long x = std::min<long>(std::max<long>((long)xLoc, 0), to.cols - 1);
  long y = std::min<long>(std::max<long>((long)yLoc, 0), to.rows - 1);
  return y * to.cols + x;
}

struct Geographic {
  double metres; // north to south in a cell

  explicit Geographic(double cell) {
    float size = cell;
    metres = size * 110574;
  }
  double East(float y) const {
    return metres * cos(y / 180 * 3.1415926);
  }
  // `dir` is 1 for east and goes on counterclockwise to 8
  float Length(float y, int dir) const {
    if (dir == 3 || dir == 7) {
      return metres;
    }
    double east = East(y);
    return dir % 2 ? east : sqrt(east * east + metres * metres);
  }
  float Area(float y) const {
    float east = East(y);
    return (east * metres) / 1000000;
  }
};

static const int DX[9] = {0, 1, 1, 0, -1, -1, -1, 0, 1};
static const int DY[9] = {0, 0, -1, -1, -1, 0, 1, 1, 1};

static int Opposite(int dir) { return (dir + 3) % 8 + 1; }

// The parameters, in the order of the names below
enum { WM, B, IM, KE, FC, KSOIL, IWU, IGW, HMAXAQ, GWC, GWE, CREST_COUNT };
enum { UNDER, LEAKI, TH, ISU, ALPHA, BETA, ALPHA0, KW_COUNT };
static const char *names[] = {"wm",     "b",   "im",    "ke",    "fc",
                              "ksoil",  "iwu", "igw",   "hmaxaq", "gwc",
                              "gwe",    "under", "leaki", "th",   "isu",
                              "alpha",  "beta", "alpha0"};

int main(int argc, char **argv) {
  if (argc < 2) {
    Fail("usage: twin CONTROL [--threads N] [--io overlap|parallel|serial] "
         "[--level L]");
  }
  int threads = std::thread::hardware_concurrency(), level = 6;
  std::string io = "overlap";
  for (int i = 2; i + 1 < argc; i += 2) {
    std::string option = argv[i];
    if (option == "--threads") {
      threads = atoi(argv[i + 1]);
    } else if (option == "--io") {
      io = argv[i + 1];
    } else if (option == "--level") {
      level = atoi(argv[i + 1]);
    } else {
      Fail("unknown option " + option);
    }
  }
  threads = std::max(threads, 1);
  size_t parts = threads * 8;
  double begun = Now(), mark = begun;
  auto lap = [&](const char *what) {
    double now = Now();
    printf("%-28s %.3f s\n", what, now - mark);
    mark = now;
  };

  Control control;
  control.Read(argv[1]);
  const Section &task = control.Find(
      "task " + Lower(Get(control.Find("execute"), "task")));
  const Section &basic = control.Find("basic");
  const Section &rain =
      control.Find("precipforcing " + Lower(Get(task, "precip")));
  const Section &evap = control.Find("petforcing " + Lower(Get(task, "pet")));
  const Section *sets[2] = {
      &control.Find("crestphysparamset " + Lower(Get(task, "param_set"))),
      &control.Find("kwparamset " + Lower(Get(task, "routing_param_set")))};
  if (Lower(Get(task, "model")) != "crestphys" ||
      Lower(Get(task, "routing")) != "kw" ||
      Lower(Get(basic, "proj")) != "geographic") {
    Fail("only CRESTPHYS with KW on a geographic grid is supported");
  }

  // Read every grid at once. The first three are the DEM, DDM and FAM.
  std::vector<std::string> gridNames = {Get(basic, "dem"), Get(basic, "ddm"),
                                        Get(basic, "fam")};
  std::vector<int> gridOf(CREST_COUNT + KW_COUNT, -1);
  std::vector<float> scalar(CREST_COUNT + KW_COUNT);
  for (int p = 0; p < CREST_COUNT + KW_COUNT; p++) {
    const Section &set = *sets[p >= CREST_COUNT];
    scalar[p] = Number(set, names[p]);
    std::string grid = Get(set, (std::string(names[p]) + "_grid").c_str());
    if (!grid.empty()) {
      gridOf[p] = gridNames.size();
      gridNames.push_back(grid);
    }
  }
  std::vector<Tif> tifs(gridNames.size());
  std::vector<std::vector<float> > rasters(gridNames.size());
  Tasks tasks;
  for (size_t g = 0; g < tifs.size(); g++) {
    tasks.push_back([&, g] {
      if (!ReadFile(gridNames[g], &tifs[g].file)) {
        Fail("can't read " + gridNames[g]);
      }
      ParseTif(gridNames[g], &tifs[g]);
      rasters[g].resize(tifs[g].shape.cols * tifs[g].shape.rows);
    });
  }
  Run(tasks, threads);
  tasks.clear();
  for (size_t g = 0; g < tifs.size(); g++) {
    DecodeTasks(&tasks, tifs[g], rasters[g].data(), parts);
  }
  Run(tasks, threads);
  for (auto &tif : tifs) {
    Bytes().swap(tif.file);
  }
  lap("read the grids");

  // Clean the flow directions, and find what flows into each cell
  const Shape dem = tifs[0].shape;
  size_t cols = dem.cols, rows = dem.rows, total = cols * rows;
  for (int g = 1; g < 3; g++) {
    if (tifs[g].shape.cols != cols || tifs[g].shape.rows != rows) {
      Fail("the DEM, DDM and FAM differ in size");
    }
  }
  bool esri = Lower(Get(basic, "esriddm")) == "true" ||
              Get(basic, "esriddm") == "1";
  const std::vector<float> &height = rasters[0], &accum = rasters[2];
  std::vector<unsigned char> flow(total), into(total);
  std::atomic<bool> bad(false);
  tasks.clear();
  Split(&tasks, total, parts, [&](size_t a, size_t b) {
    for (size_t i = a; i < b; i++) {
      float d = rasters[1][i];
      flow[i] = 0;
      if (d == tifs[1].shape.noData || (int)d == 0 ||
          height[i] == dem.noData || accum[i] == tifs[2].shape.noData) {
        continue;
      }
      int code = (int)d;
      if (esri) {
        int shift = 0;
        while (shift < 8 && (1 << shift) != code) {
          shift++;
        }
        code = shift == 0 ? 1 : shift < 8 ? 9 - shift : 9;
      }
      if (code < 1 || code > 8) {
        bad = true;
        continue;
      }
      flow[i] = code;
    }
  });
  Run(tasks, threads);
  if (bad) {
    Fail("the drainage direction map has invalid values");
  }
  tasks.clear();
  Split(&tasks, rows, parts, [&](size_t a, size_t b) {
    for (long y = a; y < (long)b; y++) {
      for (long x = 0; x < (long)cols; x++) {
        int mask = 0;
        for (int dir = 1; dir <= 8; dir++) {
          long ux = x + DX[dir], uy = y + DY[dir];
          if (ux >= 0 && uy >= 0 && ux < (long)cols && uy < (long)rows &&
              flow[uy * cols + ux] == Opposite(dir)) {
            mask |= 1 << (dir - 1);
          }
        }
        into[y * cols + x] = mask;
      }
    }
  });
  Run(tasks, threads);

  // The basin's gauges, by decreasing flow accumulation
  std::map<std::string, u32> gaugeCells;
  for (auto &section : control.sections) {
    if (section.first.compare(0, 6, "gauge ")) {
      continue;
    }
    std::string x = Get(section.second, "cellx"),
                y = Get(section.second, "celly");
    if (x.empty() || y.empty()) {
      Fail("[" + section.first + "] needs cellx and celly");
    }
    size_t cx = atol(x.c_str()), cy = atol(y.c_str());
    if (cx >= cols || cy >= rows) {
      Fail("[" + section.first + "] is outside the grid");
    }
    gaugeCells[section.first.substr(6)] = cy * cols + cx;
  }
  std::vector<u32> outlets;
  for (auto &entry :
       control.Find("basin " + Lower(Get(task, "basin")))) {
    if (entry.first == "gauge") {
      auto found = gaugeCells.find(Lower(entry.second));
      if (found == gaugeCells.end()) {
        Fail("there is no gauge " + entry.second);
      }
      outlets.push_back(found->second);
    }
  }
  std::stable_sort(outlets.begin(), outlets.end(), [&](u32 a, u32 b) {
    return (long)accum[a] > (long)accum[b];
  });

  // Walk upstream from each outlet, in the order that EF5 numbers the nodes:
  // a node's children are consecutive
  std::vector<u32> nodeAt(total, NONE); // of each cell; for now, any order
  std::vector<u32> cellOf, downOf, childOf, stack;
  size_t valid = 0;
  for (size_t i = 0; i < total; i++) {
    valid += flow[i] != 0;
  }
  cellOf.reserve(valid);
  downOf.reserve(valid);
  childOf.reserve(valid);
  for (u32 outlet : outlets) {
    if (nodeAt[outlet] != NONE) {
      continue;
    }
    if (!flow[outlet] || accum[outlet] < 0) {
      Fail("a gauge is in a cell with no data");
    }
    auto add = [&](u32 cell, u32 down) {
      nodeAt[cell] = cellOf.size();
      stack.push_back(cellOf.size());
      cellOf.push_back(cell);
      downOf.push_back(down);
      childOf.push_back(0);
    };
    add(outlet, NONE);
    while (!stack.empty()) {
      u32 i = stack.back(), cell = cellOf[i];
      stack.pop_back();
      childOf[i] = cellOf.size();
      for (int dir = 1; dir <= 8; dir++) {
        if (into[cell] >> (dir - 1) & 1) {
          u32 up = cell + DY[dir] * (long)cols + DX[dir];
          if (nodeAt[up] != NONE) {
            Fail("the flow directions have a loop, or an outlet is upstream "
                 "of one with less flow accumulation");
          }
          add(up, i);
        }
      }
    }
  }
  size_t count = cellOf.size();
  lap("find the basin");

  // Renumber in post-order, where a node's children keep their order
  std::vector<u32> sizeOf(count, 1), post(count), numbered(count);
  for (size_t i = count; i-- > 0;) {
    if (downOf[i] != NONE) {
      sizeOf[downOf[i]] += sizeOf[i];
    }
  }
  size_t done = 0;
  for (size_t i = 0; i < count; i++) {
    if (downOf[i] == NONE) {
      done += sizeOf[i];
      post[i] = done - 1;
    }
    u32 last = post[i];
    size_t children = __builtin_popcount(into[cellOf[i]]);
    for (size_t c = childOf[i] + children; c-- > childOf[i];) {
      post[c] = last - 1;
      last -= sizeOf[c];
    }
    numbered[post[i]] = i;
  }

  // Fill in the nodes
  Net net;
  net.nodes.resize(count + 1); // the last one only ends the leaks
  net.cells.resize(count);
  net.state.assign(count, State());
  net.leaked.assign(count, Leak());
  net.places.resize(count);
  net.pet.assign(count, 0);
  std::vector<u32> down(count);
  std::vector<float> crossing(count); // seconds that interflow takes
  Geographic earth(dem.cell);
  Every every = ParseEvery(Get(task, "timestep"));
  float hours = Seconds(every) / 3600.0f;
  tasks.clear();
  Split(&tasks, count, parts, [&](size_t a, size_t b) {
    for (size_t i = a; i < b; i++) {
      Node &p = net.nodes[i];
      u32 old = numbered[i], cell = cellOf[old];
      net.cells[i] = cell;
      nodeAt[cell] = i;
      p.size = sizeOf[old];
      down[i] = downOf[old] == NONE ? NONE : post[downOf[old]];

      Place at = RefLoc(dem, cell);
      long x = cell % cols, y = cell / cols;
      int dir = flow[cell];
      float rise;
      if (downOf[old] != NONE) {
        // The direction from the node below, whose length is the same
        p.horLen = earth.Length(at.y, dir);
        rise = (float)((long)height[cell] - (long)height[cellOf[downOf[old]]]);
      } else {
        long dx = x + DX[dir], dy = y + DY[dir];
        if (dx >= 0 && dy >= 0 && dx < (long)cols && dy < (long)rows &&
            flow[dy * cols + dx]) {
          p.horLen = earth.Length(at.y, dir);
          rise = height[cell] - (long)height[dy * cols + dx];
        } else {
          p.horLen = earth.Length(at.y, 3);
          rise = 1.0;
        }
      }
      float slope = ((rise < 1.0) ? 1.0 : rise) / p.horLen;
      p.area = earth.Area(at.y);
      p.flowWidth = p.area * 1000000.0 / p.horLen;

      float v[CREST_COUNT + KW_COUNT];
      for (int k = 0; k < CREST_COUNT + KW_COUNT; k++) {
        v[k] = scalar[k];
        if (gridOf[k] >= 0) {
          u32 from = Locate(dem, tifs[gridOf[k]].shape, cell);
          if (from != NONE) {
            float scale = rasters[gridOf[k]][from];
            v[k] *= scale == 0 ? 0.01f : scale;
          }
        } else if (k == IM) {
          v[k] /= 100.0;
        }
      }
      State &s = net.state[i];
      float *kw = v + CREST_COUNT;
      if (gridOf[IWU] < 0) {
        s.sm = v[IWU] * v[WM] / 100.0;
      }
      if (gridOf[IGW] < 0) {
        s.gw = v[IGW] * v[HMAXAQ] / 100.0;
      }
      if (gridOf[CREST_COUNT + ISU] < 0) {
        s.ir = kw[ISU];
      }
      if (v[WM] < 0.0) {
        v[WM] = 100.0;
      }
      if (s.sm < 0.0) {
        s.sm = 0.0;
      }
      v[IM] = v[IM] < 0.0f ? 0.0f : v[IM] > 1.0f ? 1.0f : v[IM];
      if (v[B] < 0.0) {
        v[B] = 1.0;
      } else if (v[B] != v[B]) {
        v[B] = 0.0;
      }
      if (v[FC] < 0.0) {
        v[FC] = 1.0;
      }
      if (v[HMAXAQ] < 0.0) {
        v[HMAXAQ] = 0.1;
      }
      if (v[GWE] < 0.0) {
        v[GWE] = 0;
      }
      if (v[GWC] < 0.0) {
        v[GWC] = 0;
      }
      v[KSOIL] = v[KSOIL] < 0.0f ? 0.0f : v[KSOIL] > 1.0f ? 1.0f : v[KSOIL];
      p.wm = v[WM];
      p.wmMax = v[WM] * (1 + v[B]);
      p.bPlus = 1 + v[B];
      p.bInverse = 1 / (1 + v[B]);
      p.pervious = 1 - v[IM];
      p.ke = v[KE];
      p.fc = v[FC];
      p.hmaxaq = v[HMAXAQ];
      p.gwc = v[GWC];
      p.gwe = v[GWE];
      p.drain = 1.0 - pow(1.0 - v[KSOIL], hours);

      p.leaki = kw[LEAKI] < 0.0f ? 0.0f : kw[LEAKI] > 1.0f ? 1.0f : kw[LEAKI];
      p.alpha = kw[ALPHA] < 0.0f ? 1.0f : kw[ALPHA];
      p.alpha0 = kw[ALPHA0] < 0.0f ? 1.0f : kw[ALPHA0];
      p.beta = kw[BETA] < 0.0f ? 0.6f : kw[BETA];
      p.channel = (long)accum[cell] > kw[TH];
      float speed = kw[UNDER] * (double)powf(slope, 0.5f);
      crossing[i] = p.horLen / speed;
    }
  });
  Run(tasks, threads);
  for (size_t i = 0; i < count; i++) {
    Node &p = net.nodes[i];
    float area = p.area;
    size_t at = i, left = p.size - 1;
    while (left > 0) {
      const Node &up = net.nodes[at - 1];
      area += up.contribArea;
      left -= up.size;
      at -= up.size;
    }
    p.contribArea = area;
  }
  rasters.clear();
  lap("set the nodes up");

  // Find the two cells that each hillslope cell's interflow reaches in a step
  float stepSeconds = hours * 3600.0f;
  std::vector<u32> lower(count, NONE), upper(count, NONE);
  tasks.clear();
  Split(&tasks, count, parts, [&](size_t a, size_t b) {
    for (size_t i = a; i < b; i++) {
      Node &p = net.nodes[i];
      p.split = 1.0;
      p.areaLower = p.areaUpper = 0;
      if (p.channel) {
        continue;
      }
      float before = 0, time = 0;
      u32 at = i, last = NONE;
      while (time < stepSeconds && at != NONE && !net.nodes[at].channel) {
        before = time;
        last = at;
        time += (double)crossing[at];
        at = down[at];
      }
      lower[i] = at;
      upper[i] = last;
      p.areaUpper = net.nodes[last].area;
      if (at != NONE) {
        p.areaLower = net.nodes[at].area;
        if (!net.nodes[at].channel) {
          p.split = (stepSeconds - before) / (time - before);
        }
      }
    }
  });
  Run(tasks, threads);
  std::vector<u32> fill(count + 1, 0);
  for (size_t i = 0; i < count; i++) {
    if (lower[i] != NONE) {
      fill[lower[i]]++;
    }
    if (upper[i] != NONE) {
      fill[upper[i]]++;
    }
  }
  u32 leakCount = 0;
  for (size_t i = 0; i <= count; i++) {
    net.nodes[i].leakStart = leakCount;
    leakCount += fill[i];
    fill[i] = net.nodes[i].leakStart;
  }
  net.leaks.resize(leakCount);
  for (size_t old = count; old-- > 0;) { // the order in which EF5 adds them
    u32 i = post[old];
    if (lower[i] != NONE) {
      net.leaks[fill[lower[i]]++] = 2 * i;
    }
    if (upper[i] != NONE) {
      net.leaks[fill[upper[i]]++] = 2 * i + 1;
    }
  }

  // Cut the nodes into chunks where few subtrees cross the cut
  std::vector<int> open(count + 1, 0);
  for (size_t i = 0; i < count; i++) {
    open[i + 1 - net.nodes[i].size + 1]++; // crosses cuts start + 1 ..= i
    open[i + 1]--;
  }
  for (size_t c = 1; c <= count; c++) {
    open[c] += open[c - 1];
  }
  size_t chunks = threads == 1 ? 1 : threads * 16;
  net.cuts.push_back(0);
  for (size_t c = 1; c < chunks; c++) {
    size_t middle = count * c / chunks, reach = count / chunks / 4;
    size_t best = middle;
    for (size_t at = middle - reach; at < middle + reach; at++) {
      if (open[at] < open[best]) {
        best = at;
      }
    }
    if (best > net.cuts.back()) {
      net.cuts.push_back(best);
    }
  }
  net.cuts.push_back(count);
  for (size_t c = 0; c + 1 < net.cuts.size(); c++) {
    for (size_t i = net.cuts[c]; i < net.cuts[c + 1]; i++) {
      if (net.nodes[i].size > i - net.cuts[c] + 1) {
        net.trunk.push_back(i);
      }
    }
  }
  lap("plan the routing");
  printf("%zu nodes, %zu chunks, %zu nodes across them\n", count,
         net.cuts.size() - 1, net.trunk.size());

  // The clocks of the model and its forcings
  time_t now = ParseTime(Get(task, "time_begin")),
         end = ParseTime(Get(task, "time_end"));
  time_t rainTime = now, petTime = now;
  Every rainEvery = ParseEvery(Get(rain, "freq")),
        petEvery = ParseEvery(Get(evap, "freq"));
  auto perHour = [](const std::string &unit) {
    size_t slash = unit.find('/');
    return (float)(3600.0 / Seconds(ParseEvery(unit.substr(slash + 1))));
  };
  float petConvert = perHour(Get(evap, "unit"));
  Step step;
  step.hours = hours;
  step.precipConvert = perHour(Get(rain, "unit"));
  auto rainName = [&](time_t t) {
    return Get(rain, "loc") + "/" + Dated(Get(rain, "name"), t);
  };
  std::string outDir = Get(task, "output"), grids =
                                                Lower(Get(task, "output_grids"));
  bool wantSm = grids.find("soilmoisture") != std::string::npos;
  bool wantQ = grids.find("unitstreamflow") != std::string::npos;
  std::string stateDir = Get(task, "states");
  time_t stateTime =
      stateDir.empty() ? 0 : ParseTime(Get(task, "time_state"));

  // Precipitation is double buffered: one raster is in use while the next one
  // is decoded. The outputs of the last step wait to be encoded.
  Tif rainTif[2];
  std::vector<float> rainRaster[2];
  std::string rainLoaded[2], placesFor, petLoaded;
  int current = 0;
  bool overlap = io == "overlap";
  int ioThreads = io == "serial" ? 1 : threads;
  std::vector<Output> pending;
  std::vector<float> sm(count), unitQ(count);

  auto finish = [&] { // encodes and writes what is pending
    Tasks work;
    for (auto &out : pending) {
      EncodeTasks(&work, &out, dem, nodeAt, level);
    }
    Run(work, ioThreads);
    for (auto &out : pending) {
      WriteTif(out, dem);
    }
    pending.clear();
  };
  auto open_rain = [&](int slot, const std::string &name) {
    rainLoaded[slot] = name;
    rainTif[slot].offsets.clear();
    if (!ReadFile(name, &rainTif[slot].file)) {
      rainRaster[slot].clear();
      return false;
    }
    ParseTif(name, &rainTif[slot]);
    rainRaster[slot].resize(rainTif[slot].shape.cols *
                            rainTif[slot].shape.rows);
    return true;
  };

  int missing = 0;
  double modelTime = 0;
  size_t steps = 0;
  double loopBegun = Now();
  for (now = Next(now, every); now <= end; now = Next(now, every)) {
    double stepBegun = Now();
    if (rainTime < now) {
      rainTime = Next(rainTime, rainEvery);
    }
    if (petTime < now) {
      petTime = Next(petTime, petEvery);
    }
    std::string petName =
        Get(evap, "loc") + "/" + Dated(Get(evap, "name"), petTime);
    if (petName != petLoaded) {
      petLoaded = petName;
      Tif tif;
      std::fill(net.pet.begin(), net.pet.end(), 0.0f);
      if (ReadFile(petName, &tif.file)) {
        ParseTif(petName, &tif);
        std::vector<float> raster(tif.shape.cols * tif.shape.rows);
        Tasks work;
        DecodeTasks(&work, tif, raster.data(), parts);
        Run(work, ioThreads);
        work.clear();
        Split(&work, count, parts, [&](size_t a, size_t b) {
          for (size_t i = a; i < b; i++) {
            u32 from = Locate(dem, tif.shape, net.cells[i]);
            if (from != NONE && raster[from] > 0.0) {
              net.pet[i] = raster[from] * petConvert;
            }
          }
        });
        Run(work, threads);
      } else {
        printf("Missing PET file %s, assuming zeros\n", petName.c_str());
      }
    }
    std::string name = rainName(rainTime);
    if (rainLoaded[current] != name) {
      current = 1 - current;
      if (rainLoaded[current] != name || rainRaster[current].empty()) {
        if (open_rain(current, name)) {
          Tasks work;
          DecodeTasks(&work, rainTif[current], rainRaster[current].data(),
                      parts);
          Run(work, ioThreads);
        } else {
          printf("Missing precipitation file %s, assuming zeros\n",
                 name.c_str());
          missing++;
        }
      }
    }
    // Where each node finds its rain changes only with the grid's shape
    const Shape &from = rainTif[current].shape;
    char key[200] = "missing";
    if (!rainRaster[current].empty()) {
      snprintf(key, sizeof(key), "%zu %zu %a %a %a", from.cols, from.rows,
               from.cell, from.left, from.top);
    }
    if (placesFor != key) {
      placesFor = key;
      Tasks work;
      bool there = !rainRaster[current].empty();
      Split(&work, count, parts, [&](size_t a, size_t b) {
        for (size_t i = a; i < b; i++) {
          net.places[i] = there ? Locate(dem, from, net.cells[i]) : NONE;
        }
      });
      Run(work, threads);
    }
    step.precip = rainRaster[current].data();
    step.precipNoData = from.noData;

    // The model comes first, and I/O fills in behind it
    double modelBegun = Now();
    Tasks work;
    for (size_t c = 0; c + 1 < net.cuts.size(); c++) {
      size_t a = net.cuts[c], b = net.cuts[c + 1];
      work.push_back([&, a, b] {
        for (size_t i = a; i < b; i++) {
          if (net.nodes[i].size <= i - a + 1) {
            Cell(&net, step, i, sm.data(), unitQ.data());
          }
        }
      });
    }
    bool ahead = false;
    if (overlap) {
      for (auto &out : pending) {
        EncodeTasks(&work, &out, dem, nodeAt, level);
      }
      time_t following = Next(rainTime, rainEvery);
      if (following <= end) {
        std::string next = rainName(following);
        if (rainLoaded[1 - current] != next) {
          ahead = open_rain(1 - current, next);
          if (ahead) {
            DecodeTasks(&work, rainTif[1 - current],
                        rainRaster[1 - current].data(), parts);
          }
        }
      }
    }
    Run(work, threads);
    for (u32 i : net.trunk) {
      Cell(&net, step, i, sm.data(), unitQ.data());
    }
    modelTime += Now() - modelBegun;
    if (overlap) {
      for (auto &out : pending) {
        WriteTif(out, dem);
      }
      pending.clear();
    }

    std::string when = Dated("YYYYMMDD_HHUU", now);
    if (!stateDir.empty() && now == stateTime) {
      const char *stateNames[] = {"crestphys_SM", "crestphys_GW", "kwr_pCQ",
                                  "kwr_pOQ", "kwr_IR"};
      for (int k = 0; k < 5; k++) {
        Output out;
        out.name = stateDir + "/" + stateNames[k] + "_" + when + ".tif";
        out.values.resize(count);
        for (size_t i = 0; i < count; i++) {
          const State &s = net.state[i];
          out.values[i] = k == 0   ? s.sm
                          : k == 1 ? s.gw
                          : k == 2 ? s.pq
                          : k == 3 ? s.po
                                   : s.ir;
        }
        pending.push_back(std::move(out));
      }
    }
    auto emit = [&](const char *kind, std::vector<float> *values) {
      Output out;
      out.name = outDir + "/" + kind + "." + when + ".crestphys.tif";
      out.values.swap(*values);
      values->resize(count);
      pending.push_back(std::move(out));
    };
    if (wantSm) {
      emit("sm", &sm);
    }
    if (wantQ) {
      emit("unitq", &unitQ);
    }
    if (!overlap) {
      finish();
    }
    steps++;
    printf("%s %.3f s\n", when.c_str(), Now() - stepBegun);
  }
  finish();
  double runTime = Now() - loopBegun;
  printf("model regions %.3f s in %zu steps\n", modelTime, steps);
  std::string results = outDir + "/results.json";
  if (FILE *f = fopen(results.c_str(), "w")) {
    fprintf(f,
            "{\n\"missingQPE\": %d,\n\"missingQPF\": 0,\n"
            "\"runTimeSeconds\": %f\n}",
            missing, runTime);
    fclose(f);
  }
  printf("total %.3f s\n", Now() - begun);
  return 0;
}
