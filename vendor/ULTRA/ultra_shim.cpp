// blast-rs: a C entry point to ULTRA for masking (BSD-3, like ULTRA).
// Compiled only with blast-rs's `ultra` feature.
//
// One handle = one single-threaded Ultra object.
//
// Parallel path (blastrs_ultra_window + blastrs_ultra_join): ULTRA's windows
// are independent DP problems (RestartMatrix per window); only the output
// join is order-dependent. Each window is analysed on any handle (one per
// worker thread); the join then replays, on one handle, exactly what the
// single-threaded run does after each window (append to outRepeats, set the
// smallest read ID, stream out when more than repeatBuffer repeats wait),
// in window order, and flushes. Window geometry depends only on the window
// size and overlap, so the result equals `ultra -t 1 --disable_streaming_out`
// for any thread count.
//
// Serial path: ultra_find() masks one
// sequence, driving the windows exactly as ULTRA's FASTA reader does
// (FASTAReader::ReadWindow: `window_size` new symbols per window, the last
// `overlap` symbols of the previous window copied in front once the bases
// read in the sequence reach `overlap`), then flushes ULTRA's own join and
// filters (OutputRepeats). The result equals `ultra -t 1` with the same
// settings and --disable_streaming_out, one record at a time. C++ exceptions never cross the boundary.
#include "cli.hpp"
#include "ultra.hpp"
#include <cstdint>
#include <cstdlib>
#include <new>
#include <vector>

extern "C" {
typedef struct {
  uint64_t start, end; /* 0-based, half-open */
  int32_t period;
  float score;
} ultra_repeat;

typedef struct {
  uint32_t max_period, max_insert, max_delete; /* -p -i -d */
  float min_score;                             /* -s */
  uint32_t min_units;                          /* --min_unit */
  int64_t window_size, overlap;                /* -1 = ULTRA's automatic value */
  float at, match_probability;                 /* --at -m */
} ultra_params;
}

namespace {
struct Capture : public RepeatFileWriter {
  std::vector<ultra_repeat> out;
  void WriteRepeat(RepeatRegion *r) override {
    ultra_repeat x;
    x.start = r->sequenceStart;
    x.end = r->sequenceStart + r->repeatLength;
    x.period = r->repeatPeriod;
    x.score = r->regionScore;
    out.push_back(x);
  }
};

struct Handle {
  Settings *settings = nullptr;
  Ultra *ultra = nullptr;
  Capture *capture = nullptr;
  SequenceWindow *window = nullptr;
  std::vector<symbol> overlap_buf;
  unsigned long seq_id = 0;
  unsigned long read_id = 0;
};
} // namespace

extern "C" void *blastrs_ultra_new(const ultra_params *p) {
  try {
    Handle *h = new Handle();
    Settings *s = new Settings();
    s->run_without_reader = true;
    s->hide_settings = true;
    s->threads = 1;
    // ULTRA's streaming output makes joins at window boundaries depend on
    // when its buffer (shared across records) flushes, so a record's repeats
    // depend on the records before it; with it off, each record's repeats
    // depend only on that record (= `ultra -t 1 --disable_streaming_out`)
    s->disable_streaming_out = true;
    s->max_period = p->max_period;
    s->max_insert = p->max_insert;
    s->max_delete = p->max_delete;
    s->min_score = p->min_score;
    s->min_units = p->min_units;
    s->window_size = p->window_size;
    s->overlap = p->overlap;
    s->at = p->at;
    s->match_probability = p->match_probability;
    s->assign_settings();
    h->settings = s;
    h->ultra = new Ultra(s);
    h->capture = new Capture();
    h->ultra->writers.push_back(h->capture);
    h->window = new SequenceWindow(s->window_size, s->overlap);
    h->overlap_buf.resize(s->overlap + 1);
    return h;
  } catch (...) {
    return nullptr;
  }
}

/* Returns the number of repeats (written to *out, free with
   blastrs_ultra_free_repeats), or -1 on failure. */
extern "C" long long blastrs_ultra_find(void *vh, const char *seq, size_t n, ultra_repeat **out) {
  *out = nullptr;
  try {
    Handle *h = static_cast<Handle *>(vh);
    Ultra *u = h->ultra;
    uthread *uth = u->threads[0];
    SequenceWindow *w = h->window;
    unsigned long maxlen = (unsigned long)h->settings->window_size;
    unsigned long maxov = (unsigned long)h->settings->overlap;
    h->capture->out.clear();
    h->seq_id++;
    u->primaryThread = 0;
    u->total_coverage = 0;
    u->last_rep_end = 0;

    unsigned long pos = 0, ovlen = 0;
    while (pos < n) {
      w->PrepareWindow("q", h->seq_id, pos, ovlen);
      if (ovlen > 0) w->CopyOverlap(h->overlap_buf.data());
      unsigned long take = n - pos < maxlen ? n - pos : maxlen;
      for (unsigned long k = 0; k < take; ++k) {
        symbol s = SymbolForChar(seq[pos + k]);
        w->newSeq[k] = s;
      }
      w->length = take;
      w->end += take;
      pos += take;
      // FASTAReader: symbolsReadInSeq >= maxOverlapLength -> copy overlap
      if (pos >= maxov) {
        unsigned long ol = maxov > w->length ? w->length : maxov;
        symbol *ov = &w->newSeq[w->length] - ol;
        for (unsigned long i = 0; i < ol; ++i) h->overlap_buf[i] = ov[i];
        ovlen = ol;
      }
      w->readID = h->read_id++;
      u->AnalyzeSequenceWindow(w, uth);
    }
    u->OutputRepeats(true);

    size_t m = h->capture->out.size();
    if (m > 0) {
      ultra_repeat *r = (ultra_repeat *)malloc(sizeof(ultra_repeat) * m);
      if (!r) return -1;
      for (size_t i = 0; i < m; ++i) r[i] = h->capture->out[i];
      *out = r;
    }
    h->capture->out.clear();
    return (long long)m;
  } catch (...) {
    return -1;
  }
}

/* The window size and overlap the handle's settings resolved to. */
extern "C" void blastrs_ultra_geometry(void *vh, int64_t *window_size, int64_t *overlap) {
  Handle *h = static_cast<Handle *>(vh);
  *window_size = h->settings->window_size;
  *overlap = h->settings->overlap;
}

/* Analyse one window of `seq`: new symbols [new_start, new_start+new_len),
   preceded by the `ov_len` symbols before new_start as ULTRA's overlap.
   Returns an opaque list of repeats for blastrs_ultra_join (NULL on
   failure). */
extern "C" void *blastrs_ultra_window(void *vh, const char *seq, uint64_t new_start, uint64_t new_len,
                                      uint64_t ov_len, uint64_t read_id) {
  try {
    Handle *h = static_cast<Handle *>(vh);
    Ultra *u = h->ultra;
    uthread *uth = u->threads[0];
    SequenceWindow *w = h->window;
    w->PrepareWindow("q", 1, new_start, ov_len);
    for (uint64_t i = 0; i < ov_len; ++i) w->seq[i] = SymbolForChar(seq[new_start - ov_len + i]);
    for (uint64_t k = 0; k < new_len; ++k) w->newSeq[k] = SymbolForChar(seq[new_start + k]);
    w->length = new_len;
    w->end += new_len;
    w->readID = read_id;
    u->primaryThread = -10;  // keep the repeats in uth->repeats (as FindRepeatsInString)
    u->AnalyzeSequenceWindow(w, uth);
    std::vector<RepeatRegion *> *v = new std::vector<RepeatRegion *>(uth->repeats);
    uth->repeats.clear();
    return v;
  } catch (...) {
    return nullptr;
  }
}

/* Join the windows' lists (in window order, read IDs 0..n-1) as `ultra -t 1`
   does; takes ownership of the lists. Returns the repeat count (*out freed
   with blastrs_ultra_free_repeats) or -1. */
extern "C" long long blastrs_ultra_join(void *vh, void **lists, size_t nlists, ultra_repeat **out) {
  *out = nullptr;
  try {
    Handle *h = static_cast<Handle *>(vh);
    Ultra *u = h->ultra;
    uthread *uth = u->threads[0];
    h->capture->out.clear();
    u->primaryThread = 0;
    u->total_coverage = 0;
    u->last_rep_end = 0;
    for (size_t i = 0; i < nlists; ++i) {
      std::vector<RepeatRegion *> *v = static_cast<std::vector<RepeatRegion *> *>(lists[i]);
      // Ultra::AnalyzeSequenceWindow's primary-thread tail, single thread
      uth->activeReadID = (int)i;
      if (i == 0) uth->smallestReadID = 0;
      u->outRepeats.insert(u->outRepeats.end(), v->begin(), v->end());
      delete v;
      lists[i] = nullptr;
      uth->smallestReadID = uth->activeReadID;
      if (u->outRepeats.size() > u->repeatBuffer && !u->settings->disable_streaming_out) u->OutputRepeats();
    }
    u->OutputRepeats(true);
    size_t m = h->capture->out.size();
    if (m > 0) {
      ultra_repeat *r = (ultra_repeat *)malloc(sizeof(ultra_repeat) * m);
      if (!r) return -1;
      for (size_t i = 0; i < m; ++i) r[i] = h->capture->out[i];
      *out = r;
    }
    h->capture->out.clear();
    return (long long)m;
  } catch (...) {
    return -1;
  }
}

extern "C" void blastrs_ultra_free_repeats(ultra_repeat *r) { free(r); }

extern "C" void blastrs_ultra_free(void *vh) {
  // ULTRA's destructors are not exercised by its own CLI; the handle lives
  // for the whole run (one per worker thread), so leaking at exit is fine.
  (void)vh;
}
