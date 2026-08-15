#ifndef GGMOD_BIGWIG_H
#define GGMOD_BIGWIG_H

#include "utils.h"

// ---------------------------------------------------------------------------
//  BigWig interval vector (for bigwig.c)
// ---------------------------------------------------------------------------

typedef struct {
  uint32_t start;
  uint32_t end;
  float    value;
} BwInterval;

typedef struct {
  BwInterval *data;
  int         len;
  int         cap;
} bwinterval_vec;

static inline void bwv_init(bwinterval_vec *v, int cap) {
  v->data = cap > 0 ? (BwInterval *)malloc((size_t)cap * sizeof(BwInterval)) : NULL;
  v->len  = 0;
  v->cap  = cap;
}
static inline void bwv_push(bwinterval_vec *v, BwInterval val) {
  if (v->len >= v->cap) {
    int new_cap = v->cap ? v->cap * 2 : 64;
    BwInterval *tmp = (BwInterval *)realloc(v->data, (size_t)new_cap * sizeof(BwInterval));
    if (!tmp) Rf_error("OOM in bwv_push");
    v->data = tmp;
    v->cap = new_cap;
  }
  v->data[v->len++] = val;
}
static inline void bwv_free(bwinterval_vec *v) {
  free(v->data);
  v->data = NULL; v->len = v->cap = 0;
}

#endif // GGMOD_BIGWIG_H
