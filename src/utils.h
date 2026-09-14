#ifndef GGMOD_UTILS_H
#define GGMOD_UTILS_H

#include <R.h>
#include <Rinternals.h>

#include <ctype.h>
#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <strings.h>

// Undefine R macros that conflict with variable names
#undef length

// ---------------------------------------------------------------------------
//  Macros
// ---------------------------------------------------------------------------

#define MAX(a, b) ((a) > (b) ? (a) : (b))
#define MIN(a, b) ((a) < (b) ? (a) : (b))

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

// ---------------------------------------------------------------------------
//  Checked allocation helpers (Rf_error longjmps on OOM, resetting PROTECT)
// ---------------------------------------------------------------------------

static inline void *ggmod_alloc(size_t n) {
  void *p = malloc(n ? n : 1);
  if (!p) Rf_error("ggMod: out of memory (malloc %zu bytes)", n);
  return p;
}
static inline void *ggmod_calloc(size_t n, size_t sz) {
  void *p = calloc(n ? n : 1, sz);
  if (!p) Rf_error("ggMod: out of memory (calloc %zu x %zu)", n, sz);
  return p;
}
static inline char *ggmod_strdup(const char *s) {
  char *p = strdup(s);
  if (!p) Rf_error("ggMod: out of memory (strdup)");
  return p;
}

// Copy into a fixed-size buffer, always NUL-terminating.  strncpy(dst, src,
// cap - 1) plus a manual terminator does the same thing but trips
// -Wstringop-truncation on every GCC that knows the source length.
static inline void ggmod_copy_trunc(char *dst, size_t cap, const char *src) {
  size_t n = strlen(src);
  if (n >= cap) n = cap - 1;
  memcpy(dst, src, n);
  dst[n] = '\0';
}

// ---------------------------------------------------------------------------
//  Dynamic arrays
// ---------------------------------------------------------------------------

// --- int ---
typedef struct { int *data; int len; int cap; } int_vec;

static inline void iv_init(int_vec *v, int cap) {
  v->data = cap > 0 ? (int *)malloc((size_t)cap * sizeof(int)) : NULL;
  v->len  = 0;
  v->cap  = cap;
}
static inline void iv_push(int_vec *v, int val) {
  if (v->len >= v->cap) {
    int new_cap = v->cap ? v->cap * 2 : 64;
    int *tmp = (int *)realloc(v->data, (size_t)new_cap * sizeof(int));
    if (!tmp) Rf_error("OOM in iv_push");
    v->data = tmp;
    v->cap = new_cap;
  }
  v->data[v->len++] = val;
}
static inline void iv_free(int_vec *v) { free(v->data); v->data = NULL; v->len = v->cap = 0; }

// --- double ---
typedef struct { double *data; int len; int cap; } double_vec;

static inline void dv_init(double_vec *v, int cap) {
  v->data = cap > 0 ? (double *)malloc((size_t)cap * sizeof(double)) : NULL;
  v->len  = 0;
  v->cap  = cap;
}
static inline void dv_push(double_vec *v, double val) {
  if (v->len >= v->cap) {
    int new_cap = v->cap ? v->cap * 2 : 64;
    double *tmp = (double *)realloc(v->data, (size_t)new_cap * sizeof(double));
    if (!tmp) Rf_error("OOM in dv_push");
    v->data = tmp;
    v->cap = new_cap;
  }
  v->data[v->len++] = val;
}
static inline void dv_free(double_vec *v) { free(v->data); v->data = NULL; v->len = v->cap = 0; }

// --- char ---
typedef struct { char *data; int len; int cap; } char_vec;

static inline void cv_init(char_vec *v, int cap) {
  v->data = cap > 0 ? (char *)malloc((size_t)cap * sizeof(char)) : NULL;
  v->len  = 0;
  v->cap  = cap;
}
static inline void cv_push(char_vec *v, char val) {
  if (v->len >= v->cap) {
    int new_cap = v->cap ? v->cap * 2 : 64;
    char *tmp = (char *)realloc(v->data, (size_t)new_cap * sizeof(char));
    if (!tmp) Rf_error("OOM in cv_push");
    v->data = tmp;
    v->cap = new_cap;
  }
  v->data[v->len++] = val;
}
static inline void cv_free(char_vec *v) { free(v->data); v->data = NULL; v->len = v->cap = 0; }

// --- string (owned copies) ---
typedef struct { char **data; int len; int cap; } string_vec;

static inline void sv_init(string_vec *v, int cap) {
  v->data = cap > 0 ? (char **)malloc((size_t)cap * sizeof(char *)) : NULL;
  v->len  = 0;
  v->cap  = cap;
}
static inline void sv_push(string_vec *v, const char *str) {
  if (v->len >= v->cap) {
    int new_cap = v->cap ? v->cap * 2 : 64;
    char **tmp = (char **)realloc(v->data, (size_t)new_cap * sizeof(char *));
    if (!tmp) Rf_error("OOM in sv_push");
    v->data = tmp;
    v->cap = new_cap;
  }
  v->data[v->len++] = str ? ggmod_strdup(str) : NULL;
}
static inline void sv_push_len(string_vec *v, const char *str, int len) {
  if (v->len >= v->cap) {
    int new_cap = v->cap ? v->cap * 2 : 64;
    char **tmp = (char **)realloc(v->data, (size_t)new_cap * sizeof(char *));
    if (!tmp) Rf_error("OOM in sv_push_len");
    v->data = tmp;
    v->cap = new_cap;
  }
  char *s = (char *)ggmod_alloc((size_t)len + 1);
  if (str) { memcpy(s, str, (size_t)len); s[len] = '\0'; }
  else { s[0] = '\0'; }
  v->data[v->len++] = s;
}
static inline void sv_free(string_vec *v) {
  for (int i = 0; i < v->len; i++) free(v->data[i]);
  free(v->data);
  v->data = NULL; v->len = v->cap = 0;
}

// Non-owning push: stores `str` without strdup. Pair with a str_intern pool
// that owns the strings; free with sv_free_ptrs (array only), never sv_free.
static inline void sv_push_ptr(string_vec *v, const char *str) {
  if (v->len >= v->cap) {
    int new_cap = v->cap ? v->cap * 2 : 64;
    char **tmp = (char **)realloc(v->data, (size_t)new_cap * sizeof(char *));
    if (!tmp) Rf_error("OOM in sv_push_ptr");
    v->data = tmp;
    v->cap = new_cap;
  }
  v->data[v->len++] = (char *)str;
}

// Free a vector of non-owning pointers (array only — elements belong to an
// intern pool or other owner).
static inline void sv_free_ptrs(string_vec *v) {
  free(v->data);
  v->data = NULL; v->len = v->cap = 0;
}

// --- uint64_t ---
typedef struct { uint64_t *data; int len; int cap; } uint64_vec;

static inline void u64v_init(uint64_vec *v, int cap) {
  v->data = cap > 0 ? (uint64_t *)malloc((size_t)cap * sizeof(uint64_t)) : NULL;
  v->len  = 0;
  v->cap  = cap;
}
static inline void u64v_push(uint64_vec *v, uint64_t val) {
  if (v->len >= v->cap) {
    int new_cap = v->cap ? v->cap * 2 : 64;
    uint64_t *tmp = (uint64_t *)realloc(v->data, (size_t)new_cap * sizeof(uint64_t));
    if (!tmp) Rf_error("OOM in u64v_push");
    v->data = tmp;
    v->cap = new_cap;
  }
  v->data[v->len++] = val;
}
static inline void u64v_free(uint64_vec *v) { free(v->data); v->data = NULL; v->len = v->cap = 0; }

// ---------------------------------------------------------------------------
//  Hash maps (open addressing, FNV-1a / multiplicative hash, linear probe)
// ---------------------------------------------------------------------------

#define HM_EMPTY ((size_t)-1)
#define HM_TOMB   ((size_t)-2)

// --- str → int ---
typedef struct {
  char  **keys;
  int    *vals;
  size_t *hashes;
  int     cap;
  int     len;   // live entries
  int     dead;  // tombstones
} str_int_map;

static inline size_t _hm_hash_str(const char *s) {
  size_t h = 14695981039346656037ULL;
  while (*s) { h ^= (unsigned char)*s++; h *= 1099511628211ULL; }
  return h;
}
static inline void sim_init(str_int_map *m, int cap) {
  if (cap < 16) cap = 16;
  m->keys   = (char **)ggmod_calloc((size_t)cap, sizeof(char *));
  m->vals   = (int *)ggmod_alloc((size_t)cap * sizeof(int));
  m->hashes = (size_t *)ggmod_alloc((size_t)cap * sizeof(size_t));
  for (int i = 0; i < cap; i++) m->hashes[i] = HM_EMPTY;
  m->cap  = cap;
  m->len  = 0;
  m->dead = 0;
}
static void _sim_grow(str_int_map *m) {
  int old_cap = m->cap;
  char **old_keys = m->keys;
  int *old_vals = m->vals;
  size_t *old_hashes = m->hashes;

  m->cap *= 2;
  m->keys   = (char **)ggmod_calloc((size_t)m->cap, sizeof(char *));
  m->vals   = (int *)ggmod_alloc((size_t)m->cap * sizeof(int));
  m->hashes = (size_t *)ggmod_alloc((size_t)m->cap * sizeof(size_t));
  for (int i = 0; i < m->cap; i++) m->hashes[i] = HM_EMPTY;
  m->len  = 0;
  m->dead = 0;

  for (int i = 0; i < old_cap; i++) {
    if (old_hashes[i] < HM_TOMB) {
      size_t h = old_hashes[i];
      int idx = (int)(h % (size_t)m->cap);
      while (m->hashes[idx] < HM_TOMB) { idx++; if (idx >= m->cap) idx = 0; }
      m->keys[idx]   = old_keys[i];
      m->vals[idx]   = old_vals[i];
      m->hashes[idx] = h;
      m->len++;
    }
  }
  free(old_keys); free(old_vals); free(old_hashes);
}
static inline int *sim_get(str_int_map *m, const char *key) {
  size_t h = _hm_hash_str(key);
  int idx = (int)(h % (size_t)m->cap);
  while (m->hashes[idx] != HM_EMPTY) {
    if (m->hashes[idx] < HM_TOMB && strcmp(m->keys[idx], key) == 0)
      return &m->vals[idx];
    idx++; if (idx >= m->cap) idx = 0;
  }
  return NULL;
}
static inline void sim_put(str_int_map *m, const char *key, int val) {
  if (m->len + m->dead > m->cap / 2) _sim_grow(m);
  size_t h = _hm_hash_str(key);
  int idx = (int)(h % (size_t)m->cap);
  while (m->hashes[idx] < HM_TOMB) {
    if (strcmp(m->keys[idx], key) == 0) { m->vals[idx] = val; return; }
    idx++; if (idx >= m->cap) idx = 0;
  }
  m->keys[idx]   = ggmod_strdup(key);
  m->vals[idx]   = val;
  m->hashes[idx] = h;
  m->len++;
}
static inline void sim_free(str_int_map *m) {
  for (int i = 0; i < m->cap; i++)
    if (m->hashes[i] < HM_TOMB) free(m->keys[i]);
  free(m->keys); free(m->vals); free(m->hashes);
  m->keys = NULL; m->vals = NULL; m->hashes = NULL;
  m->cap = m->len = m->dead = 0;
}

// Chunk-scoped string intern pool: each distinct string is strdup'd once and
// reused by pointer. Hot paths pushing repeated strings (read_id, call label,
// mod name) per modification call avoid thousands of redundant mallocs.
typedef struct { str_int_map map; string_vec pool; } str_intern;

static inline void si_init(str_intern *in, int cap) {
  sim_init(&in->map, cap);
  sv_init(&in->pool, cap);
}

static inline const char *si_intern(str_intern *in, const char *s) {
  int *idx = sim_get(&in->map, s);
  if (idx) return in->pool.data[*idx];
  sv_push(&in->pool, s);  // single owning strdup
  sim_put(&in->map, s, in->pool.len - 1);
  return in->pool.data[in->pool.len - 1];
}

static inline void si_free(str_intern *in) {
  sim_free(&in->map);
  sv_free(&in->pool);
}
typedef struct { str_int_map *m; int idx; } sim_iter;

static inline sim_iter sim_begin(str_int_map *m) {
  sim_iter it = {m, 0};
  while (it.idx < m->cap && m->hashes[it.idx] >= HM_TOMB) it.idx++;
  return it;
}
static inline int sim_next(sim_iter *it, const char **key, int *val) {
  str_int_map *m = it->m;
  while (it->idx < m->cap && m->hashes[it->idx] >= HM_TOMB) it->idx++;
  if (it->idx >= m->cap) return 0;
  *key = m->keys[it->idx];
  *val = m->vals[it->idx];
  it->idx++;
  return 1;
}

// --- str → str ---
typedef struct {
  char  **keys;
  char  **vals;
  size_t *hashes;
  int     cap, len, dead;
} str_str_map;

static inline void ssm_init(str_str_map *m, int cap) {
  if (cap < 16) cap = 16;
  m->keys   = (char **)ggmod_calloc((size_t)cap, sizeof(char *));
  m->vals   = (char **)ggmod_calloc((size_t)cap, sizeof(char *));
  m->hashes = (size_t *)ggmod_alloc((size_t)cap * sizeof(size_t));
  for (int i = 0; i < cap; i++) m->hashes[i] = HM_EMPTY;
  m->cap  = cap;
  m->len  = 0;
  m->dead = 0;
}
static void _ssm_grow(str_str_map *m) {
  int old_cap = m->cap;
  char **old_keys = m->keys, **old_vals = m->vals;
  size_t *old_hashes = m->hashes;

  m->cap *= 2;
  m->keys   = (char **)ggmod_calloc((size_t)m->cap, sizeof(char *));
  m->vals   = (char **)ggmod_calloc((size_t)m->cap, sizeof(char *));
  m->hashes = (size_t *)ggmod_alloc((size_t)m->cap * sizeof(size_t));
  for (int i = 0; i < m->cap; i++) m->hashes[i] = HM_EMPTY;
  m->len = m->dead = 0;

  for (int i = 0; i < old_cap; i++) {
    if (old_hashes[i] < HM_TOMB) {
      size_t h = old_hashes[i];
      int idx = (int)(h % (size_t)m->cap);
      while (m->hashes[idx] < HM_TOMB) { idx++; if (idx >= m->cap) idx = 0; }
      m->keys[idx] = old_keys[i];
      m->vals[idx] = old_vals[i];
      m->hashes[idx] = h;
      m->len++;
    }
  }
  free(old_keys); free(old_vals); free(old_hashes);
}
static inline char *ssm_get(str_str_map *m, const char *key) {
  size_t h = _hm_hash_str(key);
  int idx = (int)(h % (size_t)m->cap);
  while (m->hashes[idx] != HM_EMPTY) {
    if (m->hashes[idx] < HM_TOMB && strcmp(m->keys[idx], key) == 0)
      return m->vals[idx];
    idx++; if (idx >= m->cap) idx = 0;
  }
  return NULL;
}
static inline void ssm_put(str_str_map *m, const char *key, const char *val) {
  if (m->len + m->dead > m->cap / 2) _ssm_grow(m);
  size_t h = _hm_hash_str(key);
  int idx = (int)(h % (size_t)m->cap);
  while (m->hashes[idx] < HM_TOMB) {
    if (strcmp(m->keys[idx], key) == 0) {
      char *new_val = ggmod_strdup(val);
      if (!new_val) Rf_error("OOM in ssm_put");
      free(m->vals[idx]);
      m->vals[idx] = new_val;
      return;
    }
    idx++; if (idx >= m->cap) idx = 0;
  }
  m->keys[idx]   = ggmod_strdup(key);
  m->vals[idx]   = ggmod_strdup(val);
  m->hashes[idx] = h;
  m->len++;
}
static inline void ssm_free(str_str_map *m) {
  for (int i = 0; i < m->cap; i++) {
    if (m->hashes[i] < HM_TOMB) { free(m->keys[i]); free(m->vals[i]); }
  }
  free(m->keys); free(m->vals); free(m->hashes);
  m->keys = m->vals = NULL; m->hashes = NULL;
  m->cap = m->len = m->dead = 0;
}

// --- str → (int, int) ---
typedef struct {
  char  **keys;
  int    *v1, *v2;
  size_t *hashes;
  int     cap, len, dead;
} str_pair_map;

static inline void spm_init(str_pair_map *m, int cap) {
  if (cap < 16) cap = 16;
  m->keys   = (char **)ggmod_calloc((size_t)cap, sizeof(char *));
  m->v1     = (int *)ggmod_alloc((size_t)cap * sizeof(int));
  m->v2     = (int *)ggmod_alloc((size_t)cap * sizeof(int));
  m->hashes = (size_t *)ggmod_alloc((size_t)cap * sizeof(size_t));
  for (int i = 0; i < cap; i++) m->hashes[i] = HM_EMPTY;
  m->cap  = cap; m->len  = 0; m->dead = 0;
}
static void _spm_grow(str_pair_map *m) {
  int old_cap = m->cap;
  char **old_keys = m->keys; int *old_v1 = m->v1, *old_v2 = m->v2;
  size_t *old_hashes = m->hashes;

  m->cap *= 2;
  m->keys   = (char **)ggmod_calloc((size_t)m->cap, sizeof(char *));
  m->v1     = (int *)ggmod_alloc((size_t)m->cap * sizeof(int));
  m->v2     = (int *)ggmod_alloc((size_t)m->cap * sizeof(int));
  m->hashes = (size_t *)ggmod_alloc((size_t)m->cap * sizeof(size_t));
  for (int i = 0; i < m->cap; i++) m->hashes[i] = HM_EMPTY;
  m->len = m->dead = 0;

  for (int i = 0; i < old_cap; i++) {
    if (old_hashes[i] < HM_TOMB) {
      size_t h = old_hashes[i];
      int idx = (int)(h % (size_t)m->cap);
      while (m->hashes[idx] < HM_TOMB) { idx++; if (idx >= m->cap) idx = 0; }
      m->keys[idx] = old_keys[i];
      m->v1[idx] = old_v1[i]; m->v2[idx] = old_v2[i];
      m->hashes[idx] = h;
      m->len++;
    }
  }
  free(old_keys); free(old_v1); free(old_v2); free(old_hashes);
}
static inline void spm_inc(str_pair_map *m, const char *key, int dv1, int dv2) {
  if (m->len + m->dead > m->cap / 2) _spm_grow(m);
  size_t h = _hm_hash_str(key);
  int idx = (int)(h % (size_t)m->cap);
  while (m->hashes[idx] < HM_TOMB) {
    if (strcmp(m->keys[idx], key) == 0) { m->v1[idx] += dv1; m->v2[idx] += dv2; return; }
    idx++; if (idx >= m->cap) idx = 0;
  }
  m->keys[idx]   = ggmod_strdup(key);
  m->v1[idx]     = dv1;
  m->v2[idx]     = dv2;
  m->hashes[idx] = h;
  m->len++;
}
static inline void spm_free(str_pair_map *m) {
  for (int i = 0; i < m->cap; i++)
    if (m->hashes[i] < HM_TOMB) free(m->keys[i]);
  free(m->keys); free(m->v1); free(m->v2); free(m->hashes);
  m->keys = NULL; m->v1 = m->v2 = NULL; m->hashes = NULL;
  m->cap = m->len = m->dead = 0;
}

// --- int → double ---
typedef struct {
  int    *keys;
  double *vals;
  size_t *hashes;
  int     cap, len, dead;
} int_double_map;

static inline size_t _hm_hash_int(int k) { return (size_t)k * 2654435761ULL; }
static inline void idm_init(int_double_map *m, int cap) {
  if (cap < 16) cap = 16;
  m->keys   = (int *)ggmod_alloc((size_t)cap * sizeof(int));
  m->vals   = (double *)ggmod_alloc((size_t)cap * sizeof(double));
  m->hashes = (size_t *)ggmod_alloc((size_t)cap * sizeof(size_t));
  for (int i = 0; i < cap; i++) m->hashes[i] = HM_EMPTY;
  m->cap  = cap; m->len = 0; m->dead = 0;
}
static void _idm_grow(int_double_map *m) {
  int old_cap = m->cap;
  int *old_keys = m->keys; double *old_vals = m->vals;
  size_t *old_hashes = m->hashes;

  m->cap *= 2;
  m->keys   = (int *)ggmod_alloc((size_t)m->cap * sizeof(int));
  m->vals   = (double *)ggmod_alloc((size_t)m->cap * sizeof(double));
  m->hashes = (size_t *)ggmod_alloc((size_t)m->cap * sizeof(size_t));
  for (int i = 0; i < m->cap; i++) m->hashes[i] = HM_EMPTY;
  m->len = m->dead = 0;

  for (int i = 0; i < old_cap; i++) {
    if (old_hashes[i] < HM_TOMB) {
      int idx = (int)(old_hashes[i] % (size_t)m->cap);
      while (m->hashes[idx] < HM_TOMB) { idx++; if (idx >= m->cap) idx = 0; }
      m->keys[idx] = old_keys[i];
      m->vals[idx] = old_vals[i];
      m->hashes[idx] = old_hashes[i];
      m->len++;
    }
  }
  free(old_keys); free(old_vals); free(old_hashes);
}
static inline void idm_put(int_double_map *m, int key, double val) {
  if (m->len + m->dead > m->cap / 2) _idm_grow(m);
  size_t h = _hm_hash_int(key);
  int idx = (int)(h % (size_t)m->cap);
  while (m->hashes[idx] < HM_TOMB) {
    if (m->keys[idx] == key) { m->vals[idx] = val; return; }
    idx++; if (idx >= m->cap) idx = 0;
  }
  m->keys[idx]   = key;
  m->vals[idx]   = val;
  m->hashes[idx] = h;
  m->len++;
}
static inline int idm_find(int_double_map *m, int key, double *val) {
  size_t h = _hm_hash_int(key);
  int idx = (int)(h % (size_t)m->cap);
  while (m->hashes[idx] != HM_EMPTY) {
    if (m->hashes[idx] < HM_TOMB && m->keys[idx] == key) {
      *val = m->vals[idx]; return 1;
    }
    idx++; if (idx >= m->cap) idx = 0;
  }
  return 0;
}
static inline void idm_free(int_double_map *m) {
  free(m->keys); free(m->vals); free(m->hashes);
  m->keys = NULL; m->vals = NULL; m->hashes = NULL;
  m->cap = m->len = m->dead = 0;
}

// --- int → (int, int) ---
typedef struct {
  int    *keys;
  int    *v1, *v2;
  size_t *hashes;
  int     cap, len, dead;
} int_pair_map;

static inline void ipm_init(int_pair_map *m, int cap) {
  if (cap < 16) cap = 16;
  m->keys   = (int *)ggmod_alloc((size_t)cap * sizeof(int));
  m->v1     = (int *)ggmod_alloc((size_t)cap * sizeof(int));
  m->v2     = (int *)ggmod_alloc((size_t)cap * sizeof(int));
  m->hashes = (size_t *)ggmod_alloc((size_t)cap * sizeof(size_t));
  for (int i = 0; i < cap; i++) m->hashes[i] = HM_EMPTY;
  m->cap = cap; m->len = 0; m->dead = 0;
}
static void _ipm_grow(int_pair_map *m) {
  int old_cap = m->cap;
  int *old_keys = m->keys, *old_v1 = m->v1, *old_v2 = m->v2;
  size_t *old_hashes = m->hashes;

  m->cap *= 2;
  m->keys = (int *)ggmod_alloc((size_t)m->cap * sizeof(int));
  m->v1   = (int *)ggmod_alloc((size_t)m->cap * sizeof(int));
  m->v2   = (int *)ggmod_alloc((size_t)m->cap * sizeof(int));
  m->hashes = (size_t *)ggmod_alloc((size_t)m->cap * sizeof(size_t));
  for (int i = 0; i < m->cap; i++) m->hashes[i] = HM_EMPTY;
  m->len = m->dead = 0;

  for (int i = 0; i < old_cap; i++) {
    if (old_hashes[i] < HM_TOMB) {
      int idx = (int)(old_hashes[i] % (size_t)m->cap);
      while (m->hashes[idx] < HM_TOMB) { idx++; if (idx >= m->cap) idx = 0; }
      m->keys[idx] = old_keys[i];
      m->v1[idx] = old_v1[i]; m->v2[idx] = old_v2[i];
      m->hashes[idx] = old_hashes[i];
      m->len++;
    }
  }
  free(old_keys); free(old_v1); free(old_v2); free(old_hashes);
}
static inline void ipm_add(int_pair_map *m, int key, int dv1, int dv2) {
  if (m->len + m->dead > m->cap / 2) _ipm_grow(m);
  size_t h = _hm_hash_int(key);
  int idx = (int)(h % (size_t)m->cap);
  while (m->hashes[idx] < HM_TOMB) {
    if (m->keys[idx] == key) { m->v1[idx] += dv1; m->v2[idx] += dv2; return; }
    idx++; if (idx >= m->cap) idx = 0;
  }
  m->keys[idx]   = key;
  m->v1[idx]     = dv1;
  m->v2[idx]     = dv2;
  m->hashes[idx] = h;
  m->len++;
}
static inline int *ipm_find(int_pair_map *m, int key) {
  size_t h = _hm_hash_int(key);
  int idx = (int)(h % (size_t)m->cap);
  while (m->hashes[idx] != HM_EMPTY) {
    if (m->hashes[idx] < HM_TOMB && m->keys[idx] == key)
      return &m->v1[idx];
    idx++; if (idx >= m->cap) idx = 0;
  }
  return NULL;
}
static inline void ipm_free(int_pair_map *m) {
  free(m->keys); free(m->v1); free(m->v2); free(m->hashes);
  m->keys = NULL; m->v1 = m->v2 = NULL; m->hashes = NULL;
  m->cap = m->len = m->dead = 0;
}

// --- double → int (for pos_to_index mapping) ---
// NOTE: double_int_map (dim_*) was removed — zero callers across all .c
// sources. The live pos→index lookup uses int_double_map (idm_*) instead.

// ---------------------------------------------------------------------------
//  String sets (hash-set based, stores owned copies)
// ---------------------------------------------------------------------------

typedef struct {
  char  **keys;
  size_t *hashes;
  int     cap, len, dead;
  int     owns_keys;  // 0 = keys are interned elsewhere; free array only
} str_set;

static inline void ss_init(str_set *s, int cap) {
  if (cap < 16) cap = 16;
  s->keys   = (char **)ggmod_calloc((size_t)cap, sizeof(char *));
  s->hashes = (size_t *)ggmod_alloc((size_t)cap * sizeof(size_t));
  for (int i = 0; i < cap; i++) s->hashes[i] = HM_EMPTY;
  s->cap = cap; s->len = 0; s->dead = 0; s->owns_keys = 1;
}
static void _ss_grow(str_set *s) {
  int old_cap = s->cap;
  char **old_keys = s->keys;
  size_t *old_hashes = s->hashes;

  s->cap *= 2;
  s->keys   = (char **)ggmod_calloc((size_t)s->cap, sizeof(char *));
  s->hashes = (size_t *)ggmod_alloc((size_t)s->cap * sizeof(size_t));
  for (int i = 0; i < s->cap; i++) s->hashes[i] = HM_EMPTY;
  s->len = s->dead = 0;

  for (int i = 0; i < old_cap; i++) {
    if (old_hashes[i] < HM_TOMB) {
      int idx = (int)(old_hashes[i] % (size_t)s->cap);
      while (s->hashes[idx] < HM_TOMB) { idx++; if (idx >= s->cap) idx = 0; }
      s->keys[idx]   = old_keys[i];
      s->hashes[idx] = old_hashes[i];
      s->len++;
    }
  }
  free(old_keys); free(old_hashes);
}
static inline int ss_contains(str_set *s, const char *key) {
  size_t h = _hm_hash_str(key);
  int idx = (int)(h % (size_t)s->cap);
  while (s->hashes[idx] != HM_EMPTY) {
    if (s->hashes[idx] < HM_TOMB && strcmp(s->keys[idx], key) == 0)
      return 1;
    idx++; if (idx >= s->cap) idx = 0;
  }
  return 0;
}
static inline void ss_insert(str_set *s, const char *key) {
  if (s->len + s->dead > s->cap / 2) _ss_grow(s);
  size_t h = _hm_hash_str(key);
  int idx = (int)(h % (size_t)s->cap);
  while (s->hashes[idx] < HM_TOMB) {
    if (strcmp(s->keys[idx], key) == 0) return;  // already present
    idx++; if (idx >= s->cap) idx = 0;
  }
  s->keys[idx]   = s->owns_keys ? ggmod_strdup(key) : (char *)key;
  s->hashes[idx] = h;
  s->len++;
}
static inline void ss_free(str_set *s) {
  if (s->owns_keys)
    for (int i = 0; i < s->cap; i++)
      if (s->hashes[i] < HM_TOMB) free(s->keys[i]);
  free(s->keys); free(s->hashes);
  s->keys = NULL; s->hashes = NULL; s->cap = s->len = s->dead = 0;
}

// ---------------------------------------------------------------------------
//  Int set (hash-set based)
// ---------------------------------------------------------------------------

typedef struct {
  int    *keys;
  size_t *hashes;
  int     cap, len, dead;
} int_set;

static inline void is_init(int_set *s, int cap) {
  if (cap < 16) cap = 16;
  s->keys   = (int *)ggmod_alloc((size_t)cap * sizeof(int));
  s->hashes = (size_t *)ggmod_alloc((size_t)cap * sizeof(size_t));
  for (int i = 0; i < cap; i++) s->hashes[i] = HM_EMPTY;
  s->cap = cap; s->len = 0; s->dead = 0;
}
static void _is_grow(int_set *s) {
  int old_cap = s->cap;
  int *old_keys = s->keys;
  size_t *old_hashes = s->hashes;

  s->cap *= 2;
  s->keys   = (int *)ggmod_alloc((size_t)s->cap * sizeof(int));
  s->hashes = (size_t *)ggmod_alloc((size_t)s->cap * sizeof(size_t));
  for (int i = 0; i < s->cap; i++) s->hashes[i] = HM_EMPTY;
  s->len = s->dead = 0;

  for (int i = 0; i < old_cap; i++) {
    if (old_hashes[i] < HM_TOMB) {
      int idx = (int)(old_hashes[i] % (size_t)s->cap);
      while (s->hashes[idx] < HM_TOMB) { idx++; if (idx >= s->cap) idx = 0; }
      s->keys[idx]   = old_keys[i];
      s->hashes[idx] = old_hashes[i];
      s->len++;
    }
  }
  free(old_keys); free(old_hashes);
}
static inline int is_contains(int_set *s, int key) {
  size_t h = _hm_hash_int(key);
  int idx = (int)(h % (size_t)s->cap);
  while (s->hashes[idx] != HM_EMPTY) {
    if (s->hashes[idx] < HM_TOMB && s->keys[idx] == key) return 1;
    idx++; if (idx >= s->cap) idx = 0;
  }
  return 0;
}
static inline void is_insert(int_set *s, int key) {
  if (s->len + s->dead > s->cap / 2) _is_grow(s);
  size_t h = _hm_hash_int(key);
  int idx = (int)(h % (size_t)s->cap);
  while (s->hashes[idx] < HM_TOMB) {
    if (s->keys[idx] == key) return;  // already present
    idx++; if (idx >= s->cap) idx = 0;
  }
  s->keys[idx]   = key;
  s->hashes[idx] = h;
  s->len++;
}
static inline void is_free(int_set *s) {
  free(s->keys); free(s->hashes);
  s->keys = NULL; s->hashes = NULL; s->cap = s->len = s->dead = 0;
}

// ---------------------------------------------------------------------------
//  Sorted int set (insert + in-order iteration) — for motif sites, etc.
// ---------------------------------------------------------------------------

typedef struct {
  int *data;
  int  len;
  int  cap;
} sorted_int_set;

static inline void sis_init(sorted_int_set *s, int cap) {
  s->data = cap > 0 ? (int *)malloc((size_t)cap * sizeof(int)) : NULL;
  s->len  = 0;
  s->cap  = cap;
}
// Insert maintaining sorted order (no duplicates)
static inline void sis_insert(sorted_int_set *s, int val) {
  // binary search insertion point
  int lo = 0, hi = s->len;
  while (lo < hi) {
    int mid = (lo + hi) / 2;
    if (s->data[mid] < val) lo = mid + 1;
    else hi = mid;
  }
  if (lo < s->len && s->data[lo] == val) return;  // duplicate
  if (s->len >= s->cap) {
    int new_cap = s->cap ? s->cap * 2 : 64;
    int *tmp = (int *)realloc(s->data, (size_t)new_cap * sizeof(int));
    if (!tmp) Rf_error("OOM in sis_insert");
    s->data = tmp;
    s->cap = new_cap;
  }
  // shift right
  for (int i = s->len; i > lo; i--) s->data[i] = s->data[i - 1];
  s->data[lo] = val;
  s->len++;
}
static inline void sis_free(sorted_int_set *s) {
  free(s->data);
  s->data = NULL; s->len = s->cap = 0;
}

// ---------------------------------------------------------------------------
//  Sorted double set — for unique positions
// ---------------------------------------------------------------------------

typedef struct {
  double *data;
  int     len;
  int     cap;
} sorted_double_set;

static inline void sds_init(sorted_double_set *s, int cap) {
  s->data = cap > 0 ? (double *)malloc((size_t)cap * sizeof(double)) : NULL;
  s->len  = 0;
  s->cap  = cap;
}
static inline void sds_insert(sorted_double_set *s, double val) {
  int lo = 0, hi = s->len;
  while (lo < hi) {
    int mid = (lo + hi) / 2;
    if (s->data[mid] < val) lo = mid + 1;
    else hi = mid;
  }
  if (lo < s->len && s->data[lo] == val) return;
  if (s->len >= s->cap) {
    int new_cap = s->cap ? s->cap * 2 : 64;
    double *tmp = (double *)realloc(s->data, (size_t)new_cap * sizeof(double));
    if (!tmp) Rf_error("OOM in sds_insert");
    s->data = tmp;
    s->cap = new_cap;
  }
  for (int i = s->len; i > lo; i--) s->data[i] = s->data[i - 1];
  s->data[lo] = val;
  s->len++;
}
static inline void sds_free(sorted_double_set *s) {
  free(s->data);
  s->data = NULL; s->len = s->cap = 0;
}

// ---------------------------------------------------------------------------
//  qsort comparator helpers
// ---------------------------------------------------------------------------

static inline int _cmp_int(const void *a, const void *b) {
  int x = *(const int *)a, y = *(const int *)b;
  return (x > y) - (x < y);
}

static inline int _cmp_double(const void *a, const void *b) {
  double da = *(const double *)a, db = *(const double *)b;
  return (da > db) - (da < db);
}

// ---------------------------------------------------------------------------
//  make_dataframe — shared helper for building data.frame SEXP
//
//  IMPORTANT: Returns a SEXP that is NOT on the PROTECT stack.
//  The caller MUST immediately PROTECT the return value:
//    SEXP df = PROTECT(make_dataframe(cols, names, ncol, nrow));
//    // ... use df ...
//    UNPROTECT(1);
//  Failing to PROTECT may cause a GC-triggered use-after-free / segfault.
// ---------------------------------------------------------------------------

// Split a line into at most nf_max separator-delimited fields, writing field
// starts/lengths into f/fl (each sized nf_max). Returns the field count
// including the unterminated tail. Never writes f[nf_max]: extra separators
// beyond nf_max are ignored. skip_run > 0 collapses consecutive separators
// (whitespace-separated formats) instead of emitting empty fields.
static inline int split_fields(const char *line, const char **f, int *fl,
                               int nf_max, const char *seps, int skip_run) {
  int nf = 0;
  const char *p = line;
  f[0] = p;
  while (*p && nf < nf_max) {
    if (*p == seps[0] || (seps[1] != '\0' && *p == seps[1])) {
      fl[nf] = (int)(p - f[nf]);
      nf++;
      if (nf >= nf_max) break;
      p++;
      if (skip_run) while (*p == seps[0] || *p == seps[1]) p++;
      f[nf] = p;
      continue;
    }
    p++;
  }
  if (nf < nf_max) {
    fl[nf] = (int)(p - f[nf]);
    nf++;
  }
  return nf;
}

static SEXP make_dataframe(SEXP *cols, const char **colnames, int ncol, int nrow) {
  SEXP df    = PROTECT(Rf_allocVector(VECSXP, ncol));
  SEXP nm    = PROTECT(Rf_allocVector(STRSXP, ncol));
  SEXP klass = PROTECT(Rf_allocVector(STRSXP, 1));
  SEXP rn    = PROTECT(Rf_allocVector(INTSXP, 2));

  for (int i = 0; i < ncol; i++) {
    SET_VECTOR_ELT(df, i, cols[i]);
    SET_STRING_ELT(nm, i, Rf_mkChar(colnames[i]));
  }
  Rf_setAttrib(df, R_NamesSymbol, nm);
  SET_STRING_ELT(klass, 0, Rf_mkChar("data.frame"));
  Rf_setAttrib(df, R_ClassSymbol, klass);
  INTEGER(rn)[0] = NA_INTEGER;
  INTEGER(rn)[1] = -nrow;
  Rf_setAttrib(df, R_RowNamesSymbol, rn);

  UNPROTECT(4);
  return df;
}

#endif // GGMOD_UTILS_H
