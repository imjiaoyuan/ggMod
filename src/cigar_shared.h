#ifndef GGMOD_CIGAR_SHARED_H
#define GGMOD_CIGAR_SHARED_H

#include "utils.h"

// ---------------------------------------------------------------------------
//  Shared: build read-position → reference-position mapping from a CIGAR
//  Allocates and fills map[0..seq_len-1] (caller must free).
//  Unaligned positions are set to sentinel (-1).
//  Returns NULL if cigar is "*" (unaligned).
// ---------------------------------------------------------------------------
static inline int *cigar_build_ref_map(const char *cigar, int ref_start,
                                        int seq_len, int sentinel) {
  if (strcmp(cigar, "*") == 0) return NULL;

  int *map = (int *)malloc((size_t)seq_len * sizeof(int));
  if (!map) return NULL;
  for (int i = 0; i < seq_len; i++) map[i] = sentinel;

  int rp = 0, ref_pos = ref_start;
  const char *c = cigar;
  while (*c && rp < seq_len) {
    int n = 0;
    while (*c >= '0' && *c <= '9') {
      if (n > 214748364) break;  // overflow guard: > INT_MAX/10
      n = n * 10 + (*c - '0'); c++;
    }
    if (n == 0) n = 1;
    char op = *c;
    if (op == '\0') break;
    c++;

    switch (op) {
      case 'M': case '=': case 'X':
        for (int k = 0; k < n && rp + k < seq_len; k++)
          map[rp + k] = ref_pos + k;
        rp += n; ref_pos += n; break;
      case 'I': case 'S':
        rp += n; break;
      case 'D': case 'N':
        ref_pos += n; break;
      case 'H': break;
      default: break;
    }
  }
  return map;
}

#endif // GGMOD_CIGAR_SHARED_H
