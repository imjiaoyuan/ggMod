#include "bigwig.h"
#include <zlib.h>

/* ------------------------------------------------------------------ */
/*  bigWig binary format reader — replaces rtracklayer::summary()     */
/*  Reads binned mean signal for a genomic region from a bigWig file. */
/* ------------------------------------------------------------------ */

#define BW_MAGIC     0x888FFC26U
#define BPT_MAGIC    0x78CA8C91U

enum { SECTION_BEDGRAPH = 1, SECTION_VARSTEP = 2, SECTION_FIXEDSTEP = 3 };

/* ---------- little-endian read helpers ---------- */

static uint16_t read_u16(FILE *fp) {
  unsigned char b[2];
  if (fread(b, 1, 2, fp) != 2) Rf_error("bigwig: unexpected EOF");
  return (uint16_t)b[0] | ((uint16_t)b[1] << 8);
}

static uint32_t read_u32(FILE *fp) {
  unsigned char b[4];
  if (fread(b, 1, 4, fp) != 4) Rf_error("bigwig: unexpected EOF");
  return (uint32_t)b[0] | ((uint32_t)b[1] << 8) |
         ((uint32_t)b[2] << 16) | ((uint32_t)b[3] << 24);
}

static uint64_t read_u64(FILE *fp) {
  unsigned char b[8];
  if (fread(b, 1, 8, fp) != 8) Rf_error("bigwig: unexpected EOF");
  return (uint64_t)b[0] | ((uint64_t)b[1] << 8) |
         ((uint64_t)b[2] << 16) | ((uint64_t)b[3] << 24) |
         ((uint64_t)b[4] << 32) | ((uint64_t)b[5] << 40) |
         ((uint64_t)b[6] << 48) | ((uint64_t)b[7] << 56);
}

static uint32_t u32_at(const unsigned char *p) {
  return (uint32_t)p[0] | ((uint32_t)p[1] << 8) |
         ((uint32_t)p[2] << 16) | ((uint32_t)p[3] << 24);
}

static float f32_at(const unsigned char *p) {
  union { unsigned char b[4]; float f; } u;
  u.b[0] = p[0]; u.b[1] = p[1]; u.b[2] = p[2]; u.b[3] = p[3];
  return u.f;
}

static uint64_t u64_at(const unsigned char *p) {
  return (uint64_t)p[0] | ((uint64_t)p[1] << 8) |
         ((uint64_t)p[2] << 16) | ((uint64_t)p[3] << 24) |
         ((uint64_t)p[4] << 32) | ((uint64_t)p[5] << 40) |
         ((uint64_t)p[6] << 48) | ((uint64_t)p[7] << 56);
}

/* Lexicographic comparison of two R+tree keys (chrom_id, chromStart).
 * Returns 1 iff (ac,ap) < (bc,bp). */
static int key_lt(uint32_t ac, uint32_t ap, uint32_t bc, uint32_t bp) {
  return ac < bc || (ac == bc && ap < bp);
}

/* Lexicographic <=: returns 1 iff (ac,ap) <= (bc,bp). */
static int key_le(uint32_t ac, uint32_t ap, uint32_t bc, uint32_t bp) {
  return ac < bc || (ac == bc && ap <= bp);
}

/* ---------- B+ tree chromosome lookup ---------- */

static int bpt_find(FILE *fp, uint64_t tree_off, const char *chrom,
                    uint32_t *chrom_id, uint32_t *chrom_size) {
  size_t chrom_len = strlen(chrom);
  uint32_t key_size = 0, val_size = 0;

  if (fseeko(fp, (off_t)tree_off, SEEK_SET) != 0) return -1;
  if (read_u32(fp) != BPT_MAGIC) return -1;

  (void)read_u32(fp);              /* blockSize */
  key_size = read_u32(fp);
  val_size = read_u32(fp);
  uint64_t item_count = read_u64(fp);
  (void)read_u64(fp);              /* reserved */

  if (item_count == 0 || key_size == 0) return -1;

  size_t item_sz   = (size_t)key_size + (size_t)val_size;
  size_t node_cap  = 4096;
  unsigned char *node = (unsigned char *)malloc(node_cap);
  if (!node) return -1;
  uint64_t node_off = tree_off + 32;
  int ret = -1;

  for (;;) {
    if (fseeko(fp, (off_t)node_off, SEEK_SET) != 0) break;
    if (fread(node, 1, 4, fp) != 4) break;

    uint8_t  is_leaf = node[0];
    uint16_t count   = node[2] | ((uint16_t)node[3] << 8);

    /* Leaf items are key + value; interior items are key + childOffset(u64)
     * followed by one trailing offset slot (often zero padding). */
    size_t node_item = is_leaf ? item_sz : (size_t)key_size + 8;
    uint64_t data_sz  = (uint64_t)count * node_item;
    uint64_t child_sz = is_leaf ? 0ULL : 8ULL;
    uint64_t total_sz = 4ULL + data_sz + child_sz;
    if (total_sz > SIZE_MAX) break;

    if (total_sz > node_cap) {
      node_cap = (size_t)total_sz + 4096;
      unsigned char *tmp = (unsigned char *)realloc(node, node_cap);
      if (!tmp) break;
      node = tmp;
      if (fseeko(fp, (off_t)node_off, SEEK_SET) != 0) break;
      if (fread(node, 1, 4, fp) != 4) break;
    }

    if (fread(node + 4, 1, total_sz - 4, fp) != total_sz - 4) break;

    if (is_leaf) {
      for (uint16_t i = 0; i < count; i++) {
        const unsigned char *key = node + 4 + i * node_item;
        size_t klen = strnlen((const char *)key, (size_t)key_size);
        if (klen == chrom_len && memcmp(key, chrom, chrom_len) == 0) {
          const unsigned char *val = key + key_size;
          *chrom_id   = u32_at(val);
          *chrom_size = u32_at(val + 4);
          ret = 0;
          break;
        }
      }
      break;
    } else {
      if (count == 0) break;
      /* Separator key i is the FIRST key of child i, so the query belongs to
       * the LAST child whose separator is <= query; a query below every key
       * can only be child 0. */
      uint16_t child_idx = 0;
      for (uint16_t i = 0; i < count; i++) {
        const unsigned char *key = node + 4 + i * node_item;
        // B+ tree keys are fixed-width, not null-terminated — safe compare
        // within key_size bounds
        int cmp = strncmp(chrom, (const char *)key,
                          (size_t)key_size < chrom_len ? (size_t)key_size : chrom_len);
        if (cmp < 0 || (cmp == 0 && chrom_len < (size_t)key_size)) break;
        child_idx = i;
      }
      /* Child offsets are interleaved with the keys, not a contiguous
       * array at the node end: each key is directly followed by its
       * child's file offset. */
      node_off = u64_at(node + 4 + (size_t)child_idx * node_item + key_size);
    }
  }

  free(node);
  return ret;
}


/* Walk the B+ tree leaves and collect all chromosome names.
 * Returns a comma-separated string the caller must free, or NULL on error. */
static char *bpt_list_chroms(FILE *fp, uint64_t tree_off) {
  uint32_t key_size = 0, val_size = 0;

  if (fseeko(fp, (off_t)tree_off, SEEK_SET) != 0) return NULL;
  if (read_u32(fp) != BPT_MAGIC) return NULL;

  (void)read_u32(fp);              /* blockSize */
  key_size = read_u32(fp);
  val_size = read_u32(fp);
  uint64_t item_count = read_u64(fp);
  (void)read_u64(fp);              /* reserved */

  if (item_count == 0 || key_size == 0) return NULL;

  size_t item_sz   = (size_t)key_size + (size_t)val_size;
  size_t node_cap  = 4096;
  unsigned char *node = (unsigned char *)malloc(node_cap);
  if (!node) return NULL;

  /* collect all leaf offsets by an in-order traversal */
  uint64_vec leaves, stack;
  u64v_init(&leaves, 64);
  u64v_init(&stack, 64);
  u64v_push(&stack, tree_off + 32);

  while (stack.len > 0) {
    uint64_t off = stack.data[--stack.len];
    if (fseeko(fp, (off_t)off, SEEK_SET) != 0) continue;
    if (fread(node, 1, 4, fp) != 4) continue;

    uint8_t  is_leaf = node[0];
    uint16_t count   = node[2] | ((uint16_t)node[3] << 8);

    /* Leaf items are key + value; interior items are key + childOffset(u64)
     * plus one trailing offset slot (often zero padding). */
    size_t node_item = is_leaf ? item_sz : (size_t)key_size + 8;
    uint64_t data_sz  = (uint64_t)count * node_item;
    uint64_t child_sz = is_leaf ? 0ULL : 8ULL;
    uint64_t total_sz = 4ULL + data_sz + child_sz;
    if (total_sz > SIZE_MAX) { u64v_free(&leaves); u64v_free(&stack); free(node); return NULL; }

    if (total_sz > node_cap) {
      node_cap = (size_t)total_sz + 4096;
      unsigned char *tmp = (unsigned char *)realloc(node, node_cap);
      if (!tmp) { free(node); u64v_free(&leaves); u64v_free(&stack); return NULL; }
      node = tmp;
      if (fseeko(fp, (off_t)off, SEEK_SET) != 0) continue;
      if (fread(node, 1, 4, fp) != 4) continue;
    }

    if (fread(node + 4, 1, total_sz - 4, fp) != total_sz - 4) continue;

    if (is_leaf) {
      u64v_push(&leaves, off);
    } else {
      /* Child offsets are interleaved with the separator keys (key_i directly
       * followed by child i's offset); the trailing slot holds the final child
       * or zero padding — push it first so the LIFO stack visits it last. */
      uint64_t tail = u64_at(node + 4 + (size_t)count * node_item);
      if (tail != 0) u64v_push(&stack, tail);
      for (uint16_t i = count; i > 0; i--)
        u64v_push(&stack, u64_at(node + 4 + (size_t)(i - 1) * node_item + key_size));
    }
  }

  /* build the chromosome list string */
  size_t buf_cap = 4096;
  size_t buf_len = 0;
  char *buf = (char *)malloc(buf_cap);
  if (!buf) { free(node); u64v_free(&leaves); u64v_free(&stack); return NULL; }
  buf[0] = '\0';

  for (int li = 0; li < leaves.len; li++) {
    if (fseeko(fp, (off_t)leaves.data[li], SEEK_SET) != 0) continue;
    if (fread(node, 1, 4, fp) != 4) continue;

    uint16_t count = node[2] | ((uint16_t)node[3] << 8);
    uint64_t data_sz = (uint64_t)count * item_sz;
    uint64_t total_sz = 4ULL + data_sz;
    if (total_sz > SIZE_MAX) { free(node); free(buf); u64v_free(&leaves); u64v_free(&stack); return NULL; }

    if (total_sz > node_cap) {
      node_cap = (size_t)total_sz + 4096;
      unsigned char *tmp = (unsigned char *)realloc(node, node_cap);
      if (!tmp) { free(node); free(buf); u64v_free(&leaves); u64v_free(&stack); return NULL; }
      node = tmp;
      if (fseeko(fp, (off_t)leaves.data[li], SEEK_SET) != 0) continue;
      if (fread(node, 1, 4, fp) != 4) continue;
    }
    if (fread(node + 4, 1, total_sz - 4, fp) != total_sz - 4) continue;

    for (uint16_t i = 0; i < count; i++) {
      const unsigned char *key = node + 4 + i * item_sz;
      size_t klen = strnlen((const char *)key, (size_t)key_size);
      if (klen == 0) continue;

      size_t need = buf_len + klen + 3;
      while (need > buf_cap) {
        buf_cap *= 2;
        char *tmp = (char *)realloc(buf, buf_cap);
        if (!tmp) { free(node); free(buf); u64v_free(&leaves); u64v_free(&stack); return NULL; }
        buf = tmp;
      }
      if (buf_len > 0) {
        buf[buf_len] = ','; buf[buf_len+1] = ' '; buf_len += 2;
      }
      memcpy(buf + buf_len, key, klen);
      buf_len += klen;
      buf[buf_len] = '\0';
    }
  }

  free(node);
  u64v_free(&leaves);
  u64v_free(&stack);
  return buf;
}


/* ---------- circle-tree (R-tree) data-index lookup ---------- */

/* bigWig's data index (at unzoomedIndexOffset / full_index) is an R-tree
 * ("circle tree"), NOT a B+ tree. Magic is 0x2468ACE0 (libBigWig/pyBigWig) or
 * 0x24F4A2E1 (Kent UCSC). The 48-byte header is magic(u32) blockSize(u32)
 * itemCount(u64) startChromIx/endChromIx/startBase/endBase(u32x4)
 * endFileOffset(u64) itemsPerSlot(u32) reserved(u32); the root node follows at
 * tree_off+48.
 *
 * Each node: isLeaf(u8) reserved(u8) count(u16), then count entries of 24 bytes:
 * startChromIx(u32) startBase(u32) endChromIx(u32) endBase(u32) dataOffset(u64).
 * In a leaf, dataOffset points to a compressed data block; in an interior node,
 * to a child node. Descend/collect only entries whose bounding box overlaps the
 * query [target_chrom.q_start .. target_chrom.q_end]. Returns 0 on success, -1
 * if tree_off is not a circle tree (caller falls back to byte-scan). */
static int cir_find_blocks(FILE *fp, uint64_t tree_off,
                           uint32_t target_chrom, uint32_t q_start,
                           uint32_t q_end,
                           uint64_vec *out) {
  if (fseeko(fp, (off_t)tree_off, SEEK_SET) != 0) return -1;
  uint32_t magic = read_u32(fp);
  if (magic != 0x2468ACE0U && magic != 0x24F4A2E1U) return -1;

  size_t node_cap = 4096;
  unsigned char *node = (unsigned char *)malloc(node_cap);
  if (!node) return -1;

  uint64_vec stack;
  u64v_init(&stack, 64);
  u64v_push(&stack, tree_off + 48);   /* root node follows the 48-byte header */

  while (stack.len > 0) {
    uint64_t off = stack.data[--stack.len];
    if (fseeko(fp, (off_t)off, SEEK_SET) != 0) continue;
    if (fread(node, 1, 4, fp) != 4) continue;

    uint8_t  is_leaf = node[0];
    uint16_t count   = node[2] | ((uint16_t)node[3] << 8);

    /* Interior entries are 24 bytes (bbox 16 + child offset 8); leaf entries
     * are 32 bytes (bbox 16 + data offset 8 + compressed size 8) -- libBigWig
     * stores the block size. The data/child offset sits at +16 in both. */
    size_t ent_sz = is_leaf ? 32 : 24;
    size_t need = 4 + (size_t)count * ent_sz;
    if (need > node_cap) {
      node_cap = need + 4096;
      unsigned char *tmp = (unsigned char *)realloc(node, node_cap);
      if (!tmp) { free(node); u64v_free(&stack); return -1; }
      node = tmp;
      if (fseeko(fp, (off_t)off, SEEK_SET) != 0) continue;
      if (fread(node, 1, 4, fp) != 4) continue;
    }
    if (fread(node + 4, 1, need - 4, fp) != need - 4) continue;

    for (uint16_t i = 0; i < count; i++) {
      const unsigned char *e = node + 4 + (size_t)i * ent_sz;
      uint32_t sc = u32_at(e);
      uint32_t sb = u32_at(e + 4);
      uint32_t ec = u32_at(e + 8);
      uint32_t eb = u32_at(e + 12);
      uint64_t dataoff = u64_at(e + 16);
      /* bbox [sc,sb]..[ec,eb] overlaps query [target,q_start]..[target,q_end]? */
      if (key_le(sc, sb, target_chrom, q_end) &&
          key_le(target_chrom, q_start, ec, eb)) {
        if (is_leaf)
          u64v_push(out, dataoff);
        else
          u64v_push(&stack, dataoff);
      }
    }
  }

  free(node);
  u64v_free(&stack);
  return 0;
}


/* ---------- streaming zlib decompression ---------- */

/* Inflate a zlib stream. Returns decompressed size, 0 for a valid-but-empty
 * stream, or (size_t)-1 on error (init/alloc/truncation/inflate failure). */
#define BW_INFLATE_ERR ((size_t)-1)

static size_t stream_inflate(FILE *fp, unsigned char **ubuf,
                             size_t *ubuf_cap) {
  z_stream zs;
  memset(&zs, 0, sizeof(zs));
  if (inflateInit2(&zs, MAX_WBITS + 32) != Z_OK) return BW_INFLATE_ERR;

  unsigned char in_chunk[65536];
  size_t total_out = 0;
  int rc = Z_OK;

  while (rc != Z_STREAM_END) {
    size_t n = fread(in_chunk, 1, sizeof(in_chunk), fp);
    if (n == 0) { inflateEnd(&zs); return BW_INFLATE_ERR; }  // truncated stream

    zs.next_in  = in_chunk;
    zs.avail_in = (uInt)n;

    do {
      if (total_out + 65536 > *ubuf_cap) {
        *ubuf_cap = (*ubuf_cap > 0) ? (*ubuf_cap) * 2 : 1048576;
        unsigned char *tmp = (unsigned char *)realloc(*ubuf, *ubuf_cap);
        if (!tmp) {
          free(*ubuf);
          *ubuf = NULL;
          inflateEnd(&zs);
          return BW_INFLATE_ERR;
        }
        *ubuf = tmp;
      }
      zs.next_out  = *ubuf + total_out;
      zs.avail_out = (uInt)(*ubuf_cap - total_out);
      rc = inflate(&zs, Z_NO_FLUSH);
      if (rc == Z_STREAM_ERROR || rc == Z_DATA_ERROR || rc == Z_MEM_ERROR) {
        inflateEnd(&zs);
        return BW_INFLATE_ERR;
      }
      total_out = *ubuf_cap - zs.avail_out;
    } while (zs.avail_out == 0 && rc != Z_STREAM_END);
  }

  if (zs.avail_in > 0)
    fseeko(fp, -(off_t)zs.avail_in, SEEK_CUR);

  inflateEnd(&zs);
  return total_out;
}


/* ---------- section parsing ---------- */

/* Parse decompressed section data, pushing intervals overlapping the query. */
static void parse_sections(const unsigned char *buf, size_t buf_sz,
                           uint32_t target_chrom, uint32_t q_start,
                           uint32_t q_end, bwinterval_vec *out) {
  size_t off = 0;
  while (off + 24 <= buf_sz) {
    uint32_t chrom_id  = u32_at(buf + off);
    uint32_t chrom_beg = u32_at(buf + off + 4);
    uint32_t chrom_end = u32_at(buf + off + 8);
    uint32_t item_step = u32_at(buf + off + 12);
    uint32_t item_span = u32_at(buf + off + 16);
    uint8_t  stype     = buf[off + 20];
    uint16_t item_cnt  = buf[off + 22] | ((uint16_t)buf[off + 23] << 8);

    off += 24;

    size_t data_sz;
    if (stype == SECTION_BEDGRAPH)
      data_sz = (size_t)item_cnt * 12;   /* start + end + value */
    else if (stype == SECTION_VARSTEP)
      data_sz = (size_t)item_cnt * 8;    /* start + value */
    else
      data_sz = (size_t)item_cnt * 4;    /* fixedStep: value only */

    if (off + data_sz > buf_sz) break;

    if (chrom_id != target_chrom ||
        chrom_end <= q_start || chrom_beg >= q_end) {
      off += data_sz;
      continue;
    }

    if (stype == SECTION_BEDGRAPH) {
      for (uint16_t i = 0; i < item_cnt; i++) {
        const unsigned char *p = buf + off + i * 12;
        uint32_t beg = u32_at(p);
        uint32_t end = u32_at(p + 4);
        float    val = f32_at(p + 8);
        if (end <= q_start || beg >= q_end) continue;
        BwInterval iv = {beg, end, val};
        bwv_push(out, iv);
      }
    } else if (stype == SECTION_VARSTEP) {
      uint32_t span = (item_span > 0) ? item_span : 1;
      for (uint16_t i = 0; i < item_cnt; i++) {
        const unsigned char *p = buf + off + i * 8;
        uint32_t beg = u32_at(p);           /* start read from data */
        float    val = f32_at(p + 4);
        uint32_t end = beg + span;
        if (end <= q_start || beg >= q_end) continue;
        BwInterval iv = {beg, end, val};
        bwv_push(out, iv);
      }
    } else if (stype == SECTION_FIXEDSTEP) {
      uint32_t step = (item_step > 0) ? item_step : 1;
      uint32_t span = (item_span > 0) ? item_span : 1;
      for (uint16_t i = 0; i < item_cnt; i++) {
        float    val = f32_at(buf + off + i * 4);
        uint32_t beg = chrom_beg + i * step;
        uint32_t end = beg + span;
        if (end <= q_start || beg >= q_end) continue;
        BwInterval iv = {beg, end, val};
        bwv_push(out, iv);
      }
    }
    off += data_sz;
  }
}


/* Read and decompress only the blocks whose offsets were returned by the R+
 * tree index, then parse overlapping intervals from each. */
static void read_sections_indexed(FILE *fp, const uint64_vec *offsets,
                                   uint32_t target_chrom, uint32_t q_start,
                                   uint32_t q_end, bwinterval_vec *out) {
  unsigned char *ubuf = NULL;
  size_t ubuf_cap = 0;

  for (int i = 0; i < offsets->len; i++) {
    if (fseeko(fp, (off_t)offsets->data[i], SEEK_SET) != 0) {
      Rf_warning("bigwig: seek to block offset %llu failed",
                 (unsigned long long)offsets->data[i]);
      continue;
    }

    size_t unc = stream_inflate(fp, &ubuf, &ubuf_cap);
    if (unc == BW_INFLATE_ERR) {
      Rf_warning("bigwig: failed to inflate block at offset %llu (corrupt or truncated data)",
                 (unsigned long long)offsets->data[i]);
      continue;
    }
    if (unc == 0) continue;

    parse_sections(ubuf, unc, target_chrom, q_start, q_end, out);
  }

  free(ubuf);
}


/* Read data sections from the compressed block area at data_off. */
static void read_sections_scan(FILE *fp, uint64_t data_off, uint32_t target_chrom,
                          uint32_t q_start, uint32_t q_end,
                          bwinterval_vec *out) {
  if (fseeko(fp, (off_t)data_off, SEEK_SET) != 0) return;

  unsigned char *ubuf = NULL;
  size_t ubuf_cap = 0;

  for (int nb = 0; ; nb++) {
    long pos = ftell(fp);
    if (pos < 0) break;

    unsigned char lead[128];
    size_t nlead = fread(lead, 1, sizeof(lead), fp);
    if (nlead < 2) break;

    int zoff = -1;
    for (size_t i = 0; i + 1 < nlead; i++) {
      if (lead[i] == 0x78 && (lead[i+1] == 0x01 || lead[i+1] == 0x9C ||
                              lead[i+1] == 0xDA || lead[i+1] == 0x5E)) {
        zoff = (int)i;
        break;
      }
    }

    if (zoff < 0) {
      if (fseeko(fp, pos + 1, SEEK_SET) != 0) break;
      continue;
    }

    long zstart = pos + zoff;
    if (fseeko(fp, zstart, SEEK_SET) != 0) break;

    size_t unc = stream_inflate(fp, &ubuf, &ubuf_cap);
    if (unc == 0 || unc == BW_INFLATE_ERR) {
      // Heuristic scan: a failed inflate here usually means the zlib lead
      // bytes were a coincidence in non-block data — advance and retry
      if (fseeko(fp, zstart + 1, SEEK_SET) != 0) break;
      continue;
    }

    parse_sections(ubuf, unc, target_chrom, q_start, q_end, out);
  }

  free(ubuf);
}


/* ---------- binning + result ---------- */

static SEXP build_result(const double *bin_sum, const double *bin_cov,
                         int n_bins, uint32_t q_start, uint32_t q_end) {
  // Include ALL bins spanning the full query region — zero-signal bins are
  // needed so the x-axis covers the complete range (otherwise the plot gets
  // truncated at the last data point, omitting empty regions at the edges).
  int any_data = 0;
  for (int i = 0; i < n_bins; i++) {
    if (bin_cov[i] > 0.0) { any_data = 1; break; }
  }
  if (!any_data) return R_NilValue;

  int n_out = n_bins;

  double bin_w = (double)(q_end - q_start + 1) / n_bins;

  SEXP col_start = PROTECT(Rf_allocVector(INTSXP, n_out));
  SEXP col_end   = PROTECT(Rf_allocVector(INTSXP, n_out));
  SEXP col_score = PROTECT(Rf_allocVector(REALSXP, n_out));

  int *st  = INTEGER(col_start);
  int *en  = INTEGER(col_end);
  double *sc = REAL(col_score);

  for (int i = 0; i < n_bins; i++) {
    st[i]  = (int)(q_start + i * bin_w);
    en[i]  = (int)(q_start + (i + 1) * bin_w);
    if (en[i] > (int)q_end) en[i] = (int)q_end;
    sc[i]  = (bin_cov[i] > 0.0) ? (bin_sum[i] / bin_cov[i]) : 0.0;
  }

  SEXP cols[3] = {col_start, col_end, col_score};
  const char *colnames[3] = {"start", "end", "score"};
  SEXP df = make_dataframe(cols, colnames, 3, n_out);

  UNPROTECT(3);
  return df;
}


/* List chromosome names in a bigWig file by walking the B+ tree leaves.
 * Returns a comma-separated string (empty on failure) for R to split. Used to
 * reconcile a query chromosome whose "chr" prefix differs between the annotation
 * (e.g. Ensembl "8") and the signal file (e.g. UCSC "chr8"). */
SEXP C_bigwig_chroms(SEXP file_) {
  const char *path = CHAR(STRING_ELT(file_, 0));
  FILE *fp = fopen(path, "rb");
  if (!fp) { Rf_warning("bigwig: cannot open %s", path); return Rf_mkString(""); }
  if (read_u32(fp) != BW_MAGIC) {
    Rf_warning("bigwig: bad magic in %s", path);
    fclose(fp);
    return Rf_mkString("");
  }
  (void)read_u16(fp);                 /* version */
  (void)read_u16(fp);                 /* zoom levels */
  uint64_t chrom_tree = read_u64(fp);
  char *list = bpt_list_chroms(fp, chrom_tree);
  fclose(fp);
  SEXP out = PROTECT(Rf_mkString(list ? list : ""));
  free(list);
  UNPROTECT(1);
  return out;
}


/* ---------- main entry point ---------- */

SEXP C_read_bigwig_cpp(SEXP file_, SEXP chrom_, SEXP q_start_,
                       SEXP q_end_, SEXP n_bins_) {
  const char *path   = CHAR(STRING_ELT(file_, 0));
  const char *chrom  = CHAR(STRING_ELT(chrom_, 0));
  uint32_t q_start   = (uint32_t)INTEGER(q_start_)[0];
  uint32_t q_end     = (uint32_t)INTEGER(q_end_)[0];
  int n_bins         = INTEGER(n_bins_)[0];

  if (q_start >= q_end) return R_NilValue;
  if (n_bins < 1) n_bins = 1;
  if (n_bins > 100000) n_bins = 100000;

  FILE *fp = fopen(path, "rb");
  if (!fp) {
    Rf_warning("bigwig: cannot open %s", path);
    return R_NilValue;
  }

  /* --- read header --- */
  if (read_u32(fp) != BW_MAGIC) {
    Rf_warning("bigwig: bad magic in %s", path);
    fclose(fp);
    return R_NilValue;
  }
  (void)read_u16(fp);                    /* version */
  uint16_t zoom_levels = read_u16(fp);
  uint64_t chrom_tree  = read_u64(fp);
  uint64_t data_off    = read_u64(fp);
  uint64_t full_index  = read_u64(fp);   /* fullIndexOffset (R+ tree) */
  (void)read_u16(fp);                    /* fieldCount */
  (void)read_u16(fp);                    /* definedFieldCount */
  (void)read_u64(fp);                    /* autoSqlOffset */
  (void)read_u64(fp);                    /* totalSummaryOffset */
  (void)read_u32(fp);                    /* uncompressBufSize */
  (void)read_u64(fp);                    /* extensionOffset */

  /* skip zoom headers */
  for (uint16_t z = 0; z < zoom_levels; z++) {
    (void)read_u32(fp); (void)read_u32(fp);
    (void)read_u64(fp); (void)read_u64(fp);
  }

  /* --- find chromosome --- */
  uint32_t chrom_id = 0, chrom_size = 0;
  if (bpt_find(fp, chrom_tree, chrom, &chrom_id, &chrom_size) != 0) {
    char *chrom_list = bpt_list_chroms(fp, chrom_tree);
    if (chrom_list) {
      Rf_warning("bigwig: chromosome \"%s\" not found in %s. "
                 "Available chromosomes: %s",
                 chrom, path, chrom_list);
      free(chrom_list);
    } else {
      Rf_warning("bigwig: chromosome \"%s\" not found in %s",
                 chrom, path);
    }
    fclose(fp);
    return R_NilValue;
  }
  /* --- read data sections --- */
  bwinterval_vec intervals;
  bwv_init(&intervals, 256);

  int idx_ok = 0;   /* circle-tree index available and used */
  if (full_index != 0) {
    uint64_vec block_offsets;
    u64v_init(&block_offsets, 256);
    if (cir_find_blocks(fp, full_index, chrom_id, q_start, q_end,
                        &block_offsets) == 0) {
      idx_ok = 1;
      read_sections_indexed(fp, &block_offsets, chrom_id,
                            q_start, q_end, &intervals);
    }
    u64v_free(&block_offsets);
  }

  /* Fallback to byte-scan only if the circle-tree index was unavailable (no
   * full_index, or not a circle-tree format). When the index is valid but the
   * region genuinely has no data, intervals stays empty and we return NULL
   * below instead of scanning the whole file. */
  if (!idx_ok && intervals.len == 0) {
    if (data_off > 64)  // below the header size: header garbage, scanning
                        // from ~0 would heuristic-scan a multi-GB file
      read_sections_scan(fp, data_off, chrom_id, q_start, q_end, &intervals);
    else
      Rf_warning("bigwig: unusable data offset %llu in %s; skipping byte-scan "
                 "fallback", (unsigned long long)data_off, path);
  }

  fclose(fp);

  if (intervals.len == 0) {
    Rf_warning("bigwig: chromosome \"%s\" found in %s but no signal data "
               "overlaps %s:%u-%u",
               chrom, path, chrom, q_start, q_end);
    bwv_free(&intervals);
    return R_NilValue;
  }

  /* --- bin --- */
  double *bin_sum = (double *)calloc((size_t)n_bins, sizeof(double));
  double *bin_cov = (double *)calloc((size_t)n_bins, sizeof(double));
  if (!bin_sum || !bin_cov) {
    free(bin_sum); free(bin_cov);
    bwv_free(&intervals);
    Rf_error("OOM in C_read_bigwig_cpp (bin arrays)");
  }
  double bin_w = (double)(q_end - q_start + 1) / n_bins;

  for (int k = 0; k < intervals.len; k++) {
    uint32_t s = intervals.data[k].start;
    uint32_t e = intervals.data[k].end;
    float    v = intervals.data[k].value;

    if (s >= q_end || e <= q_start) continue;

    double ov_start = (s > q_start) ? (double)s : (double)q_start;
    double ov_end   = (e < q_end)   ? (double)e : (double)q_end;
    if (ov_end <= ov_start) continue;

    int b0 = (int)floor((ov_start - q_start) / bin_w);
    int b1 = (int)floor((ov_end - 1.0 - q_start) / bin_w);
    if (b0 < 0) b0 = 0;
    if (b1 >= n_bins) b1 = n_bins - 1;

    for (int b = b0; b <= b1; b++) {
      double bs = q_start + b * bin_w;
      double be = q_start + (b + 1) * bin_w;
      if (be > q_end) be = q_end;
      double ov = (ov_end < be ? ov_end : be) -
                  (ov_start > bs ? ov_start : bs);
      if (ov <= 0.0) continue;
      bin_sum[b] += (double)v * ov;
      bin_cov[b] += ov;
    }
  }

  SEXP result = build_result(bin_sum, bin_cov, n_bins, q_start, q_end);
  free(bin_sum);
  free(bin_cov);
  bwv_free(&intervals);
  return result;
}
