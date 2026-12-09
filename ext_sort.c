/*  ext_sort.c -- external merge sort of variable length records.

    Copyright (C) 2026 Genome Research Ltd.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL
THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING
FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER
DEALINGS IN THE SOFTWARE
*/

#include <config.h>

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <errno.h>
#include <fcntl.h>
#include <unistd.h>
#include <sys/types.h>

#include <lz4.h>

#include "ext_sort.h"

#ifdef _WIN32
#define ftruncate _chsize
#endif

// In memory, each record is a header (its length) followed by its data,
// both padded to 8 bytes.  On disk, a run is a stream of 4-byte lengths
// each followed by the data, cut into blocks of ES_BLOCK bytes that are
// compressed with LZ4 and stored as raw size, compressed size, data.
#define ES_ALIGN(x) (((x) + 7) & ~((size_t)7))
#define ES_HDR 8
#define ES_BLOCK (256 * 1024)

typedef struct {
    off_t pos, end;         // unread part of the run in the file
    uint8_t *buf;           // uncompressed data
    size_t buf_len, buf_off;
    uint8_t *rec;           // current record, aligned copy
    size_t rec_size;
    uint32_t rec_len;
} es_run_t;

struct ext_sort_s {
    ext_sort_cmp_f cmp;
    size_t mem_limit;
    char *prefix;

    uint8_t *arena;         // records held in memory
    size_t arena_used, arena_size;
    size_t *offs;           // offsets of the records in the arena
    size_t n_offs, offs_size;

    FILE *fp;               // runs, opened on first spill
    off_t file_end;
    uint8_t *block;         // block being written
    size_t block_len;
    char *comp;             // compressed block
    es_run_t *runs;
    size_t n_runs, runs_size;

    int reading;
    size_t mem_pos;         // next in-memory record when reading
    size_t *heap;           // merge heap of sources; source n_runs is memory
    size_t n_heap;
    int pending;            // source returned last, to be advanced
    size_t last_src;

    uint64_t count, disk_peak, disk_written;
    int error;
};

// qsort has no context argument
static const uint8_t *es_sort_base;
static ext_sort_cmp_f es_sort_cmp;

static int es_offset_cmp(const void *a, const void *b) {
    return es_sort_cmp(es_sort_base + *(const size_t *)a + ES_HDR,
                       es_sort_base + *(const size_t *)b + ES_HDR);
}


static void es_sort_memory(ext_sort_t *s) {
    es_sort_base = s->arena;
    es_sort_cmp  = s->cmp;
    qsort(s->offs, s->n_offs, sizeof(s->offs[0]), es_offset_cmp);
}


static int es_open_file(ext_sort_t *s) {
    size_t len = strlen(s->prefix) + 16;
    char *name = malloc(len);
    unsigned int count;
    int fd = -1;

    if (!name)
        return -1;

    for (count = 1; count < 100000; count++) {
        snprintf(name, len, "%s.%u", s->prefix, count);

#ifdef _WIN32
        fd = _open(name, O_RDWR|O_CREAT|O_EXCL|O_BINARY|O_TEMPORARY, 0600);
#else
        fd = open(name, O_RDWR|O_CREAT|O_EXCL, 0600);
#endif

        if (fd >= 0 || errno != EEXIST)
            break;
    }

    if (fd < 0) {
        fprintf(stderr, "[ext_sort] error: unable to create temporary file %s.\n", name);
        free(name);
        return -1;
    }

#ifndef _WIN32
    unlink(name);
#endif
    free(name);

    if ((s->fp = fdopen(fd, "w+b")) == NULL) {
        close(fd);
        return -1;
    }

    return 0;
}


/* Compress and write the current block. */
static int es_write_block(ext_sort_t *s) {
    uint32_t hdr[2];
    int comp_len = LZ4_compress_default((const char *)s->block, s->comp, s->block_len,
                                        LZ4_compressBound(ES_BLOCK));

    if (comp_len <= 0) {
        fprintf(stderr, "[ext_sort] error: unable to compress temporary data.\n");
        return -1;
    }

    hdr[0] = s->block_len;
    hdr[1] = comp_len;

    if (fwrite(hdr, sizeof(hdr), 1, s->fp) != 1 || fwrite(s->comp, comp_len, 1, s->fp) != 1) {
        fprintf(stderr, "[ext_sort] error: unable to write temporary file.\n");
        return -1;
    }

    s->file_end += sizeof(hdr) + comp_len;
    s->block_len = 0;

    return 0;
}


static int es_write(ext_sort_t *s, const void *data, size_t len) {
    const uint8_t *d = data;

    while (len) {
        size_t n = ES_BLOCK - s->block_len;

        if (n > len)
            n = len;

        memcpy(s->block + s->block_len, d, n);
        s->block_len += n;
        d += n;
        len -= n;

        if (s->block_len == ES_BLOCK && es_write_block(s))
            return -1;
    }

    return 0;
}


/* Sort the records held in memory and write them out as a run. */
static int es_spill(ext_sort_t *s) {
    es_run_t *run;
    size_t i;

    if (!s->fp && es_open_file(s))
        return -1;

    if (!s->block) {
        if (!(s->block = malloc(ES_BLOCK)) || !(s->comp = malloc(LZ4_compressBound(ES_BLOCK))))
            return -1;
    }

    if (s->n_runs == s->runs_size) {
        size_t new_size = s->runs_size ? s->runs_size * 2 : 16;
        es_run_t *tmp = realloc(s->runs, new_size * sizeof(*tmp));

        if (!tmp)
            return -1;

        s->runs = tmp;
        s->runs_size = new_size;
    }

    es_sort_memory(s);

    if (fseeko(s->fp, s->file_end, SEEK_SET))
        return -1;

    run = &s->runs[s->n_runs++];
    memset(run, 0, sizeof(*run));
    run->pos = s->file_end;
    s->block_len = 0;

    for (i = 0; i < s->n_offs; i++) {
        uint8_t *r = s->arena + s->offs[i];
        uint32_t len;

        memcpy(&len, r, sizeof(len));

        if (es_write(s, &len, sizeof(len)) || es_write(s, r + ES_HDR, len))
            return -1;
    }

    if (s->block_len && es_write_block(s))
        return -1;

    run->end = s->file_end;
    s->disk_written += run->end - run->pos;

    if ((uint64_t) s->file_end > s->disk_peak)
        s->disk_peak = s->file_end;

    s->arena_used = 0;
    s->n_offs = 0;

    return 0;
}


ext_sort_t *ext_sort_init(const char *tmp_prefix, size_t mem_limit, ext_sort_cmp_f cmp) {
    ext_sort_t *s = calloc(1, sizeof(*s));

    if (!s)
        return NULL;

    if (!(s->prefix = strdup(tmp_prefix))) {
        free(s);
        return NULL;
    }

    s->cmp = cmp;
    s->mem_limit = mem_limit < 1024 ? 1024 : mem_limit;

    return s;
}


int ext_sort_add(ext_sort_t *s, const void *rec, uint32_t len) {
    size_t need = ES_HDR + ES_ALIGN(len);

    if (s->reading) {
        s->error = 1;
        return -1;
    }

    // keep the arena and the offsets within the memory limit
    if (s->n_offs && s->arena_used + need + (s->n_offs + 1) * sizeof(size_t) > s->mem_limit) {
        if (es_spill(s)) {
            s->error = 1;
            return -1;
        }
    }

    if (s->arena_used + need > s->arena_size) {
        size_t new_size = s->arena_size ? s->arena_size : 4096;
        uint8_t *tmp;

        while (new_size < s->arena_used + need)
            new_size *= 2;

        if (!(tmp = realloc(s->arena, new_size))) {
            s->error = 1;
            return -1;
        }

        s->arena = tmp;
        s->arena_size = new_size;
    }

    if (s->n_offs == s->offs_size) {
        size_t new_size = s->offs_size ? s->offs_size * 2 : 256;
        size_t *tmp = realloc(s->offs, new_size * sizeof(*tmp));

        if (!tmp) {
            s->error = 1;
            return -1;
        }

        s->offs = tmp;
        s->offs_size = new_size;
    }

    memcpy(s->arena + s->arena_used, &len, sizeof(len));
    memcpy(s->arena + s->arena_used + ES_HDR, rec, len);
    s->offs[s->n_offs++] = s->arena_used;
    s->arena_used += need;
    s->count++;

    return 0;
}


/* Decompress the next block of the run after any unread bytes.
   Returns the number of bytes available. */
static size_t es_fill(ext_sort_t *s, es_run_t *run) {
    size_t keep = run->buf_len - run->buf_off;
    uint32_t hdr[2];

    if (keep && run->buf_off)
        memmove(run->buf, run->buf + run->buf_off, keep);

    run->buf_off = 0;
    run->buf_len = keep;

    if (run->pos >= run->end)
        return keep;

    if (fseeko(s->fp, run->pos, SEEK_SET)
        || fread(hdr, sizeof(hdr), 1, s->fp) != 1
        || hdr[0] > ES_BLOCK || hdr[1] > (uint32_t) LZ4_compressBound(ES_BLOCK)
        || fread(s->comp, hdr[1], 1, s->fp) != 1
        || LZ4_decompress_safe(s->comp, (char *)run->buf + keep, hdr[1], ES_BLOCK) != (int) hdr[0]) {
        fprintf(stderr, "[ext_sort] error: unable to read temporary file.\n");
        s->error = 1;
        return 0;
    }

    run->pos += sizeof(hdr) + hdr[1];
    run->buf_len += hdr[0];

    return run->buf_len;
}


/* Read the next record of a run into run->rec.  Returns 1 if there is one,
   0 at the end of the run, -1 on error. */
static int es_run_read(ext_sort_t *s, es_run_t *run) {
    uint32_t len;
    size_t copied = 0;

    if (run->buf_len - run->buf_off < sizeof(len)) {
        if (es_fill(s, run) < sizeof(len))
            return s->error ? -1 : 0;
    }

    memcpy(&len, run->buf + run->buf_off, sizeof(len));
    run->buf_off += sizeof(len);

    if (len > run->rec_size) {
        uint8_t *tmp = realloc(run->rec, ES_ALIGN(len));

        if (!tmp) {
            s->error = 1;
            return -1;
        }

        run->rec = tmp;
        run->rec_size = ES_ALIGN(len);
    }

    while (copied < len) {
        size_t avail = run->buf_len - run->buf_off;

        if (!avail) {
            if (!es_fill(s, run)) {
                s->error = 1;
                return -1;
            }

            continue;
        }

        if (avail > len - copied)
            avail = len - copied;

        memcpy(run->rec + copied, run->buf + run->buf_off, avail);
        run->buf_off += avail;
        copied += avail;
    }

    run->rec_len = len;

    return 1;
}


static inline const uint8_t *es_source_rec(ext_sort_t *s, size_t src, uint32_t *len) {
    if (src == s->n_runs) {
        const uint8_t *r = s->arena + s->offs[s->mem_pos];

        if (len) memcpy(len, r, sizeof(*len));
        return r + ES_HDR;
    }

    if (len) *len = s->runs[src].rec_len;
    return s->runs[src].rec;
}


static inline int es_heap_less(ext_sort_t *s, size_t a, size_t b) {
    return s->cmp(es_source_rec(s, a, NULL), es_source_rec(s, b, NULL)) < 0;
}


static void es_sift_down(ext_sort_t *s, size_t i) {
    for (;;) {
        size_t l = 2 * i + 1, r = l + 1, m = i;

        if (l < s->n_heap && es_heap_less(s, s->heap[l], s->heap[m])) m = l;
        if (r < s->n_heap && es_heap_less(s, s->heap[r], s->heap[m])) m = r;
        if (m == i) break;

        size_t t = s->heap[i]; s->heap[i] = s->heap[m]; s->heap[m] = t;
        i = m;
    }
}


int ext_sort_finish(ext_sort_t *s) {
    size_t i;

    if (s->error)
        return -1;

    s->reading = 1;
    s->mem_pos = 0;
    s->pending = 0;
    s->n_heap = 0;

    if (s->n_offs)
        es_sort_memory(s);

    if (!s->n_runs)
        return 0;

    if (fflush(s->fp))
        return -1;

    if (!(s->heap = realloc(s->heap, (s->n_runs + 1) * sizeof(size_t)))) {
        s->error = 1;
        return -1;
    }

    for (i = 0; i < s->n_runs; i++) {
        es_run_t *run = &s->runs[i];
        int r;

        // a block, plus the start of a record left over from the last one
        if (!(run->buf = malloc(ES_BLOCK + sizeof(uint32_t)))) {
            s->error = 1;
            return -1;
        }

        if ((r = es_run_read(s, run)) < 0)
            return -1;

        if (r)
            s->heap[s->n_heap++] = i;
    }

    if (s->n_offs)
        s->heap[s->n_heap++] = s->n_runs;

    for (i = s->n_heap / 2; i-- > 0;)
        es_sift_down(s, i);

    return 0;
}


const void *ext_sort_next(ext_sort_t *s, uint32_t *len) {
    if (s->error || !s->reading)
        return NULL;

    if (!s->n_runs) {
        const void *r;

        if (s->mem_pos >= s->n_offs)
            return NULL;

        r = es_source_rec(s, s->n_runs, len);
        s->mem_pos++;

        return r;
    }

    if (s->pending) {
        // advance the source of the record returned last time
        size_t src = s->last_src;
        int more;

        if (src == s->n_runs) {
            more = ++s->mem_pos < s->n_offs;
        } else if ((more = es_run_read(s, &s->runs[src])) < 0) {
            return NULL;
        }

        if (!more)
            s->heap[0] = s->heap[--s->n_heap];

        if (s->n_heap)
            es_sift_down(s, 0);

        s->pending = 0;
    }

    if (!s->n_heap)
        return NULL;

    s->last_src = s->heap[0];
    s->pending = 1;

    return es_source_rec(s, s->last_src, len);
}


int ext_sort_error(ext_sort_t *s) {
    return s->error;
}


int ext_sort_reset(ext_sort_t *s) {
    size_t i;

    for (i = 0; i < s->n_runs; i++) {
        free(s->runs[i].buf);
        free(s->runs[i].rec);
    }

    if (s->n_runs) {
        if (fflush(s->fp) || ftruncate(fileno(s->fp), 0)) {
            s->error = 1;
            return -1;
        }
    }

    s->n_runs = 0;
    s->file_end = 0;
    s->arena_used = 0;
    s->n_offs = 0;
    s->reading = 0;
    s->mem_pos = 0;
    s->n_heap = 0;
    s->pending = 0;
    s->count = 0;

    return s->error ? -1 : 0;
}


uint64_t ext_sort_count(ext_sort_t *s) {
    return s->count;
}


uint64_t ext_sort_disk_peak(ext_sort_t *s) {
    return s->disk_peak;
}


uint64_t ext_sort_disk_written(ext_sort_t *s) {
    return s->disk_written;
}


void ext_sort_destroy(ext_sort_t *s) {
    size_t i;

    if (!s)
        return;

    for (i = 0; i < s->n_runs; i++) {
        free(s->runs[i].buf);
        free(s->runs[i].rec);
    }

    if (s->fp)
        fclose(s->fp);

    free(s->runs);
    free(s->block);
    free(s->comp);
    free(s->heap);
    free(s->offs);
    free(s->arena);
    free(s->prefix);
    free(s);
}
