/*  ext_sort.h -- external merge sort of variable length records.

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

/*
  A sorted collection of variable length records that keeps at most a given
  number of bytes in memory.  Past that limit the records held are sorted and
  written to a temporary file as a run; reading merges the runs (and whatever
  is still in memory).  Records are handed to the comparison function 8-byte
  aligned, so they can be accessed as structs.
*/

#ifndef EXT_SORT_H
#define EXT_SORT_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef int (*ext_sort_cmp_f)(const void *a, const void *b);
typedef struct ext_sort_s ext_sort_t;

/* Make a new collection.  Temporary files are named from tmp_prefix and are
   unlinked as soon as they are opened.  Returns NULL on failure. */
ext_sort_t *ext_sort_init(const char *tmp_prefix, size_t mem_limit, ext_sort_cmp_f cmp);

/* Add a copy of a record.  Returns 0 on success, -1 on failure. */
int ext_sort_add(ext_sort_t *s, const void *rec, uint32_t len);

/* Stop adding and get ready to read back in sorted order.
   Returns 0 on success, -1 on failure. */
int ext_sort_finish(ext_sort_t *s);

/* Next record in sorted order.  The pointer is valid until the next call.
   Returns NULL at the end, or on error (see ext_sort_error). */
const void *ext_sort_next(ext_sort_t *s, uint32_t *len);

/* Non-zero if an error occurred. */
int ext_sort_error(ext_sort_t *s);

/* Discard all records and go back to adding.  Returns 0 on success. */
int ext_sort_reset(ext_sort_t *s);

/* Number of records added since the last reset. */
uint64_t ext_sort_count(ext_sort_t *s);

/* Largest temporary file size seen and total bytes written to disk. */
uint64_t ext_sort_disk_peak(ext_sort_t *s);
uint64_t ext_sort_disk_written(ext_sort_t *s);

/* Free memory and close (and so delete) the temporary file. */
void ext_sort_destroy(ext_sort_t *s);

#ifdef __cplusplus
}
#endif

#endif /* EXT_SORT_H */
