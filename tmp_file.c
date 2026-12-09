/*
    tmp_file.c - write to and read from a temporary binary file
    for fast storage plus added compression.

    Copyright (C) 2017, 2018 Genome Research Ltd.

    Author: Andrew Whitwham <aw7@sanger.ac.uk>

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

#include <stdio.h>
#include <string.h>
#include <unistd.h>
#include <stdlib.h>
#include <stdarg.h>
#include <fcntl.h>
#include <errno.h>

#ifdef _WIN32
#include <windows.h>
#endif /* _WIN32 */

#include "tmp_file.h"
#include "htslib/sam.h"


static void HTS_FORMAT(HTS_PRINTF_FMT, 2, 3)
tmp_print_error(tmp_file_t *tmp, const char *fmt, ...) {
    va_list argp;

    if (tmp->verbose) {
        va_start(argp, fmt);
        vfprintf(stderr, fmt, argp);
        va_end(argp);
    }
}


static int tmp_file_init(tmp_file_t *tmp, int verbose) {
    tmp->stream       = LZ4_createStream();
    tmp->data_size    = 0;
    tmp->group_size   = TMP_SAM_GROUP_SIZE;
    tmp->input_size   = 0;
    tmp->read_size    = 0;
    tmp->output_size  = 0;
    tmp->entry_number = 0;
    tmp->offset = 0;
    tmp->max_data_size    = TMP_SAM_MAX_DATA + sizeof(bam1_t); // arbitrary but growable
    tmp->ring_buffer_size = TMP_SAM_RING_SIZE; // arbitrary (min 64K) but growable
    tmp->comp_buffer_size = LZ4_COMPRESSBOUND(tmp->max_data_size * tmp->group_size);
    tmp->ring_buffer = malloc(sizeof(uint8_t) * tmp->ring_buffer_size);
    tmp->ring_index  = tmp->ring_buffer;
    tmp->comp_buffer = malloc(tmp->comp_buffer_size);
    tmp->verbose = verbose;
    tmp->dict = NULL;
    tmp->groups_written = 0;

    if (!tmp->ring_buffer || !tmp->comp_buffer || !tmp->stream) {
        tmp_print_error(tmp, "[tmp_file] Error: unable to allocate compression buffers.\n");
        return TMP_SAM_MEM_ERROR;
    }

    return TMP_SAM_OK;
}


/*
 * Creates a uniquely named file from tmp_name, opens it for reading and
 * writing and (where possible) unlinks it so it is deleted when closed.
 * Returns 0 on success, a negative number on failure.
 */
static int tmp_file_create(char *tmp_name, char **name, FILE **fp, int verbose) {
    unsigned int count = 1;
    const unsigned int max_count = 100000; // more tries than this then something else is wrong
    int fd;

    // make space to write extended file name
    if ((*name = malloc(strlen(tmp_name) + 7)) == NULL) {
        if (verbose) fprintf(stderr, "[tmp_file] Error: unable to allocate memory for %s.\n", tmp_name);
        return TMP_SAM_MEM_ERROR;
    }

    // make sure temp file has a unique name
    while (count < max_count) {
        sprintf(*name, "%s.%d", tmp_name, count);


        #ifdef _WIN32
        if ((fd = _open(*name, O_RDWR|O_CREAT|O_EXCL|O_BINARY|O_TEMPORARY, 0600)) == -1) {
        #else
        if ((fd = open(*name, O_RDWR|O_CREAT|O_EXCL, 0600)) == -1) {
        #endif /* _WIN32 */

            if (errno != EEXIST) {
                if (verbose) fprintf(stderr, "[tmp_file] Error: unable to create tmp file %s.\n", *name);
                return TMP_SAM_FILE_ERROR;
            }

            count++;
            continue;
        }

        break;
    }

    if (count >= max_count) {
        if (verbose) fprintf(stderr, "[tmp_file] Error: unable to create unique temp file.\n");
        return TMP_SAM_FILE_ERROR;
    }

    if ((*fp = fdopen(fd, "w+b")) == NULL) {
        if (verbose) fprintf(stderr, "[tmp_file] Error: unable to open write file %s.\n", *name);
        return TMP_SAM_FILE_ERROR;
    }

    #ifndef _WIN32
    unlink(*name); // should auto delete when closed on linux
    #endif

    return TMP_SAM_OK;
}


/*
 * Opens the temp file and initialises memory.
 * Verbose mode prints out error messages to stderr.
 * Returns 0 on success, a negative number on failure.
 */
int tmp_file_open_write(tmp_file_t *tmp, char *tmp_name, int verbose) {
    int ret;

    if ((ret = tmp_file_init(tmp, verbose))) {
        return ret;
    }

    return tmp_file_create(tmp_name, &tmp->name, &tmp->fp, verbose);
}


/*
 * The ring buffer stores precompressionn/post decompression data.  LZ4 requires that
 * previous data (64K worth) be available for efficient compression.  This function grows
 * the ring buffer when needed.
 * Returns 0 on success, a negative number on failure.
 */
static int tmp_file_grow_ring_buffer(tmp_file_t *tmp, size_t new_size) {
    // save the dictionary so lz4 can continue to function
    int dict_size = 64 * 1024; // 64K max size

    if (tmp->groups_written) {
        // if compression has been done then there is a dictionary to save

        if (tmp->dict == NULL) {

            if ((tmp->dict = malloc(sizeof(char) * dict_size)) == NULL) {
                tmp_print_error(tmp, "[tmp_file] Error: unable to allocate memory for compression dictionary.\n");
                return TMP_SAM_MEM_ERROR;
            }
        }

        if (LZ4_saveDict(tmp->stream, tmp->dict, dict_size) == 0) {
            tmp_print_error(tmp, "[tmp_file] Error: unable to save compression dictionary.\n");
            return TMP_SAM_LZ4_ERROR;
        }
    }

    if ((tmp->ring_buffer = realloc(tmp->ring_buffer, sizeof(char) * new_size)) == NULL) {
        tmp_print_error(tmp, "[tmp_file] Error: unable to reallocate ring buffer.\n");
        return TMP_SAM_MEM_ERROR;
    }

    tmp->ring_buffer_size = new_size;

    return TMP_SAM_OK;
}


/*
 * This does the actual compression and writing to a file.  The file format consists of a
 * single size_t for the size of the compressed data followed by the data itself.
 * Returns 0 on success, a negative number on failure.
 */
static int tmp_file_write_to_file(tmp_file_t *tmp) {
    size_t comp_size;

    if (tmp->input_size > tmp->max_data_size) {
        tmp->max_data_size += tmp->input_size + sizeof(bam1_t);
        tmp->comp_buffer_size = LZ4_COMPRESSBOUND(tmp->max_data_size);

        if ((tmp->comp_buffer = realloc(tmp->comp_buffer, sizeof(char) * tmp->comp_buffer_size)) == NULL) {
            tmp_print_error(tmp, "[tmp_file] Error: unable to reallocate compression buffer.\n");
            return TMP_SAM_MEM_ERROR;
        }

        // make sure the ring buffer is big enough to accommodate the new max_data_size
        if (tmp->ring_buffer_size < tmp->max_data_size * 5) {
            int ret;
            if ((ret = tmp_file_grow_ring_buffer(tmp, tmp->max_data_size * 5))) {
                return ret;
            }
        }
    }

    tmp->ring_index = tmp->ring_buffer + tmp->offset;

    comp_size = LZ4_compress_fast_continue(tmp->stream, (const char *)tmp->ring_index,
                   tmp->comp_buffer, tmp->input_size, tmp->comp_buffer_size, 1);

    if (comp_size == 0) {
        tmp_print_error(tmp, "[tmp_file] Error: compression failed.\n");
        return TMP_SAM_LZ4_ERROR;
    }

    if (fwrite(&comp_size, sizeof(size_t), 1, tmp->fp) < 1) {
        tmp_print_error(tmp, "[tmp_file] Error: tmp file write size failed.\n");
        return TMP_SAM_FILE_ERROR;
    }

    if (fwrite(tmp->comp_buffer, sizeof(char), comp_size, tmp->fp) < comp_size) {
        tmp_print_error(tmp, "[tmp_file] Error: tmp file write data failed.\n");
        return TMP_SAM_FILE_ERROR;
    }

    tmp->offset += tmp->input_size;

    if (tmp->offset >= tmp->ring_buffer_size - tmp->max_data_size)
        tmp->offset = 0;

    tmp->input_size = 0;
    tmp->entry_number = 0;
    tmp->groups_written++;

    return TMP_SAM_OK;
}


/*
 * Stores an in memory bam structure for writing and if enough are gathered together writes
 * it to a file.  Multiple alignments compress better that single ones though after a certain number
 * there is a law of diminishing returns.
 * Returns 0 on success, a negative number on failure.
 */
int tmp_file_write(tmp_file_t *tmp, bam1_t *inbam) {

    if ((tmp->offset + tmp->input_size + sizeof(bam1_t) + inbam->l_data) >= tmp->ring_buffer_size) {
        int ret;

        if ((ret = tmp_file_grow_ring_buffer(tmp, (tmp->offset + tmp->input_size + sizeof(bam1_t) + inbam->l_data) * 2))) {
            tmp_print_error(tmp, "[tmp_file] Error: input line too big. (%zu).\n",
                            (tmp->input_size + inbam->l_data));

            return ret;
        }
    }

    tmp->ring_index = tmp->ring_buffer + tmp->offset + tmp->input_size;

    // copy data into the ring buffer
    memcpy(tmp->ring_index, inbam, sizeof(bam1_t));
    memcpy(tmp->ring_index + sizeof(bam1_t) , inbam->data, inbam->l_data);
    tmp->input_size += sizeof(bam1_t) + inbam->l_data;
    tmp->entry_number++;

    if (tmp->entry_number == tmp->group_size) {
        // actually write out the data
        int ret;

        if ((ret = tmp_file_write_to_file(tmp))) {
            return ret;
        }
    }

    return TMP_SAM_OK;
}


/*
 * Marks the end of file writing.  Adds a size_t 0 to mark the end of
 * the file. Companion function to tmp_file_begin_read below.
 * Returns 0 on success, a negative number on failure.
 */
int tmp_file_end_write(tmp_file_t *tmp) {
    size_t terminator = 0;

    if (tmp->entry_number) {
        int ret;

        if ((ret = tmp_file_write_to_file(tmp))) {
            return ret;
        }
    }

    if (fwrite(&terminator, sizeof(size_t), 1, tmp->fp) < 1) {
        tmp_print_error(tmp, "[tmp_file] Error: tmp file write terminator failed.\n");
        return TMP_SAM_FILE_ERROR;
    }

    fflush(tmp->fp);

    LZ4_freeStream(tmp->stream);

    return TMP_SAM_OK;
}


/*
 * Prepares the file for reading.
 * Companion function to tmp_file_end_write above.
 * Returns 0 on success, a negative number on failure.
 */
int tmp_file_begin_read(tmp_file_t *tmp) {

    rewind(tmp->fp);

    tmp->dstream = LZ4_createStreamDecode();
    tmp->offset  = 0;
    tmp->entry_number = tmp->group_size;

    if (!tmp->dstream) {
        tmp_print_error(tmp, "[tmp_file] Error: unable to allocate compression stream.\n");
        return TMP_SAM_MEM_ERROR;
    }

    return TMP_SAM_OK;
}


/*
 * Read the next alignment, either from memory or from a file.
 * Returns size of entry on success, 0 on end of file or a negative on error.
 */
int tmp_file_read(tmp_file_t *tmp, bam1_t *inbam) {
    int entry_size;
    uint8_t *data = inbam->data;

    /* while tmp_file_read assumes that the same bam1_t variable
       is being used in each call, this may not be the case. So
       default to the lowest memory size for safety. */
    if (tmp->data_size > inbam->m_data) {
        tmp->data_size = inbam->m_data;
    }

    if (tmp->entry_number == tmp->group_size) {
        // read more data
        size_t comp_size;

        if (fread(&comp_size, sizeof(size_t), 1, tmp->fp) == 0 || comp_size == 0) {
            return TMP_SAM_OK;
        }

        if  (tmp->offset >= tmp->ring_buffer_size - tmp->max_data_size)
            tmp->offset = 0;

        tmp->ring_index = tmp->ring_buffer + tmp->offset;

        if (fread(tmp->comp_buffer, sizeof(char), comp_size, tmp->fp) > comp_size) {
            tmp_print_error(tmp, "[tmp_file] Error: error reading compressed data.\n");
            return TMP_SAM_FILE_ERROR;
        }

        tmp->output_size = LZ4_decompress_safe_continue(tmp->dstream, tmp->comp_buffer,
                        (char *)tmp->ring_index, comp_size, tmp->max_data_size);

        if (tmp->output_size == 0) {
            tmp_print_error(tmp, "[tmp_file] Error: decompression failed.\n");
            return TMP_SAM_LZ4_ERROR;
        }

        tmp->entry_number = 0;
        tmp->read_size    = 0;
    }

    tmp->ring_index = tmp->ring_buffer + tmp->offset;
    memcpy(inbam, tmp->ring_index, sizeof(bam1_t));
    inbam->data = data; // put the pointer to real bam data back

    if ((unsigned int)inbam->l_data > tmp->data_size) {
        uint8_t *tmp_data;
        tmp->data_size = inbam->l_data; kroundup32(tmp->data_size);

        if ((tmp_data = realloc(inbam->data, sizeof(uint8_t) * tmp->data_size)) == NULL) {
            tmp_print_error(tmp, "[tmp_file] Error: unable to allocate tmp bam data memory.\n");
            return TMP_SAM_MEM_ERROR;
        }

        inbam->data = tmp_data;
    }

    inbam->m_data = tmp->data_size; // set to the actual data size

    entry_size = sizeof(bam1_t);

    memcpy(inbam->data, tmp->ring_index + entry_size, inbam->l_data);
    entry_size += inbam->l_data;

    tmp->offset += entry_size;
    tmp->read_size += entry_size;
    tmp->entry_number++;

    if (tmp->read_size > tmp->output_size) {
        tmp_print_error(tmp, "[tmp_file] Error: wrong size of data returned RS:%zu OS:%zu EN:%zu GS:%zu.\n",
            tmp->read_size, tmp->output_size, tmp->entry_number, tmp->group_size);
        return TMP_SAM_LZ4_ERROR;
    }

    if (tmp->read_size == tmp->output_size && tmp->entry_number != tmp->group_size) {
        // hopefully the last entries in the read file
        tmp->entry_number = tmp->group_size;
    }

    return entry_size;
}


/*
 * Frees up memory, closes the file and deletes it.
 * Returns 0 on success or EOF on failure.
 */
int tmp_file_destroy(tmp_file_t *tmp) {
    int ret = 0;

    ret = fclose(tmp->fp);

    LZ4_freeStreamDecode(tmp->dstream);
    free(tmp->ring_buffer);
    free(tmp->comp_buffer);
    free(tmp->name);
    free(tmp->dict);

    return ret;
}


/*
 * First-in first-out store of alignments.
 *
 * Records are appended to an input buffer.  Once it holds TMP_FIFO_BLOCK_SIZE
 * bytes it is compressed as one independent LZ4 block and written at the end
 * of the file.  Reading takes blocks back from the file in the same order, and
 * once the file is exhausted takes the records still in the input buffer, so a
 * FIFO that drains before a block fills never touches the disk.  When every
 * block has been read back the file is reused from the start.
 *
 * On disk each block is a uint32_t raw size, a uint32_t compressed size and
 * the compressed data.  Each record is its bam1_core_t, its l_data and its
 * data.
 */

/*
 * Opens the fifo file and initialises memory.
 * Returns 0 on success, a negative number on failure.
 */
int tmp_fifo_open(tmp_fifo_t *fifo, char *tmp_name, int verbose) {
    memset(fifo, 0, sizeof(*fifo));
    fifo->verbose = verbose;

    return tmp_file_create(tmp_name, &fifo->name, &fifo->fp, verbose);
}


static int tmp_fifo_grow(uint8_t **buf, size_t *size, size_t needed) {
    uint8_t *tmp;
    size_t new_size = *size ? *size : TMP_FIFO_BLOCK_SIZE;

    while (new_size < needed)
        new_size *= 2;

    if (new_size == *size)
        return TMP_SAM_OK;

    if ((tmp = realloc(*buf, new_size)) == NULL)
        return TMP_SAM_MEM_ERROR;

    *buf = tmp;
    *size = new_size;

    return TMP_SAM_OK;
}


/*
 * Compresses the input buffer and appends it to the file.
 * Returns 0 on success, a negative number on failure.
 */
static int tmp_fifo_write_block(tmp_fifo_t *fifo) {
    uint32_t sizes[2];
    int comp_size, bound = LZ4_compressBound(fifo->in_len);

    if (bound <= 0 || tmp_fifo_grow(&fifo->comp_buf, &fifo->comp_size, bound)) {
        if (fifo->verbose) fprintf(stderr, "[tmp_file] Error: unable to allocate fifo compression buffer.\n");
        return TMP_SAM_MEM_ERROR;
    }

    comp_size = LZ4_compress_default((const char *)fifo->in_buf, (char *)fifo->comp_buf,
                                     fifo->in_len, fifo->comp_size);

    if (comp_size <= 0) {
        if (fifo->verbose) fprintf(stderr, "[tmp_file] Error: fifo compression failed.\n");
        return TMP_SAM_LZ4_ERROR;
    }

    sizes[0] = fifo->in_len;
    sizes[1] = comp_size;

    if (fseeko(fifo->fp, fifo->write_off, SEEK_SET)
        || fwrite(sizes, sizeof(sizes), 1, fifo->fp) < 1
        || fwrite(fifo->comp_buf, 1, comp_size, fifo->fp) < (size_t)comp_size) {
        if (fifo->verbose) fprintf(stderr, "[tmp_file] Error: fifo write failed on %s.\n", fifo->name);
        return TMP_SAM_FILE_ERROR;
    }

    fifo->write_off += sizeof(sizes) + comp_size;
    fifo->in_len = 0;

    return TMP_SAM_OK;
}


/*
 * Reads the next block from the file into the output buffer.
 * Returns 0 on success, a negative number on failure.
 */
static int tmp_fifo_read_block(tmp_fifo_t *fifo) {
    uint32_t sizes[2];

    if (fseeko(fifo->fp, fifo->read_off, SEEK_SET)
        || fread(sizes, sizeof(sizes), 1, fifo->fp) < 1) {
        if (fifo->verbose) fprintf(stderr, "[tmp_file] Error: fifo read failed on %s.\n", fifo->name);
        return TMP_SAM_FILE_ERROR;
    }

    if (tmp_fifo_grow(&fifo->comp_buf, &fifo->comp_size, sizes[1])
        || tmp_fifo_grow(&fifo->out_buf, &fifo->out_size, sizes[0])) {
        if (fifo->verbose) fprintf(stderr, "[tmp_file] Error: unable to allocate fifo read buffers.\n");
        return TMP_SAM_MEM_ERROR;
    }

    if (fread(fifo->comp_buf, 1, sizes[1], fifo->fp) < sizes[1]) {
        if (fifo->verbose) fprintf(stderr, "[tmp_file] Error: fifo read failed on %s.\n", fifo->name);
        return TMP_SAM_FILE_ERROR;
    }

    if (LZ4_decompress_safe((const char *)fifo->comp_buf, (char *)fifo->out_buf, sizes[1], sizes[0]) != (int)sizes[0]) {
        if (fifo->verbose) fprintf(stderr, "[tmp_file] Error: fifo decompression failed.\n");
        return TMP_SAM_LZ4_ERROR;
    }

    fifo->read_off += sizeof(sizes) + sizes[1];
    fifo->out_len = sizes[0];

    return TMP_SAM_OK;
}


/*
 * Adds an alignment to the end of the fifo.
 * Returns 0 on success, a negative number on failure.
 */
int tmp_fifo_push(tmp_fifo_t *fifo, bam1_t *b) {
    size_t rec_size = sizeof(bam1_core_t) + sizeof(int32_t) + b->l_data;
    int32_t l_data = b->l_data;
    uint8_t *p;

    if (tmp_fifo_grow(&fifo->in_buf, &fifo->in_size, fifo->in_len + rec_size)) {
        if (fifo->verbose) fprintf(stderr, "[tmp_file] Error: unable to allocate fifo buffer.\n");
        return TMP_SAM_MEM_ERROR;
    }

    p = fifo->in_buf + fifo->in_len;
    memcpy(p, &b->core, sizeof(bam1_core_t));
    p += sizeof(bam1_core_t);
    memcpy(p, &l_data, sizeof(int32_t));
    p += sizeof(int32_t);
    memcpy(p, b->data, b->l_data);

    fifo->in_len += rec_size;
    fifo->count++;

    if (fifo->in_len >= TMP_FIFO_BLOCK_SIZE)
        return tmp_fifo_write_block(fifo);

    return TMP_SAM_OK;
}


/*
 * Takes the alignment at the start of the fifo and copies it into b.
 * Returns 1 on success, 0 if the fifo is empty or a negative number on failure.
 */
int tmp_fifo_pop(tmp_fifo_t *fifo, bam1_t *b) {
    int32_t l_data;
    uint8_t *p;
    int ret;

    if (fifo->count == 0)
        return 0;

    if (fifo->out_pos == fifo->out_len) {
        if (fifo->read_off < fifo->write_off) {
            if ((ret = tmp_fifo_read_block(fifo)))
                return ret;
        } else {
            // nothing left in the file, take the records not yet written
            uint8_t *tmp_buf = fifo->out_buf;
            size_t tmp_size = fifo->out_size;

            fifo->out_buf = fifo->in_buf;
            fifo->out_size = fifo->in_size;
            fifo->out_len = fifo->in_len;
            fifo->in_buf = tmp_buf;
            fifo->in_size = tmp_size;
            fifo->in_len = 0;
        }

        fifo->out_pos = 0;

        if (fifo->read_off == fifo->write_off) {
            // every block has been read back, so reuse the file
            fifo->read_off = fifo->write_off = 0;
        }
    }

    p = fifo->out_buf + fifo->out_pos;
    memcpy(&b->core, p, sizeof(bam1_core_t));
    p += sizeof(bam1_core_t);
    memcpy(&l_data, p, sizeof(int32_t));
    p += sizeof(int32_t);

    if ((uint32_t)l_data > b->m_data) {
        uint32_t new_size = l_data;
        uint8_t *tmp_data;

        kroundup32(new_size);

        if ((tmp_data = realloc(b->data, new_size)) == NULL) {
            if (fifo->verbose) fprintf(stderr, "[tmp_file] Error: unable to allocate tmp bam data memory.\n");
            return TMP_SAM_MEM_ERROR;
        }

        b->data = tmp_data;
        b->m_data = new_size;
    }

    memcpy(b->data, p, l_data);
    b->l_data = l_data;

    fifo->out_pos += sizeof(bam1_core_t) + sizeof(int32_t) + l_data;
    fifo->count--;

    return 1;
}


/*
 * Frees up memory, closes the file and deletes it.
 * Returns 0 on success or EOF on failure.
 */
int tmp_fifo_destroy(tmp_fifo_t *fifo) {
    int ret = 0;

    if (fifo->fp)
        ret = fclose(fifo->fp);

    free(fifo->in_buf);
    free(fifo->out_buf);
    free(fifo->comp_buf);
    free(fifo->name);
    memset(fifo, 0, sizeof(*fifo));

    return ret;
}
