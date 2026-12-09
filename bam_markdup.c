/*  bam_markdup.c -- Mark duplicates from a coord sorted file that has gone
                     through fixmates with the mate scoring option on.

    Copyright (C) 2017-2026 Genome Research Ltd.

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

Estimate library size derived from Picard DuplicationMetrics.java
Copyright (c) 2009,2018 The Broad Institute.  MIT license.
*/

#include <config.h>

#include <stdlib.h>
#include <stddef.h>
#include <inttypes.h>
#include <string.h>
#include <stdio.h>
#include <unistd.h>
#include <ctype.h>
#include <time.h>
#include <sys/stat.h>
#include <math.h>
#include <regex.h>
#include "htslib/thread_pool.h"
#include "htslib/sam.h"
#include "sam_opts.h"
#include "samtools.h"
#include "htslib/khash.h"
#include "htslib/klist.h"
#include "htslib/kstring.h"
#include "tmp_file.h"
#include "ext_sort.h"
#include "bam.h"


typedef struct {
    samFile *in;
    samFile *out;
    char *prefix;
    int remove_dups;
    int32_t max_length;
    int do_stats;
    int supp;
    int tag;
    int opt_dist;
    int no_pg;
    int clear;
    int mode;
    int write_index;
    int include_fails;
    int check_chain;
    char *stats_file;
    char *arg_list;
    char *out_fn;
    regex_t *rgx;
    int rgx_x;
    int rgx_y;
    int rgx_t;
    char *barcode;
    regex_t *bc_rgx;
    int read_groups;
    int json;
    int dc;
    int move_umi;
    char umi_sep;
    int two_pass;
    size_t two_pass_mem;
} md_param_t;

typedef struct {
    hts_pos_t this_coord;
    hts_pos_t other_coord;
    int32_t this_ref;
    int32_t other_ref;
    int32_t barcode;
    int32_t read_group;
    int8_t single;
    int8_t leftmost;
    int8_t orientation;
} key_data_t;

typedef struct read_queue_s {
    key_data_t pair_key;
    key_data_t single_key;
    bam1_t *b;
    struct read_queue_s *duplicate;
    struct read_queue_s *original;
    int dc;
    hts_pos_t pos;
    int dup_checked;
    int read_group;
} read_queue_t;

typedef struct {
    read_queue_t *p;
} in_hash_t;

typedef struct {
    char *name;
    char type;
    int read_group;
} dup_map_t;

typedef struct {
    bam1_t *b;
    int64_t score;
    int64_t mate_score;
    long x;
    long y;
    int opt;
    int beg;
    int end;
    int len;
} check_t;

typedef struct {
    check_t *c;
    size_t size;
    size_t length;
} check_list_t;

typedef struct {
    long reading;
    long writing;
    long excluded;
    long duplicate;
    long single;
    long pair;
    long single_dup;
    long examined;
    long optical;
    long single_optical;
    long np_duplicate;
    long np_opt_duplicate;
} stats_block_t;

static khint32_t do_hash(unsigned char *key, khint32_t len);

static khint_t hash_key(key_data_t key) {
    int i = 0;
    khint_t hash;

    if (key.single) {
        unsigned char sig[21];

        memcpy(sig + i, &key.this_ref, 4);      i += 4;
        memcpy(sig + i, &key.this_coord, 8);    i += 8;
        memcpy(sig + i, &key.orientation, 1);   i += 1;
        memcpy(sig + i, &key.barcode, 4);       i += 4;
        memcpy(sig + i, &key.read_group, 4);    i += 4;

        hash = do_hash(sig, i);
    } else {
        unsigned char sig[34];

        memcpy(sig + i, &key.this_ref, 4);      i += 4;
        memcpy(sig + i, &key.this_coord, 8);    i += 8;
        memcpy(sig + i, &key.other_ref, 4);     i += 4;
        memcpy(sig + i, &key.other_coord, 8);   i += 8;
        memcpy(sig + i, &key.leftmost, 1);      i += 1;
        memcpy(sig + i, &key.orientation, 1);   i += 1;
        memcpy(sig + i, &key.barcode, 4);       i += 4;
        memcpy(sig + i, &key.read_group, 4);    i += 4;

        hash = do_hash(sig, i);
    }

    return hash;
}


static int key_equal(key_data_t a, key_data_t b) {
    int match = 1;

    if (a.this_coord != b.this_coord)
        match = 0;
    else if (a.orientation != b.orientation)
        match = 0;
    else if (a.this_ref != b.this_ref)
        match = 0;
    else if (a.single != b.single)
        match = 0;
    else if (a.barcode != b.barcode)
        match = 0;
    else if (a.read_group != b.read_group)
        match = 0;

    if (!a.single) {
        if (a.other_coord != b.other_coord)
            match = 0;
        else if (a.leftmost != b.leftmost)
            match = 0;
        else if (a.other_ref != b.other_ref)
            match = 0;
    }

    return match;
}


#define __free_queue_element(p)

// Orientations (prime numbers to feed to hashing algorithm)
#define O_FF 2
#define O_RR 3
#define O_FR 5
#define O_RF 7

// Left or rightmost
#define R_LE 11
#define R_RI 13

#define BMD_WARNING_MAX 10

#define MD_MIN_QUALITY 15

// Duplicate finding mode
#define MD_MODE_TEMPLATE 0
#define MD_MODE_SEQUENCE 1

KHASH_INIT(reads, key_data_t, in_hash_t, 1, hash_key, key_equal) // read map hash
KLIST_INIT(read_queue, read_queue_t, __free_queue_element) // the reads buffer
KHASH_MAP_INIT_STR(duplicates, dup_map_t) // map of duplicates for supplementary dup id
KHASH_MAP_INIT_STR(read_groups, int) // read group lookup

/* The Bob Jenkins one_at_a_time hash to reduce the key to a 32 bit value. */

static khint32_t do_hash(unsigned char *key, khint32_t len) {
    khint32_t   hash, i;

    for (hash = 0, i = 0; i < len; ++i) {
        hash += key[i];
        hash += (hash << 10);
        hash ^= (hash >> 6);
    }

    hash += (hash << 3);
    hash ^= (hash >> 11);
    hash += (hash << 15);

    return hash;
}


/* Get mate score from tag. */

static int64_t get_mate_score(bam1_t *b) {
    uint8_t *data;
    int64_t score;

    if ((data = bam_aux_get(b, "ms"))) {
        score = bam_aux2i(data);
    } else {
        print_error("markdup", "error, no ms score tag. Please run samtools fixmate on file first.\n");
        return -1;
    }

    return score;
}


/* Calc current score from quality. */

static int64_t calc_score(bam1_t *b)
{
    int64_t score = 0;
    uint8_t  *qual = bam_get_qual(b);
    int i;

    for (i = 0; i < b->core.l_qseq; i++) {
        if (qual[i] >= MD_MIN_QUALITY) score += qual[i];
    }

    return score;
}


/* Create a signature hash of the current read and its pair.
   Uses the unclipped start (or end depending on orientation),
   the reference id, orientation and whether the current
   read is leftmost of the pair. */


static int make_pair_key(md_param_t *param, key_data_t *key, bam1_t *bam, int rg_num, long *warnings) {
     hts_pos_t this_coord, this_end, other_coord, other_end, leftmost;
    int32_t this_ref, other_ref, barcode = 0;
    int8_t orientation, left_read;
    uint8_t *data;
    char *cig, *bar;
    long incoming_warnings = *warnings;

    this_ref    = bam->core.tid + 1; // avoid a 0 being put into the hash
    other_ref   = bam->core.mtid + 1;

    this_coord = unclipped_start(bam, 1);
    this_end   = unclipped_end(bam, 1);

    if ((data = bam_aux_get(bam, "MC"))) {
        if (!(cig = bam_aux2Z(data))) {
            print_error("markdup", "error, MC tag wrong type. Please use the MC tag provided by samtools fixmate.\n");
            return 1;
        }

        other_end   = unclipped_other_end(bam->core.mpos, cig, 1);
        other_coord = unclipped_other_start(bam->core.mpos, cig, 1);
    } else {
        print_error("markdup", "error, no MC tag. Please run samtools fixmate on file first.\n");
        return 1;
    }

    // work out orientations
    if (param->mode == MD_MODE_TEMPLATE) {

        if (this_ref != other_ref) {
            leftmost = this_ref < other_ref;
        } else {
            if (bam_is_rev(bam) == bam_is_mrev(bam)) {
                if (!bam_is_rev(bam)) {
                    leftmost = this_coord <= other_coord;
                } else {
                    leftmost = this_end <= other_end;
                }
            } else {
                if (bam_is_rev(bam)) {
                    leftmost = this_end <= other_coord;
                } else {
                    leftmost = this_coord <= other_end;
                }
            }
        }

        // pair orientation
        if (leftmost) {
            if (bam_is_rev(bam) == bam_is_mrev(bam)) {
                other_coord = other_end;

                if (!bam_is_rev(bam)) {
                    if (bam->core.flag & BAM_FREAD1) {
                        orientation = O_FF;
                    } else {
                        orientation = O_RR;
                    }
                } else {
                    if (bam->core.flag & BAM_FREAD1) {
                        orientation = O_RR;
                    } else {
                        orientation = O_FF;
                    }
                }
            } else {
                if (!bam_is_rev(bam)) {
                    orientation = O_FR;
                    other_coord = other_end;
                } else {
                    orientation = O_RF;
                    this_coord = this_end;
                }
            }
        } else {
            if (bam_is_rev(bam) == bam_is_mrev(bam)) {
                this_coord = this_end;

                if (!bam_is_rev(bam)) {
                    if (bam->core.flag & BAM_FREAD1) {
                        orientation = O_RR;
                    } else {
                        orientation = O_FF;
                    }
                } else {
                    if (bam->core.flag & BAM_FREAD1) {
                        orientation = O_FF;
                    } else {
                        orientation = O_RR;
                    }
                }
            } else {
                if (!bam_is_rev(bam)) {
                    orientation = O_RF;
                    other_coord = other_end;
                } else {
                    orientation = O_FR;
                    this_coord = this_end;
                }
            }
        }
    } else { // MD_MODE_SEQUENCE

        if (this_ref != other_ref) {
            leftmost = this_ref - other_ref;
        } else {
            if (bam_is_rev(bam) == bam_is_mrev(bam)) {
                if (!bam_is_rev(bam)) {
                    leftmost = this_coord - other_coord;
                } else {
                    leftmost = this_end - other_end;
                }
            } else {
                if (bam_is_rev(bam)) {
                    leftmost = this_end - other_coord;
                } else {
                    leftmost = this_coord - other_end;
                }
            }
        }

        if (leftmost < 0) {
            leftmost = 1;
        } else if (leftmost > 0) {
            leftmost = 0;
        } else {
            // tie breaks

            if (bam->core.pos == bam->core.mpos) {
                if (bam->core.flag & BAM_FREAD1) {
                    leftmost = 1;
                } else {
                    leftmost = 0;
                }
            } else if (bam->core.pos < bam->core.mpos) {
                leftmost = 1;
            } else {
                leftmost = 0;
            }
        }

        // pair orientation
        if (leftmost) {
            if (bam_is_rev(bam) == bam_is_mrev(bam)) {

                if (!bam_is_rev(bam)) {
                        orientation = O_FF;
                } else {
                        orientation = O_RR;
                }
            } else {
                if (!bam_is_rev(bam)) {
                    orientation = O_FR;
                } else {
                    orientation = O_RF;
                }
            }
        } else {
            if (bam_is_rev(bam) == bam_is_mrev(bam)) {

                if (!bam_is_rev(bam)) {
                        orientation = O_RR;
                } else {
                        orientation = O_FF;
                }
            } else {
                if (!bam_is_rev(bam)) {
                    orientation = O_RF;
                } else {
                    orientation = O_FR;
                }
            }
        }

        if (!bam_is_rev(bam)) {
            this_coord = unclipped_start(bam, 1);
        } else {
            this_coord = unclipped_end(bam, 1);
        }

        if (!bam_is_mrev(bam)) {
            other_coord = unclipped_other_start(bam->core.mpos, cig, 1);
        } else {
            other_coord = unclipped_other_end(bam->core.mpos, cig, 1);
        }
    }

    if (!leftmost)
        left_read = R_RI;
    else
        left_read = R_LE;

    if (param->barcode) {
        if ((data = bam_aux_get(bam, param->barcode))) {
            if (!(bar = bam_aux2Z(data))) {
                (*warnings)++;

                if (*warnings <= BMD_WARNING_MAX) {
                    print_error("markdup", "warning, %s tag wrong type. Aux tag needs to be a string type.\n", param->barcode);
                }
            } else {
                barcode = do_hash((unsigned char *)bar, strlen(bar));
            }
        }
    } else if (param->bc_rgx) {
        int result;
        regmatch_t matches[3];
        size_t max_matches = 2;
        char *qname = bam_get_qname(bam);

        if ((result = regexec(param->bc_rgx, qname, max_matches, matches, 0)) == 0) {
            int bc_start, bc_end;

            bc_start = matches[1].rm_so;
            bc_end   = matches[1].rm_eo;

            if (bc_start != -1) {
                barcode = do_hash((unsigned char *)qname + bc_start, bc_end - bc_start);
            } else {
                (*warnings)++;

                if (*warnings <= BMD_WARNING_MAX) {
                    print_error("markdup", "warning, barcode regex unable to match substring on %s.\n", qname);
                }
            }
        } else {
            (*warnings)++;

            if (*warnings <= BMD_WARNING_MAX) {
                char warn_msg[256];

                regerror(result, param->bc_rgx, warn_msg, 256);
                print_error("markdup", "warning, barcode regex match error \"%s\" on %s.\n", warn_msg, qname);
            }
        }
    }

    if ((*warnings == BMD_WARNING_MAX) && (incoming_warnings != *warnings)) {
        print_error("markdup", "warning, %ld barcode read warnings.  New warnings will not be reported.\n",
                        *warnings);
    }

    key->single        = 0;
    key->this_ref      = this_ref;
    key->this_coord    = this_coord;
    key->other_ref     = other_ref;
    key->other_coord   = other_coord;
    key->leftmost      = left_read;
    key->orientation   = orientation;
    key->barcode       = barcode;
    key->read_group    = rg_num;

    return 0;
}


/* Create a signature hash of single read (or read with an unmatched pair).
   Uses unclipped start (or end depending on orientation), reference id,
   and orientation. */

static void make_single_key(md_param_t *param, key_data_t *key, bam1_t *bam, int rg_num, long *warnings) {
    hts_pos_t this_coord;
    int32_t this_ref, barcode = 0;
    int8_t orientation;
    uint8_t *data;
    char *bar;
    long incoming_warnings = *warnings;

    this_ref = bam->core.tid + 1; // avoid a 0 being put into the hash

    if (bam_is_rev(bam)) {
        this_coord = unclipped_end(bam, 1);
        orientation = O_RR;
    } else {
        this_coord = unclipped_start(bam, 1);
        orientation = O_FF;
    }

    if (param->barcode) {
        if ((data = bam_aux_get(bam, param->barcode))) {
            if (!(bar = bam_aux2Z(data))) {
                (*warnings)++;

                if (*warnings <= BMD_WARNING_MAX) {
                    print_error("markdup", "warning, %s tag wrong type. Aux tag needs to be a string type.\n", param->barcode);
                }
            } else {
                barcode = do_hash((unsigned char *)bar, strlen(bar));
            }
        }
    } else if (param->bc_rgx) {
        int result;
        regmatch_t matches[3];
        size_t max_matches = 2;
        char *qname = bam_get_qname(bam);

        if ((result = regexec(param->bc_rgx, qname, max_matches, matches, 0)) == 0) {
            int bc_start, bc_end;

            bc_start = matches[1].rm_so;
            bc_end   = matches[1].rm_eo;

            if (bc_start != -1) {
                barcode = do_hash((unsigned char *)qname + bc_start, bc_end - bc_start);
            } else {
                (*warnings)++;

                if (*warnings <= BMD_WARNING_MAX) {
                    print_error("markdup", "warning, barcode regex unable to match substring on %s.\n", qname);
                }
            }
        } else {
            (*warnings)++;

            if (*warnings <= BMD_WARNING_MAX) {
                char warn_msg[256];

                regerror(result, param->bc_rgx, warn_msg, 256);
                print_error("markdup", "warning, barcode regex match error \"%s\" on %s.\n", warn_msg, qname);
            }
        }
    }

    if ((*warnings == BMD_WARNING_MAX) && (incoming_warnings != *warnings)) {
        print_error("markdup", "warning, %ld barcode read warnings.  New warnings will not be reported.\n",
                        *warnings);
    }


    key->single        = 1;
    key->this_ref      = this_ref;
    key->this_coord    = this_coord;
    key->orientation   = orientation;
    key->barcode       = barcode;
    key->read_group    = rg_num;
}


/* Move UMI from read name to RX aux tag.
   Re-runs the barcode regex on the QNAME, extracts the matched
   substring, adds it as an RX:Z tag, and truncates the QNAME
   to remove the UMI and its preceding delimiter. */

static int move_umi_to_tag(md_param_t *param, bam1_t *b) {
    regmatch_t matches[3];
    size_t max_matches = 2;
    char *qname = bam_get_qname(b);
    int result;

    if (!param->bc_rgx)
        return 0;

    result = regexec(param->bc_rgx, qname, max_matches, matches, 0);

    if (result != 0 || matches[1].rm_so == -1)
        return 0;  // no match, nothing to do

    int bc_start = matches[1].rm_so;
    int bc_end   = matches[1].rm_eo;
    int umi_len  = bc_end - bc_start;

    // Extract the UMI substring
    char *umi = malloc(umi_len + 1);
    if (!umi) {
        print_error("markdup", "error, unable to allocate memory for UMI string.\n");
        return -1;
    }
    memcpy(umi, qname + bc_start, umi_len);
    umi[umi_len] = '\0';

    // Add/update the RX tag
    if (bam_aux_update_str(b, "RX", umi_len + 1, umi)) {
        print_error("markdup", "error, unable to add RX tag.\n");
        free(umi);
        return -1;
    }
    free(umi);

    // Truncate the QNAME: remove the UMI and one adjacent separator (if present).
    // Re-fetch qname as bam_aux_update_str may have reallocated.
    qname = bam_get_qname(b);

    int r_start = bc_start;
    int r_end = bc_end;

    if (r_start > 0 && qname[r_start - 1] == param->umi_sep) {
        r_start--;
    } else if (r_end < b->core.l_qname - 1 && qname[r_end] == param->umi_sep) {
        r_end++;
    }

    int delta = r_end - r_start;
    if (delta > 0) {
        int old_l_qname = b->core.l_qname;  // includes NUL + padding
        int old_l_extqname = b->core.l_qname - b->core.l_extranul;

        // Shift the characters in qname
        memmove(qname + r_start, qname + r_end, old_l_extqname - r_end);

        int new_l_extqname = old_l_extqname - delta;
        // Pad to 4-byte alignment
        int new_l_qname = (new_l_extqname + 3) & ~3;
        int pad_delta = old_l_qname - new_l_qname;

        // Fill the new padding with NULs up to new_l_qname
        for (int i = new_l_extqname; i < new_l_qname; i++)
            qname[i] = '\0';

        if (pad_delta > 0) {
            // Shift the rest of the data (cigar, seq, qual, aux) left by pad_delta
            uint8_t *data_start = (uint8_t *)qname + old_l_qname;
            int data_len = b->l_data - ((data_start)-b->data);
            memmove((uint8_t *)qname + new_l_qname, data_start, data_len);

            b->core.l_qname = new_l_qname;
            b->core.l_extranul = new_l_qname - new_l_extqname;
            b->l_data -= pad_delta;
        } else {
            b->core.l_extranul += delta;
        }
    }

    return 0;
}


/* Add the duplicate name to a hash if it does not exist. */

static int add_duplicate(khash_t(duplicates) *d_hash, bam1_t *dupe, char *orig_name, char type, int group) {
    khiter_t d;
    int ret;

    d = kh_get(duplicates, d_hash, bam_get_qname(dupe));

    if (d == kh_end(d_hash)) {
        char *name = strdup(bam_get_qname(dupe));
        if (name) {
            d = kh_put(duplicates, d_hash, name, &ret);
        } else {
            ret = -1;
        }

        if (ret >= 0) {
            if (orig_name) {
                if (ret == 0) {
                    // replace old name
                    free(kh_value(d_hash, d).name);
                    free(name);
                }

                kh_value(d_hash, d).name = strdup(orig_name);

                if (kh_value(d_hash, d).name == NULL) {
                    print_error("markdup", "error, unable to allocate memory for duplicate original name.\n");
                    return 1;
                }
            } else {
                kh_value(d_hash, d).name = NULL;
            }

            kh_value(d_hash, d).type = type;
            kh_value(d_hash, d).read_group = group;
        } else {
            print_error("markdup", "error, unable to store supplementary duplicates.\n");
            free(name);
            return 1;
        }
    }

    return 0;
}


/* Get coordinates from the standard Illumina style read names.
   Returned values are of the x and y coordinates and a section of
   the read name to test (t) for string equality e.g. lane and tile part. */

static int get_coordinates_colons(md_param_t *param, const char *qname, int *t_beg, int *t_end, long *x_coord, long *y_coord, long *warnings) {
    int sep = 0;
    int pos = 0;
    int xpos = 0, ypos = 0;
    char *end;

    while (qname[pos]) {
        if (qname[pos] == ':') {
            sep++;

            if (sep == 2) {
                xpos = pos + 1;
            } else if (sep == 3) {
                ypos = pos + 1;
            } else if (sep == 4) { // HiSeq style names
                xpos = ypos;
                ypos = pos + 1;
            } else if (sep == 5) { // Newer Illumina format
                xpos = pos + 1;
            } else if (sep == 6) {
                ypos = pos + 1;
            }
        }

        pos++;
    }

    /* The most current Illumina read format at time of writing is:
       @machine:run:flowcell:lane:tile:x:y:UMI or
       @machine:run:flowcell:lane:tile:x:y

       Counting the separating colons gives us a quick format check.
       Older name formats have fewer elements.
    */

    if (!(sep == 3 || sep == 4 || sep == 6 || sep == 7)) {
        (*warnings)++;

        if (*warnings <= BMD_WARNING_MAX) {
            print_error("markdup", "warning, cannot decipher read name %s for optical duplicate marking.\n", qname);
        }

        return 1;
    } else {
        *x_coord = strtol(qname + xpos, &end, 10);

        if ((qname + xpos) == end) {
            (*warnings)++;

            if (*warnings <= BMD_WARNING_MAX) {
                print_error("markdup", "warning, cannot decipher x coordinate in %s .\n", qname);
            }

            return 1;
        }

        *y_coord = strtol(qname + ypos, &end, 10);

        if ((qname + ypos) == end) {
            (*warnings)++;

            if (*warnings <= BMD_WARNING_MAX) {
                print_error("markdup", "warning, cannot decipher y coordinate in %s .\n", qname);
            }

            return 1;
        }

        *t_beg = 0;
        *t_end = xpos;
    }

    return 0;
}

/* Get the coordinates from the read name.
   Returned values are of the x and y coordinates and an optional section of
   the read name to test (t) for string equality e.g. lane and tile part. */

static inline int get_coordinates_regex(md_param_t *param, const char *qname, int *t_beg, int *t_end, long *x_coord, long *y_coord, long *warnings) {
    regmatch_t matches[5];
    size_t max_matches = 5;
    int xpos, ypos, xend, yend, xlen, ylen;
    char coord[255];
    char *end;

    if (!param->rgx_t)
        max_matches = 4;

    if (regexec(param->rgx, qname, max_matches, matches, 0))
        return -1;

    xpos = matches[param->rgx_x].rm_so;
    ypos = matches[param->rgx_y].rm_so;

    if (param->rgx_t) {
        *t_beg = matches[param->rgx_t].rm_so;
        *t_end = matches[param->rgx_t].rm_eo;
    } else {
        *t_beg = *t_end = 0;
    }

    if (xpos == -1 || ypos == -1 || *t_beg == -1)
        return -1;

    xend = matches[param->rgx_x].rm_eo;
    yend = matches[param->rgx_y].rm_eo;

    if ((xlen = xend - xpos) > 254) {
        (*warnings)++;

        if (*warnings <= BMD_WARNING_MAX) {
            print_error("markdup", "warning, x coordinate string longer than allowed qname length in %s (%d long).\n", qname, xlen);
        }

        return 1;
    }

    strncpy(coord, qname + xpos, xlen);
    coord[xlen] = '\0';
    *x_coord = strtol(coord, &end, 10);

    if (coord == end) {
        (*warnings)++;

        if (*warnings <= BMD_WARNING_MAX) {
            print_error("markdup", "warning, cannot decipher x coordinate in %s (%s).\n", qname, coord);
        }

        return 1;
    }

    if ((ylen = yend - ypos) > 254) {
        (*warnings)++;

        if (*warnings <= BMD_WARNING_MAX) {
            print_error("markdup", "warning, y coordinate string longer than allowed qname length in %s (%d long).\n", qname, ylen);
        }

        return 1;
    }

    strncpy(coord, qname + ypos, ylen);
    coord[ylen] = '\0';
    *y_coord = strtol(coord, &end, 10);

    if (coord == end) {
        (*warnings)++;

        if (*warnings <= BMD_WARNING_MAX) {
            print_error("markdup", "warning, cannot decipher y coordinate in %s (%s).\n", qname, coord);
        }

        return 1;
    }

    return 0;
}


static int get_coordinates(md_param_t *param, const char *name, int *t_beg, int *t_end, long *x_coord, long *y_coord, long *warnings) {
    int ret = 1;

    if (param->rgx == NULL) {
        ret = get_coordinates_colons(param, name, t_beg, t_end, x_coord, y_coord, warnings);
    } else {
        ret = get_coordinates_regex(param, name, t_beg, t_end, x_coord, y_coord, warnings);
    }

    return ret;
}


/* Using the coordinates from the read name, see whether the duplicated read is
   close enough (set by max_dist) to the original to be counted as optical.*/

static int is_optical_duplicate(md_param_t *param, bam1_t *ori, bam1_t *dup, long max_dist, long *warnings) {
    int ret = 0;
    char *original, *duplicate;
    long ox, oy, dx, dy;
    int o_beg = 0, o_end = 0, d_beg = 0, d_end = 0;

    original  = bam_get_qname(ori);
    duplicate = bam_get_qname(dup);

    if (get_coordinates(param, original, &o_beg, &o_end, &ox, &oy, warnings)) {
        return ret;
    }

    if (get_coordinates(param, duplicate, &d_beg, &d_end, &dx, &dy, warnings)) {
        return ret;
    }

    int o_len = o_end - o_beg;
    int d_len = d_end - d_beg;

    if ((o_len == d_len) && memcmp(original + o_beg, duplicate + d_beg, o_len) == 0) {
        long xdiff, ydiff;

        if (ox > dx) {
            xdiff = ox - dx;
        } else {
            xdiff = dx - ox;
        }

        if (xdiff <= max_dist) {
            // still might be optical

            if (oy > dy) {
                ydiff = oy - dy;
            } else {
                ydiff = dy - oy;
            }

            if (ydiff <= max_dist) ret = 1;
        }
    }

    return ret;
}


/* Using the coordinates from the Illumina read name, see whether the duplicated read is
   close enough (set by max_dist) to the original to be counted as optical.

   This function needs the values from the first read to be already calculated. */

static int optical_duplicate_partial(md_param_t *param, const char *name, const int o_beg, const int o_end, const long ox, const long oy, bam1_t *dup, check_t *c, long max_dist, long *warnings) {
    int ret = 0;
    char *duplicate;
    int d_beg = 0, d_end = 0;
    long dx, dy;

    duplicate = bam_get_qname(dup);

    if (get_coordinates(param, duplicate, &d_beg, &d_end, &dx, &dy, warnings)) {
        return ret;
    }

    int o_len = o_end - o_beg;
    int d_len = d_end - d_beg;

    if ((o_len == d_len) && memcmp(name + o_beg, duplicate + d_beg, o_len) == 0) {
        // the initial parts match, look at the numbers
        long xdiff, ydiff;

        if (ox > dx) {
            xdiff = ox - dx;
        } else {
            xdiff = dx - ox;
        }

        if (xdiff <= max_dist) {
            // still might be optical

            if (oy > dy) {
                ydiff = oy - dy;
            } else {
                ydiff = dy - oy;
            }

            if (ydiff <= max_dist) ret = 1;
        }
    }

    c->x = dx;
    c->y = dy;
    c->beg = d_beg;
    c->end = d_end;
    c->len = d_end - d_beg;

    return ret;
}


/* Mark the read as a duplicate and update the duplicate hash (if needed) */
static int mark_duplicates(md_param_t *param, khash_t(duplicates) *dup_hash, bam1_t *ori, bam1_t *dup,
                           int read_group, long *optical, long *warn) {
    char dup_type = 0;
    long incoming_warnings = *warn;

    dup->core.flag |= BAM_FDUP;

    if (param->tag) {
        if (bam_aux_update_str(dup, "do", strlen(bam_get_qname(ori)) + 1, bam_get_qname(ori))) {
            print_error("markdup", "error, unable to append 'do' tag.\n");
            return -1;
        }
    }

    if (param->opt_dist) { // mark optical duplicates
        if (is_optical_duplicate(param, ori, dup, param->opt_dist, warn)) {
            bam_aux_update_str(dup, "dt", 3, "SQ");
            dup_type = 'O';
            (*optical)++;
        } else {
            // not an optical duplicate
            bam_aux_update_str(dup, "dt", 3, "LB");
        }
    }

    if ((*warn == BMD_WARNING_MAX) && (incoming_warnings != *warn)) {
        print_error("markdup", "warning, %ld decipher read name warnings.  New warnings will not be reported.\n",
                        *warn);
    }

    if (param->supp) {
        if (bam_aux_get(dup, "SA") || (dup->core.flag & BAM_FMUNMAP) || bam_aux_get(dup, "XA")) {
            char *original = NULL;

            if (param->tag) {
                original = bam_get_qname(ori);
            }

            if (add_duplicate(dup_hash, dup, original, dup_type, read_group))
                return -1;
        }
    }

    return 0;
}


/* If the duplicate type has changed to optical then retag and duplicate hash. */
static inline int optical_retag(md_param_t *param, khash_t(duplicates) *dup_hash, bam1_t *b, int paired, stats_block_t *stats) {
    int ret = 0;

    if (bam_aux_update_str(b, "dt", 3, "SQ")) {
        print_error("markdup", "error, unable to update 'dt' tag.\n");
        ret = -1;
    }

    if (paired) {
        stats->optical++;
    } else {
        stats->single_optical++;
    }

    if (param->supp) {
        // Change the duplicate type

        if (bam_aux_get(b, "SA") || (b->core.flag & BAM_FMUNMAP)
            || bam_aux_get(b, "XA")) {
            khiter_t d;

            d = kh_get(duplicates, dup_hash, bam_get_qname(b));

            if (d == kh_end(dup_hash)) {
                // error, name should already be in dup hash
                print_error("markdup", "error, duplicate name %s not found in hash.\n",
                    bam_get_qname(b));
                ret = -1;
            } else {
                kh_value(dup_hash, d).type = 'O';
            }
        }
    }

    return ret;
}


/* This is based on the fixmate actions for when only one of a pair is present */
static inline int has_mate(bam1_t *b) {
    int ret = 0;

    if ((b->core.flag & BAM_FPAIRED) && !(b->core.flag & BAM_FMUNMAP) &&
       !((b->core.mtid == -1) && (b->core.mpos == -1))) {
        ret = 1;
    }

    return ret;
}


/* Check all duplicates of the highest quality read (the "original") for consistency.  Also
   pre-calculate any values for use in check_duplicate_chain later.
   Returns 0 on success, >0 on coordinate reading error (program can continue) or
   <0 on an error (program should not continue. */
static int check_chain_against_original(md_param_t *param, khash_t(duplicates) *dup_hash, read_queue_t *ori,
             check_list_t *list, long *warn, stats_block_t *stats) {

    int ret = 0, coord_fail = 0;
    char *ori_name = bam_get_qname(ori->b);
    read_queue_t *current = ori->duplicate;
    int t_beg = 0, t_end = 0;
    long x, y;

    if (param->opt_dist) {
        coord_fail = get_coordinates(param, ori_name, &t_beg, &t_end, &x, &y, warn);
    }

    list->length = 0;

    while (current) {
        check_t *c;

        if (list->length >= list->size) {
            check_t *tmp;

            list->size *= 2;

            if (!(tmp = realloc(list->c, list->size * sizeof(check_t)))) {
                print_error("markdup", "error, Unable to expand optical check list.\n");
                return -1;
            }

            list->c = tmp;
        }

        c = &list->c[list->length];

        c->b = current->b;
        c->x = -1;
        c->y = -1;
        c->beg = 0;
        c->end = 0;
        c->len = -1;
        c->opt = 0;
        c->score = 0;
        c->mate_score = 0;
        current->dup_checked = 1;

        if (param->tag) {
            uint8_t *data;

            // at this stage all duplicates should have a do tag
            if ((data = bam_aux_get(current->b, "do")) != NULL) {
                // see if we need to change the tag
                char *old_name = bam_aux2Z(data);

                if (old_name) {
                    if (strcmp(old_name, ori_name) != 0) {
                        if (bam_aux_update_str(current->b, "do", strlen(ori_name) + 1, (const char *)ori_name)) {
                            print_error("markdup", "error, unable to update 'do' tag.\n");
                            ret =  -1;
                            break;
                        }
                    }
                } else {
                    print_error("markdup", "error, 'do' tag has wrong type for read %s.\n", bam_get_qname(current->b));
                    ret = -1;
                    break;
                }
            }
        }

        if (param->opt_dist && !coord_fail) {
            uint8_t *data;
            char *dup_type;
            int is_opt = 0;
            int current_paired = has_mate(current->b);

            if ((data = bam_aux_get(current->b, "dt"))) {
                if ((dup_type = bam_aux2Z(data))) {
                    if (strcmp(dup_type, "SQ") == 0) {
                        c->opt = 1;
                    }
                }
            }

            // need to run this to get the duplicates x and y scores
            is_opt = optical_duplicate_partial(param, ori_name, t_beg, t_end, x, y, current->b, c, param->opt_dist, warn);

            if (!c->opt && is_opt) {
                if (optical_retag(param, dup_hash, current->b, current_paired, stats)) {
                    ret = -1;
                    break;
                }

                c->opt = 1;
            }

            c->score = calc_score(current->b);

            if (current_paired) {
                if ((c->mate_score = get_mate_score(current->b)) == -1) {
                     print_error("markdup", "error, no ms score tag. Please run samtools fixmate on file first.\n");
                     ret = -1;
                     break;
                }
            }
        }

        current = current->duplicate;
        list->length++;
    }

    if (!ret && coord_fail)
        ret = coord_fail;

    ori->dup_checked = 1;

    return ret;
}


static int chain_sort(const void *a, const void *b) {
    check_t *ac = (check_t *) a;
    check_t *bc = (check_t *) b;
    int ret;

    if ((ret = ac->len - bc->len))
        return ret;
    else if (ac->len > 0 && (ret = memcmp(bam_get_qname(ac->b) + ac->beg, bam_get_qname(bc->b) + bc->beg, ac->len)))
        return ret;

    return (ac->x - bc->x);
}


/* Check all the duplicates against each other to see if they are optical duplicates. */
static int check_duplicate_chain(md_param_t *param, khash_t(duplicates) *dup_hash, check_list_t *list,
             long *warn, stats_block_t *stats) {
    int ret = 0;
    size_t curr = 0;

    qsort(list->c, list->length, sizeof(list->c[0]), chain_sort);

    while (curr < list->length - 1) {
        check_t *base = &list->c[curr];
        char *base_name = bam_get_qname(base->b);
        int end_name_match = curr;

        // find the end of the matching name parts
        while (++end_name_match < list->length) {
            check_t *chk = &list->c[end_name_match];

            if ((base->len != chk->len) || (base->len > 0 && memcmp(base_name + base->beg, bam_get_qname(chk->b) + chk->beg, base->len) != 0))
                break;
        }

        // reads without coordinates are never optical duplicates
        if (base->len < 0) {
            curr = end_name_match;
            continue;
        }

        while (curr < end_name_match) {
            size_t count = curr;
            check_t *current = &list->c[curr];
            int current_paired = has_mate(current->b);

            while (++count < end_name_match && (list->c[count].x - current->x <= param->opt_dist)) {
                // while close enough along the x coordinate
                check_t *chk = &list->c[count];

                if (current->opt && chk->opt)
                    continue;

                long ydiff;

                if (current->y > chk->y) {
                    ydiff = current->y - chk->y;
                } else {
                    ydiff = chk->y - current->y;
                }

                if (ydiff > param->opt_dist)
                    continue;

                // optical duplicates
                int chk_dup = 0;
                int chk_paired = has_mate(chk->b);

                if (current_paired != chk_paired) {
                    if (!chk_paired) {
                        // chk is single vs pair, this is a dup.
                        chk_dup = 1;
                    }
                } else {
                    // do it by scores
                    int64_t cur_score, chk_score;

                    if ((current->b->core.flag & BAM_FQCFAIL) != (chk->b->core.flag & BAM_FQCFAIL)) {
                        if (current->b->core.flag & BAM_FQCFAIL) {
                            cur_score = 0;
                            chk_score = 1;
                        } else {
                            cur_score = 1;
                            chk_score = 0;
                        }
                    } else {
                        cur_score = current->score;
                        chk_score = chk->score;

                        if (current_paired) {
                            // they are pairs so add mate scores.
                            chk_score += chk->mate_score;
                            cur_score += current->mate_score;
                        }
                    }

                    if (cur_score == chk_score) {
                        if (strcmp(bam_get_qname(chk->b), bam_get_qname(current->b)) < 0) {
                            chk_score++;
                        } else {
                            chk_score--;
                        }
                    }

                    if (cur_score > chk_score) {
                        chk_dup = 1;
                    }
                }

                if (chk_dup) {
                    // the duplicate is the optical duplicate
                    if (!chk->opt) { // only change if not already an optical duplicate
                        if (optical_retag(param, dup_hash, chk->b, chk_paired, stats)) {
                            ret = -1;
                            goto fail;
                        }

                        chk->opt = 1;
                    }
                } else {
                    if (!current->opt) {
                        if (optical_retag(param, dup_hash, current->b, current_paired, stats)) {
                            ret = -1;
                            goto fail;
                        }

                        current->opt = 1;
                    }
                }
            }

            curr++;
        }
    }

 fail:
    return ret;
}


/* Where there is more than one duplicate go down the list and check for optical duplicates and change
   do tags (where used) to point to original (non-duplicate) read. */
static int find_duplicate_chains(md_param_t *param, read_queue_t *in_read , khash_t(duplicates) *dup_hash, check_list_t *dup_list,
                                long *warn, stats_block_t *stats) {
    int ret = 0;

    while (in_read->original) in_read = in_read->original;

    // check against the original for tagging and optical duplication
    if ((ret = check_chain_against_original(param, dup_hash, in_read, dup_list, warn, stats + in_read->read_group))) {
        if (ret < 0) { // real error
            ret = -1;
        } else { // coordinate decoding error
            ret = 0;
        }
    } else {
        // check the rest of the duplicates against each other for optical duplication
        if (param->opt_dist && check_duplicate_chain(param, dup_hash, dup_list, warn, stats + in_read->read_group)) {
            ret = -1;
        }
    }

    return ret;
}


/*
  Function to use when estimating library size.

  This is based on an approximate formula for the coverage of a set
  obtained after sampling it a given number of times with replacement.

  x = number of items in the set (the number of unique fragments in the library)

  c = number of unique items (unique read pairs observed)

  n = number of items samples (total number of read pairs)

  c and n are known; x is unknown.

  As n -> infinity, the coverage (c/x) can be given as:

  c / x = 1 - exp(-n / x)  (see https://math.stackexchange.com/questions/32800)

  This needs to be solved for x, so it is rearranged to put both terms on the
  left side and estimate_library_size() finds a value of x which gives a
  result of zero (or as close as it can get).
 */
static inline double coverage_equation(double x, double c, double n) {
    return c / x - 1 + exp(-n / x);
}


/* estimate the library size, based on the Picard code in DuplicationMetrics.java*/
static unsigned long estimate_library_size(unsigned long paired_reads, unsigned long paired_duplicate_reads, unsigned long optical) {
    unsigned long estimated_size = 0;
    unsigned long non_optical_pairs = (paired_reads - optical) / 2;
    unsigned long unique_pairs = (paired_reads - paired_duplicate_reads) / 2;
    unsigned long duplicate_pairs = (paired_duplicate_reads - optical) / 2;

    if ((non_optical_pairs && duplicate_pairs && unique_pairs) && (non_optical_pairs > duplicate_pairs)) {
        double m = 1;
        double M = 100;
        int i;

        if (coverage_equation(m * (double)unique_pairs, (double)unique_pairs, (double)non_optical_pairs) < 0) {
            print_error("markdup", "warning, unable to calculate estimated library size.\n");
            return  estimated_size;
        }

        while (coverage_equation(M * (double)unique_pairs, (double)unique_pairs, (double)non_optical_pairs) > 0) {
            M *= 10;
        }

        for (i = 0; i < 40; i++) {
            double r = (m + M) / 2;
            double u = coverage_equation(r * (double)unique_pairs, (double)unique_pairs, (double)non_optical_pairs);

            if (u > 0) {
                m = r;
            } else if (u < 0) {
                M = r;
            } else {
                break;
            }
        }

        estimated_size = (unsigned long)(unique_pairs * (m + M) / 2);
    } else {
        print_error("markdup", "warning, unable to calculate estimated library size."
                        " Read pairs %ld should be greater than duplicate pairs %ld,"
                        " which should both be non zero.\n",
                        non_optical_pairs, duplicate_pairs);
    }

    return estimated_size;
}


static void write_stats(FILE *fp, const char *title,  const char *title_con, stats_block_t *stats) {
    unsigned long els;

    els = estimate_library_size(stats->pair, stats->duplicate, stats->optical);

    if (title) {
        fprintf(fp, "%s%s\n", title, title_con);
    }

    fprintf(fp,
            "READ: %ld\n"
            "WRITTEN: %ld\n"
            "EXCLUDED: %ld\n"
            "EXAMINED: %ld\n"
            "PAIRED: %ld\n"
            "SINGLE: %ld\n"
            "DUPLICATE PAIR: %ld\n"
            "DUPLICATE SINGLE: %ld\n"
            "DUPLICATE PAIR OPTICAL: %ld\n"
            "DUPLICATE SINGLE OPTICAL: %ld\n"
            "DUPLICATE NON PRIMARY: %ld\n"
            "DUPLICATE NON PRIMARY OPTICAL: %ld\n"
            "DUPLICATE PRIMARY TOTAL: %ld\n"
            "DUPLICATE TOTAL: %ld\n"
            "ESTIMATED_LIBRARY_SIZE: %ld\n", stats->reading, stats->writing, stats->excluded, stats->examined, stats->pair, stats->single,
                            stats->duplicate, stats->single_dup, stats->optical, stats->single_optical, stats->np_duplicate, stats->np_opt_duplicate,
                            stats->single_dup + stats->duplicate, stats->single_dup + stats->duplicate + stats->np_duplicate, els);
}


static void write_json_stats(FILE *fp, const char *offset, const char *group_name, stats_block_t *stats, const char *end) {
    unsigned long  els;

    els = estimate_library_size(stats->pair, stats->duplicate, stats->optical);

    if (group_name) {
        fprintf(fp, "%s\"READ GROUP\": \"%s\",\n", offset, group_name);
    }

    fprintf(fp, "%s\"READ\": %ld,\n", offset, stats->reading);
    fprintf(fp, "%s\"WRITTEN\": %ld,\n", offset, stats->writing);
    fprintf(fp, "%s\"EXCLUDED\": %ld,\n", offset, stats->excluded);
    fprintf(fp, "%s\"EXAMINED\": %ld,\n", offset, stats->examined);
    fprintf(fp, "%s\"PAIRED\": %ld,\n", offset, stats->pair);
    fprintf(fp, "%s\"SINGLE\": %ld,\n", offset, stats->single);
    fprintf(fp, "%s\"DUPLICATE PAIR\": %ld,\n", offset, stats->duplicate);
    fprintf(fp, "%s\"DUPLICATE SINGLE\": %ld,\n", offset, stats->single_dup);
    fprintf(fp, "%s\"DUPLICATE PAIR OPTICAL\": %ld,\n", offset, stats->optical);
    fprintf(fp, "%s\"DUPLICATE SINGLE OPTICAL\": %ld,\n", offset, stats->single_optical);
    fprintf(fp, "%s\"DUPLICATE NON PRIMARY\": %ld,\n", offset, stats->np_duplicate);
    fprintf(fp, "%s\"DUPLICATE NON PRIMARY OPTICAL\": %ld,\n", offset, stats->np_opt_duplicate);
    fprintf(fp, "%s\"DUPLICATE PRIMARY TOTAL\": %ld,\n", offset, stats->single_dup + stats->duplicate);
    fprintf(fp, "%s\"DUPLICATE TOTAL\": %ld,\n", offset, stats->single_dup + stats->duplicate + stats->np_duplicate);
    fprintf(fp, "%s\"ESTIMATED_LIBRARY_SIZE\": %ld", offset, els);

    if (end) {
        fprintf(fp, "%s", end);
    }
}


typedef struct {
    khash_t(reads) *pair_hash;
    khash_t(reads) *single_hash;
    khash_t(duplicates) *dup_hash;
    khash_t(read_groups) *rg_hash;
} hash_collection;

typedef struct {
    long bc;
    long opt;
} warning_t;

typedef struct {
    int32_t prev_tid;
    hts_pos_t prev_coord;
} position_t;


static int populate_read_groups_hash(md_param_t *param, bam_hdr_t *header, hash_collection *hashes) {
    int num_groups = sam_hdr_count_lines(header, "RG");
    int g_ret = 0;

    if (num_groups > 0) {
        int i;

        for (i = 0; i < num_groups; i++) {
            const char *rg_key;
            khiter_t rg;

            rg_key = sam_hdr_line_name(header, "RG", i);

            if (rg_key) {
                rg = kh_get(read_groups, hashes->rg_hash, rg_key);

                if (rg == kh_end(hashes->rg_hash)) { // new entry
                    rg = kh_put(read_groups, hashes->rg_hash, rg_key, &g_ret);

                    if (g_ret > 0) {
                        kh_value(hashes->rg_hash, rg) = i + 1;
                    } else {
                        print_error("markdup", "error, unable to populate read group ids.  "
                                 "Read groups will not be used\n");
                        g_ret = -1;
                        break;
                    }
                } else {
                    print_error("markdup", "error, duplicate read group ids %s."
                              "Read groups will not be used\n", rg_key);
                    g_ret = -1;
                    break;
                }
            } else {
                print_error("markdup", "error, Unable to retrieve read group at position %d."
                          "Read groups will not be used\n", i);
                g_ret = -1;
                break;
            }
        }
    } else {
        print_error("markdup", "error, no read groups found.\n");
        g_ret = -1;
    }

    if (g_ret < 0) {
        print_error("markdup", "error, read groups will not be used.\n");
        param->read_groups = 0;
        num_groups = 0;
    }

    return num_groups;
}


static int test_for_duplication(md_param_t *param, read_queue_t *in_read,
            hash_collection *hashes, stats_block_t *stats, warning_t *warnings) {
    khiter_t k;

    // look at the pairs first
    if (has_mate(in_read->b)) {
        int ret, mate_tmp;
        key_data_t pair_key;
        key_data_t single_key;
        in_hash_t *bp;

        if (make_pair_key(param, &pair_key, in_read->b, in_read->read_group, &warnings->bc)) {
            print_error("markdup", "error, unable to assign pair hash key.\n");
            return 1;
        }

        make_single_key(param, &single_key, in_read->b, in_read->read_group, &warnings->bc);

        stats->pair++;
        in_read->pos = single_key.this_coord; // cigar/orientation modified pos

        // put in singles hash for checking against non paired reads
        k = kh_put(reads, hashes->single_hash, single_key, &ret);

        if (ret > 0) { // new
            // add to single duplicate hash
            bp = &kh_val(hashes->single_hash, k);
            bp->p = in_read;
            in_read->single_key = single_key;
        } else if (ret == 0) { // exists
            // look at singles only for duplication marking
            bp = &kh_val(hashes->single_hash, k);

            if (!has_mate(bp->p->b)) {
               // singleton will always be marked duplicate even if
               // scores more than one read of the pair
                bam1_t *dup = bp->p->b;

                if (param->check_chain) {
                    in_read->duplicate = bp->p;
                    bp->p->original = in_read;
                }

                bp->p = in_read;
                bp->p->dc += 1;

                if (mark_duplicates(param, hashes->dup_hash, bp->p->b, dup, in_read->read_group, &stats->single_optical, &warnings->opt))
                    return 1;

                stats->single_dup++;
            }
        } else {
            print_error("markdup", "error, single hashing failure for paired read.\n");
            return 1;
        }

        // now do the pair
        k = kh_put(reads, hashes->pair_hash, pair_key, &ret);

        if (ret > 0) { // new
            // add to the pair hash
            bp = &kh_val(hashes->pair_hash, k);
            bp->p = in_read;
            in_read->pair_key = pair_key;
        } else if (ret == 0) {
            int64_t old_score, new_score, tie_add = 0;
            bam1_t *dup = NULL;

            bp = &kh_val(hashes->pair_hash, k);

            if ((bp->p->b->core.flag & BAM_FQCFAIL) != (in_read->b->core.flag & BAM_FQCFAIL)) {
                if (bp->p->b->core.flag & BAM_FQCFAIL) {
                    old_score = 0;
                    new_score = 1;
                } else {
                    old_score = 1;
                    new_score = 0;
                }
            } else {
                if ((mate_tmp = get_mate_score(bp->p->b)) == -1) {
                    print_error("markdup", "error, no ms score tag. Please run samtools fixmate on file first.\n");
                    return 1;
                } else {
                    old_score = calc_score(bp->p->b) + mate_tmp;
                }

                if ((mate_tmp = get_mate_score(in_read->b)) == -1) {
                    print_error("markdup", "error, no ms score tag. Please run samtools fixmate on file first.\n");
                    return 1;
                } else {
                    new_score = calc_score(in_read->b) + mate_tmp;
                }
            }

            // choose the highest score as the original
            // and add it to the pair hash, mark the other as duplicate

            if (new_score == old_score) {
                if (strcmp(bam_get_qname(in_read->b), bam_get_qname(bp->p->b)) < 0) {
                    tie_add = 1;
                } else {
                    tie_add = -1;
                }
            }

            if (new_score + tie_add > old_score) { // swap reads
                dup = bp->p->b;
                in_read->dc += bp->p->dc;

                if (param->check_chain) {

                    if (in_read->duplicate) {
                        read_queue_t *current = in_read->duplicate;

                        while (current->duplicate) {
                            current = current->duplicate;
                        }

                        current->duplicate = bp->p;
                    } else {
                        in_read->duplicate = bp->p;
                    }

                    bp->p->original = in_read;
                }

                bp->p = in_read;
            } else {
                if (param->check_chain) {
                    if (bp->p->duplicate) {
                        if (in_read->duplicate) {
                            read_queue_t *current = bp->p->duplicate;

                            while (current->duplicate) {
                                current = current->duplicate;
                            }

                            current->duplicate = in_read->duplicate;
                        }

                        in_read->duplicate = bp->p->duplicate;
                    }

                    bp->p->duplicate = in_read;
                    in_read->original = bp->p;
                }

                dup = in_read->b;
                bp->p->dc += 1;
            }

            if (mark_duplicates(param, hashes->dup_hash, bp->p->b, dup, in_read->read_group, &stats->optical, &warnings->opt))
                return 1;

            stats->duplicate++;
        } else {
            print_error("markdup", "error, pair hashing failure.\n");
            return 1;
        }
    } else { // do the single (or effectively single) reads
        int ret;
        key_data_t single_key;
        in_hash_t *bp;

        make_single_key(param, &single_key, in_read->b, in_read->read_group, &warnings->bc);

        stats->single++;
        in_read->pos = single_key.this_coord; // cigar/orientation modified pos

        k = kh_put(reads, hashes->single_hash, single_key, &ret);

        if (ret > 0) { // new
            bp = &kh_val(hashes->single_hash, k);
            bp->p = in_read;
            in_read->single_key = single_key;
        } else if (ret == 0) { // exists
            bp = &kh_val(hashes->single_hash, k);

            if (has_mate(bp->p->b)) {
                // if matched against one of a pair just mark as duplicate

                if (param->check_chain) {
                    if (bp->p->duplicate) {
                        in_read->duplicate = bp->p->duplicate;
                    }

                    bp->p->duplicate = in_read;
                    in_read->original = bp->p;
                }

                bp->p->dc += 1;

                if (mark_duplicates(param, hashes->dup_hash, bp->p->b, in_read->b, in_read->read_group, &stats->single_optical, &warnings->opt))
                    return 1;

            } else {
                int64_t old_score, new_score;
                bam1_t *dup = NULL;

                old_score = calc_score(bp->p->b);
                new_score = calc_score(in_read->b);

                // choose the highest score as the original, add it
                // to the single hash and mark the other as duplicate
                if (new_score > old_score) { // swap reads
                    dup = bp->p->b;
                    in_read->dc += bp->p->dc;

                    if (param->check_chain) {
                        in_read->duplicate = bp->p;
                        bp->p->original = in_read;
                    }

                    bp->p = in_read;
                } else {
                    if (param->check_chain) {
                        if (bp->p->duplicate) {
                            in_read->duplicate = bp->p->duplicate;
                        }

                        bp->p->duplicate = in_read;
                        in_read->original = bp->p;
                    }

                    bp->p->dc += 1;
                    dup = in_read->b;
                }

                if (mark_duplicates(param, hashes->dup_hash, bp->p->b, dup, in_read->read_group, &stats->single_optical, &warnings->opt))
                    return 1;
            }

            stats->single_dup++;
        } else {
            print_error("markdup", "error, single hashing failure for single read.\n");
            return 1;
        }
    }

    return 0;
}


static int write_single_read(md_param_t *param, bam_hdr_t *header, tmp_file_t *temp,
                                read_queue_t *in_read, stats_block_t *stat_array) {


    if (param->dc && !(in_read->b->core.flag & BAM_FDUP)) {
        bam_aux_update_int(in_read->b, "dc",  in_read->dc);
    }

    if (param->move_umi) {
        if (move_umi_to_tag(param, in_read->b) < 0)
            return 1;
    }

    if (param->supp) {
        if (tmp_file_write(temp, in_read->b)) {
            print_error("markdup", "error, writing temp output failed on final write.\n");
            return 1;
        }
    } else {
        if (sam_write1(param->out, header, in_read->b) < 0) {
            print_error("markdup", "error, writing output failed on final write.\n");
            return 1;
        }
    }

    stat_array[in_read->read_group].writing++;

    return 0;
}


/* markdup uses a moving window along the length of the contig.  Once the window has moved past the
   read (left hand pos plus length) and so passed the possibility of being a duplicate it gets
   written out and removed from memory. */

static int write_out_of_scope_reads(md_param_t *param, bam_hdr_t *header, tmp_file_t *temp,
        position_t *positions, klist_t(read_queue) *read_buffer,
        hash_collection *hashes, check_list_t *dup_list,
        stats_block_t *stat_array, warning_t *warnings) {
    khiter_t k;
    kliter_t(read_queue) *rq;
    read_queue_t *in_read;

    rq = kl_begin(read_buffer);
    while (rq != kl_end(read_buffer)) {
        in_read = &kl_val(rq);

        /* keep a moving window of reads based on coordinates and max read length.  Any unaligned reads
           should just be written as they cannot be matched as duplicates. */
        if (in_read->pos + param->max_length > positions->prev_coord &&
            in_read->b->core.tid == positions->prev_tid && (positions->prev_tid != -1 || positions->prev_coord != -1)) {
            break;
        }

        if (param->check_chain && !in_read->dup_checked && (in_read->original || in_read->duplicate)) {
            if (find_duplicate_chains(param, in_read, hashes->dup_hash, dup_list, &warnings->opt, stat_array)) {
                print_error("markdup", "error, duplicate checking failed.\n");
                return 1;
            }
        }

        if (!param->remove_dups || !(in_read->b->core.flag & BAM_FDUP)) {
            if (write_single_read(param, header, temp, in_read, stat_array))
                return 1;
        }

        // remove from hash
        if (in_read->pair_key.single == 0) {
            k = kh_get(reads, hashes->pair_hash, in_read->pair_key);
            kh_del(reads, hashes->pair_hash, k);
        }

        if (in_read->single_key.single == 1) {
            k = kh_get(reads, hashes->single_hash, in_read->single_key);
            kh_del(reads, hashes->single_hash, k);
        }

        kl_shift(read_queue, read_buffer, NULL);
        bam_destroy1(in_read->b);
        rq = kl_begin(read_buffer);
    }

    return 0;
}


/* this writes out any remaining reads once the end of the bam file has been reached. */

static int write_out_end_of_list(md_param_t *param, bam_hdr_t *header, tmp_file_t *temp,
        klist_t(read_queue) *read_buffer, hash_collection *hashes, check_list_t *dup_list,
        stats_block_t *stat_array, warning_t *warnings) {

    kliter_t(read_queue) *rq;
    read_queue_t *in_read;

     // write out the end of the list
    rq = kl_begin(read_buffer);
    while (rq != kl_end(read_buffer)) {
        in_read = &kl_val(rq);

        if (bam_get_qname(in_read->b)) { // last entry will be blank
            if (param->check_chain && !in_read->dup_checked && (in_read->original || in_read->duplicate)) {
                if (find_duplicate_chains(param, in_read, hashes->dup_hash, dup_list, &warnings->opt, stat_array)) {
                    print_error("markdup", "error, duplicate checking failed.\n");
                    return 1;
                }
            }

            if (!param->remove_dups || !(in_read->b->core.flag & BAM_FDUP)) {
                if (write_single_read(param, header, temp, in_read, stat_array))
                    return 1;
            }
        }

        kl_shift(read_queue, read_buffer, NULL);
        bam_destroy1(in_read->b);
        rq = kl_begin(read_buffer);
    }

    return 0;
}

/* since supplememtary reads can appear before or after the primary reads we need to do a second pass to write
   everything out in order. */

static int write_everything_with_supplementary_reads(md_param_t *param, bam_hdr_t *header, tmp_file_t *temp,
        hash_collection *hashes, stats_block_t *stat_array) {

    bam1_t *b;
    int ret;
    khiter_t k;

    if (tmp_file_end_write(temp)) {
        print_error("markdup", "error, unable to end tmp writing.\n");
        return 1;
    }

    // read data from temp file and mark duplicate supplementary alignments

    if (tmp_file_begin_read(temp)) {
        return 1;
    }

    b = bam_init1();

    while ((ret = tmp_file_read(temp, b)) > 0) {

        if ((b->core.flag & BAM_FSUPPLEMENTARY) || (b->core.flag & BAM_FUNMAP) || (b->core.flag & BAM_FSECONDARY)) {

            k = kh_get(duplicates, hashes->dup_hash, bam_get_qname(b));

            if (k != kh_end(hashes->dup_hash)) {

                b->core.flag  |= BAM_FDUP;
                stat_array[kh_val(hashes->dup_hash, k).read_group].np_duplicate++;

                if (param->tag && kh_val(hashes->dup_hash, k).name) {
                    if (bam_aux_update_str(b, "do", strlen(kh_val(hashes->dup_hash, k).name) + 1, (char*)kh_val(hashes->dup_hash, k).name)) {
                        print_error("markdup", "error, unable to append supplementary 'do' tag.\n");
                        return 1;
                    }
                }

                if (param->opt_dist) {
                    if (kh_val(hashes->dup_hash, k).type) {
                        bam_aux_update_str(b, "dt", 3, "SQ");
                        stat_array[kh_val(hashes->dup_hash, k).read_group].np_opt_duplicate++;
                    } else {
                        bam_aux_update_str(b, "dt", 3, "LB");
                    }
                }
            }
        }

        if (!param->remove_dups || !(b->core.flag & BAM_FDUP)) {
            if (param->dc && (b->core.flag & BAM_FDUP)) {
                uint8_t* data = bam_aux_get(b, "dc");
                if(data) bam_aux_del(b, data);
            }

            if (sam_write1(param->out, header, b) < 0) {
                print_error("markdup", "error, writing final output failed.\n");
                return 1;
            }
        }
    }

    bam_destroy1(b);

    if (ret == -1) {
        print_error("markdup", "error, failed to read tmp file.\n");
        return 1;
    }

    return 0;
}


static void do_stats(md_param_t *param, bam_hdr_t *header, stats_block_t *stat_array, int num_groups) {
    FILE *fp;
    int file_open = 0;
    stats_block_t total;
    int i;

    if (param->stats_file) {
        if (NULL == (fp = fopen(param->stats_file, "w"))) {
            print_error("markdup", "warning, cannot write stats to %s.\n", param->stats_file);
            fp = stderr;
        } else {
            file_open = 1;
        }
    } else {
        fp = stderr;
    }

    total = stat_array[0];

    if (param->read_groups) {
        for (i = 1; i <= num_groups; i++) {
            total.reading += stat_array[i].reading;
            total.writing += stat_array[i].writing;
            total.excluded += stat_array[i].excluded;
            total.duplicate += stat_array[i].duplicate;
            total.single += stat_array[i].single;
            total.pair += stat_array[i].pair;
            total.single_dup += stat_array[i].single_dup;
            total.examined += stat_array[i].examined;
            total.optical += stat_array[i].optical;
            total.single_optical += stat_array[i].single_optical;
            total.np_duplicate += stat_array[i].np_duplicate;
            total.np_opt_duplicate += stat_array[i].np_opt_duplicate;
        }
    }

    if (!param->json) {
        write_stats(fp, "COMMAND: ", param->arg_list, &total);
        fprintf(fp, "\n");

        if (param->read_groups) {
            if (stat_array[0].reading) {
                write_stats(fp, "READ GROUP: ", "ungrouped", stat_array);
                fprintf(fp, "\n");
            }

            for (i = 0; i < num_groups; i++) {
                write_stats(fp, "READ GROUP: ", sam_hdr_line_name(header, "RG", i), stat_array + i + 1);
                fprintf(fp, "\n");
            }
        }
    } else {
        char space4[]  = "    ";
        char space8[]  = "        ";
        char space12[] = "            ";

        fprintf(fp, "{\n");
        fprintf(fp, "%s\"COMMAND\": \"%s\",\n", space4, param->arg_list);
        write_json_stats(fp, space4, NULL, &total, param->read_groups ? ",\n" : "\n");

        if (param->read_groups) {
            fprintf(fp, "%s\"READ GROUPS\": [\n", space4);

            if (stat_array[0].reading) {
                fprintf(fp, "%s{\n", space8);
                write_json_stats(fp, space12, "ungrouped", stat_array, "\n");
                fprintf(fp, "%s},\n", space8);
            }

            for (i = 0; i < num_groups; i++) {
                fprintf(fp, "%s{\n", space8);

                write_json_stats(fp, space12,  sam_hdr_line_name(header, "RG", i), stat_array + i + 1, "\n");

                if (i < num_groups -1 ) {
                    fprintf(fp, "%s},\n", space8);
                } else {
                    fprintf(fp, "%s}\n", space8);
                }
            }

            fprintf(fp, "%s]\n", space4);
        }

        fprintf(fp, "}\n");
    }

    if (file_open) {
        fclose(fp);
    }
}


/*
  Two-pass duplicate marking (--two-pass).

  The streaming code above keeps every record inside the -l window in memory,
  which on a deep pile means every record of the pile.  This mode keeps
  memory within a budget at any depth and makes the same decisions:

  Pass 1 copies every record to a temporary file (tmp_file.c) and, for each
  examined read, adds a compact md2_read_t (keys, scores, optical
  coordinates and name) to two external sorts (ext_sort.c), one by pair key
  and one by single key.  It also simulates the release of reads from the
  streaming window, which decides how long a hash entry lives: each read
  records the first record still in the window when it was examined (head).

  Resolving goes through the single keys and then the pair keys, each
  sorted by key and then by input order, and replays the hash logic of
  test_for_duplication group by group.  A group ends where the streaming code
  would have dropped its hash entry.  With check_chain the duplicates that
  test_for_duplication links into a chain are collected per chain and the
  checks of find_duplicate_chains are applied to them.  The resulting
  changes (flag, do, dt and dc tags) are sorted by record number.

  Pass 2 reads the temporary file back and applies those changes, so the
  output is in input order as before.
*/

#define MD2_PAIRED   0x01   // has_mate()
#define MD2_QCFAIL   0x02
#define MD2_SUPP     0x04   // SA, XA or mate unmapped: goes in the -S duplicate names
#define MD2_HAS_MS   0x08
#define MD2_COORDS   0x10   // optical coordinates read from the name
#define MD2_OPT      0x20   // marked as optical duplicate when first marked

#define MD2_DT_NONE 0
#define MD2_DT_LB   1
#define MD2_DT_SQ   2

typedef struct {
    key_data_t key;         // sort key: single key or pair key
    key_data_t pair_key;    // pair key of a paired read
    int64_t order;          // idx, or the idx of the paired read a kind 1 entry is attached to
    int64_t idx;            // record number in the input
    int64_t head;           // first record still in the window when this read was examined
    int64_t score;
    int64_t mate_score;
    long x, y;
    int32_t rg;
    int32_t t_beg, t_end;
    uint16_t flags;
    uint8_t kind;           // 0 examined read, 1 single duplicate attached to a paired read
    uint8_t pad;
    uint32_t name_len;      // including the NUL
    char name[];
} md2_read_t;

typedef struct {
    key_data_t key;         // pair key of the paired read gaining the count
    int64_t pidx;
    int64_t time;           // record number of the read causing it
} md2_dc_event_t;

typedef struct {
    int64_t idx;
    int64_t dc;             // value for the dc tag, -1 for the default
    uint8_t kind;           // 0 examined read, 1 supplementary etc. marked by name (-S)
    uint8_t dup;
    uint8_t dt;
    uint8_t pad;
    uint32_t do_len;        // including the NUL, 0 for no do tag
    char do_name[];
} md2_decision_t;

typedef struct {
    int64_t time;           // order of marking, as for the dup_hash
    int32_t rg;
    uint8_t kind;           // 0 marked, 1 later changed to optical
    uint8_t sub;
    uint8_t type;
    uint8_t pad;
    uint32_t name_len;
    uint32_t orig_len;      // 0 when there is no original name
    char data[];            // name, then original name
} md2_dup_name_t;

typedef struct {
    int64_t idx;
    uint32_t name_len;
    uint32_t pad;
    char name[];
} md2_supp_read_t;

typedef struct {
    md2_read_t *r;
    int opt;
} md2_window_t;

typedef struct {
    int64_t *s;
    size_t start, end, size;
} md2_seq_queue_t;

typedef struct {
    md2_seq_queue_t fifo;   // window reads in this y bucket, oldest first
    md2_seq_queue_t best;   // reads not beaten by a later read in the bucket
} md2_bucket_t;

KHASH_MAP_INIT_INT64(md2_buckets, md2_bucket_t)

typedef struct {
    int32_t tid;
    hts_pos_t pos;          // largest window position up to here
    int64_t count;
} md2_pending_t;

typedef struct {
    md_param_t *param;
    stats_block_t *stats;
    warning_t *warnings;
    int check_chain;
    ext_sort_t *pairs, *singles, *chain, *dc_events, *decisions, *dup_names, *supp_reads;
    const md2_dc_event_t *dc_cur;
    kstring_t buf;
    md2_window_t *win;      // optical sweep window, a ring indexed by sequence number
    size_t win_size;
    int64_t win_head, win_tail;
    khash_t(md2_buckets) *buckets;
    long bucket_width;
} md2_ctx_t;


static int md2_key_cmp(const key_data_t *a, const key_data_t *b) {
#define MD2_CMP(f) if (a->f != b->f) return a->f < b->f ? -1 : 1
    MD2_CMP(this_ref);
    MD2_CMP(this_coord);
    MD2_CMP(orientation);
    MD2_CMP(single);
    MD2_CMP(barcode);
    MD2_CMP(read_group);

    if (!a->single) {
        MD2_CMP(other_ref);
        MD2_CMP(other_coord);
        MD2_CMP(leftmost);
    }

    return 0;
}


static int md2_read_cmp(const void *av, const void *bv) {
    const md2_read_t *a = av, *b = bv;
    int ret;

    if ((ret = md2_key_cmp(&a->key, &b->key)))
        return ret;

    MD2_CMP(order);
    MD2_CMP(kind);
    MD2_CMP(idx);

    return 0;
}


static inline int md2_tile_len(const md2_read_t *r) {
    return (r->flags & MD2_COORDS) ? r->t_end - r->t_beg : -1;
}


/* The order of check_duplicate_chain's chain_sort: name part, then x. */
static int md2_chain_cmp(const void *av, const void *bv) {
    const md2_read_t *a = av, *b = bv;
    int al = md2_tile_len(a), bl = md2_tile_len(b), ret;

    if (al != bl)
        return al < bl ? -1 : 1;

    if (al > 0 && (ret = memcmp(a->name + a->t_beg, b->name + b->t_beg, al)))
        return ret;

    MD2_CMP(x);
    MD2_CMP(idx);

    return 0;
}


static int md2_dc_event_cmp(const void *av, const void *bv) {
    const md2_dc_event_t *a = av, *b = bv;
    int ret;

    if ((ret = md2_key_cmp(&a->key, &b->key)))
        return ret;

    MD2_CMP(pidx);
    MD2_CMP(time);

    return 0;
}


static int md2_decision_cmp(const void *av, const void *bv) {
    const md2_decision_t *a = av, *b = bv;

    MD2_CMP(idx);
    MD2_CMP(kind);

    return 0;
}


static int md2_dup_name_cmp(const void *av, const void *bv) {
    const md2_dup_name_t *a = av, *b = bv;
    int ret;

    if ((ret = strcmp(a->data, b->data)))
        return ret;

    MD2_CMP(kind);
    MD2_CMP(time);
    MD2_CMP(sub);

    return 0;
}


static int md2_supp_read_cmp(const void *av, const void *bv) {
    const md2_supp_read_t *a = av, *b = bv;
    int ret;

    if ((ret = strcmp(a->name, b->name)))
        return ret;

    MD2_CMP(idx);

    return 0;
}
#undef MD2_CMP


static inline uint32_t md2_read_len(const md2_read_t *r) {
    return offsetof(md2_read_t, name) + r->name_len;
}


/* Copy a read into a growable buffer. */
static md2_read_t *md2_copy_read(md2_read_t **dst, size_t *size, const md2_read_t *src) {
    uint32_t len = md2_read_len(src);

    if (len > *size) {
        md2_read_t *tmp = realloc(*dst, len);

        if (!tmp) {
            print_error("markdup", "error, unable to allocate memory for read.\n");
            return NULL;
        }

        *dst = tmp;
        *size = len;
    }

    memcpy(*dst, src, len);

    return *dst;
}


static int md2_add_decision(md2_ctx_t *ctx, int64_t idx, uint8_t kind, uint8_t dup, uint8_t dt,
                            int64_t dc, const char *do_name) {
    md2_decision_t *d;
    uint32_t do_len = do_name ? strlen(do_name) + 1 : 0;
    uint32_t len = offsetof(md2_decision_t, do_name) + do_len;

    ctx->buf.l = 0;

    if (ks_resize(&ctx->buf, len) < 0)
        return -1;

    d = (md2_decision_t *)ctx->buf.s;
    memset(d, 0, offsetof(md2_decision_t, do_name));
    d->idx = idx;
    d->dc = dc;
    d->kind = kind;
    d->dup = dup;
    d->dt = dt;
    d->do_len = do_len;

    if (do_len)
        memcpy(d->do_name, do_name, do_len);

    return ext_sort_add(ctx->decisions, d, len);
}


static int md2_add_dup_name(md2_ctx_t *ctx, const char *name, int64_t time, uint8_t sub, uint8_t kind,
                            uint8_t type, int32_t rg, const char *orig) {
    md2_dup_name_t *n;
    uint32_t name_len = strlen(name) + 1;
    uint32_t orig_len = orig ? strlen(orig) + 1 : 0;
    uint32_t len = offsetof(md2_dup_name_t, data) + name_len + orig_len;

    ctx->buf.l = 0;

    if (ks_resize(&ctx->buf, len) < 0)
        return -1;

    n = (md2_dup_name_t *)ctx->buf.s;
    memset(n, 0, offsetof(md2_dup_name_t, data));
    n->time = time;
    n->rg = rg;
    n->kind = kind;
    n->sub = sub;
    n->type = type;
    n->name_len = name_len;
    n->orig_len = orig_len;
    memcpy(n->data, name, name_len);

    if (orig_len)
        memcpy(n->data + name_len, orig, orig_len);

    return ext_sort_add(ctx->dup_names, n, len);
}


/* is_optical_duplicate on the stored name parts and coordinates. */
static int md2_is_optical(md_param_t *param, const md2_read_t *ori, const md2_read_t *dup) {
    int len = md2_tile_len(ori);
    long xdiff, ydiff;

    if (len < 0 || len != md2_tile_len(dup))
        return 0;

    if (memcmp(ori->name + ori->t_beg, dup->name + dup->t_beg, len))
        return 0;

    xdiff = ori->x > dup->x ? ori->x - dup->x : dup->x - ori->x;
    ydiff = ori->y > dup->y ? ori->y - dup->y : dup->y - ori->y;

    return xdiff <= param->opt_dist && ydiff <= param->opt_dist;
}


/* mark_duplicates: the duplicate gets its flag, a do tag naming the
   original and a dt tag.  time and sub give the order in which the streaming
   code would have marked it, for the first-come entries of the -S names.
   With check_chain the duplicate goes into the current chain and its tags are
   decided when the chain is complete. */
static int md2_mark(md2_ctx_t *ctx, const md2_read_t *dup, const md2_read_t *ori,
                    int64_t time, uint8_t sub, int32_t rg, long *optical) {
    md_param_t *param = ctx->param;
    int opt = 0;

    if (param->opt_dist && md2_is_optical(param, ori, dup)) {
        opt = 1;
        (*optical)++;
    }

    if (param->supp && (dup->flags & MD2_SUPP)) {
        if (md2_add_dup_name(ctx, dup->name, time, sub, 0, opt ? 'O' : 0, rg,
                             param->tag ? ori->name : NULL))
            return -1;
    }

    if (ctx->check_chain) {
        md2_read_t *c;
        uint32_t len = md2_read_len(dup);

        ctx->buf.l = 0;

        if (ks_resize(&ctx->buf, len) < 0)
            return -1;

        c = (md2_read_t *)ctx->buf.s;
        memcpy(c, dup, len);

        if (opt)
            c->flags |= MD2_OPT;

        return ext_sort_add(ctx->chain, c, len);
    }

    return md2_add_decision(ctx, dup->idx, 0, 1,
                            param->opt_dist ? (opt ? MD2_DT_SQ : MD2_DT_LB) : MD2_DT_NONE,
                            -1, param->tag ? ori->name : NULL);
}


/* Count (and consume) the dc increments a paired read got from single reads
   up to and including record number upto.  The reads are asked for in the
   order of the pair sort, so the events are read in step with it. */
static int64_t md2_dc_count(md2_ctx_t *ctx, const md2_read_t *p, int64_t upto) {
    int64_t n = 0;

    if (!ctx->param->dc)
        return 0;

    while (ctx->dc_cur) {
        const md2_dc_event_t *e = ctx->dc_cur;
        int c = md2_key_cmp(&e->key, &p->key);

        if (!c)
            c = e->pidx < p->idx ? -1 : e->pidx > p->idx;

        if (c > 0 || (c == 0 && e->time > upto))
            break;

        if (c == 0)
            n++;

        ctx->dc_cur = ext_sort_next(ctx->dc_events, NULL);
    }

    return n;
}


static int md2_add_dc_event(md2_ctx_t *ctx, const md2_read_t *p, int64_t time) {
    md2_dc_event_t e;

    memset(&e, 0, sizeof(e));
    e.key = p->pair_key;
    e.pidx = p->idx;
    e.time = time;

    return ext_sort_add(ctx->dc_events, &e, sizeof(e));
}


/* The duplicate of the comparison in check_duplicate_chain: does chk lose
   to cur? */
static int md2_chk_loses(const md2_read_t *cur, const md2_read_t *chk) {
    int cur_paired = (cur->flags & MD2_PAIRED) != 0;
    int chk_paired = (chk->flags & MD2_PAIRED) != 0;
    int64_t cur_score, chk_score;

    if (cur_paired != chk_paired)
        return !chk_paired;

    if ((cur->flags & MD2_QCFAIL) != (chk->flags & MD2_QCFAIL)) {
        if (cur->flags & MD2_QCFAIL) {
            cur_score = 0;
            chk_score = 1;
        } else {
            cur_score = 1;
            chk_score = 0;
        }
    } else {
        cur_score = cur->score;
        chk_score = chk->score;

        if (cur_paired) {
            chk_score += chk->mate_score;
            cur_score += cur->mate_score;
        }
    }

    if (cur_score == chk_score) {
        if (strcmp(chk->name, cur->name) < 0) {
            chk_score++;
        } else {
            chk_score--;
        }
    }

    return cur_score > chk_score;
}


/* A duplicate in the chain is settled: write its decision. */
static int md2_chain_settle(md2_ctx_t *ctx, const md2_read_t *root, const md2_read_t *r, int opt) {
    md_param_t *param = ctx->param;

    if (opt && !(r->flags & MD2_OPT)) {
        // optical_retag
        stats_block_t *stats = ctx->stats + root->rg;

        if (r->flags & MD2_PAIRED) {
            stats->optical++;
        } else {
            stats->single_optical++;
        }

        if (param->supp && (r->flags & MD2_SUPP)) {
            if (md2_add_dup_name(ctx, r->name, 0, 0, 1, 'O', 0, NULL))
                return -1;
        }
    }

    return md2_add_decision(ctx, r->idx, 0, 1,
                            param->opt_dist ? (opt ? MD2_DT_SQ : MD2_DT_LB) : MD2_DT_NONE,
                            -1, param->tag ? root->name : NULL);
}


/* A queue of window sequence numbers. */
static int md2_seq_push(md2_seq_queue_t *q, int64_t s) {
    if (q->end == q->size) {
        if (q->start > q->size / 2) {
            memmove(q->s, q->s + q->start, (q->end - q->start) * sizeof(*q->s));
            q->end -= q->start;
            q->start = 0;
        } else {
            size_t new_size = q->size ? q->size * 2 : 16;
            int64_t *tmp = realloc(q->s, new_size * sizeof(*tmp));

            if (!tmp)
                return -1;

            q->s = tmp;
            q->size = new_size;
        }
    }

    q->s[q->end++] = s;

    return 0;
}


static inline md2_window_t *md2_win_get(md2_ctx_t *ctx, int64_t seq) {
    return &ctx->win[seq & (ctx->win_size - 1)];
}


static inline long md2_floor_div(long a, long b) {
    return a >= 0 ? a / b : -((-a + b - 1) / b);
}


/* Is there a read in the window within opt_dist of y that t loses to? */
static int md2_win_outranked(md2_ctx_t *ctx, const md2_read_t *t) {
    long d = ctx->param->opt_dist;
    long lo = t->y - d, hi = t->y + d;
    long b, b_end = md2_floor_div(hi, ctx->bucket_width);

    for (b = md2_floor_div(lo, ctx->bucket_width); b <= b_end; b++) {
        khiter_t k = kh_get(md2_buckets, ctx->buckets, b);
        md2_bucket_t *bk;

        if (k == kh_end(ctx->buckets))
            continue;

        bk = &kh_val(ctx->buckets, k);

        if (bk->fifo.start == bk->fifo.end)
            continue;

        if (b * ctx->bucket_width >= lo && b * ctx->bucket_width + ctx->bucket_width - 1 <= hi) {
            // the whole bucket is in range, only its best read matters
            if (md2_chk_loses(md2_win_get(ctx, bk->best.s[bk->best.start])->r, t))
                return 1;
        } else {
            size_t i;

            for (i = bk->fifo.start; i < bk->fifo.end; i++) {
                const md2_read_t *o = md2_win_get(ctx, bk->fifo.s[i])->r;
                long ydiff = o->y > t->y ? o->y - t->y : t->y - o->y;

                if (ydiff <= d && md2_chk_loses(o, t))
                    return 1;
            }
        }
    }

    return 0;
}


/* Take the oldest read out of the window and settle it. */
static int md2_window_pop(md2_ctx_t *ctx, const md2_read_t *root) {
    int64_t seq = ctx->win_head++;
    md2_window_t *w = md2_win_get(ctx, seq);
    khiter_t k = kh_get(md2_buckets, ctx->buckets, md2_floor_div(w->r->y, ctx->bucket_width));
    md2_bucket_t *bk = &kh_val(ctx->buckets, k);
    int ret;

    // reads leave their bucket in the order they entered it
    bk->fifo.start++;

    if (bk->best.start < bk->best.end && bk->best.s[bk->best.start] == seq)
        bk->best.start++;

    // the reads after it in the window are all within opt_dist in x
    if (!w->opt && md2_win_outranked(ctx, w->r))
        w->opt = 1;

    ret = md2_chain_settle(ctx, root, w->r, w->opt);

    free(w->r);
    w->r = NULL;

    return ret;
}


static int md2_window_push(md2_ctx_t *ctx, const md2_read_t *r, uint32_t len, int opt) {
    int64_t seq;
    md2_window_t *w;
    md2_bucket_t *bk;
    khiter_t k;
    int absent;

    if ((size_t)(ctx->win_tail - ctx->win_head) == ctx->win_size) {
        size_t new_size = ctx->win_size ? ctx->win_size * 2 : 256;
        md2_window_t *tmp = malloc(new_size * sizeof(*tmp));

        if (!tmp)
            return -1;

        for (seq = ctx->win_head; seq < ctx->win_tail; seq++)
            tmp[seq & (new_size - 1)] = ctx->win[seq & (ctx->win_size - 1)];

        free(ctx->win);
        ctx->win = tmp;
        ctx->win_size = new_size;
    }

    seq = ctx->win_tail;
    w = md2_win_get(ctx, seq);

    if (!(w->r = malloc(len)))
        return -1;

    memcpy(w->r, r, len);
    w->opt = opt;
    ctx->win_tail++;

    k = kh_put(md2_buckets, ctx->buckets, md2_floor_div(r->y, ctx->bucket_width), &absent);

    if (absent < 0)
        return -1;

    bk = &kh_val(ctx->buckets, k);

    if (absent)
        memset(bk, 0, sizeof(*bk));

    if (md2_seq_push(&bk->fifo, seq))
        return -1;

    // best keeps the reads not beaten by a later read in the bucket, best first
    while (bk->best.end > bk->best.start
           && md2_chk_loses(r, md2_win_get(ctx, bk->best.s[bk->best.end - 1])->r))
        bk->best.end--;

    return md2_seq_push(&bk->best, seq);
}


static void md2_window_clear_buckets(md2_ctx_t *ctx) {
    khiter_t k;

    for (k = kh_begin(ctx->buckets); k != kh_end(ctx->buckets); k++) {
        if (kh_exist(ctx->buckets, k)) {
            free(kh_val(ctx->buckets, k).fifo.s);
            free(kh_val(ctx->buckets, k).best.s);
        }
    }

    kh_clear(md2_buckets, ctx->buckets);
}


/* find_duplicate_chains for a complete chain: every duplicate gets the
   original's name in its do tag, and becomes an optical duplicate if it is
   close to the original or loses to another duplicate close to it.

   check_duplicate_chain compares every pair with the same name part within
   opt_dist in x and y, and marks the loser.  The loser of a pair does not
   depend on the order of comparison, so the result is: a read is optical if
   any read close to it beats it.  That is found with a sweep along x over the
   chain sorted by name part and x, keeping only the reads within opt_dist in
   x.  Each read is checked against the reads before it when it enters the
   window and against the reads after it when it leaves, looking only at y
   buckets near it (whole buckets by their best read). */
static int md2_chain(md2_ctx_t *ctx, const md2_read_t *root) {
    md_param_t *param = ctx->param;
    const md2_read_t *r;
    uint32_t len;
    int root_ok = param->opt_dist && (root->flags & MD2_COORDS);
    int ret = 0;

    if (ext_sort_finish(ctx->chain))
        return -1;

    while ((r = ext_sort_next(ctx->chain, &len))) {
        int opt = (r->flags & MD2_OPT) != 0;

        if (root_ok && (r->flags & MD2_PAIRED) && !(r->flags & MD2_HAS_MS)) {
            print_error("markdup", "error, no ms score tag. Please run samtools fixmate on file first.\n");
            print_error("markdup", "error, duplicate checking failed.\n");
            ret = -1;
            break;
        }

        if (!root_ok || !(r->flags & MD2_COORDS)) {
            if (md2_chain_settle(ctx, root, r, opt)) {
                ret = -1;
                break;
            }

            continue;
        }

        if (md2_is_optical(param, root, r))
            opt = 1;

        // settle the reads that can no longer be compared with this one
        while (ctx->win_head < ctx->win_tail) {
            const md2_read_t *f = md2_win_get(ctx, ctx->win_head)->r;
            int l = md2_tile_len(f);

            if (l == md2_tile_len(r) && (l <= 0 || memcmp(f->name + f->t_beg, r->name + r->t_beg, l) == 0)
                && r->x - f->x <= param->opt_dist)
                break;

            if (md2_window_pop(ctx, root)) {
                ret = -1;
                goto out;
            }
        }

        if (!opt && md2_win_outranked(ctx, r))
            opt = 1;

        if (md2_window_push(ctx, r, len, opt)) {
            ret = -1;
            break;
        }
    }

    while (!ret && ctx->win_head < ctx->win_tail) {
        if (md2_window_pop(ctx, root))
            ret = -1;
    }

 out:
    while (ctx->win_head < ctx->win_tail) {
        free(md2_win_get(ctx, ctx->win_head++)->r);
    }

    md2_window_clear_buckets(ctx);

    if (ext_sort_error(ctx->chain))
        ret = -1;

    if (ext_sort_reset(ctx->chain))
        ret = -1;

    return ret;
}


/* End of a group of reads with the same single key. */
static int md2_end_single_group(md2_ctx_t *ctx, const md2_read_t *e, int64_t e_dc) {
    md_param_t *param = ctx->param;

    if (e->flags & MD2_PAIRED) {
        // the chain belongs to the paired read, pass it on to the pair groups
        if (ctx->check_chain && ext_sort_count(ctx->chain)) {
            const md2_read_t *r;
            uint32_t len;

            if (ext_sort_finish(ctx->chain))
                return -1;

            while ((r = ext_sort_next(ctx->chain, &len))) {
                md2_read_t *a;

                ctx->buf.l = 0;

                if (ks_resize(&ctx->buf, len) < 0)
                    return -1;

                a = (md2_read_t *)ctx->buf.s;
                memcpy(a, r, len);
                a->key = e->pair_key;
                a->order = e->idx;
                a->kind = 1;

                if (ext_sort_add(ctx->pairs, a, len))
                    return -1;
            }

            if (ext_sort_error(ctx->chain) || ext_sort_reset(ctx->chain))
                return -1;
        }
    } else {
        if (param->dc && e_dc != 1) {
            if (md2_add_decision(ctx, e->idx, 0, 0, MD2_DT_NONE, e_dc, NULL))
                return -1;
        }

        if (ctx->check_chain && ext_sort_count(ctx->chain)) {
            if (md2_chain(ctx, e))
                return -1;
        }
    }

    return 0;
}


/* The single hash part of test_for_duplication. */
static int md2_resolve_singles(md2_ctx_t *ctx) {
    md_param_t *param = ctx->param;
    const md2_read_t *r;
    md2_read_t *e = NULL;
    size_t e_size = 0;
    int64_t first = 0, e_dc = 0;
    int in_group = 0, ret = -1;

    if (ext_sort_finish(ctx->singles))
        return -1;

    while ((r = ext_sort_next(ctx->singles, NULL))) {
        stats_block_t *stats = ctx->stats + r->rg;

        // the hash entry goes when the read that made it leaves the window
        if (in_group && (md2_key_cmp(&r->key, &e->key) || first < r->head)) {
            if (md2_end_single_group(ctx, e, e_dc))
                goto out;

            in_group = 0;
        }

        if (!in_group) {
            if (!md2_copy_read(&e, &e_size, r))
                goto out;

            first = r->idx;
            e_dc = 1;
            in_group = 1;
            continue;
        }

        if (r->flags & MD2_PAIRED) {
            if (!(e->flags & MD2_PAIRED)) {
                // the single read is a duplicate of the paired one
                if (md2_mark(ctx, e, r, r->idx, 0, r->rg, &stats->single_optical))
                    goto out;

                stats->single_dup++;

                if (param->dc && md2_add_dc_event(ctx, r, r->idx))
                    goto out;

                if (!md2_copy_read(&e, &e_size, r))
                    goto out;
            }
        } else if (e->flags & MD2_PAIRED) {
            if (md2_mark(ctx, r, e, r->idx, 0, r->rg, &stats->single_optical))
                goto out;

            if (param->dc && md2_add_dc_event(ctx, e, r->idx))
                goto out;

            stats->single_dup++;
        } else {
            if (r->score > e->score) {
                if (md2_mark(ctx, e, r, r->idx, 0, r->rg, &stats->single_optical))
                    goto out;

                e_dc = 1 + e_dc;

                if (!md2_copy_read(&e, &e_size, r))
                    goto out;
            } else {
                if (md2_mark(ctx, r, e, r->idx, 0, r->rg, &stats->single_optical))
                    goto out;

                e_dc += 1;
            }

            stats->single_dup++;
        }
    }

    if (ext_sort_error(ctx->singles))
        goto out;

    if (in_group && md2_end_single_group(ctx, e, e_dc))
        goto out;

    ret = 0;

 out:
    free(e);

    return ret;
}


static int md2_end_pair_group(md2_ctx_t *ctx, const md2_read_t *e, int64_t e_dc) {
    md_param_t *param = ctx->param;

    if (param->dc) {
        e_dc += md2_dc_count(ctx, e, INT64_MAX);

        if (e_dc != 1 && md2_add_decision(ctx, e->idx, 0, 0, MD2_DT_NONE, e_dc, NULL))
            return -1;
    }

    if (ctx->check_chain && ext_sort_count(ctx->chain))
        return md2_chain(ctx, e);

    return 0;
}


/* The pair hash part of test_for_duplication. */
static int md2_resolve_pairs(md2_ctx_t *ctx) {
    md_param_t *param = ctx->param;
    const md2_read_t *r;
    md2_read_t *e = NULL;
    size_t e_size = 0;
    uint32_t len;
    int64_t first = 0, e_dc = 0;
    int in_group = 0, ret = -1;

    if (param->dc) {
        if (ext_sort_finish(ctx->dc_events))
            return -1;

        ctx->dc_cur = ext_sort_next(ctx->dc_events, NULL);
    }

    if (ext_sort_finish(ctx->pairs))
        return -1;

    while ((r = ext_sort_next(ctx->pairs, &len))) {
        stats_block_t *stats = ctx->stats + r->rg;
        int64_t old_score, new_score, tie_add = 0;

        if (r->kind == 1) {
            // a single read duplicate in the chain of a read of this group
            if (ext_sort_add(ctx->chain, r, len))
                goto out;

            continue;
        }

        if (in_group && (md2_key_cmp(&r->key, &e->key) || first < r->head)) {
            if (md2_end_pair_group(ctx, e, e_dc))
                goto out;

            in_group = 0;
        }

        if (!in_group) {
            if (!md2_copy_read(&e, &e_size, r))
                goto out;

            first = r->idx;
            e_dc = 1 + md2_dc_count(ctx, e, r->idx);
            in_group = 1;
            continue;
        }

        e_dc += md2_dc_count(ctx, e, r->idx);

        if ((e->flags & MD2_QCFAIL) != (r->flags & MD2_QCFAIL)) {
            if (e->flags & MD2_QCFAIL) {
                old_score = 0;
                new_score = 1;
            } else {
                old_score = 1;
                new_score = 0;
            }
        } else {
            if (!(e->flags & MD2_HAS_MS) || !(r->flags & MD2_HAS_MS)) {
                print_error("markdup", "error, no ms score tag. Please run samtools fixmate on file first.\n");
                print_error("markdup", "error, no ms score tag. Please run samtools fixmate on file first.\n");
                goto out;
            }

            old_score = e->score + e->mate_score;
            new_score = r->score + r->mate_score;
        }

        if (new_score == old_score) {
            if (strcmp(r->name, e->name) < 0) {
                tie_add = 1;
            } else {
                tie_add = -1;
            }
        }

        if (new_score + tie_add > old_score) {
            int64_t r_dc;

            if (md2_mark(ctx, e, r, r->idx, 1, r->rg, &stats->optical))
                goto out;

            r_dc = 1 + md2_dc_count(ctx, r, r->idx) + e_dc;

            if (!md2_copy_read(&e, &e_size, r))
                goto out;

            e_dc = r_dc;
        } else {
            if (md2_mark(ctx, r, e, r->idx, 1, r->rg, &stats->optical))
                goto out;

            e_dc += 1;
        }

        stats->duplicate++;
    }

    if (ext_sort_error(ctx->pairs) || (param->dc && ext_sort_error(ctx->dc_events)))
        goto out;

    if (in_group && md2_end_pair_group(ctx, e, e_dc))
        goto out;

    ret = 0;

 out:
    free(e);

    return ret;
}


/* write_everything_with_supplementary_reads looks names up in the dup_hash.
   Here the duplicate names and the names of the reads it would look up are
   both sorted by name and joined.  The first duplicate marked with a name
   gives the entry, as add_duplicate keeps the first. */
static int md2_join_supp_names(md2_ctx_t *ctx) {
    md_param_t *param = ctx->param;
    const md2_dup_name_t *n;
    const md2_supp_read_t *s;
    kstring_t name = KS_INITIALIZE, orig = KS_INITIALIZE;
    int ret = -1;

    if (ext_sort_finish(ctx->dup_names) || ext_sort_finish(ctx->supp_reads))
        return -1;

    n = ext_sort_next(ctx->dup_names, NULL);
    s = ext_sort_next(ctx->supp_reads, NULL);

    while (n) {
        int32_t rg = n->rg;
        uint8_t type = n->type;
        int has_orig = n->orig_len != 0;

        name.l = orig.l = 0;

        if (kputs(n->data, &name) < 0 || (has_orig && kputs(n->data + n->name_len, &orig) < 0))
            goto out;

        while ((n = ext_sort_next(ctx->dup_names, NULL)) && strcmp(n->data, name.s) == 0) {
            if (n->kind == 1)
                type = 'O';
        }

        while (s && strcmp(s->name, name.s) < 0)
            s = ext_sort_next(ctx->supp_reads, NULL);

        while (s && strcmp(s->name, name.s) == 0) {
            uint8_t dt = MD2_DT_NONE;

            ctx->stats[rg].np_duplicate++;

            if (param->opt_dist) {
                if (type) {
                    dt = MD2_DT_SQ;
                    ctx->stats[rg].np_opt_duplicate++;
                } else {
                    dt = MD2_DT_LB;
                }
            }

            if (md2_add_decision(ctx, s->idx, 1, 1, dt, -1, (param->tag && has_orig) ? orig.s : NULL))
                goto out;

            s = ext_sort_next(ctx->supp_reads, NULL);
        }
    }

    if (ext_sort_error(ctx->dup_names) || ext_sort_error(ctx->supp_reads))
        goto out;

    ret = 0;

 out:
    ks_free(&name);
    ks_free(&orig);

    return ret;
}


/* Make the compact record of an examined read and add it to the sorts. */
static int md2_add_read(md2_ctx_t *ctx, bam1_t *b, int32_t rg, int64_t idx, int64_t head,
                        hts_pos_t *pos) {
    md_param_t *param = ctx->param;
    stats_block_t *stats = ctx->stats + rg;
    char *qname = bam_get_qname(b);
    uint32_t name_len = strlen(qname) + 1;
    uint32_t len = offsetof(md2_read_t, name) + name_len;
    md2_read_t *r;
    uint8_t *data;
    key_data_t single_key;

    ctx->buf.l = 0;

    if (ks_resize(&ctx->buf, len) < 0)
        return -1;

    r = (md2_read_t *)ctx->buf.s;
    memset(r, 0, offsetof(md2_read_t, name));
    memset(&single_key, 0, sizeof(single_key));

    if (has_mate(b)) {
        if (make_pair_key(param, &r->pair_key, b, rg, &ctx->warnings->bc)) {
            print_error("markdup", "error, unable to assign pair hash key.\n");
            return -1;
        }

        make_single_key(param, &single_key, b, rg, &ctx->warnings->bc);
        r->flags |= MD2_PAIRED;
        stats->pair++;
    } else {
        make_single_key(param, &single_key, b, rg, &ctx->warnings->bc);
        stats->single++;
    }

    *pos = single_key.this_coord; // cigar/orientation modified pos

    r->idx = r->order = idx;
    r->head = head;
    r->rg = rg;
    r->score = calc_score(b);

    if ((data = bam_aux_get(b, "ms"))) {
        r->mate_score = bam_aux2i(data);

        if (r->mate_score != -1)
            r->flags |= MD2_HAS_MS;
    }

    if (b->core.flag & BAM_FQCFAIL)
        r->flags |= MD2_QCFAIL;

    if (param->supp && (bam_aux_get(b, "SA") || (b->core.flag & BAM_FMUNMAP) || bam_aux_get(b, "XA")))
        r->flags |= MD2_SUPP;

    if (param->opt_dist) {
        int t_beg = 0, t_end = 0;
        long incoming_warnings = ctx->warnings->opt;

        if (get_coordinates(param, qname, &t_beg, &t_end, &r->x, &r->y, &ctx->warnings->opt) == 0) {
            r->flags |= MD2_COORDS;
            r->t_beg = t_beg;
            r->t_end = t_end;
        }

        if ((ctx->warnings->opt == BMD_WARNING_MAX) && (incoming_warnings != ctx->warnings->opt)) {
            print_error("markdup", "warning, %ld decipher read name warnings.  New warnings will not be reported.\n",
                            ctx->warnings->opt);
        }
    }

    r->name_len = name_len;
    memcpy(r->name, qname, name_len);

    r->key = single_key;

    if (ext_sort_add(ctx->singles, r, len))
        return -1;

    if (r->flags & MD2_PAIRED) {
        r->key = r->pair_key;

        if (ext_sort_add(ctx->pairs, r, len))
            return -1;
    }

    return 0;
}


static int md2_add_supp_read(md2_ctx_t *ctx, bam1_t *b, int64_t idx, bam1_t **umi_b) {
    md2_supp_read_t *s;
    char *qname;
    uint32_t name_len, len;

    if (ctx->param->move_umi) {
        // the name is looked up after the UMI has been moved out of it
        if (!*umi_b && !(*umi_b = bam_init1()))
            return -1;

        if (!bam_copy1(*umi_b, b) || move_umi_to_tag(ctx->param, *umi_b) < 0)
            return -1;

        qname = bam_get_qname(*umi_b);
    } else {
        qname = bam_get_qname(b);
    }

    name_len = strlen(qname) + 1;
    len = offsetof(md2_supp_read_t, name) + name_len;
    ctx->buf.l = 0;

    if (ks_resize(&ctx->buf, len) < 0)
        return -1;

    s = (md2_supp_read_t *)ctx->buf.s;
    memset(s, 0, offsetof(md2_supp_read_t, name));
    s->idx = idx;
    s->name_len = name_len;
    memcpy(s->name, qname, name_len);

    return ext_sort_add(ctx->supp_reads, s, len);
}


static int md2_lookup_read_group(md_param_t *param, hash_collection *hashes, bam1_t *b) {
    if (param->read_groups) {
        uint8_t *data;
        char *rg;

        if ((data = bam_aux_get(b, "RG"))) {
            if ((rg = bam_aux2Z(data))) {
                khiter_t r = kh_get(read_groups, hashes->rg_hash, rg);

                if (r != kh_end(hashes->rg_hash))
                    return kh_value(hashes->rg_hash, r);
            }
        }
    }

    return 0;
}


static int bam_mark_duplicates_two_pass(md_param_t *param, bam_hdr_t *header, hash_collection *hashes,
                                        stats_block_t *stat_array, warning_t *warnings) {
    md2_ctx_t ctx;
    tmp_file_t temp;
    int temp_open = 0, ret, exclude, result = 1;
    bam1_t *b = NULL, *umi_b = NULL;
    position_t positions = {0, 0};
    md2_pending_t *pending = NULL;
    size_t pend_start = 0, pend_n = 0, pend_size = 0;
    int64_t idx = 0, released = 0;
    size_t mem = param->two_pass_mem;
    const md2_decision_t *d;
    off_t temp_size = 0;
    clock_t t_start = clock(), t_pass1 = 0, t_resolve = 0;

    memset(&ctx, 0, sizeof(ctx));
    ctx.param = param;
    ctx.stats = stat_array;
    ctx.warnings = warnings;
    ctx.check_chain = param->check_chain && (param->tag || param->opt_dist);
    ctx.bucket_width = param->opt_dist >= 8 ? param->opt_dist / 8 : 1;

    if (!(ctx.buckets = kh_init(md2_buckets))) {
        print_error("markdup", "error, unable to allocate memory to initialise structures.\n");
        return 1;
    }

    if (!(ctx.pairs      = ext_sort_init(param->prefix, mem / 4,  md2_read_cmp))
        || !(ctx.singles    = ext_sort_init(param->prefix, mem / 4,  md2_read_cmp))
        || !(ctx.supp_reads = ext_sort_init(param->prefix, mem / 8,  md2_supp_read_cmp))
        || !(ctx.chain      = ext_sort_init(param->prefix, mem / 8,  md2_chain_cmp))
        || !(ctx.decisions  = ext_sort_init(param->prefix, mem / 8,  md2_decision_cmp))
        || !(ctx.dc_events  = ext_sort_init(param->prefix, mem / 16, md2_dc_event_cmp))
        || !(ctx.dup_names  = ext_sort_init(param->prefix, mem / 16, md2_dup_name_cmp))) {
        print_error("markdup", "error, unable to allocate memory to initialise structures.\n");
        goto fail;
    }

    if (!(b = bam_init1())) {
        print_error("markdup", "error, unable to allocate memory for alignment.\n");
        goto fail;
    }

    if (tmp_file_open_write(&temp, param->prefix, 1)) {
        print_error("markdup", "error, unable to open tmp file %s.\n", param->prefix);
        goto fail;
    }

    temp_open = 1;

    if (param->include_fails) {
        exclude = (BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FUNMAP);
    } else {
        exclude = (BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FUNMAP | BAM_FQCFAIL);
    }

    // pass 1
    while ((ret = sam_read1(param->in, header, b)) >= 0) {
        int32_t rg;
        hts_pos_t pos;
        stats_block_t *stats;

        if (b->core.tid >= 0) {
            if (b->core.tid < positions.prev_tid ||
               ((b->core.tid == positions.prev_tid) && (b->core.pos < positions.prev_coord))) {
                print_error("markdup", "error, not in coordinate sorted order.\n");
                goto fail;
            }
        }

        positions.prev_coord = pos = b->core.pos;
        positions.prev_tid   = b->core.tid;

        rg = md2_lookup_read_group(param, hashes, b);
        stats = stat_array + rg;
        stats->reading++;

        if (param->clear && (b->core.flag & BAM_FDUP)) {
            uint8_t *data;

            b->core.flag ^= BAM_FDUP;

            if ((data = bam_aux_get(b, "dt")) != NULL) {
                bam_aux_del(b, data);
            }

            if ((data = bam_aux_get(b, "do")) != NULL) {
                bam_aux_del(b, data);
            }
        }

        if (!(b->core.flag & exclude)) {
            stats->examined++;

            if (md2_add_read(&ctx, b, rg, idx, released, &pos))
                goto fail;
        } else {
            stats->excluded++;

            if (param->supp && (b->core.flag & (BAM_FSUPPLEMENTARY | BAM_FUNMAP | BAM_FSECONDARY))
                && !(param->remove_dups && (b->core.flag & BAM_FDUP))) {
                if (md2_add_supp_read(&ctx, b, idx, &umi_b))
                    goto fail;
            }
        }

        if (tmp_file_write(&temp, b)) {
            print_error("markdup", "error, writing temp output failed.\n");
            goto fail;
        }

        /* Track the window of write_out_of_scope_reads.  Reads leave it in
           order, once their position and that of every read before them is
           out of range, so only runs of reads sharing the largest position so
           far need keeping. */
        if (pend_n && pending[(pend_start + pend_n - 1) % pend_size].tid == b->core.tid
            && pos <= pending[(pend_start + pend_n - 1) % pend_size].pos) {
            pending[(pend_start + pend_n - 1) % pend_size].count++;
        } else {
            if (pend_n == pend_size) {
                size_t new_size = pend_size ? pend_size * 2 : 64, i;
                md2_pending_t *tmp = malloc(new_size * sizeof(*tmp));

                if (!tmp) {
                    print_error("markdup", "error, unable to allocate memory for read window.\n");
                    goto fail;
                }

                for (i = 0; i < pend_n; i++)
                    tmp[i] = pending[(pend_start + i) % pend_size];

                free(pending);
                pending = tmp;
                pend_size = new_size;
                pend_start = 0;
            }

            pending[(pend_start + pend_n) % pend_size].tid = b->core.tid;
            pending[(pend_start + pend_n) % pend_size].pos = pos;
            pending[(pend_start + pend_n) % pend_size].count = 1;
            pend_n++;
        }

        while (pend_n) {
            md2_pending_t *p = &pending[pend_start];

            if (p->pos + param->max_length > positions.prev_coord &&
                p->tid == positions.prev_tid && (positions.prev_tid != -1 || positions.prev_coord != -1)) {
                break;
            }

            released += p->count;
            pend_start = (pend_start + 1) % pend_size;
            pend_n--;
        }

        idx++;
    }

    if (ret < -1) {
        print_error("markdup", "error, truncated input file.\n");
        goto fail;
    }

    if (tmp_file_end_write(&temp)) {
        print_error("markdup", "error, unable to end tmp writing.\n");
        goto fail;
    }

    temp_size = ftello(temp.fp);
    t_pass1 = clock();

    // resolve
    if (md2_resolve_singles(&ctx) || md2_resolve_pairs(&ctx)) {
        print_error("markdup", "error, duplicate resolution failed.\n");
        goto fail;
    }

    if (param->supp && md2_join_supp_names(&ctx)) {
        print_error("markdup", "error, supplementary duplicate resolution failed.\n");
        goto fail;
    }

    if (ext_sort_finish(ctx.decisions))
        goto fail;

    t_resolve = clock();

    // pass 2
    if (tmp_file_begin_read(&temp))
        goto fail;

    d = ext_sort_next(ctx.decisions, NULL);

    for (idx = 0; (ret = tmp_file_read(&temp, b)) > 0; idx++) {
        int64_t dc = 1;

        if (d && d->idx == idx && d->kind == 0) {
            if (d->dup) {
                b->core.flag |= BAM_FDUP;

                if (d->do_len && bam_aux_update_str(b, "do", d->do_len, d->do_name)) {
                    print_error("markdup", "error, unable to append 'do' tag.\n");
                    goto fail;
                }

                if (d->dt)
                    bam_aux_update_str(b, "dt", 3, d->dt == MD2_DT_SQ ? "SQ" : "LB");
            }

            if (d->dc >= 0)
                dc = d->dc;

            d = ext_sort_next(ctx.decisions, NULL);
        }

        if (param->remove_dups && (b->core.flag & BAM_FDUP))
            continue;

        if (param->dc && !(b->core.flag & BAM_FDUP))
            bam_aux_update_int(b, "dc", dc);

        if (param->move_umi && move_umi_to_tag(param, b) < 0)
            goto fail;

        stat_array[md2_lookup_read_group(param, hashes, b)].writing++;

        if (param->supp) {
            if (d && d->idx == idx && d->kind == 1) {
                b->core.flag |= BAM_FDUP;

                if (d->do_len && bam_aux_update_str(b, "do", d->do_len, d->do_name)) {
                    print_error("markdup", "error, unable to append supplementary 'do' tag.\n");
                    goto fail;
                }

                if (d->dt)
                    bam_aux_update_str(b, "dt", 3, d->dt == MD2_DT_SQ ? "SQ" : "LB");

                d = ext_sort_next(ctx.decisions, NULL);
            }

            if (param->remove_dups && (b->core.flag & BAM_FDUP))
                continue;

            if (param->dc && (b->core.flag & BAM_FDUP)) {
                uint8_t *data = bam_aux_get(b, "dc");
                if (data) bam_aux_del(b, data);
            }
        }

        if (sam_write1(param->out, header, b) < 0) {
            print_error("markdup", "error, writing final output failed.\n");
            goto fail;
        }
    }

    if (ret < 0 || ext_sort_error(ctx.decisions)) {
        print_error("markdup", "error, failed to read tmp file.\n");
        goto fail;
    }

    if (d) {
        print_error("markdup", "error, unused duplicate decisions.\n");
        goto fail;
    }

    if (hts_verbose >= 4) {
        fprintf(stderr, "[markdup] two-pass: cpu seconds pass 1 %.1f, resolve %.1f, pass 2 %.1f\n",
                (double)(t_pass1 - t_start) / CLOCKS_PER_SEC, (double)(t_resolve - t_pass1) / CLOCKS_PER_SEC,
                (double)(clock() - t_resolve) / CLOCKS_PER_SEC);
        fprintf(stderr, "[markdup] two-pass: %"PRId64" records, temp records %lld bytes, "
                "sort files peak (pairs %"PRIu64", singles %"PRIu64", chain %"PRIu64", decisions %"PRIu64
                ", supp %"PRIu64", dup names %"PRIu64", dc %"PRIu64") bytes\n",
                idx, (long long) temp_size,
                ext_sort_disk_peak(ctx.pairs), ext_sort_disk_peak(ctx.singles),
                ext_sort_disk_peak(ctx.chain), ext_sort_disk_peak(ctx.decisions),
                ext_sort_disk_peak(ctx.supp_reads), ext_sort_disk_peak(ctx.dup_names),
                ext_sort_disk_peak(ctx.dc_events));
    }

    result = 0;

 fail:
    if (temp_open)
        tmp_file_destroy(&temp);

    ext_sort_destroy(ctx.pairs);
    ext_sort_destroy(ctx.singles);
    ext_sort_destroy(ctx.supp_reads);
    ext_sort_destroy(ctx.chain);
    ext_sort_destroy(ctx.decisions);
    ext_sort_destroy(ctx.dc_events);
    ext_sort_destroy(ctx.dup_names);
    free(ctx.win);
    md2_window_clear_buckets(&ctx);
    kh_destroy(md2_buckets, ctx.buckets);
    ks_free(&ctx.buf);
    free(pending);
    bam_destroy1(b);
    if (umi_b) bam_destroy1(umi_b);

    return result;
}


/* Compare the reads near each other (coordinate sorted) and try to spot the duplicates.
   Generally the highest quality scoring is chosen as the original and all others the duplicates.
   The score is based on the sum of the quality values (<= 15) of the read and its mate (if any).
   While single reads are compared to only one read of a pair, the pair will chosen as the original.
   The comparison is done on position and orientation, see above for details.

   Marking the supplementary reads of a duplicate as also duplicates takes an extra file read/write
   step.  This is because the duplicate can occur before the primary read.*/

static int bam_mark_duplicates(md_param_t *param) {
    bam_hdr_t *header = NULL;
    khiter_t k;
    klist_t(read_queue) *read_buffer = kl_init(read_queue);
    kliter_t(read_queue) *rq;
    position_t positions = {0, 0};
    read_queue_t *in_read;
    int ret;
    stats_block_t *stats, *stat_array = NULL;
    int num_groups = 0;
    warning_t warnings = {0, 0};
    tmp_file_t temp;
    char *idx_fn = NULL;
    int exclude = 0;
    check_list_t dup_list = {NULL, 0, 0};
    hash_collection hashes;

    hashes.pair_hash    = kh_init(reads);
    hashes.single_hash  = kh_init(reads);
    hashes.dup_hash     = kh_init(duplicates);
    hashes.rg_hash      = kh_init(read_groups);


    if (!hashes.pair_hash || !hashes.single_hash || !read_buffer || !hashes.dup_hash || !hashes.rg_hash) {
        print_error("markdup", "error, unable to allocate memory to initialise structures.\n");
        goto fail;
    }

    if ((header = sam_hdr_read(param->in)) == NULL) {
        print_error("markdup", "error reading header\n");
        goto fail;
    }

    // accept unknown, unsorted or coordinate sort order, but error on queryname sorted.
    // only really works on coordinate sorted files.
    kstring_t str = KS_INITIALIZE;
    if (!sam_hdr_find_tag_hd(header, "SO", &str) && str.s && !strcmp(str.s, "queryname")) {
        print_error("markdup", "error, queryname sorted, must be sorted by coordinate.\n");
        ks_free(&str);
        goto fail;
    }

    ks_free(&str);

    if (samtools_add_pg_line(header, param->arg_list, param->no_pg) != 0) {
        print_error("markdup", "warning, unable to add @PG line to header.\n");
    }

    if (sam_hdr_write(param->out, header) < 0) {
        print_error("markdup", "error writing header.\n");
        goto fail;
    }

    if (param->write_index) {
        if (!(idx_fn = auto_index(param->out, param->out_fn, header)))
            goto fail;
    }

    if (param->read_groups) {
        num_groups = populate_read_groups_hash(param, header, &hashes);
    }

    // stat_array[0] will be for ungrouped reads
    stat_array = calloc(num_groups + 1, sizeof(stats_block_t));

    if (stat_array == NULL) {
        print_error("markdup", "error, unable to allocate memory for stats.\n");
        goto fail;
    }

    if (param->two_pass) {
        if (bam_mark_duplicates_two_pass(param, header, &hashes, stat_array, &warnings))
            goto fail;

        goto finish;
    }

    // get the buffer going
    in_read = kl_pushp(read_queue, read_buffer);
    if (!in_read) {
        print_error("markdup", "error, unable to allocate memory to hold reads.\n");
        goto fail;
    }

    // handling supplementary reads needs a temporary file
    if (param->supp) {
        if (tmp_file_open_write(&temp, param->prefix, 1)) {
            print_error("markdup", "error, unable to open tmp file %s.\n", param->prefix);
            goto fail;
        }
    }

    if ((in_read->b = bam_init1()) == NULL) {
        print_error("markdup", "error, unable to allocate memory for alignment.\n");
        goto fail;
    }

    if (param->check_chain && !(param->tag || param->opt_dist))
        param->check_chain = 0;

    if (param->check_chain) {
        dup_list.size = 128;
        dup_list.c = NULL;

        if ((dup_list.c = malloc(dup_list.size * sizeof(check_t))) == NULL) {
            print_error("markdup", "error, unable to allocate memory for dup_list.\n");
            goto fail;
        }
    }

    while ((ret = sam_read1(param->in, header, in_read->b)) >= 0) {

        // do some basic coordinate order checks
        if (in_read->b->core.tid >= 0) { // -1 for unmapped reads
            if (in_read->b->core.tid < positions.prev_tid ||
               ((in_read->b->core.tid == positions.prev_tid) && (in_read->b->core.pos < positions.prev_coord))) {
                print_error("markdup", "error, not in coordinate sorted order.\n");
                goto fail;
            }
        }

        positions.prev_coord = in_read->pos = in_read->b->core.pos;
        positions.prev_tid   =  in_read->b->core.tid;
        in_read->pair_key.single   = 1;
        in_read->single_key.single = 0;
        in_read->duplicate = NULL;
        in_read->original = NULL;
        in_read->dup_checked = 0;
        in_read->read_group = 0;
        in_read->dc = 1;

        if (param->read_groups) {
            uint8_t *data;
            char *rg;

            if ((data = bam_aux_get(in_read->b, "RG"))) {
                if ((rg = bam_aux2Z(data))) {
                    khiter_t r;

                    r = kh_get(read_groups, hashes.rg_hash, rg);

                    if (r != kh_end(hashes.rg_hash)) {
                        in_read->read_group = kh_value(hashes.rg_hash, r);
                    }
                }
            }
        }

        stats = stat_array + in_read->read_group;
        stats->reading++;

        if (param->clear && (in_read->b->core.flag & BAM_FDUP)) {
            uint8_t *data;

            in_read->b->core.flag ^= BAM_FDUP;

            if ((data = bam_aux_get(in_read->b, "dt")) != NULL) {
                bam_aux_del(in_read->b, data);
            }

            if ((data = bam_aux_get(in_read->b, "do")) != NULL) {
                bam_aux_del(in_read->b, data);
            }
        }

        if (param->include_fails) {
            exclude |= (BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FUNMAP);
        } else {
            exclude |= (BAM_FSECONDARY | BAM_FSUPPLEMENTARY | BAM_FUNMAP | BAM_FQCFAIL);
        }

        // read must not be secondary, supplementary, unmapped or (possibly) failed QC
        if (!(in_read->b->core.flag & exclude)) {
            stats->examined++;
            if (test_for_duplication(param, in_read, &hashes, stats, &warnings))
                goto fail;

        } else {
            stats->excluded++;
        }

        // loop through the stored reads and write out those we
        // no longer need
        if (write_out_of_scope_reads(param, header, &temp, &positions, read_buffer,
                &hashes, &dup_list, stat_array, &warnings))
            goto fail;

        // set the next one up for reading
        in_read = kl_pushp(read_queue, read_buffer);
        if (!in_read) {
            print_error("markdup", "error, unable to allocate memory for read in queue.\n");
            goto fail;
        }

        if ((in_read->b = bam_init1()) == NULL) {
            print_error("markdup", "error, unable to allocate memory for alignment.\n");
            goto fail;
        }
    }

    if (ret < -1) {
        print_error("markdup", "error, truncated input file.\n");
        goto fail;
    }

    // write out the end of the list
    if (write_out_end_of_list(param, header, &temp, read_buffer, &hashes, &dup_list, stat_array, &warnings))
        goto fail;

    if (param->supp) {
        if (write_everything_with_supplementary_reads(param, header, &temp, &hashes, stat_array))
            goto fail;

        // clean up
        for (k = kh_begin(hashes.dup_hash); k != kh_end(hashes.dup_hash); ++k) {
            if (kh_exist(hashes.dup_hash, k)) {
                free(kh_val(hashes.dup_hash, k).name);
                free((char *)kh_key(hashes.dup_hash, k));
                kh_key(hashes.dup_hash, k) = NULL;
            }
        }

        tmp_file_destroy(&temp);
    }

 finish:
    if (warnings.opt) {
        print_error("markdup", "warning, number of failed attempts to get coordinates from read names = %ld\n",
                        warnings.opt);
    }

    if (warnings.bc) {
        print_error("markdup", "warning, number of failed attempts to get barcodes = %ld\n", warnings.bc);
    }

    if (param->do_stats) {
        do_stats(param, header, stat_array, num_groups);
    }

    if (param->write_index) {
        if (sam_idx_save(param->out) < 0) {
            print_error_errno("markdup", "error, writing index failed");
            goto fail;
        }
    }

    if (param->check_chain && (param->tag || param->opt_dist))
        free(dup_list.c);

    free(idx_fn);
    free(stat_array);
    kh_destroy(reads, hashes.pair_hash);
    kh_destroy(reads, hashes.single_hash);
    kl_destroy(read_queue, read_buffer);
    kh_destroy(duplicates, hashes.dup_hash);
    kh_destroy(read_groups, hashes.rg_hash);
    sam_hdr_destroy(header);

    return 0;

 fail:
    for (rq = kl_begin(read_buffer); rq != kl_end(read_buffer); rq = kl_next(rq))
        bam_destroy1(kl_val(rq).b);
    kl_destroy(read_queue, read_buffer);

    for (k = kh_begin(hashes.dup_hash); k != kh_end(hashes.dup_hash); ++k) {
        if (kh_exist(hashes.dup_hash, k)) {
            free((char *)kh_key(hashes.dup_hash, k));
        }
    }
    kh_destroy(duplicates, hashes.dup_hash);
    kh_destroy(read_groups, hashes.rg_hash);

    if (param->check_chain && (param->tag || param->opt_dist))
        free(dup_list.c);

    free(idx_fn);
    free(stat_array);
    kh_destroy(reads, hashes.pair_hash);
    kh_destroy(reads, hashes.single_hash);
    sam_hdr_destroy(header);
    return 1;
}


static int markdup_usage(void) {
    fprintf(stderr, "\n");
    fprintf(stderr, "Usage:  samtools markdup <input.bam> <output.bam>\n\n");
    fprintf(stderr, "Option: \n");
    fprintf(stderr, "  -r                 Remove duplicate reads\n");
    fprintf(stderr, "  -l INT             Max read length (default 300 bases)\n");
    fprintf(stderr, "  -S                 Mark supplementary alignments of duplicates as duplicates (slower).\n");
    fprintf(stderr, "  -s                 Report stats.\n");
    fprintf(stderr, "  -f NAME            Write stats to named file.  Implies -s.\n");
    fprintf(stderr, "  --json             Output stats in JSON.  Also implies -s\n");
    fprintf(stderr, "  -T PREFIX          Write temporary files to PREFIX.samtools.nnnn.nnnn.tmp.\n");
    fprintf(stderr, "  -d INT             Optical distance (if set, marks with dt tag)\n");
    fprintf(stderr, "  -c                 Clear previous duplicate settings and tags.\n");
    fprintf(stderr, "  -m --mode TYPE     Duplicate decision method for paired reads.\n"
                    "                     TYPE = t measure positions based on template start/end (default).\n"
                    "                            s measure positions based on sequence start.\n");
    fprintf(stderr, "  -u                 Output uncompressed data\n");
    fprintf(stderr, "  --include-fails    Include quality check failed reads.\n");
    fprintf(stderr, "  --no-PG            Do not add a PG line\n");
    fprintf(stderr, "  --no-multi-dup     Reduced duplicates of duplicates checking.\n");
    fprintf(stderr, "  --read-coords STR  Regex for coords from read name.\n");
    fprintf(stderr, "  --coords-order STR Order of regex elements. txy (default).  With t being a part of\n"
                    "                     the read names that must be equal and x/y being coordinates.\n");
    fprintf(stderr, "  --barcode-tag STR  Use barcode a tag that duplicates much match.\n");
    fprintf(stderr, "  --barcode-name     Use the UMI/barcode in the read name (eighth colon-delimited part).\n");
    fprintf(stderr, "  --barcode-rgx STR  Regex for barcode in the readname (alternative to --barcode-name).\n");
    fprintf(stderr, "  --move-umi-to-tag  Move UMI from read name to RX tag (use with --barcode-name/--barcode-rgx).\n");
    fprintf(stderr, "  --umi-separator CHAR   Separator for UMI (default ':').\n");
    fprintf(stderr, "  --use-read-groups  Use the read group tags in duplicate matching.\n");
    fprintf(stderr, "  -t                 Mark primary duplicates with the name of the original in a \'do\' tag."
                                        " Mainly for information and debugging.\n");
    fprintf(stderr, "  --duplicate-count  Record the original primary read duplication count(include itself) in a \'dc\' tag.\n");
    fprintf(stderr, "  --two-pass         Find duplicates with external sorts and a second pass over a\n"
                    "                     temporary copy of the input; memory use does not grow with depth.\n");
    fprintf(stderr, "  --two-pass-mem INT Memory for the --two-pass sorts (default 768M).  Implies --two-pass.\n");

    sam_global_opt_help(stderr, "-.O..@..");

    fprintf(stderr, "\nThe input file must be coordinate sorted and must have gone"
                     " through fixmates with the mate scoring option on.\n");

    return 1;
}


int bam_markdup(int argc, char **argv) {
    int c, ret, bc_name = 0;
    char wmode[4] = {'w', 0, 0, 0};
    sam_global_args ga = SAM_GLOBAL_ARGS_INIT;
    htsThreadPool p = {NULL, 0};
    kstring_t tmpprefix = {0, 0, NULL};
    struct stat st;
    unsigned int t;
    char *regex = NULL, *bc_regex = NULL;
    char *regex_order = "txy";
    md_param_t param = {NULL, NULL, NULL, 0, 300, 0, 0, 0, 0, 0, 0, 0, 0, 0,
                        1, NULL, NULL, NULL, NULL, 0, 0, 0, NULL, NULL, 0, 0, 0, 0, ':', 0, 768 << 20};

    static const struct option lopts[] = {
        SAM_OPT_GLOBAL_OPTIONS('-', 0, 'O', 0, 0, '@'),
        {"include-fails", no_argument, NULL, 1001},
        {"no-PG", no_argument, NULL, 1002},
        {"mode", required_argument, NULL, 'm'},
        {"no-multi-dup", no_argument, NULL, 1003},
        {"read-coords", required_argument, NULL, 1004},
        {"coords-order", required_argument, NULL, 1005},
        {"barcode-tag", required_argument, NULL, 1006},
        {"barcode-name", no_argument, NULL, 1007},
        {"barcode-rgx", required_argument, NULL, 1008},
        {"use-read-groups", no_argument, NULL, 1009},
        {"json", no_argument, NULL, 1010},
        {"duplicate-count", no_argument, NULL, 1011},
        {"move-umi-to-tag", no_argument, NULL, 1012},
        {"umi-separator", required_argument, NULL, 1013},
        {"two-pass", no_argument, NULL, 1014},
        {"two-pass-mem", required_argument, NULL, 1015},
        {NULL, 0, NULL, 0}
    };

    while ((c = getopt_long(argc, argv, "rsl:StT:O:@:f:d:cm:u", lopts, NULL)) >= 0) {
        switch (c) {
            case 'r': param.remove_dups = 1; break;
            case 'l': param.max_length = atoi(optarg); break;
            case 's': param.do_stats = 1; break;
            case 'T': kputs(optarg, &tmpprefix); break;
            case 'S': param.supp = 1; break;
            case 't': param.tag = 1; break;
            case 'f': param.stats_file = optarg; param.do_stats = 1; break;
            case 'd': param.opt_dist = atoi(optarg); break;
            case 'c': param.clear = 1; break;
            case 'm':
                if (strcmp(optarg, "t") == 0) {
                    param.mode = MD_MODE_TEMPLATE;
                } else if (strcmp(optarg, "s") == 0) {
                    param.mode = MD_MODE_SEQUENCE;
                } else {
                    print_error("markdup", "error, unknown mode '%s'.\n", optarg);
                    return markdup_usage();
                }

                break;
            case 'u': wmode[1] = '0'; break;
            case 1001: param.include_fails = 1; break;
            case 1002: param.no_pg = 1; break;
            case 1003: param.check_chain = 0; break;
            case 1004: regex = optarg; break;
            case 1005: regex_order = optarg; break;
            case 1006: param.barcode = optarg; break;
            case 1007: bc_name = 1; break;
            case 1008: bc_name = 1, bc_regex = optarg; break;
            case 1009: param.read_groups = 1; break;
            case 1010: param.json = 1; param.do_stats = 1; break;
            case 1011: param.dc = 1; break;
            case 1012: param.move_umi = 1; break;
            case 1013: param.umi_sep = optarg[0]; break;
            case 1014: param.two_pass = 1; break;
            case 1015: {
                    char *q;
                    param.two_pass_mem = strtol(optarg, &q, 0);
                    if (*q == 'k' || *q == 'K') param.two_pass_mem <<= 10;
                    else if (*q == 'm' || *q == 'M') param.two_pass_mem <<= 20;
                    else if (*q == 'g' || *q == 'G') param.two_pass_mem <<= 30;
                    param.two_pass = 1;
                    break;
                }
            default: if (parse_sam_global_opt(c, optarg, lopts, &ga) == 0) break;
            /* else fall-through */
            case '?': return markdup_usage();
        }
    }

    if (optind + 2 > argc)
        return markdup_usage();

    if (param.barcode && bc_name) {
        print_error("markdup", "error, cannot specify --barcode-tag and "
                        "--barcode-name (or --barcode-rgx) at same time.\n");
        return 1;
    }

    if (param.move_umi && !bc_name) {
        print_error("markdup", "error, --move-umi-to-tag requires "
                        "--barcode-name or --barcode-rgx.\n");
        return 1;
    }

    if (param.move_umi && param.barcode) {
        print_error("markdup", "error, --move-umi-to-tag cannot be used with "
                        "--barcode-tag (UMI is already in a tag).\n");
        return 1;
    }

    if (param.opt_dist < 0) param.opt_dist = 0;
    if (param.max_length < 0) param.max_length = 300;

    if (regex) {
        int result;

        // set the order the elements of the regex are assigned to.
        // x and y being coordinates, t being any other important part of the read
        // e.g. tile and lane
        // x and y order does not matter as long as it is consistent

        if ((strncmp(regex_order, "txy", 3) == 0) || (strncmp(regex_order, "tyx", 3) == 0)) {
            param.rgx_t = 1;
            param.rgx_x = 2;
            param.rgx_y = 3;
        } else if ((strncmp(regex_order, "xyt", 3) == 0) || (strncmp(regex_order, "yxt", 3) == 0)) {
            param.rgx_x = 1;
            param.rgx_y = 2;
            param.rgx_t = 3;
        } else if ((strncmp(regex_order, "xty", 3) == 0) || (strncmp(regex_order, "ytx", 3) == 0)) {
            param.rgx_x = 1;
            param.rgx_t = 2;
            param.rgx_y = 3;
        } else if ((strncmp(regex_order, "xy", 2) == 0) || (strncmp(regex_order, "yx", 2) == 0)) {
            param.rgx_x = 1;
            param.rgx_y = 2;
            param.rgx_t = 0;
        } else {
            print_error("markdup", "error,  could not recognise regex coordinate order \"%s\".\n", regex_order);
            return 1;
        }

        if ((param.rgx = malloc(sizeof(regex_t))) == NULL) {
            print_error("markdup", "error,  could not allocate memory for regex.\n");
            return 1;
        }

        if ((result = regcomp(param.rgx, regex, REG_EXTENDED))) {
            char err_msg[256];

            regerror(result, param.rgx, err_msg, 256);
            print_error("markdup", "error, regex fail \"%s\"\n", err_msg);
            free(param.rgx);
            return 1;
        }
    }

    if (bc_name) {
        int result;

        /* From Illumina UMI documentation: "The UMI sequence is located in the
           eighth colon-delimited field of the read name (QNAME)". */
        char *rgx = "[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:[^:]+:([!-?A-~]+)";

        if ((param.bc_rgx = malloc(sizeof(regex_t))) == NULL) {
            print_error("markdup", "error,  could not allocate memory for barcode regex.\n");
            return 1;
        }

        if (bc_regex) {
            rgx = bc_regex;
        }

        if ((result = regcomp(param.bc_rgx, rgx, REG_EXTENDED))) {
            char err_msg[256];

            regerror(result, param.bc_rgx, err_msg, 256);
            print_error("markdup", "error, barcode regex fail \"%s\"\n", err_msg);
            free(param.bc_rgx);
            return 1;
        }
    }

    param.in = sam_open_format(argv[optind], "r", &ga.in);

    if (!param.in) {
        print_error_errno("markdup", "error, failed to open \"%s\" for input", argv[optind]);
        return 1;
    }

    strcat(wmode, "b"); // default if unknown suffix
    sam_open_mode(wmode + strlen(wmode)-1, argv[optind + 1], NULL);
    param.out = sam_open_format(argv[optind + 1], wmode, &ga.out);

    if (!param.out) {
        print_error_errno("markdup", "error, failed to open \"%s\" for output", argv[optind + 1]);
        return 1;
    }

    if (ga.nthreads > 0)  {
        if (!(p.pool = hts_tpool_init(ga.nthreads))) {
            print_error("markdup", "error creating thread pool.\n");
            return 1;
        }

        hts_set_opt(param.in,  HTS_OPT_THREAD_POOL, &p);
        hts_set_opt(param.out, HTS_OPT_THREAD_POOL, &p);
    }

    // actual stuff happens here

    // we need temp files so fix up the name here
    if (tmpprefix.l == 0) {

        if (strcmp(argv[optind + 1], "-") != 0)
            ksprintf(&tmpprefix, "%s.", argv[optind + 1]);
        else
            kputc('.', &tmpprefix);
    }

    if (stat(tmpprefix.s, &st) == 0 && S_ISDIR(st.st_mode)) {
        if (tmpprefix.s[tmpprefix.l-1] != '/') kputc('/', &tmpprefix);
    }

    t = ((unsigned) time(NULL)) ^ ((unsigned) clock());
    ksprintf(&tmpprefix, "samtools.%d.%u.tmp", (int) getpid(), t % 10000);
    param.prefix = tmpprefix.s;

    param.arg_list = stringify_argv(argc + 1, argv - 1);
    param.write_index = ga.write_index;
    param.out_fn = argv[optind + 1];

    ret = bam_mark_duplicates(&param);

    sam_close(param.in);

    if (sam_close(param.out) < 0) {
        print_error("markdup", "error closing output file.\n");
        ret = 1;
    }

    if (p.pool) hts_tpool_destroy(p.pool);

    if (param.rgx) {
        regfree(param.rgx);
        free(param.rgx);
    }

    if (param.bc_rgx) {
        regfree(param.bc_rgx);
        free(param.bc_rgx);
    }

    free(param.arg_list);
    free(tmpprefix.s);
    sam_global_args_free(&ga);

    return ret;
}
