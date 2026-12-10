/*
Copyright 2011 Google Inc. All Rights Reserved.

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

Unless required by applicable law or agreed to in writing, software
distributed under the License is distributed on an "AS IS" BASIS,
WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
See the License for the specific language governing permissions and
limitations under the License.

Author: lode.vandevenne@gmail.com (Lode Vandevenne)
Author: jyrki.alakuijala@gmail.com (Jyrki Alakuijala)
*/

#ifndef ZOPFLI_ZOPFLI_H_
#define ZOPFLI_ZOPFLI_H_

#include <stddef.h>
#include <stdlib.h> /* for size_t */

#ifdef __cplusplus
extern "C" {
#endif

/*
Runs body(arg, i) once for every i in [0, n), possibly concurrently, and
returns when all of them are done.
*/
typedef void (*ZopfliParallelFor)(void* ctx, size_t n,
                                  void (*body)(void* arg, size_t i), void* arg);

/*
Defined by this zopfli, whose ZopfliOptions has parallel_for and stop_requested.
*/
#define ZOPFLI_PARALLEL_FOR 1

/*
Fills the longest match cache of the master block [instart, inend) of in:
for every position pos with pos + 258 <= inend, what ZopfliFindLongestMatch
(limit 258, with sublen) would store there with the hash running from
max(instart - 32768, 0) up to inend: length[pos - instart],
dist[pos - instart] and the 16 (length - 3, dist low, dist high) entries at
sublen[(pos - instart) * 48]. Leaves the other positions alone. Returns 0,
changing nothing, to leave the block to zopfli's own searches.
*/
typedef int (*ZopfliFillCache)(void* ctx, const unsigned char* in,
                               size_t instart, size_t inend,
                               unsigned short* length, unsigned short* dist,
                               unsigned char* sublen);

/*
Defined by this zopfli, whose ZopfliOptions has fill_cache.
*/
#define ZOPFLI_FILL_CACHE 1

/*
Options used throughout the program.
*/
typedef struct ZopfliOptions {
  /* Whether to print output */
  int verbose;

  /* Whether to print more detailed output */
  int verbose_more;

  /*
  Maximum amount of times to rerun forward and backward pass to optimize LZ77
  compression cost. Good values: 10, 15 for small files, 5 for files over
  several MB in size or it will be too slow.
  */
  int numiterations;

  /*
  If true, splits the data in multiple deflate blocks with optimal choice
  for the block boundaries. Block splitting gives better compression. Default:
  true (1).
  */
  int blocksplitting;

  /*
  No longer used, left for compatibility.
  */
  int blocksplittinglast;

  /*
  Maximum amount of blocks to split into (0 for unlimited, but this can give
  extreme results that hurt compression on some files). Default value: 15.
  */
  int blocksplittingmax;

  /*
  If set, ZopfliDeflate optimizes up to parallel_width master blocks at once
  through it (all of them if parallel_width is 0) and writes them in order, so
  the output is the same as without it. Default: NULL.
  */
  ZopfliParallelFor parallel_for;
  void* parallel_ctx;
  size_t parallel_width;

  /*
  If set, ZopfliDeflate asks it before each master block whether to stop;
  once it returns nonzero, what was written is incomplete and must be
  discarded. Default: NULL.
  */
  int (*stop_requested)(void* ctx);
  void* stop_ctx;

  /*
  If set, each master block's longest match cache is filled through it before
  the block splitter runs, instead of search by search; the output is the
  same. Default: NULL.
  */
  ZopfliFillCache fill_cache;
  void* fill_ctx;
} ZopfliOptions;

/* Initializes options with default values. */
void ZopfliInitOptions(ZopfliOptions* options);

/* Output format */
typedef enum {
  ZOPFLI_FORMAT_GZIP,
  ZOPFLI_FORMAT_ZLIB,
  ZOPFLI_FORMAT_DEFLATE
} ZopfliFormat;

/*
Compresses according to the given output format and appends the result to the
output.

options: global program options
output_type: the output format to use
out: pointer to the dynamic output array to which the result is appended. Must
  be freed after use
outsize: pointer to the dynamic output array size
*/
void ZopfliCompress(const ZopfliOptions* options, ZopfliFormat output_type,
                    const unsigned char* in, size_t insize,
                    unsigned char** out, size_t* outsize);

#ifdef __cplusplus
}  // extern "C"
#endif

#endif  /* ZOPFLI_ZOPFLI_H_ */
