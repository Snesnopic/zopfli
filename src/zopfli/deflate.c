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

#include "deflate.h"

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _MSC_VER
#include <intrin.h>
#endif

#include "blocksplitter.h"
#include "squeeze.h"
#include "symbols.h"
#include "tree.h"

/*
bp = bitpointer, always in range [0, 7].
The outsize is number of necessary bytes to encode the bits.
Given the value of bp and the amount of bytes, the amount of bits represented
is not simply bytesize * 8 + bp because even representing one bit requires a
whole byte. It is: (bp == 0) ? (bytesize * 8) : ((bytesize - 1) * 8 + bp)
*/
static void AddBit(int bit,
                   unsigned char* bp, unsigned char** out, size_t* outsize) {
  if (*bp == 0) ZOPFLI_APPEND_DATA(0, out, outsize);
  (*out)[*outsize - 1] |= bit << *bp;
  *bp = (*bp + 1) & 7;
}

static void AddBits(unsigned symbol, unsigned length,
                    unsigned char* bp, unsigned char** out, size_t* outsize) {
  /* TODO(lode): make more efficient (add more bits at once). */
  unsigned i;
  for (i = 0; i < length; i++) {
    unsigned bit = (symbol >> i) & 1;
    if (*bp == 0) ZOPFLI_APPEND_DATA(0, out, outsize);
    (*out)[*outsize - 1] |= bit << *bp;
    *bp = (*bp + 1) & 7;
  }
}

/*
Adds bits, like AddBits, but the order is inverted. The deflate specification
uses both orders in one standard.
*/
static void AddHuffmanBits(unsigned symbol, unsigned length,
                           unsigned char* bp, unsigned char** out,
                           size_t* outsize) {
  /* TODO(lode): make more efficient (add more bits at once). */
  unsigned i;
  for (i = 0; i < length; i++) {
    unsigned bit = (symbol >> (length - i - 1)) & 1;
    if (*bp == 0) ZOPFLI_APPEND_DATA(0, out, outsize);
    (*out)[*outsize - 1] |= bit << *bp;
    *bp = (*bp + 1) & 7;
  }
}

/*
Ensures there are at least 2 distance codes to support buggy decoders.
Zlib 1.2.1 and below have a bug where it fails if there isn't at least 1
distance code (with length > 0), even though it's valid according to the
deflate spec to have 0 distance codes. On top of that, some mobile phones
require at least two distance codes. To support these decoders too (but
potentially at the cost of a few bytes), add dummy code lengths of 1.
References to this bug can be found in the changelog of
Zlib 1.2.2 and here: http://www.jonof.id.au/forum/index.php?topic=515.0.

d_lengths: the 32 lengths of the distance codes.
*/
static void PatchDistanceCodesForBuggyDecoders(unsigned* d_lengths) {
  int num_dist_codes = 0; /* Amount of non-zero distance codes */
  int i;
  for (i = 0; i < 30 /* Ignore the two unused codes from the spec */; i++) {
    if (d_lengths[i]) num_dist_codes++;
    if (num_dist_codes >= 2) return; /* Two or more codes is fine. */
  }

  if (num_dist_codes == 0) {
    d_lengths[0] = d_lengths[1] = 1;
  } else if (num_dist_codes == 1) {
    d_lengths[d_lengths[0] ? 1 : 0] = 1;
  }
}

/*
Encodes the Huffman tree and returns how many bits its encoding takes. If out
is a null pointer, only returns the size and runs faster.
*/
static size_t EncodeTree(const unsigned* ll_lengths,
                         const unsigned* d_lengths,
                         int use_16, int use_17, int use_18,
                         unsigned char* bp,
                         unsigned char** out, size_t* outsize) {
  unsigned lld_total;  /* Total amount of literal, length, distance codes. */
  /* Runlength encoded version of lengths of litlen and dist trees. */
  unsigned* rle = 0;
  unsigned* rle_bits = 0;  /* Extra bits for rle values 16, 17 and 18. */
  size_t rle_size = 0;  /* Size of rle array. */
  size_t rle_bits_size = 0;  /* Should have same value as rle_size. */
  unsigned hlit = 29;  /* 286 - 257 */
  unsigned hdist = 29;  /* 32 - 1, but gzip does not like hdist > 29.*/
  unsigned hclen;
  unsigned hlit2;
  size_t i, j;
  size_t clcounts[19];
  unsigned clcl[19];  /* Code length code lengths. */
  unsigned clsymbols[19];
  /* The order in which code length code lengths are encoded as per deflate. */
  static const unsigned order[19] = {
    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15
  };
  int size_only = !out;
  size_t result_size = 0;

  for(i = 0; i < 19; i++) clcounts[i] = 0;

  /* Trim zeros. */
  while (hlit > 0 && ll_lengths[257 + hlit - 1] == 0) hlit--;
  while (hdist > 0 && d_lengths[1 + hdist - 1] == 0) hdist--;
  hlit2 = hlit + 257;

  lld_total = hlit2 + hdist + 1;

  for (i = 0; i < lld_total; i++) {
    /* This is an encoding of a huffman tree, so now the length is a symbol */
    unsigned char symbol = i < hlit2 ? ll_lengths[i] : d_lengths[i - hlit2];
    unsigned count = 1;
    if(use_16 || (symbol == 0 && (use_17 || use_18))) {
      for (j = i + 1; j < lld_total && symbol ==
          (j < hlit2 ? ll_lengths[j] : d_lengths[j - hlit2]); j++) {
        count++;
      }
    }
    i += count - 1;

    /* Repetitions of zeroes */
    if (symbol == 0 && count >= 3) {
      if (use_18) {
        while (count >= 11) {
          unsigned count2 = count > 138 ? 138 : count;
          if (!size_only) {
            ZOPFLI_APPEND_DATA(18, &rle, &rle_size);
            ZOPFLI_APPEND_DATA(count2 - 11, &rle_bits, &rle_bits_size);
          }
          clcounts[18]++;
          count -= count2;
        }
      }
      if (use_17) {
        while (count >= 3) {
          unsigned count2 = count > 10 ? 10 : count;
          if (!size_only) {
            ZOPFLI_APPEND_DATA(17, &rle, &rle_size);
            ZOPFLI_APPEND_DATA(count2 - 3, &rle_bits, &rle_bits_size);
          }
          clcounts[17]++;
          count -= count2;
        }
      }
    }

    /* Repetitions of any symbol */
    if (use_16 && count >= 4) {
      count--;  /* Since the first one is hardcoded. */
      clcounts[symbol]++;
      if (!size_only) {
        ZOPFLI_APPEND_DATA(symbol, &rle, &rle_size);
        ZOPFLI_APPEND_DATA(0, &rle_bits, &rle_bits_size);
      }
      while (count >= 3) {
        unsigned count2 = count > 6 ? 6 : count;
        if (!size_only) {
          ZOPFLI_APPEND_DATA(16, &rle, &rle_size);
          ZOPFLI_APPEND_DATA(count2 - 3, &rle_bits, &rle_bits_size);
        }
        clcounts[16]++;
        count -= count2;
      }
    }

    /* No or insufficient repetition */
    clcounts[symbol] += count;
    while (count > 0) {
      if (!size_only) {
        ZOPFLI_APPEND_DATA(symbol, &rle, &rle_size);
        ZOPFLI_APPEND_DATA(0, &rle_bits, &rle_bits_size);
      }
      count--;
    }
  }

  ZopfliCalculateBitLengths(clcounts, 19, 7, clcl);
  if (!size_only) ZopfliLengthsToSymbols(clcl, 19, 7, clsymbols);

  hclen = 15;
  /* Trim zeros. */
  while (hclen > 0 && clcounts[order[hclen + 4 - 1]] == 0) hclen--;

  if (!size_only) {
    AddBits(hlit, 5, bp, out, outsize);
    AddBits(hdist, 5, bp, out, outsize);
    AddBits(hclen, 4, bp, out, outsize);

    for (i = 0; i < hclen + 4; i++) {
      AddBits(clcl[order[i]], 3, bp, out, outsize);
    }

    for (i = 0; i < rle_size; i++) {
      unsigned symbol = clsymbols[rle[i]];
      AddHuffmanBits(symbol, clcl[rle[i]], bp, out, outsize);
      /* Extra bits. */
      if (rle[i] == 16) AddBits(rle_bits[i], 2, bp, out, outsize);
      else if (rle[i] == 17) AddBits(rle_bits[i], 3, bp, out, outsize);
      else if (rle[i] == 18) AddBits(rle_bits[i], 7, bp, out, outsize);
    }
  }

  result_size += 14;  /* hlit, hdist, hclen bits */
  result_size += (hclen + 4) * 3;  /* clcl bits */
  for(i = 0; i < 19; i++) {
    result_size += clcl[i] * clcounts[i];
  }
  /* Extra bits. */
  result_size += clcounts[16] * 2;
  result_size += clcounts[17] * 3;
  result_size += clcounts[18] * 7;

  /* Note: in case of "size_only" these are null pointers so no effect. */
  free(rle);
  free(rle_bits);

  return result_size;
}

/* Longest list of code lengths a tree holds. */
#define ZOPFLI_TREE_MAX (ZOPFLI_NUM_LL + ZOPFLI_NUM_D)

/* A tree's code lengths as code length symbols with their extra bits. */
typedef struct TreeRle {
  unsigned char symbols[ZOPFLI_TREE_MAX];
  unsigned char extra[ZOPFLI_TREE_MAX];
  size_t size;
} TreeRle;

/* Size in bits of the tree written as rle, and its code length code. */
static size_t TreeRleSize(const TreeRle* rle, unsigned* clcl, unsigned* hclen) {
  static const unsigned order[19] = {
    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15
  };
  size_t clcounts[19] = {0};
  size_t i, size;
  for (i = 0; i < rle->size; i++) clcounts[rle->symbols[i]]++;
  ZopfliCalculateBitLengths(clcounts, 19, 7, clcl);
  *hclen = 15;
  while (*hclen > 0 && clcounts[order[*hclen + 4 - 1]] == 0) (*hclen)--;
  size = 14 + (*hclen + 4) * 3;
  for (i = 0; i < 19; i++) size += clcl[i] * clcounts[i];
  return size + clcounts[16] * 2 + clcounts[17] * 3 + clcounts[18] * 7;
}

/* The cheapest way to write the lengths when each symbol costs cost bits. */
static void CheapestTreeRle(const unsigned char* lengths, size_t n,
                            const unsigned* cost, TreeRle* rle) {
  unsigned best[ZOPFLI_TREE_MAX + 1];
  unsigned char symbol[ZOPFLI_TREE_MAX + 1];
  unsigned char step[ZOPFLI_TREE_MAX + 1];
  size_t run = 0, i, k;
  best[n] = 0;
  for (i = n; i-- > 0;) {
    run = i + 1 < n && lengths[i + 1] == lengths[i] ? run + 1 : 1;
    best[i] = cost[lengths[i]] + best[i + 1];
    symbol[i] = lengths[i];
    step[i] = 1;
    if (lengths[i] == 0) {
      for (k = 3; k <= run && k <= 138; k++) {
        unsigned c = best[i + k] + (k < 11 ? cost[17] + 3 : cost[18] + 7);
        if (c < best[i]) {
          best[i] = c;
          symbol[i] = k < 11 ? 17 : 18;
          step[i] = (unsigned char)k;
        }
      }
    }
    if (i > 0 && lengths[i - 1] == lengths[i]) {
      for (k = 3; k <= run && k <= 6; k++) {
        unsigned c = best[i + k] + cost[16] + 2;
        if (c < best[i]) {
          best[i] = c;
          symbol[i] = 16;
          step[i] = (unsigned char)k;
        }
      }
    }
  }
  rle->size = 0;
  for (i = 0; i < n; i += step[i]) {
    rle->symbols[rle->size] = symbol[i];
    rle->extra[rle->size++] = symbol[i] < 16 ? 0 :
        (unsigned char)(step[i] - (symbol[i] == 18 ? 11 : 3));
  }
}

/*
Alternates between the cheapest way to write the lengths under a code length
code and the best code for it, from a few starting codes. Returns the size.
*/
static size_t SmallestTreeRle(const unsigned* ll_lengths,
                              const unsigned* d_lengths,
                              unsigned* hlit, unsigned* hdist, TreeRle* best) {
  /* Costs of 16, 17 and 18 to start from; the other symbols cost 4. */
  static const unsigned char starts[5][3] = {
    {4, 4, 4}, {3, 4, 4}, {5, 5, 3}, {2, 3, 5}, {9, 9, 9}
  };
  unsigned char lengths[ZOPFLI_TREE_MAX];
  size_t n, i, s, bestsize = 0;
  *hlit = 29;
  *hdist = 29;
  while (*hlit > 0 && ll_lengths[257 + *hlit - 1] == 0) (*hlit)--;
  while (*hdist > 0 && d_lengths[1 + *hdist - 1] == 0) (*hdist)--;
  n = *hlit + 257;
  for (i = 0; i < n; i++) lengths[i] = (unsigned char)ll_lengths[i];
  for (i = 0; i < *hdist + 1; i++) lengths[n + i] = (unsigned char)d_lengths[i];
  n += *hdist + 1;

  for (s = 0; s < 5; s++) {
    unsigned cost[19], clcl[19], hclen;
    size_t last = 0;
    for (i = 0; i < 16; i++) cost[i] = 4;
    for (i = 16; i < 19; i++) cost[i] = starts[s][i - 16];
    for (;;) {
      TreeRle rle;
      size_t size;
      CheapestTreeRle(lengths, n, cost, &rle);
      size = TreeRleSize(&rle, clcl, &hclen);
      if (last != 0 && size >= last) break;
      last = size;
      if (bestsize == 0 || size < bestsize) {
        bestsize = size;
        *best = rle;
      }
      for (i = 0; i < 19; i++) cost[i] = clcl[i] ? clcl[i] : 7;
    }
  }
  return bestsize;
}

static void WriteTreeRle(unsigned hlit, unsigned hdist, const TreeRle* rle,
                         unsigned char* bp,
                         unsigned char** out, size_t* outsize) {
  static const unsigned order[19] = {
    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15
  };
  unsigned clcl[19], clsymbols[19], hclen;
  size_t i;
  TreeRleSize(rle, clcl, &hclen);
  ZopfliLengthsToSymbols(clcl, 19, 7, clsymbols);
  AddBits(hlit, 5, bp, out, outsize);
  AddBits(hdist, 5, bp, out, outsize);
  AddBits(hclen, 4, bp, out, outsize);
  for (i = 0; i < hclen + 4; i++) AddBits(clcl[order[i]], 3, bp, out, outsize);
  for (i = 0; i < rle->size; i++) {
    unsigned symbol = rle->symbols[i];
    AddHuffmanBits(clsymbols[symbol], clcl[symbol], bp, out, outsize);
    if (symbol == 16) AddBits(rle->extra[i], 2, bp, out, outsize);
    else if (symbol == 17) AddBits(rle->extra[i], 3, bp, out, outsize);
    else if (symbol == 18) AddBits(rle->extra[i], 7, bp, out, outsize);
  }
}

static void AddDynamicTree(const unsigned* ll_lengths,
                           const unsigned* d_lengths,
                           unsigned char* bp,
                           unsigned char** out, size_t* outsize) {
  int i;
  int best = 0;
  size_t bestsize = 0;
  unsigned hlit, hdist;
  TreeRle rle;

  for(i = 0; i < 8; i++) {
    size_t size = EncodeTree(ll_lengths, d_lengths,
                             i & 1, i & 2, i & 4,
                             0, 0, 0);
    if (bestsize == 0 || size < bestsize) {
      bestsize = size;
      best = i;
    }
  }

  if (SmallestTreeRle(ll_lengths, d_lengths, &hlit, &hdist, &rle) < bestsize) {
    WriteTreeRle(hlit, hdist, &rle, bp, out, outsize);
    return;
  }

  EncodeTree(ll_lengths, d_lengths,
             best & 1, best & 2, best & 4,
             bp, out, outsize);
}

/*
Gives the exact size of the tree, in bits, as it will be encoded in DEFLATE.
*/
/*
The smallest of EncodeTree's sizes over the 8 combinations of use_16, use_17
and use_18, computed from the runs of equal code lengths: EncodeTree takes a
whole run at once when it may repeat it, and one length at a time otherwise.
*/
static size_t SmallestTreeSize(const unsigned* ll_lengths,
                               const unsigned* d_lengths) {
  unsigned char runsymbol[ZOPFLI_NUM_LL + ZOPFLI_NUM_D];
  unsigned short runlength[ZOPFLI_NUM_LL + ZOPFLI_NUM_D];
  static const unsigned order[19] = {
    16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15
  };
  unsigned hlit = 29, hdist = 29, hlit2, lld_total;
  size_t numruns = 0, i, r, best = 0;
  int combo;

  while (hlit > 0 && ll_lengths[257 + hlit - 1] == 0) hlit--;
  while (hdist > 0 && d_lengths[1 + hdist - 1] == 0) hdist--;
  hlit2 = hlit + 257;
  lld_total = hlit2 + hdist + 1;
  for (i = 0; i < lld_total; i++) {
    unsigned char symbol = i < hlit2 ? ll_lengths[i] : d_lengths[i - hlit2];
    if (numruns > 0 && runsymbol[numruns - 1] == symbol) {
      runlength[numruns - 1]++;
    } else {
      runsymbol[numruns] = symbol;
      runlength[numruns] = 1;
      numruns++;
    }
  }

  for (combo = 0; combo < 8; combo++) {
    int use_16 = combo & 1, use_17 = combo & 2, use_18 = combo & 4;
    size_t clcounts[19] = {0};
    unsigned clcl[19];
    unsigned hclen = 15;
    size_t size = 14;
    for (r = 0; r < numruns; r++) {
      unsigned symbol = runsymbol[r];
      unsigned count = runlength[r];
      if (!(use_16 || (symbol == 0 && (use_17 || use_18)))) {
        clcounts[symbol] += count;
        continue;
      }
      if (symbol == 0 && count >= 3) {
        if (use_18) {
          while (count >= 11) {
            unsigned count2 = count > 138 ? 138 : count;
            clcounts[18]++;
            count -= count2;
          }
        }
        if (use_17) {
          while (count >= 3) {
            unsigned count2 = count > 10 ? 10 : count;
            clcounts[17]++;
            count -= count2;
          }
        }
      }
      if (use_16 && count >= 4) {
        count--;
        clcounts[symbol]++;
        while (count >= 3) {
          unsigned count2 = count > 6 ? 6 : count;
          clcounts[16]++;
          count -= count2;
        }
      }
      clcounts[symbol] += count;
    }
    ZopfliCalculateBitLengths(clcounts, 19, 7, clcl);
    while (hclen > 0 && clcounts[order[hclen + 4 - 1]] == 0) hclen--;
    size += (hclen + 4) * 3;
    for (i = 0; i < 19; i++) size += clcl[i] * clcounts[i];
    size += clcounts[16] * 2 + clcounts[17] * 3 + clcounts[18] * 7;
    if (best == 0 || size < best) best = size;
  }
  return best;
}

/* Code lengths of a tree, and the size of their smallest encoding. */
typedef struct TreeSizeEntry {
  unsigned char lengths[ZOPFLI_NUM_LL + ZOPFLI_NUM_D];
  size_t size;  /* 0 for an empty entry. */
} TreeSizeEntry;

static size_t CalculateTreeSize(const unsigned* ll_lengths,
                                const unsigned* d_lengths) {
  static ZOPFLI_THREAD_LOCAL TreeSizeEntry cache[ZOPFLI_TREE_CACHE_SIZE];
  unsigned char lengths[ZOPFLI_NUM_LL + ZOPFLI_NUM_D];
  unsigned long long hash = 14695981039346656037ULL;
  TreeSizeEntry* entry;
  size_t result = 0;
  int i;

  /* Lengths fit in a byte, being at most 15. */
  for (i = 0; i < ZOPFLI_NUM_LL; i++) lengths[i] = (unsigned char)ll_lengths[i];
  for (i = 0; i < ZOPFLI_NUM_D; i++) {
    lengths[ZOPFLI_NUM_LL + i] = (unsigned char)d_lengths[i];
  }
  for (i = 0; i < ZOPFLI_NUM_LL + ZOPFLI_NUM_D; i++) {
    hash = (hash ^ lengths[i]) * 1099511628211ULL;
  }
  entry = &cache[(hash ^ (hash >> 32)) % ZOPFLI_TREE_CACHE_SIZE];
  if (entry->size != 0 &&
      memcmp(entry->lengths, lengths, sizeof(lengths)) == 0) {
    return entry->size;
  }

  result = SmallestTreeSize(ll_lengths, d_lengths);

  memcpy(entry->lengths, lengths, sizeof(lengths));
  entry->size = result;
  return result;
}

/*
Adds all lit/len and dist codes from the lists as huffman symbols. Does not add
end code 256. expected_data_size is the uncompressed block size, used for
assert, but you can set it to 0 to not do the assertion.
*/
static void AddLZ77Data(const ZopfliLZ77Store* lz77,
                        size_t lstart, size_t lend,
                        size_t expected_data_size,
                        const unsigned* ll_symbols, const unsigned* ll_lengths,
                        const unsigned* d_symbols, const unsigned* d_lengths,
                        unsigned char* bp,
                        unsigned char** out, size_t* outsize) {
  size_t testlength = 0;
  size_t i;

  for (i = lstart; i < lend; i++) {
    unsigned dist = lz77->dists[i];
    unsigned litlen = lz77->litlens[i];
    if (dist == 0) {
      assert(litlen < 256);
      assert(ll_lengths[litlen] > 0);
      AddHuffmanBits(ll_symbols[litlen], ll_lengths[litlen], bp, out, outsize);
      testlength++;
    } else {
      unsigned lls = ZopfliGetLengthSymbol(litlen);
      unsigned ds = ZopfliGetDistSymbol(dist);
      assert(litlen >= 3 && litlen <= 288);
      assert(ll_lengths[lls] > 0);
      assert(d_lengths[ds] > 0);
      AddHuffmanBits(ll_symbols[lls], ll_lengths[lls], bp, out, outsize);
      AddBits(ZopfliGetLengthExtraBitsValue(litlen),
              ZopfliGetLengthExtraBits(litlen),
              bp, out, outsize);
      AddHuffmanBits(d_symbols[ds], d_lengths[ds], bp, out, outsize);
      AddBits(ZopfliGetDistExtraBitsValue(dist),
              ZopfliGetDistExtraBits(dist),
              bp, out, outsize);
      testlength += litlen;
    }
  }
  assert(expected_data_size == 0 || testlength == expected_data_size);
}

static void GetFixedTree(unsigned* ll_lengths, unsigned* d_lengths) {
  size_t i;
  for (i = 0; i < 144; i++) ll_lengths[i] = 8;
  for (i = 144; i < 256; i++) ll_lengths[i] = 9;
  for (i = 256; i < 280; i++) ll_lengths[i] = 7;
  for (i = 280; i < 288; i++) ll_lengths[i] = 8;
  for (i = 0; i < 32; i++) d_lengths[i] = 5;
}

/*
Same as CalculateBlockSymbolSize, but for block size smaller than histogram
size.
*/
static size_t CalculateBlockSymbolSizeSmall(const unsigned* ll_lengths,
                                            const unsigned* d_lengths,
                                            const ZopfliLZ77Store* lz77,
                                            size_t lstart, size_t lend) {
  size_t result = 0;
  size_t i;
  for (i = lstart; i < lend; i++) {
    assert(i < lz77->size);
    assert(lz77->litlens[i] < 259);
    if (lz77->dists[i] == 0) {
      result += ll_lengths[lz77->litlens[i]];
    } else {
      int ll_symbol = ZopfliGetLengthSymbol(lz77->litlens[i]);
      int d_symbol = ZopfliGetDistSymbol(lz77->dists[i]);
      result += ll_lengths[ll_symbol];
      result += d_lengths[d_symbol];
      result += ZopfliGetLengthSymbolExtraBits(ll_symbol);
      result += ZopfliGetDistSymbolExtraBits(d_symbol);
    }
  }
  result += ll_lengths[256]; /*end symbol*/
  return result;
}

/*
Same as CalculateBlockSymbolSize, but with the histogram provided by the caller.
*/
static size_t CalculateBlockSymbolSizeGivenCounts(const size_t* ll_counts,
                                                  const size_t* d_counts,
                                                  const unsigned* ll_lengths,
                                                  const unsigned* d_lengths,
                                                  const ZopfliLZ77Store* lz77,
                                                  size_t lstart, size_t lend) {
  size_t result = 0;
  size_t i;
  /* Both ways sum the same integers; the counts are cheaper from about 128
  symbols on. */
  if (lstart + 128 > lend) {
    return CalculateBlockSymbolSizeSmall(
        ll_lengths, d_lengths, lz77, lstart, lend);
  } else {
    for (i = 0; i < 256; i++) {
      result += ll_lengths[i] * ll_counts[i];
    }
    for (i = 257; i < 286; i++) {
      result += ll_lengths[i] * ll_counts[i];
      result += ZopfliGetLengthSymbolExtraBits(i) * ll_counts[i];
    }
    for (i = 0; i < 30; i++) {
      result += d_lengths[i] * d_counts[i];
      result += ZopfliGetDistSymbolExtraBits(i) * d_counts[i];
    }
    result += ll_lengths[256]; /*end symbol*/
    return result;
  }
}

/*
Calculates size of the part after the header and tree of an LZ77 block, in bits.
*/
static size_t CalculateBlockSymbolSize(const unsigned* ll_lengths,
                                       const unsigned* d_lengths,
                                       const ZopfliLZ77Store* lz77,
                                       size_t lstart, size_t lend) {
  if (lstart + ZOPFLI_NUM_LL * 3 > lend) {
    return CalculateBlockSymbolSizeSmall(
        ll_lengths, d_lengths, lz77, lstart, lend);
  } else {
    size_t ll_counts[ZOPFLI_NUM_LL];
    size_t d_counts[ZOPFLI_NUM_D];
    ZopfliLZ77GetHistogram(lz77, lstart, lend, ll_counts, d_counts);
    return CalculateBlockSymbolSizeGivenCounts(
        ll_counts, d_counts, ll_lengths, d_lengths, lz77, lstart, lend);
  }
}

static size_t AbsDiff(size_t x, size_t y) {
  if (x > y)
    return x - y;
  else
    return y - x;
}

/*
Changes the population counts in a way that the consequent Huffman tree
compression, especially its rle-part, will be more likely to compress this data
more efficiently. length contains the size of the histogram.
*/
void OptimizeHuffmanForRle(int length, size_t* counts) {
  int i, k, stride;
  size_t symbol, sum, limit;
  int stack_good_for_rle[ZOPFLI_NUM_LL];
  int* good_for_rle;

  /* 1) We don't want to touch the trailing zeros. We may break the
  rules of the format by adding more data in the distance codes. */
  for (; length >= 0; --length) {
    if (length == 0) {
      return;
    }
    if (counts[length - 1] != 0) {
      /* Now counts[0..length - 1] does not have trailing zeros. */
      break;
    }
  }
  /* 2) Let's mark all population counts that already can be encoded
  with an rle code.*/
  good_for_rle = length <= ZOPFLI_NUM_LL
      ? stack_good_for_rle : (int*)malloc((unsigned)length * sizeof(int));
  for (i = 0; i < length; ++i) good_for_rle[i] = 0;

  /* Let's not spoil any of the existing good rle codes.
  Mark any seq of 0's that is longer than 5 as a good_for_rle.
  Mark any seq of non-0's that is longer than 7 as a good_for_rle.*/
  symbol = counts[0];
  stride = 0;
  for (i = 0; i < length + 1; ++i) {
    if (i == length || counts[i] != symbol) {
      if ((symbol == 0 && stride >= 5) || (symbol != 0 && stride >= 7)) {
        for (k = 0; k < stride; ++k) {
          good_for_rle[i - k - 1] = 1;
        }
      }
      stride = 1;
      if (i != length) {
        symbol = counts[i];
      }
    } else {
      ++stride;
    }
  }

  /* 3) Let's replace those population counts that lead to more rle codes. */
  stride = 0;
  limit = counts[0];
  sum = 0;
  for (i = 0; i < length + 1; ++i) {
    if (i == length || good_for_rle[i]
        /* Heuristic for selecting the stride ranges to collapse. */
        || AbsDiff(counts[i], limit) >= 4) {
      if (stride >= 4 || (stride >= 3 && sum == 0)) {
        /* The stride must end, collapse what we have, if we have enough (4). */
        int count = (sum + stride / 2) / stride;
        if (count < 1) count = 1;
        if (sum == 0) {
          /* Don't make an all zeros stride to be upgraded to ones. */
          count = 0;
        }
        for (k = 0; k < stride; ++k) {
          /* We don't want to change value at counts[i],
          that is already belonging to the next stride. Thus - 1. */
          counts[i - k - 1] = count;
        }
      }
      stride = 0;
      sum = 0;
      if (i < length - 3) {
        /* All interesting strides have a count of at least 4,
        at least when non-zeros. */
        limit = (counts[i] + counts[i + 1] +
                 counts[i + 2] + counts[i + 3] + 2) / 4;
      } else if (i < length) {
        limit = counts[i];
      } else {
        limit = 0;
      }
    }
    ++stride;
    if (i != length) {
      sum += counts[i];
    }
  }

  if (good_for_rle != stack_good_for_rle) free(good_for_rle);
}

/*
Tries out OptimizeHuffmanForRle for this block, if the result is smaller,
uses it, otherwise keeps the original. Returns size of encoded tree and data in
bits, not including the 3-bit block header.
*/
static double TryOptimizeHuffmanForRle(
    const ZopfliLZ77Store* lz77, size_t lstart, size_t lend,
    const size_t* ll_counts, const size_t* d_counts,
    unsigned* ll_lengths, unsigned* d_lengths) {
  size_t ll_counts2[ZOPFLI_NUM_LL];
  size_t d_counts2[ZOPFLI_NUM_D];
  unsigned ll_lengths2[ZOPFLI_NUM_LL];
  unsigned d_lengths2[ZOPFLI_NUM_D];
  double treesize;
  double datasize;
  double treesize2;
  double datasize2;

  treesize = CalculateTreeSize(ll_lengths, d_lengths);
  datasize = CalculateBlockSymbolSizeGivenCounts(ll_counts, d_counts,
      ll_lengths, d_lengths, lz77, lstart, lend);

  memcpy(ll_counts2, ll_counts, sizeof(ll_counts2));
  memcpy(d_counts2, d_counts, sizeof(d_counts2));
  OptimizeHuffmanForRle(ZOPFLI_NUM_LL, ll_counts2);
  OptimizeHuffmanForRle(ZOPFLI_NUM_D, d_counts2);
  ZopfliCalculateBitLengths(ll_counts2, ZOPFLI_NUM_LL, 15, ll_lengths2);
  ZopfliCalculateBitLengths(d_counts2, ZOPFLI_NUM_D, 15, d_lengths2);
  PatchDistanceCodesForBuggyDecoders(d_lengths2);

  treesize2 = CalculateTreeSize(ll_lengths2, d_lengths2);
  datasize2 = CalculateBlockSymbolSizeGivenCounts(ll_counts, d_counts,
      ll_lengths2, d_lengths2, lz77, lstart, lend);

  if (treesize2 + datasize2 < treesize + datasize) {
    memcpy(ll_lengths, ll_lengths2, sizeof(ll_lengths2));
    memcpy(d_lengths, d_lengths2, sizeof(d_lengths2));
    return treesize2 + datasize2;
  }
  return treesize + datasize;
}

/*
Calculates the bit lengths for the symbols for dynamic blocks. Chooses bit
lengths that give the smallest size of tree encoding + encoding of all the
symbols to have smallest output size. This are not necessarily the ideal Huffman
bit lengths. Returns size of encoded tree and data in bits, not including the
3-bit block header.
*/
static double GetDynamicLengths(const ZopfliLZ77Store* lz77,
                                size_t lstart, size_t lend,
                                unsigned* ll_lengths, unsigned* d_lengths) {
  size_t ll_counts[ZOPFLI_NUM_LL];
  size_t d_counts[ZOPFLI_NUM_D];

  ZopfliLZ77GetHistogram(lz77, lstart, lend, ll_counts, d_counts);
  ll_counts[256] = 1;  /* End symbol. */
  ZopfliCalculateBitLengths(ll_counts, ZOPFLI_NUM_LL, 15, ll_lengths);
  ZopfliCalculateBitLengths(d_counts, ZOPFLI_NUM_D, 15, d_lengths);
  PatchDistanceCodesForBuggyDecoders(d_lengths);
  return TryOptimizeHuffmanForRle(
      lz77, lstart, lend, ll_counts, d_counts, ll_lengths, d_lengths);
}

double ZopfliCalculateBlockSize(const ZopfliLZ77Store* lz77,
                                size_t lstart, size_t lend, int btype) {
  unsigned ll_lengths[ZOPFLI_NUM_LL];
  unsigned d_lengths[ZOPFLI_NUM_D];

  double result = 3; /* bfinal and btype bits */

  if (btype == 0) {
    size_t length = ZopfliLZ77GetByteRange(lz77, lstart, lend);
    size_t rem = length % 65535;
    size_t blocks = length / 65535 + (rem ? 1 : 0);
    /* An uncompressed block must actually be split into multiple blocks if it's
       larger than 65535 bytes long. Eeach block header is 5 bytes: 3 bits,
       padding, LEN and NLEN (potential less padding for first one ignored). */
    return blocks * 5 * 8 + length * 8;
  } if (btype == 1) {
    GetFixedTree(ll_lengths, d_lengths);
    result += CalculateBlockSymbolSize(
        ll_lengths, d_lengths, lz77, lstart, lend);
  } else {
    result += GetDynamicLengths(lz77, lstart, lend, ll_lengths, d_lengths);
  }

  return result;
}

double ZopfliCalculateBlockSizeAutoType(const ZopfliLZ77Store* lz77,
                                        size_t lstart, size_t lend) {
  double uncompressedcost = ZopfliCalculateBlockSize(lz77, lstart, lend, 0);
  /* Don't do the expensive fixed cost calculation for larger blocks that are
     unlikely to use it. */
  double fixedcost = (lz77->size > 1000) ?
      uncompressedcost : ZopfliCalculateBlockSize(lz77, lstart, lend, 1);
  double dyncost = ZopfliCalculateBlockSize(lz77, lstart, lend, 2);
  return (uncompressedcost < fixedcost && uncompressedcost < dyncost)
      ? uncompressedcost
      : (fixedcost < dyncost ? fixedcost : dyncost);
}

/* Since an uncompressed block can be max 65535 in size, it actually adds
multible blocks if needed. */
static void AddNonCompressedBlock(const ZopfliOptions* options, int final,
                                  const unsigned char* in, size_t instart,
                                  size_t inend,
                                  unsigned char* bp,
                                  unsigned char** out, size_t* outsize) {
  size_t pos = instart;
  (void)options;
  for (;;) {
    size_t i;
    unsigned short blocksize = 65535;
    unsigned short nlen;
    int currentfinal;

    if (pos + blocksize > inend) blocksize = inend - pos;
    currentfinal = pos + blocksize >= inend;

    nlen = ~blocksize;

    AddBit(final && currentfinal, bp, out, outsize);
    /* BTYPE 00 */
    AddBit(0, bp, out, outsize);
    AddBit(0, bp, out, outsize);

    /* Any bits of input up to the next byte boundary are ignored. */
    *bp = 0;

    ZOPFLI_APPEND_DATA(blocksize % 256, out, outsize);
    ZOPFLI_APPEND_DATA((blocksize / 256) % 256, out, outsize);
    ZOPFLI_APPEND_DATA(nlen % 256, out, outsize);
    ZOPFLI_APPEND_DATA((nlen / 256) % 256, out, outsize);

    for (i = 0; i < blocksize; i++) {
      ZOPFLI_APPEND_DATA(in[pos + i], out, outsize);
    }

    if (currentfinal) break;
    pos += blocksize;
  }
}

/*
Adds a deflate block with the given LZ77 data to the output.
options: global program options
btype: the block type, must be 1 or 2
final: whether to set the "final" bit on this block, must be the last block
litlens: literal/length array of the LZ77 data, in the same format as in
    ZopfliLZ77Store.
dists: distance array of the LZ77 data, in the same format as in
    ZopfliLZ77Store.
lstart: where to start in the LZ77 data
lend: where to end in the LZ77 data (not inclusive)
expected_data_size: the uncompressed block size, used for assert, but you can
  set it to 0 to not do the assertion.
bp: output bit pointer
out: dynamic output array to append to
outsize: dynamic output array size
*/
static void AddLZ77Block(const ZopfliOptions* options, int btype, int final,
                         const ZopfliLZ77Store* lz77,
                         size_t lstart, size_t lend,
                         size_t expected_data_size,
                         unsigned char* bp,
                         unsigned char** out, size_t* outsize) {
  unsigned ll_lengths[ZOPFLI_NUM_LL];
  unsigned d_lengths[ZOPFLI_NUM_D];
  unsigned ll_symbols[ZOPFLI_NUM_LL];
  unsigned d_symbols[ZOPFLI_NUM_D];
  size_t detect_block_size = *outsize;
  size_t compressed_size;
  size_t uncompressed_size = 0;
  size_t i;
  if (btype == 0) {
    size_t length = ZopfliLZ77GetByteRange(lz77, lstart, lend);
    size_t pos = lstart == lend ? 0 : lz77->pos[lstart];
    size_t end = pos + length;
    AddNonCompressedBlock(options, final,
                          lz77->data, pos, end, bp, out, outsize);
    return;
  }

  AddBit(final, bp, out, outsize);
  AddBit(btype & 1, bp, out, outsize);
  AddBit((btype & 2) >> 1, bp, out, outsize);

  if (btype == 1) {
    /* Fixed block. */
    GetFixedTree(ll_lengths, d_lengths);
  } else {
    /* Dynamic block. */
    unsigned detect_tree_size;
    assert(btype == 2);

    GetDynamicLengths(lz77, lstart, lend, ll_lengths, d_lengths);

    detect_tree_size = *outsize;
    AddDynamicTree(ll_lengths, d_lengths, bp, out, outsize);
    if (options->verbose) {
      fprintf(stderr, "treesize: %d\n", (int)(*outsize - detect_tree_size));
    }
  }

  ZopfliLengthsToSymbols(ll_lengths, ZOPFLI_NUM_LL, 15, ll_symbols);
  ZopfliLengthsToSymbols(d_lengths, ZOPFLI_NUM_D, 15, d_symbols);

  detect_block_size = *outsize;
  AddLZ77Data(lz77, lstart, lend, expected_data_size,
              ll_symbols, ll_lengths, d_symbols, d_lengths,
              bp, out, outsize);
  /* End symbol. */
  AddHuffmanBits(ll_symbols[256], ll_lengths[256], bp, out, outsize);

  for (i = lstart; i < lend; i++) {
    uncompressed_size += lz77->dists[i] == 0 ? 1 : lz77->litlens[i];
  }
  compressed_size = *outsize - detect_block_size;
  if (options->verbose) {
    fprintf(stderr, "compressed block size: %d (%dk) (unc: %d)\n",
           (int)compressed_size, (int)(compressed_size / 1024),
           (int)(uncompressed_size));
  }
}

/*
Adds the block in the type that takes the fewest bits. If stored isn't null, a
block that is best left uncompressed isn't added: its byte range goes there and
the return value is 1, since its padding depends on where the block begins.
*/
static int AddLZ77BlockAutoType(const ZopfliOptions* options, int final,
                                const ZopfliLZ77Store* lz77,
                                size_t lstart, size_t lend,
                                size_t expected_data_size, size_t* stored,
                                unsigned char* bp,
                                unsigned char** out, size_t* outsize) {
  double uncompressedcost = ZopfliCalculateBlockSize(lz77, lstart, lend, 0);
  double fixedcost = ZopfliCalculateBlockSize(lz77, lstart, lend, 1);
  double dyncost = ZopfliCalculateBlockSize(lz77, lstart, lend, 2);

  /* Whether to perform the expensive calculation of creating an optimal block
  with fixed huffman tree to check if smaller. Only do this for small blocks or
  blocks which already are pretty good with fixed huffman tree. */
  int expensivefixed = (lz77->size < 1000) || fixedcost <= dyncost * 1.1;
  int left = 0;

  ZopfliLZ77Store fixedstore;
  if (lstart == lend) {
    /* Smallest empty block is represented by fixed block */
    AddBits(final, 1, bp, out, outsize);
    AddBits(1, 2, bp, out, outsize);  /* btype 01 */
    AddBits(0, 7, bp, out, outsize);  /* end symbol has code 0000000 */
    return 0;
  }
  ZopfliInitLZ77Store(lz77->data, &fixedstore);
  if (expensivefixed) {
    /* Recalculate the LZ77 with ZopfliLZ77OptimalFixed */
    size_t instart = lz77->pos[lstart];
    size_t inend = instart + ZopfliLZ77GetByteRange(lz77, lstart, lend);

    ZopfliBlockState s;
    ZopfliInitBlockState(options, instart, inend, 1, &s);
    ZopfliLZ77OptimalFixed(&s, lz77->data, instart, inend, &fixedstore);
    fixedcost = ZopfliCalculateBlockSize(&fixedstore, 0, fixedstore.size, 1);
    ZopfliCleanBlockState(&s);
  }

  if (uncompressedcost < fixedcost && uncompressedcost < dyncost) {
    if (stored) {
      stored[0] = lz77->pos[lstart];
      stored[1] = stored[0] + ZopfliLZ77GetByteRange(lz77, lstart, lend);
      left = 1;
    } else {
      AddLZ77Block(options, 0, final, lz77, lstart, lend,
                   expected_data_size, bp, out, outsize);
    }
  } else if (fixedcost < dyncost) {
    if (expensivefixed) {
      AddLZ77Block(options, 1, final, &fixedstore, 0, fixedstore.size,
                   expected_data_size, bp, out, outsize);
    } else {
      AddLZ77Block(options, 1, final, lz77, lstart, lend,
                   expected_data_size, bp, out, outsize);
    }
  } else {
    AddLZ77Block(options, 2, final, lz77, lstart, lend,
                 expected_data_size, bp, out, outsize);
  }

  ZopfliCleanLZ77Store(&fixedstore);
  return left;
}

/*
Deflate a part, to allow ZopfliDeflate() to use multiple master blocks if
needed.
It is possible to call this function multiple times in a row, shifting
instart and inend to next bytes of the data. If instart is larger than 0, then
previous bytes are used as the initial dictionary for LZ77.
This function will usually output multiple deflate blocks. If final is 1, then
the final bit will be set on the last block.
*/
/*
A master block's LZ77 data and its block boundaries, as the dynamic block type
chooses them before anything is written.
*/
typedef struct ZopfliPart {
  ZopfliLZ77Store lz77;
  size_t* splitpoints;
  size_t npoints;
} ZopfliPart;

/*
Finds the block boundaries and the LZ77 data of in[instart, inend). It only
reads the input, so parts can be computed in any order or at the same time.
*/
/* Whether the caller asked to stop. */
static int Stopped(const ZopfliOptions* options) {
  return options->stop_requested &&
         options->stop_requested(options->stop_ctx);
}

#ifdef ZOPFLI_LONGEST_MATCH_CACHE
/*
Forgets the matches the block splitter's greedy run found near the end of the
blocks but the last: there they depend on where the input ends, which is the
block's end for the block and the master block's end for the splitter. Before
both 258 bytes from the end and the run of equal bytes that reaches the end,
the hash chains, the "same" values and the limit are those of the block.
*/
static void ForgetBlockEnds(const unsigned char* in, size_t instart,
                            const size_t* splitpoints, size_t npoints,
                            ZopfliLongestMatchCache* lmc) {
  size_t i, j;
  for (i = 0; i < npoints; i++) {
    size_t start = i == 0 ? instart : splitpoints[i - 1];
    size_t end = splitpoints[i];
    size_t keep = end >= start + ZOPFLI_MAX_MATCH
        ? end - ZOPFLI_MAX_MATCH + 1 : start;
    size_t tail = end - 1;
    while (tail > instart && in[tail - 1] == in[end - 1]) tail--;
    if (tail < keep) keep = tail < start ? start : tail;
    for (j = keep; j < end; j++) {
      lmc->length[j - instart] = 1;
      lmc->dist[j - instart] = 0;
    }
  }
}

/* Points s at the part of the master block's cache that covers its block. */
static void ShareCache(ZopfliLongestMatchCache* master, size_t instart,
                       ZopfliLongestMatchCache* view, ZopfliBlockState* s) {
  size_t offset = s->blockstart - instart;
  view->length = master->length + offset;
  view->dist = master->dist + offset;
  view->sublen = master->sublen + offset * ZOPFLI_CACHE_LENGTH * 3;
  s->lmc = view;
}
#endif

/* The blocks of one master block, optimized through options->parallel_for. */
typedef struct BlockBatch {
  const ZopfliOptions* options;
  const unsigned char* in;
  size_t instart;
  size_t inend;
  const size_t* splitpoints;
  size_t npoints;
  void* lmc;
  ZopfliLZ77Store* stores;
  double* costs;
} BlockBatch;

/*
Starts the block state of in[start, end), on the master block's cache when
there is one.
*/
static void InitBlock(const ZopfliOptions* options, size_t start, size_t end,
                      void* lmc, size_t instart, void* view,
                      ZopfliBlockState* s) {
#ifdef ZOPFLI_LONGEST_MATCH_CACHE
  if (lmc) {
    ZopfliInitBlockState(options, start, end, 0, s);
    ShareCache((ZopfliLongestMatchCache*)lmc, instart,
               (ZopfliLongestMatchCache*)view, s);
    return;
  }
#else
  (void)lmc;
  (void)instart;
  (void)view;
#endif
  ZopfliInitBlockState(options, start, end, 1, s);
}

static void CleanBlock(void* lmc, ZopfliBlockState* s) {
#ifdef ZOPFLI_LONGEST_MATCH_CACHE
  if (lmc) s->lmc = 0;
#else
  (void)lmc;
#endif
  ZopfliCleanBlockState(s);
}

static void ComputeBlock(void* arg, size_t i) {
  BlockBatch* batch = (BlockBatch*)arg;
  size_t start = i == 0 ? batch->instart : batch->splitpoints[i - 1];
  size_t end = i == batch->npoints ? batch->inend : batch->splitpoints[i];
  ZopfliBlockState s;
#ifdef ZOPFLI_LONGEST_MATCH_CACHE
  ZopfliLongestMatchCache view;
#else
  int view;
#endif
  /* Left empty: the caller checks for a stop before writing anything. */
  if (Stopped(batch->options)) return;
  InitBlock(batch->options, start, end, batch->lmc, batch->instart, &view, &s);
  ZopfliLZ77Optimal(&s, batch->in, start, end, batch->options->numiterations,
                    &batch->stores[i]);
  batch->costs[i] = ZopfliCalculateBlockSizeAutoType(&batch->stores[i], 0,
                                                     batch->stores[i].size);
  CleanBlock(batch->lmc, &s);
}

static void ComputePart(const ZopfliOptions* options,
                        const unsigned char* in, size_t instart, size_t inend,
                        ZopfliPart* part) {
  size_t i;
  /* byte coordinates rather than lz77 index */
  size_t* splitpoints_uncompressed = 0;
  size_t npoints = 0;
  size_t* splitpoints = 0;
  double totalcost = 0;
  ZopfliLZ77Store* lz77 = &part->lz77;
  /* The matches the block splitter searches, for the blocks to reuse. */
  void* lmc = 0;
#ifdef ZOPFLI_LONGEST_MATCH_CACHE
  ZopfliLongestMatchCache mastercache;
  ZopfliLongestMatchCache view;
#else
  int view;
#endif

  if (options->blocksplitting) {
#ifdef ZOPFLI_LONGEST_MATCH_CACHE
    ZopfliInitCache(inend - instart, &mastercache);
    lmc = &mastercache;
#if ZOPFLI_CACHE_LENGTH == 16
    if (options->fill_cache) {
      options->fill_cache(options->fill_ctx, in, instart, inend,
                          mastercache.length, mastercache.dist,
                          mastercache.sublen);
    }
#endif
    ZopfliBlockSplitWithCache(options, in, instart, inend,
                              options->blocksplittingmax, &mastercache,
                              &splitpoints_uncompressed, &npoints);
    ForgetBlockEnds(in, instart, splitpoints_uncompressed, npoints,
                    &mastercache);
#else
    ZopfliBlockSplit(options, in, instart, inend,
                     options->blocksplittingmax,
                     &splitpoints_uncompressed, &npoints);
#endif
    splitpoints = (size_t*)malloc(sizeof(*splitpoints) * npoints);
  }

  ZopfliInitLZ77Store(in, lz77);

  if (options->parallel_for && npoints > 0) {
    /* The blocks don't depend on each other: optimize them concurrently, then
    add them up in order. */
    BlockBatch batch;
    batch.options = options;
    batch.in = in;
    batch.instart = instart;
    batch.inend = inend;
    batch.splitpoints = splitpoints_uncompressed;
    batch.npoints = npoints;
    batch.lmc = lmc;
    batch.stores =
        (ZopfliLZ77Store*)malloc(sizeof(*batch.stores) * (npoints + 1));
    batch.costs = (double*)malloc(sizeof(*batch.costs) * (npoints + 1));
    if (!batch.stores || !batch.costs) exit(-1); /* Allocation failed. */
    for (i = 0; i <= npoints; i++) {
      ZopfliInitLZ77Store(in, &batch.stores[i]);
      batch.costs[i] = 0;
    }
    options->parallel_for(options->parallel_ctx, npoints + 1, ComputeBlock,
                          &batch);
    for (i = 0; i <= npoints; i++) {
      totalcost += batch.costs[i];
      ZopfliAppendLZ77Store(&batch.stores[i], lz77);
      if (i < npoints) splitpoints[i] = lz77->size;
      ZopfliCleanLZ77Store(&batch.stores[i]);
    }
    free(batch.stores);
    free(batch.costs);
  } else for (i = 0; i <= npoints; i++) {
    size_t start = i == 0 ? instart : splitpoints_uncompressed[i - 1];
    size_t end = i == npoints ? inend : splitpoints_uncompressed[i];
    ZopfliBlockState s;
    ZopfliLZ77Store store;
    ZopfliInitLZ77Store(in, &store);
    InitBlock(options, start, end, lmc, instart, &view, &s);
    ZopfliLZ77Optimal(&s, in, start, end, options->numiterations, &store);
    totalcost += ZopfliCalculateBlockSizeAutoType(&store, 0, store.size);

    ZopfliAppendLZ77Store(&store, lz77);
    if (i < npoints) splitpoints[i] = lz77->size;

    CleanBlock(lmc, &s);
    ZopfliCleanLZ77Store(&store);
  }
#ifdef ZOPFLI_LONGEST_MATCH_CACHE
  if (lmc) ZopfliCleanCache(&mastercache);
#endif

  /* Second block splitting attempt */
  if (options->blocksplitting && npoints > 1) {
    size_t* splitpoints2 = 0;
    size_t npoints2 = 0;
    double totalcost2 = 0;

    ZopfliBlockSplitLZ77(options, lz77,
                         options->blocksplittingmax, &splitpoints2, &npoints2);

    for (i = 0; i <= npoints2; i++) {
      size_t start = i == 0 ? 0 : splitpoints2[i - 1];
      size_t end = i == npoints2 ? lz77->size : splitpoints2[i];
      totalcost2 += ZopfliCalculateBlockSizeAutoType(lz77, start, end);
    }

    if (totalcost2 < totalcost) {
      free(splitpoints);
      splitpoints = splitpoints2;
      npoints = npoints2;
    } else {
      free(splitpoints2);
    }
  }

  free(splitpoints_uncompressed);
  part->splitpoints = splitpoints;
  part->npoints = npoints;
}

static void FreePart(ZopfliPart* part) {
  ZopfliCleanLZ77Store(&part->lz77);
  free(part->splitpoints);
}

/* Writes a computed part and frees it. */
static void EmitPart(const ZopfliOptions* options, int final, ZopfliPart* part,
                     unsigned char* bp, unsigned char** out, size_t* outsize) {
  size_t i;
  for (i = 0; i <= part->npoints; i++) {
    size_t start = i == 0 ? 0 : part->splitpoints[i - 1];
    size_t end = i == part->npoints ? part->lz77.size : part->splitpoints[i];
    AddLZ77BlockAutoType(options, i == part->npoints && final,
                         &part->lz77, start, end, 0, 0,
                         bp, out, outsize);
  }

  FreePart(part);
}

void ZopfliDeflatePart(const ZopfliOptions* options, int btype, int final,
                       const unsigned char* in, size_t instart, size_t inend,
                       unsigned char* bp, unsigned char** out,
                       size_t* outsize) {
  ZopfliPart part;

  /* If btype=2 is specified, it tries all block types. If a lesser btype is
  given, then however it forces that one. Neither of the lesser types needs
  block splitting as they have no dynamic huffman trees. */
  if (btype == 0) {
    AddNonCompressedBlock(options, final, in, instart, inend, bp, out, outsize);
    return;
  } else if (btype == 1) {
    ZopfliLZ77Store store;
    ZopfliBlockState s;
    ZopfliInitLZ77Store(in, &store);
    ZopfliInitBlockState(options, instart, inend, 1, &s);

    ZopfliLZ77OptimalFixed(&s, in, instart, inend, &store);
    AddLZ77Block(options, btype, final, &store, 0, store.size, 0,
                 bp, out, outsize);

    ZopfliCleanBlockState(&s);
    ZopfliCleanLZ77Store(&store);
    return;
  }

  ComputePart(options, in, instart, inend, &part);
  /* blocks optimized concurrently can be missing after a stop */
  if (options->parallel_for && Stopped(options)) {
    FreePart(&part);
    return;
  }
  EmitPart(options, final, &part, bp, out, outsize);
}

#if ZOPFLI_MASTER_BLOCK_SIZE != 0
/* A block left uncompressed, and the bit of its part's output it goes at. */
typedef struct StoredBlock {
  size_t at;
  size_t range[2];
  int final;
} StoredBlock;

/* The output of a master block, from bit 0 on and without its stored blocks. */
typedef struct WrittenPart {
  unsigned char* data;
  size_t size;
  unsigned char bp;
  StoredBlock* stored;
  size_t nstored;
} WrittenPart;

typedef struct PartBatch {
  const ZopfliOptions* options;
  const unsigned char* in;
  size_t insize;
  int final;
  size_t nblocks;
  volatile long next;  /* The first master block nobody took yet. */
  WrittenPart* parts;
} PartBatch;

/* Adds one to a counter shared by threads and returns what it was. */
static long TakeNext(volatile long* next) {
#ifdef _MSC_VER
  return _InterlockedExchangeAdd(next, 1);
#else
  return __sync_fetch_and_add(next, 1);
#endif
}

static size_t BitCount(size_t size, unsigned char bp) {
  return bp == 0 ? size * 8 : (size - 1) * 8 + bp;
}

/* Computes a master block and writes it to an output of its own. */
static void WritePart(const PartBatch* batch, size_t index,
                      WrittenPart* written) {
  size_t start = index * ZOPFLI_MASTER_BLOCK_SIZE;
  size_t end = start + ZOPFLI_MASTER_BLOCK_SIZE;
  int final = batch->final && index + 1 == batch->nblocks;
  ZopfliPart part;
  size_t i;
  if (end > batch->insize) end = batch->insize;
  ComputePart(batch->options, batch->in, start, end, &part);
  /* Blocks can be missing after a stop: nothing of this gets written. */
  if (!Stopped(batch->options)) {
    for (i = 0; i <= part.npoints; i++) {
      size_t lstart = i == 0 ? 0 : part.splitpoints[i - 1];
      size_t lend = i == part.npoints ? part.lz77.size : part.splitpoints[i];
      StoredBlock block;
      block.at = BitCount(written->size, written->bp);
      block.final = final && i == part.npoints;
      if (AddLZ77BlockAutoType(batch->options, block.final, &part.lz77,
                               lstart, lend, 0, block.range,
                               &written->bp, &written->data, &written->size)) {
        ZOPFLI_APPEND_DATA(block, &written->stored, &written->nstored);
      }
    }
  }
  FreePart(&part);
}

/*
Takes master blocks until none is left. As many of these run as there may be
master blocks in memory at once.
*/
static void WriteParts(void* arg, size_t runner) {
  PartBatch* batch = (PartBatch*)arg;
  (void)runner;
  while (!Stopped(batch->options)) {
    size_t i = (size_t)TakeNext(&batch->next);
    if (i >= batch->nblocks) return;
    WritePart(batch, i, &batch->parts[i]);
  }
}

/* Appends the bits of data from start to end. */
static void AppendBits(const unsigned char* data, size_t start, size_t end,
                       unsigned char* bp, unsigned char** out,
                       size_t* outsize) {
  for (; start < end && (start & 7) != 0; start++) {
    AddBit((data[start >> 3] >> (start & 7)) & 1, bp, out, outsize);
  }
  for (; end - start >= 8; start += 8) {
    unsigned byte = data[start >> 3];
    if (*bp != 0) {
      (*out)[*outsize - 1] |= (byte << *bp) & 255;
      byte >>= 8 - *bp;
    }
    ZOPFLI_APPEND_DATA(byte, out, outsize);
  }
  for (; start < end; start++) {
    AddBit((data[start >> 3] >> (start & 7)) & 1, bp, out, outsize);
  }
}

/*
Dynamic blocks of a multi master block input, computed and written through
options->parallel_for, then joined in order.
*/
static void DeflateParallel(const ZopfliOptions* options, int final,
                            const unsigned char* in, size_t insize,
                            unsigned char* bp, unsigned char** out,
                            size_t* outsize) {
  PartBatch batch;
  size_t width, i, j;
  batch.options = options;
  batch.in = in;
  batch.insize = insize;
  batch.final = final;
  batch.nblocks = (insize + ZOPFLI_MASTER_BLOCK_SIZE - 1) /
                  ZOPFLI_MASTER_BLOCK_SIZE;
  width = options->parallel_width != 0 &&
          options->parallel_width < batch.nblocks ?
          options->parallel_width : batch.nblocks;
  batch.next = 0;
  batch.parts = (WrittenPart*)calloc(batch.nblocks, sizeof(*batch.parts));
  if (!batch.parts) exit(-1); /* Allocation failed. */

  options->parallel_for(options->parallel_ctx, width, WriteParts, &batch);
  for (i = 0; i < batch.nblocks; i++) {
    WrittenPart* part = &batch.parts[i];
    if (!Stopped(options)) {
      size_t done = 0;
      for (j = 0; j < part->nstored; j++) {
        const StoredBlock* block = &part->stored[j];
        AppendBits(part->data, done, block->at, bp, out, outsize);
        AddNonCompressedBlock(options, block->final, in, block->range[0],
                              block->range[1], bp, out, outsize);
        done = block->at;
      }
      AppendBits(part->data, done, BitCount(part->size, part->bp),
                 bp, out, outsize);
    }
    free(part->data);
    free(part->stored);
  }

  free(batch.parts);
}
#endif

void ZopfliDeflate(const ZopfliOptions* options, int btype, int final,
                   const unsigned char* in, size_t insize,
                   unsigned char* bp, unsigned char** out, size_t* outsize) {
 size_t offset = *outsize;
#if ZOPFLI_MASTER_BLOCK_SIZE == 0
  ZopfliDeflatePart(options, btype, final, in, 0, insize, bp, out, outsize);
#else
  size_t i = 0;
  if (options->parallel_for && btype == 2 &&
      insize > ZOPFLI_MASTER_BLOCK_SIZE) {
    DeflateParallel(options, final, in, insize, bp, out, outsize);
  } else do {
    int masterfinal = (i + ZOPFLI_MASTER_BLOCK_SIZE >= insize);
    int final2 = final && masterfinal;
    size_t size = masterfinal ? insize - i : ZOPFLI_MASTER_BLOCK_SIZE;
    if (Stopped(options)) break;
    ZopfliDeflatePart(options, btype, final2,
                      in, i, i + size, bp, out, outsize);
    i += size;
  } while (i < insize);
#endif
  if (options->verbose) {
    fprintf(stderr,
            "Original Size: %lu, Deflate: %lu, Compression: %f%% Removed\n",
            (unsigned long)insize, (unsigned long)(*outsize - offset),
            100.0 * (double)(insize - (*outsize - offset)) / (double)insize);
  }
}
