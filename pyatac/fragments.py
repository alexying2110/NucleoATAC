"""Read ATAC-seq fragments from a BAM file into numpy arrays.

Pure-Python (pysam) replacement for the original ``fragments.pyx`` Cython
module.  Semantics are kept identical to the original:

* only reads that are ``proper_pair`` and on the forward strand are used, so
  each fragment is counted exactly once (via its leftmost mate);
* for ATAC data the left end is shifted by +4 and the fragment length is
  ``|TLEN| - 8`` (Tn5 insertion-to-insertion distance);
* the fragment "center" column is ``left + (ilen - 1) // 2`` (floor division,
  the original Cython used Python division semantics on C ints).

@author: Alicia Schep (original Cython); Python 3 port.
"""

from typing import Iterable, Tuple

import numpy as np
import pysam


def _fragments(bam: pysam.AlignmentFile, chrom: str, start: int, end: int, atac: bool):
    """Yield ``(left_pos, insert_len)`` for every fragment overlapping the region.

    ``start``/``end`` are the *fetch* coordinates (already padded by the caller).
    """
    for read in bam.fetch(chrom, start, end):
        if read.is_proper_pair and not read.is_reverse:
            if atac:
                yield read.reference_start + 4, abs(read.template_length) - 8
            else:
                yield read.reference_start, abs(read.template_length)


def fragment_arrays(bamfile: str, chrom: str, start: int, end: int, atac: bool = True
                    ) -> Tuple[np.ndarray, np.ndarray]:
    """Return arrays ``(left, ilen)`` of fragments fetched from ``chrom:start-end``."""
    with pysam.AlignmentFile(bamfile) as bam:
        pairs = list(_fragments(bam, chrom, start, end, atac))
    if not pairs:
        return np.zeros(0, dtype=np.int64), np.zeros(0, dtype=np.int64)
    arr = np.asarray(pairs, dtype=np.int64)
    return arr[:, 0], arr[:, 1]


def makeFragmentMat(bamfile: str, chrom: str, start: int, end: int, lower: int, upper: int,
                    atac: bool = True) -> np.ndarray:
    """2D count matrix: rows = insert size (lower..upper), cols = fragment center."""
    nrow = upper - lower
    ncol = end - start
    mat = np.zeros((nrow, ncol), dtype=np.float64)
    left, ilen = fragment_arrays(bamfile, chrom, max(0, start - upper), end + upper, atac)
    row = ilen - lower
    col = (ilen - 1) // 2 + left - start
    keep = (col >= 0) & (col < ncol) & (row < nrow) & (row >= 0)
    np.add.at(mat, (row[keep], col[keep]), 1)
    return mat


def getInsertions(bamfile: str, chrom: str, start: int, end: int, lower: int, upper: int,
                  atac: bool = True) -> np.ndarray:
    """Insertion counts (both fragment ends) for fragments with lower <= size < upper."""
    plus, minus = getStrandedInsertions(bamfile, chrom, start, end, lower, upper, atac)
    return plus + minus


def getStrandedInsertions(bamfile: str, chrom: str, start: int, end: int, lower: int,
                          upper: int, atac: bool = True) -> Tuple[np.ndarray, np.ndarray]:
    """Left-end (plus) and right-end (minus) insertion counts."""
    npos = end - start
    plus = np.zeros(npos, dtype=np.float64)
    minus = np.zeros(npos, dtype=np.float64)
    left, ilen = fragment_arrays(bamfile, chrom, max(0, start - upper), end + upper, atac)
    right = left + ilen - 1
    ok = (ilen >= lower) & (ilen < upper)
    lpos = left[ok & (left >= start) & (left < end)] - start
    rpos = right[ok & (right >= start) & (right < end)] - start
    np.add.at(plus, lpos, 1)
    np.add.at(minus, rpos, 1)
    return plus, minus


def getAllFragmentSizes(bamfile: str, lower: int, upper: int, atac: bool = True) -> np.ndarray:
    """Fragment-size histogram over the whole BAM file."""
    sizes = np.zeros(upper - lower, dtype=np.float64)
    with pysam.AlignmentFile(bamfile) as bam:
        for read in bam:
            if read.is_proper_pair and not read.is_reverse:
                ilen = abs(read.template_length) - 8 if atac else abs(read.template_length)
                if lower <= ilen < upper:
                    sizes[ilen - lower] += 1
    return sizes


def getFragmentSizesFromChunkList(chunks: Iterable, bamfile: str, lower: int, upper: int,
                                  atac: bool = True) -> np.ndarray:
    """Fragment-size histogram of fragments whose center lies inside any chunk.

    A fragment overlapping two chunks is counted once per chunk containing its
    center (same as the original).
    """
    sizes = np.zeros(upper - lower, dtype=np.float64)
    for chunk in chunks:
        left, ilen = fragment_arrays(bamfile, chunk.chrom, max(0, chunk.start - upper),
                                     chunk.end + upper, atac)
        center = left + (ilen - 1) // 2
        ok = (ilen < upper) & (ilen >= lower) & (center >= chunk.start) & (center < chunk.end)
        np.add.at(sizes, ilen[ok] - lower, 1)
    return sizes
