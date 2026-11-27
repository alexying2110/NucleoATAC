"""Reading values from bgzipped, tabix-indexed bedGraph files."""

import numpy as np
import pysam


class BedGraphFile:
    """Thin wrapper around a tabix-indexed bedGraph."""

    def __init__(self, bedgraph):
        self.tbx = pysam.TabixFile(bedgraph)

    def read(self, chrom, start, end, empty=np.nan):
        """Per-base values of ``chrom:start-end`` (``empty`` where no interval covers a base).

        Equivalent to assigning every overlapping interval in file order (later intervals win),
        but vectorised: the per-row Python loop dominated `nuc`/`nfr` runtime.
        """
        n = end - start
        out = np.ones(n) * empty
        if chrom not in self.tbx.contigs:
            return out
        rows = [line.split('\t', 4) for line in self.tbx.fetch(chrom, start, end)]
        if not rows:
            return out
        lo = np.array([int(r[1]) for r in rows]) - start
        hi = np.array([int(r[2]) for r in rows]) - start
        vals = np.array([float(r[3]) for r in rows])
        lo = np.maximum(lo, 0)
        hi = np.minimum(hi, n)
        keep = hi > lo
        lo, hi, vals = lo[keep], hi[keep], vals[keep]
        if len(lo) > 1 and np.any(lo[1:] < hi[:-1]):
            # overlapping intervals: keep the original "last write wins" semantics
            for a, b, v in zip(lo, hi, vals):
                out[a:b] = v
            return out
        lengths = hi - lo
        idx = np.repeat(lo - np.concatenate(([0], np.cumsum(lengths)[:-1])), lengths) + np.arange(lengths.sum())
        out[idx] = np.repeat(vals, lengths)
        return out

    def close(self):
        self.tbx.close()


def tabix_bedgraph(bedgraph):
    pysam.tabix_compress(bedgraph, bedgraph + '.gz')
    pysam.tabix_index(bedgraph + '.gz', seq_col=0, start_col=1, end_col=2, zerobased=True)
