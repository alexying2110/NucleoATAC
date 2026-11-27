# Bugs found in the original NucleoATAC 0.3.4 (upstream a56e741)

Original behaviour is preserved by default unless noted. Each entry lists what, where, impact and repro.

## 1. Uninitialised accumulator in `calculateCov`
- **Where:** `nucleoatac/multinomial_cov.pyx` (`cdef DTYPE_t value` is never set to 0 before `value += ...`).
- **Impact:** C undefined behaviour that makes `nucleoatac nuc` **nondeterministic**. The variance (and so the
  nucleosome z-score) is only correct when the stack slot happens to hold 0. Otherwise it holds leftover garbage
  (~1e9 in our runs), the z-score collapses to ~0 and a real nucleosome is silently dropped (and, through `merge`,
  replaced by a nearby occupancy peak in `nucmap_combined`).
- **Repro:** run the bioconda 0.3.4 `nucleoatac nuc` twice on the same inputs (smoke set, chr22:37-38 Mb, GSE170245):
  the two `nucpos.bed.gz` files differ (8 vs 2 nucleosomes dropped in our runs). Rebuilding the same .pyx with only
  `cdef DTYPE_t value = 0` gives a deterministic result that the port matches record for record.
- **Size of the effect (chr22 bench, 2083 peaks):** the original called 1698 nucleosomes (nucpos + redundant); with
  the accumulator fixed it calls 1766. All 1698 are among the 1766; 68 (3.9%) were dropped at random, which also
  changed 109 `nucmap_combined` records and 35 `nfrpos` records.
- **Now:** the Rust port starts at 0.0 (no flag to reproduce random garbage).

## 2. Typo in `_chunkCompare` breaks sorting of unsorted BED input
- **Where:** `pyatac/chunk.py`, `_chunkCompare`: `elif chunk2.start > chunk2.start:` (should be `chunk1.start > chunk2.start`).
- **Impact:** for two regions on the same chromosome where the first starts later, the comparator returns 0
  ("equal") instead of 1. `ChunkList.merge()` calls `sort()` when the input is not sorted, and the sort can then
  leave regions out of order. Regions that overlap are then not merged, and the same bases can be processed twice
  (duplicate/overlapping output lines). Sorted input (as the docs require) is not affected.
- **Repro:** BED with lines `chr1 500 600` then `chr1 100 200` then `chr1 150 550`.
- **Now:** kept (same comparator through `functools.cmp_to_key`).

## 3. `nucleoatac merge --sep/--min_occ` are parsed as strings
- **Where:** `nucleoatac/cli.py`, `add_merge_parser`: no `type=` on `--sep` and `--min_occ`.
- **Impact:** when passed on the command line, Python 2 compares `float >= str` as False, so `merge` keeps no
  calls at all; `--sep` string makes `start - sep` raise TypeError. Defaults (used by `nucleoatac run`) are fine.
- **Repro:** `nucleoatac merge --occpeaks x.occpeaks.bed.gz --nucpos x.nucpos.bed.gz --min_occ 0.1` → empty output.

## 4. `Track.get(pos=0)` ignores the position
- **Where:** `pyatac/tracks.py`, `Track.get`: `if pos:` is False for `pos == 0` and the whole track is returned.
- **Impact:** only reachable for a call exactly at chromosome position 0; practically never.

## 5. Variance read count truncated to int
- **Where:** `NucleosomeCalling.SignalDistribution.analStd` passes the float `nuc_cov` to Cython `int r`.
- **Impact:** none in practice (coverage is a sum of integer counts), noted for completeness. Kept (`int(...)`).
