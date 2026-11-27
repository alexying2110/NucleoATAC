# merge

Combine high-resolution nucleosome calls with occupancy peaks into one map.

## Example Usage

```bash
nucleoatac merge --occpeaks sample.occpeaks.bed.gz --nucpos sample.nucpos.bed.gz --out sample
```

## Arguments

### `--occpeaks`, `--nucpos` (required)
Outputs of `occ` and `nuc`.
### `--out`
Output basename. Default: derived from `--nucpos`.
### `--sep`
Occupancy peaks within this distance of a nucleosome call are dropped. Default: `120`.
### `--min_occ`
Minimum occupancy lower bound of a record to be kept. Default: `0.1`.

## Output

```
<basename>.nucmap_combined.bed.gz(.tbi)  # chrom, dyad, dyad+1, occ, occ_lower, occ_upper, reads, source (nuc|occ)
```

## Notes

- Numbers are printed with Python 2 `str()` formatting (12 significant digits) as in 0.3.4.
- Passing `--sep`/`--min_occ` on the command line is broken in the original (strings, BUGS.md #3); kept as is.

## TODOs

- Offer the BUGS.md #3 fix behind a flag.
