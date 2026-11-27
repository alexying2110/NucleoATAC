# nuc

Nucleosome positions and the NucleoATAC cross-correlation signal.

## Example Usage

```bash
nucleoatac nuc --bed peaks.bed --bam sample.bam --fasta hg38.fa --vmat sample.VMat \
  --occ_track sample.occ.bedgraph.gz --sizes sample.fragmentsizes.txt --out sample --cores 3
```

## Arguments

### `--bed`, `--bam`, `--out`, `--vmat` (required)
Regions, BAM, output basename, processed V-plot from `vprocess`.
### `--fasta`, `--pwm`
Bias model inputs (as in `occ`). Defaults: none, `Human`.
### `--sizes`
Fragment-size distribution (otherwise computed from the BAM). Default: none.
### `--occ_track`
Occupancy track from `occ` (its `.lower_bound`/`.upper_bound` siblings are read too). Default: none.
### `--cores`
Processes (workers = cores - 1). Default: `1`.
### `--write_all`
Also write raw and background signal tracks. Default: off.
### `--not_atac`
Data is not ATAC-seq (no +4/-8 Tn5 shift). Default: ATAC.
### `--exact_variance`
Original O(n²) variance summation (bit-identical z-scores; slow). Default: off (O(n) closed form).
### `--min_z` / `--min_lr`
Z-score / log-likelihood-ratio thresholds. Default: `3` / `0`.
### `--nuc_sep` / `--redundant_sep`
Minimum separation of non-redundant / redundant calls. Default: `120` / `25`.
### `--sd`
SD of the signal smoothing. Default: `10`.

## Output

```
<basename>.nucpos.bed.gz(.tbi)            # see columns below
<basename>.nucpos.redundant.bed.gz(.tbi)
<basename>.nucleoatac_signal.bedgraph.gz(.tbi)
<basename>.nucleoatac_signal.smooth.bedgraph.gz(.tbi)
[<basename>.nucleoatac_raw.bedgraph.gz, <basename>.nucleoatac_background.bedgraph.gz with --write_all]
```
nucpos columns: chrom, dyad (0-based), dyad+1, z-score, occupancy, occ lower, occ upper, log-LR,
normalised signal, raw signal, nucleosome-sized fragments, sub-nucleosomal fragments, fuzziness.

## Notes

- The original computed the z-score variance with an uninitialised accumulator, so it randomly dropped
  nucleosomes (BUGS.md #1). This version is deterministic.
- The insertion track the original computed here and never used is no longer computed.

## TODOs

- The FFT cross-correlation and bedgraph reading now dominate; a Rust bedgraph reader could help.
