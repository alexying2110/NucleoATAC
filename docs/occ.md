# occ

Nucleosome occupancy track, occupancy peaks and the NFR/nucleosomal fragment-size model.

## Example Usage

```bash
nucleoatac occ --bed peaks.bed --bam sample.bam --fasta hg38.fa --out sample --cores 3
```

## Arguments

Step subcommands keep the original 0.3 flags (long options only) for backward compatibility.

### `--bed` (required)
Peaks / regions in BED format.
### `--bam` (required)
Sorted, indexed paired-end BAM.
### `--out` (required)
Output basename (files are `<basename>.*`).
### `--fasta`
Indexed FASTA; without it no Tn5 sequence bias is modelled. Default: none.
### `--pwm`
Tn5 PWM (`Human`, `Yeast` or a file). Default: `Human`.
### `--sizes`
Fragment-size file to use instead of computing it from the BAM. Default: none.
### `--cores`
Processes (workers = cores - 1, min 1). Default: `1`.
### `--upper`
Upper fragment size (exclusive). Default: `251`.
### `--flank`
Half-window (bp) around each position for the local occupancy estimate. Default: `60`.
### `--min_occ`
Minimum lower-bound occupancy of peaks used for the nucleosomal size distribution. Default: `0.1`.
### `--nuc_sep`
Minimum separation between occupancy peaks. Default: `120`.
### `--confidence_interval`
Confidence level of the occupancy bounds. Default: `0.9`.
### `--step`
Step (bp) between occupancy estimates; even values are reduced by 1. Default: `5`.

## Output

```
<basename>.occ.bedgraph.gz(.tbi)               # occupancy (smoothed)
<basename>.occ.lower_bound.bedgraph.gz(.tbi)
<basename>.occ.upper_bound.bedgraph.gz(.tbi)
<basename>.occpeaks.bed.gz(.tbi)   # chrom, dyad (0-based), dyad+1, occ, occ_lower, occ_upper, reads in 121 bp
<basename>.fragmentsizes.txt
<basename>.occ_fit.txt / .occ_fit.eps
<basename>.nuc_dist.txt / .nuc_dist.eps
```

## Notes

- The per-window maximum-likelihood loop runs in Rust (`nucleoatac_native.occupancy_track`) and reproduces
  the numpy summation order of the original; the NFR gamma fit's brute-force grid is vectorised (identical values).

## TODOs

- kltk-style short flags / positional BAM for the step subcommands.
