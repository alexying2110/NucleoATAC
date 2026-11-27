# nfr

Call nucleosome-free regions between consecutive nucleosomes.

## Example Usage

```bash
nucleoatac nfr --bed peaks.bed --occ_track sample.occ.bedgraph.gz --calls sample.nucmap_combined.bed.gz \
  --bam sample.bam --fasta hg38.fa --out sample
```

## Arguments

### `--bed`, `--occ_track`, `--calls` (required)
Regions, occupancy track, nucleosome map (`nucmap_combined`).
### `--ins_track` / `--bam`
Insertion track, or BAM to compute it from (one is required). Default: none.
### `--fasta`, `--pwm`
Bias model. Defaults: none, `Human`.
### `--out`
Output basename. Default: derived from `--calls`.
### `--cores`
Processes. Default: `1`.
### `--max_occ` / `--max_occ_upper`
Maximum mean occupancy / maximum of the minimum occupancy upper bound in an NFR. Default: `0.1` / `0.25`.

## Output

```
<basename>.nfrpos.bed.gz(.tbi)  # chrom, start, end, mean occ, min occ upper bound, insertion density, bias density
<basename>.ins.bedgraph.gz(.tbi)  # only when --bam is given
```

## Notes

- Unchanged algorithm; fragments are read with pysam instead of the Cython module.

## TODOs

- None.
