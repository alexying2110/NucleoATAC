# run

Run the whole NucleoATAC pipeline (`occ` → `vprocess` → `nuc` → `merge` → `nfr`) on one or more
paired-end ATAC-seq BAM files.

## Example Usage

```bash
nucleoatac run sample.bam -p peaks.bed -f hg38.fa
nucleoatac run alignments/ -p peaks.bed -f hg38.fa -o nucleo_out -t 2 -g grch38
nucleoatac run 'rep*.bam' -p peaks.bed -f hg38.fa -o out --write-all
# deprecated 0.3 interface (still works; output files are <basename>.*)
nucleoatac run --bed peaks.bed --bam sample.bam --fasta hg38.fa --out sample --cores 3
```

## Arguments

BAMs are the primary input: files, globs or directories (expanded to `*.bam`). Each BAM must
have a `.bai`/`.csi` index, be readable and contain paired reads; invalid inputs are dropped with a
one-line message on stderr, and the command exits 1 if none are left.

### `-b`, `--bam`
Explicit BAM inputs (same as positional). Default: none.

### `-p`, `--peaks` (required)
BED of regions to analyse. Use broad, extended, merged open-chromatin regions (e.g. MACS broad peaks,
`bedtools slop` + `bedtools merge`). Regions must not overlap.

### `-f`, `--fasta` (required)
Genome FASTA used for the alignment, indexed with `samtools faidx` (bgzipped FASTA with `.fai`+`.gzi` works).

### `-o`, `--out`
Output directory (created if needed). Default: `$PWD/<YYYYmmddTHHMMSS>_nucleoatac`.

### `-g`, `--genome`
Genome name; aliases are normalised (hg38/grch38, hg19/grch37, mm10/grcm38, mm39/grcm39, mm9, chm13/t2t/chm13v2,
dm6, sacCer3). Only used to choose the default Tn5 PWM (Yeast for sacCer3, Human otherwise) and for the metadata.
Default: none.

### `-w`, `--pwm`
Tn5 insertion PWM: `Human`, `Yeast`, or a PWM descriptor file. Default: from `--genome`, else `Human`.

### `-t`, `--threads`
Worker processes for the per-region work (one more process is used for writing). Default: `1`.

### `-a`, `--write-all`
Also write `nucleoatac_raw` and `nucleoatac_background` signal tracks. Default: off.

### `-x`, `--exact-variance`
Compute nucleosome z-score variances with the original O(n²) summation (bit-identical to 0.3.4, ~100x
slower in `nuc`). The default O(n) closed form differs only by rounding (~1e-13 relative). Default: off.

### `-h`, `--help`
Show help.

## Output

```
<out>/
  NUCLEOATAC_METADATA.txt                       # date, version, inputs, all resolved parameters
  <sample>.fragmentsizes.txt                    # fragment-size distribution in peaks
  <sample>.occ_fit.txt / .occ_fit.eps           # NFR / nucleosome fragment-size model
  <sample>.nuc_dist.txt / .nuc_dist.eps         # fragment sizes at occupancy peaks
  <sample>.occ.bedgraph.gz(.tbi)                # occupancy track (+ .occ.lower_bound / .occ.upper_bound)
  <sample>.occpeaks.bed.gz(.tbi)                # low-resolution nucleosome calls from occupancy
  <sample>.VMat / .VMat.eps                     # processed V-plot
  <sample>.nucpos.bed.gz(.tbi)                  # nucleosome dyads (+ .nucpos.redundant.bed.gz)
  <sample>.nucleoatac_signal.bedgraph.gz(.tbi)  # + .nucleoatac_signal.smooth.bedgraph.gz
  <sample>.nucmap_combined.bed.gz(.tbi)         # nucpos merged with occpeaks
  <sample>.nfrpos.bed.gz(.tbi)                  # nucleosome-free regions
  <sample>.ins.bedgraph.gz(.tbi)                # Tn5 insertion track
```
Column definitions are in `nuc.md`, `occ.md`, `merge.md`, `nfr.md`.

## Notes

- `<sample>` is the BAM file name without `.bam`; several BAMs share one output directory.
- Ctrl+C removes the partial output (the whole directory if `run` created it).
- Output values match NucleoATAC 0.3.4 within floating-point rounding (see `BUGS.md` and the gate in
  `tests/gate.py`): ~1e-13 relative, except the "fuzziness" column of `nucpos` (local L-BFGS-B fit; usually
  ~1e-6, rarely a few %). The original could randomly drop nucleosomes (BUGS.md #1); this version does not.
- Single-end BAMs are rejected: NucleoATAC needs fragment lengths.

## TODOs

- Expose the per-step parameters (e.g. `--min-z`, `--nuc-sep`) on `run`.
- Allow per-sample peak files.
