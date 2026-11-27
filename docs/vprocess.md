# vprocess

Trim, symmetrise, size-normalise, smooth and normalise the V-plot used as the nucleosome template.

## Example Usage

```bash
nucleoatac vprocess --sizes sample.nuc_dist.txt --out sample
```

## Arguments

### `--out` (required)
Output basename.
### `--sizes`
Fragment-size distribution to normalise rows to (usually `<basename>.nuc_dist.txt` from `occ`). Default: none.
### `--vplot`
Input VMat. Default: the bundled S. cerevisiae V-plot (`nucleoatac/vplot/standard_vplot.VMat`).
### `--lower` / `--upper`
Fragment-size range kept (lower inclusive, upper exclusive). Default: `105` / `251`.
### `--flank`
Half-width (bp) around the dyad. Default: `60`.
### `--smooth`
Gaussian smoothing SD (0 = none). Default: `0.75`.
### `--plot_extra`
Also write autocorrelation, insertion-profile and insert-size plots. Default: off.

## Output

```
<basename>.VMat       # text matrix (sizes x positions) used by `nuc`
<basename>.VMat.eps
```

## Notes

- Takes well under a second; unchanged from 0.3.4 apart from scipy API renames.

## TODOs

- None.
