#!/usr/bin/env python3
"""Compare NucleoATAC outputs of a new run against golden baseline outputs.

Usage: compare.py <baseline_dir> <baseline_prefix> <new_dir> <new_prefix> [--rtol R] [--atol A]

Text outputs (.bed.gz / .bedgraph.gz decompressed, .txt, .VMat) are compared
line by line.  A file is IDENTICAL if bytes match after decompression; otherwise,
if --rtol/--atol are given, numeric fields are compared with that tolerance and
the max abs/rel deviation is reported.  EPS plots are only checked for existence.
"""
import argparse
import gzip
import math
import os
import sys

SUFFIXES = [
    'occ.bedgraph.gz', 'occ.lower_bound.bedgraph.gz', 'occ.upper_bound.bedgraph.gz',
    'occpeaks.bed.gz', 'nuc_dist.txt', 'fragmentsizes.txt', 'occ_fit.txt', 'VMat',
    'nucpos.bed.gz', 'nucpos.redundant.bed.gz', 'nucleoatac_signal.bedgraph.gz',
    'nucleoatac_signal.smooth.bedgraph.gz', 'nucmap_combined.bed.gz', 'nfrpos.bed.gz',
    'ins.bedgraph.gz',
]
PLOTS = ['occ_fit.eps', 'nuc_dist.eps', 'VMat.eps']


def read_lines(path):
    opener = gzip.open if path.endswith('.gz') else open
    with opener(path, 'rt') as fh:
        return fh.read().splitlines()


def num(x):
    try:
        return float(x)
    except ValueError:
        return None


def expand_bedgraph(lines):
    """Per-base values {(chrom, pos): value} of a bedgraph (run-length encoding can
    legitimately differ when neighbouring values differ by 1 ulp)."""
    out = {}
    for line in lines:
        c, s, e, v = line.split('\t')[:4]
        val = float(v)
        for p in range(int(s), int(e)):
            out[(c, p)] = val
    return out


def compare_bedgraph_tol(a_lines, b_lines, rtol, atol):
    """Per-base tolerance comparison; returns (ok, max_abs, max_rel, n_bad_bases)."""
    a, b = expand_bedgraph(a_lines), expand_bedgraph(b_lines)
    bad = len(set(a) ^ set(b))
    max_abs = max_rel = 0.0
    for k in set(a) & set(b):
        x, y = a[k], b[k]
        if x == y or (math.isnan(x) and math.isnan(y)):
            continue
        d = abs(x - y)
        max_abs, max_rel = max(max_abs, d), max(max_rel, d / max(abs(x), abs(y), 1e-300))
        bad += d > atol + rtol * abs(x)
    return bad == 0, max_abs, max_rel, bad


# Statistically gated columns (1-based): nucpos col 13 = "fuzziness", a local, often ill-conditioned
# L-BFGS-B fit. scipy 1.18 (C port) vs 1.2 (Fortran) agree to ~1e-6 for most records but ~1% of fits land
# in a different local optimum (redundant calls more often). The fit is chaotic: changing the input signal by
# ~1e-15 (2D vs row-wise FFT) moved the share of redundant calls within 1e-3 from 89% to 84%. So the gate uses
# robust statistics: median relative deviation <= 1e-4 and Pearson r >= 0.99 (plus the share is reported).
STAT_COLS = {'nucpos.bed.gz': [13], 'nucpos.redundant.bed.gz': [13]}
STAT_REL, STAT_MEDIAN, STAT_R = 1e-3, 1e-4, 0.99
STAT_MIN_N, STAT_SMALL_RTOL = 20, 0.05
COL_RTOL = {k: {c: math.inf for c in v} for k, v in STAT_COLS.items()}


def stat_gate(a_lines, b_lines, col):
    """Aggregate check of one column over records matched by (chrom, start)."""
    a = {tuple(l.split('\t')[:2]): float(l.split('\t')[col - 1]) for l in a_lines}
    b = {tuple(l.split('\t')[:2]): float(l.split('\t')[col - 1]) for l in b_lines}
    keys = sorted(set(a) & set(b))
    if not keys:
        return True, ''
    xs = [a[k] for k in keys]; ys = [b[k] for k in keys]
    if len(keys) < STAT_MIN_N:  # too few records for fractions / correlation: per-record 5% bound
        worst = max(abs(x - y) / max(abs(x), 1e-300) for x, y in zip(xs, ys))
        return worst <= STAT_SMALL_RTOL, f' col{col}: n={len(keys)} max rel {worst:.2g} (<= {STAT_SMALL_RTOL:g})'

    rels = sorted(abs(x - y) / max(abs(x), 1e-300) for x, y in zip(xs, ys))
    median = rels[len(rels) // 2]
    close = sum(r <= STAT_REL for r in rels) / len(keys)
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    sxx = sum((x - mx) ** 2 for x in xs); syy = sum((y - my) ** 2 for y in ys)
    r = sxy / math.sqrt(sxx * syy) if sxx > 0 and syy > 0 else 1.0
    ok = median <= STAT_MEDIAN and r >= STAT_R
    return ok, f' col{col}: median rel dev {median:.2g}, {close:.1%} within {STAT_REL:g}, r={r:.5f}'



def compare_bed_keyed(a_lines, b_lines, rtol, atol, col_rtol, allowed_extra):
    """Match records by (chrom, start); numeric fields compared with tolerance.

    Returns (ok, max_abs, max_rel, n_bad, extra_report).  Records present in only one file
    count as bad unless their (chrom, start) is listed in ``allowed_extra``.
    """
    a = {tuple(l.split('\t')[:2]): l.split('\t') for l in a_lines}
    b = {tuple(l.split('\t')[:2]): l.split('\t') for l in b_lines}
    only_a, only_b = set(a) - set(b), set(b) - set(a)
    unexplained = (only_a | only_b) - allowed_extra
    bad = len(unexplained)
    max_abs = max_rel = 0.0
    for k in set(a) & set(b):
        fa, fb = a[k], b[k]
        if fa == fb:
            continue
        if len(fa) != len(fb):
            bad += 1
            continue
        line_bad = False
        for col, (x, y) in enumerate(zip(fa, fb), start=1):
            if x == y:
                continue
            nx, ny = num(x), num(y)
            if nx is None or ny is None:
                line_bad = True
                continue
            if math.isnan(nx) and math.isnan(ny):
                continue
            d = abs(nx - ny)
            tol = col_rtol.get(col, rtol)
            if col not in col_rtol:
                max_abs, max_rel = max(max_abs, d), max(max_rel, d / max(abs(nx), abs(ny), 1e-300))
            if d > atol + tol * abs(nx):
                line_bad = True
        bad += line_bad
    rep = ''
    if only_a or only_b:
        rep = f' only_base={sorted(only_a)} only_new={sorted(only_b)} unexplained={sorted(unexplained)}'
    return bad == 0, max_abs, max_rel, bad, rep


def compare_tol(a_lines, b_lines, rtol, atol):
    """Return (ok, max_abs, max_rel, n_bad_lines)."""
    if len(a_lines) != len(b_lines):
        return False, math.inf, math.inf, abs(len(a_lines) - len(b_lines))
    max_abs = max_rel = 0.0
    bad = 0
    for la, lb in zip(a_lines, b_lines):
        if la == lb:
            continue
        fa, fb = la.split('\t'), lb.split('\t')
        if len(fa) != len(fb):
            bad += 1
            continue
        line_bad = False
        for x, y in zip(fa, fb):
            if x == y:
                continue
            nx, ny = num(x), num(y)
            if nx is None or ny is None:
                line_bad = True
                continue
            if math.isnan(nx) and math.isnan(ny):
                continue
            d = abs(nx - ny)
            r = d / max(abs(nx), abs(ny), 1e-300)
            max_abs, max_rel = max(max_abs, d), max(max_rel, r)
            if d > atol + rtol * abs(nx):
                line_bad = True
        bad += line_bad
    return bad == 0, max_abs, max_rel, bad


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('base_dir'); ap.add_argument('base_prefix')
    ap.add_argument('new_dir'); ap.add_argument('new_prefix')
    ap.add_argument('--rtol', type=float, default=None)
    ap.add_argument('--atol', type=float, default=0.0)
    ap.add_argument('--allow-extra', default=None,
                    help='TSV of chrom<TAB>start records allowed to appear in only one file '
                         '(documented consequences of bugs in the original, see BUGS.md)')
    args = ap.parse_args()
    allowed = set()
    if args.allow_extra:
        allowed = {tuple(l.split()[:2]) for l in open(args.allow_extra) if l.strip() and not l.startswith('#')}
    failed = 0
    for suf in SUFFIXES:
        a = os.path.join(args.base_dir, f'{args.base_prefix}.{suf}')
        b = os.path.join(args.new_dir, f'{args.new_prefix}.{suf}')
        if not os.path.exists(a):
            continue
        if not os.path.exists(b):
            print(f'MISSING    {suf}'); failed += 1; continue
        la, lb = read_lines(a), read_lines(b)
        if la == lb:
            print(f'IDENTICAL  {suf} ({len(la)} lines)')
            continue
        if args.rtol is None:
            ndiff = sum(x != y for x, y in zip(la, lb)) + abs(len(la) - len(lb))
            print(f'DIFFERENT  {suf} ({ndiff}/{len(la)} lines differ)'); failed += 1
            continue
        if 'bedgraph' in suf:
            ok, mabs, mrel, bad = compare_bedgraph_tol(la, lb, args.rtol, args.atol)
            unit = 'bases'
            rep = ''
        elif suf.endswith('.bed.gz'):
            ok, mabs, mrel, bad, rep = compare_bed_keyed(la, lb, args.rtol, args.atol,
                                                         COL_RTOL.get(suf, {}), allowed)
            for col in STAT_COLS.get(suf, []):
                sok, srep = stat_gate(la, lb, col)
                ok = ok and sok
                rep += srep
            unit = f'records (of {len(la)})'
        else:
            ok, mabs, mrel, bad = compare_tol(la, lb, args.rtol, args.atol)
            unit = f'lines (of {len(la)})'
            rep = ''
        tag = 'WITHIN_TOL' if ok else 'DIFFERENT '
        print(f'{tag} {suf} max_abs={mabs:.3g} max_rel={mrel:.3g} bad {unit}={bad}{rep}')
        failed += not ok
    for p in PLOTS:
        if not os.path.exists(os.path.join(args.new_dir, f'{args.new_prefix}.{p}')):
            print(f'MISSING    {p} (plot)'); failed += 1
    print('GATE', 'PASS' if failed == 0 else f'FAIL ({failed})')
    sys.exit(1 if failed else 0)


if __name__ == '__main__':
    main()
