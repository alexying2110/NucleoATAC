"""``nucleoatac`` command line entry point (kltk-style front end).

New style::

    nucleoatac run sample.bam [more.bam | dir/ | 'glob*.bam'] -p peaks.bed -f genome.fa [-o outdir]

Backward compatible (deprecated) style, handled by the original parsers in
:mod:`nucleoatac.cli`::

    nucleoatac run --bed peaks.bed --bam sample.bam --fasta genome.fa --out basename
    nucleoatac occ|vprocess|nuc|merge|nfr --flag value ...
"""

import os

# Parallelism comes from worker processes (--threads); keep BLAS/OpenMP single-threaded in
# every process (inherited by the spawned workers) to avoid oversubscription.
for _var in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_var, '1')

import argparse
import datetime
import shutil
import sys
import time
from typing import List, Optional

from nucleoatac import __version__
from nucleoatac.inputs import (GENOME_PWM, fasta_problem, normalize_genome, sample_name,
                               valid_bams, warn)

TOOL = 'nucleoatac'
STEP_COMMANDS = ('occ', 'vprocess', 'nuc', 'merge', 'nfr')
#: flags that only exist in the original `run` parser -> legacy invocation
LEGACY_RUN_FLAGS = ('--bed', '--bam', '--fasta', '--cores', '--write_all', '--exact_variance')

USAGE = f"""usage: {TOOL} <command> [args]

NucleoATAC {__version__}: nucleosome calling from paired-end ATAC-seq.

commands:
  run        full pipeline (occ -> vprocess -> nuc -> merge -> nfr) for one or more BAMs
  occ        nucleosome occupancy track and fragment-size model
  vprocess   process the V-plot used for nucleosome calling
  nuc        nucleosome positions and NucleoATAC signal tracks
  merge      merge occupancy peaks and nucleosome calls
  nfr        nucleosome-free regions

`{TOOL} <command> -h` shows the options of a command. Docs: docs/<command>.md
"""


def build_run_parser() -> argparse.ArgumentParser:
    """Parser for the new-style ``nucleoatac run``."""
    p = argparse.ArgumentParser(
        prog=f'{TOOL} run',
        description='Run the full NucleoATAC pipeline on one or more paired-end ATAC-seq BAMs.')
    p.add_argument('bams', nargs='*', metavar='BAM',
                   help='BAM files, globs or directories (indexed, paired-end).')
    p.add_argument('-b', '--bam', dest='bam_flag', nargs='+', default=[], metavar='BAM',
                   help='Explicit BAM inputs (same as positional).')
    p.add_argument('-p', '--peaks', required=True, metavar='BED',
                   help='Regions to analyse (broad, merged, non-overlapping open-chromatin regions).')
    p.add_argument('-f', '--fasta', required=True, metavar='FASTA',
                   help='Genome FASTA used for the alignments (indexed with samtools faidx).')
    p.add_argument('-o', '--out', default=None, metavar='DIR',
                   help='Output directory. Default: $PWD/<DATETIME>_nucleoatac')
    p.add_argument('-g', '--genome', default=None, metavar='NAME',
                   help='Genome name (hg38/grch38, hg19/grch37, mm10, mm39, mm9, chm13/t2t, dm6, '
                        'sacCer3). Only used to pick the default Tn5 PWM and for the metadata.')
    p.add_argument('-w', '--pwm', default=None, metavar='PWM',
                   help="Tn5 PWM: 'Human', 'Yeast' or a PWM file. Default: from --genome, else Human.")
    p.add_argument('-t', '--threads', type=int, default=1, metavar='N',
                   help='Worker processes for the per-region work. Default: 1')
    p.add_argument('-a', '--write-all', action='store_true',
                   help='Also write the raw and background NucleoATAC signal tracks.')
    p.add_argument('-x', '--exact-variance', action='store_true',
                   help='Use the original O(n^2) variance summation for nucleosome z-scores '
                        '(bit-identical to 0.3.4, much slower). Default: O(n) closed form.')
    return p


def default_out_dir() -> str:
    """``$PWD/<YYYYmmddTHHMMSS>_nucleoatac``."""
    return os.path.join(os.getcwd(), datetime.datetime.now().strftime('%Y%m%dT%H%M%S') + '_' + TOOL)


def write_metadata(out_dir: str, lines: List[str]) -> None:
    """Write ``<out>/NUCLEOATAC_METADATA.txt`` and echo the same text to stderr."""
    text = '\n'.join(lines) + '\n'
    with open(os.path.join(out_dir, TOOL.upper() + '_METADATA.txt'), 'w') as fh:
        fh.write(text)
    sys.stderr.write(text)


def run_new(argv: List[str]) -> int:
    """New-style ``nucleoatac run``; returns the exit status."""
    args = build_run_parser().parse_args(argv)
    try:
        genome = normalize_genome(args.genome)
    except ValueError as e:
        warn(f'{TOOL} run: {e}')
        return 1
    bams = valid_bams(args.bams + args.bam_flag)
    if not bams:
        warn(f'{TOOL} run: no valid BAM inputs')
        return 1
    for label, path in (('peaks', args.peaks),):
        if not os.path.isfile(path):
            warn(f'{TOOL} run: {label} file {path} not found')
            return 1
    problem = fasta_problem(args.fasta)
    if problem:
        warn(f'{TOOL} run: fasta {args.fasta}: {problem}')
        return 1
    if args.threads < 1:
        warn(f'{TOOL} run: --threads must be >= 1')
        return 1
    pwm = args.pwm or GENOME_PWM.get(genome, 'Human')
    out_dir = os.path.abspath(args.out or default_out_dir())
    created = not os.path.exists(out_dir)
    os.makedirs(out_dir, exist_ok=True)
    before = set(os.listdir(out_dir))
    # The original used `cores` = workers + 1 (one process is reserved for writing).
    cores = args.threads + 1
    meta = [f'date\t{datetime.datetime.now().isoformat(timespec="seconds")}',
            f'tool\t{TOOL} {__version__}',
            f'command\t{" ".join(sys.argv)}',
            f'bams\t{",".join(os.path.abspath(b) for b in bams)}',
            f'peaks\t{os.path.abspath(args.peaks)}',
            f'fasta\t{os.path.abspath(args.fasta)}',
            f'genome\t{genome}',
            f'pwm\t{pwm}',
            f'out\t{out_dir}',
            f'threads\t{args.threads}',
            f'write_all\t{args.write_all}',
            f'exact_variance\t{args.exact_variance}',
            'step_params\tdefaults of 0.3.4 (occ: upper=251 flank=60 min_occ=0.1 nuc_sep=120 '
            'ci=0.9 step=5; vprocess: lower=105 upper=251 flank=60 smooth=0.75; nuc: min_z=3 '
            'min_lr=0 nuc_sep=120 redundant_sep=25 sd=10; merge: sep=120 min_occ=0.1; '
            'nfr: max_occ=0.1 max_occ_upper=0.25)']
    write_metadata(out_dir, meta)
    from nucleoatac.pipeline import run_pipeline
    try:
        for bam in bams:
            prefix = os.path.join(out_dir, sample_name(bam))
            timings = {}
            t0 = time.time()
            warn(f'[{TOOL}] {sample_name(bam)}: start')
            run_pipeline(bam=bam, bed=args.peaks, fasta=args.fasta, out=prefix, cores=cores,
                         pwm=pwm, write_all=args.write_all, exact_variance=args.exact_variance,
                         log=lambda m: warn(f'[{TOOL}] {m}'), timings=timings)
            steps = ' '.join(f'{k}={v:.1f}s' for k, v in timings.items())
            warn(f'[{TOOL}] {sample_name(bam)}: done in {time.time() - t0:.1f}s ({steps})')
    except KeyboardInterrupt:
        warn(f'{TOOL}: interrupted, removing partial output')
        if created:
            shutil.rmtree(out_dir, ignore_errors=True)
        else:
            for f in set(os.listdir(out_dir)) - before:
                path = os.path.join(out_dir, f)
                shutil.rmtree(path, ignore_errors=True) if os.path.isdir(path) else os.remove(path)
        return 130
    return 0


def run_legacy(argv: List[str]) -> int:
    """Original 0.3.x interface (unchanged behaviour)."""
    from nucleoatac.cli import nucleoatac_parser, nucleoatac_main
    print('Command run:  ' + ' '.join(map(str, sys.argv)))
    print('nucleoatac version ' + __version__)
    print('start run at: ' + time.strftime('%Y-%m-%d %H:%M'))
    args = nucleoatac_parser().parse_args(argv)
    try:
        nucleoatac_main(args)
    except KeyboardInterrupt:
        sys.stderr.write('User interrupted nucleoatac.')
        return 0
    print('end run at: ' + time.strftime('%Y-%m-%d %H:%M'))
    return 0


def is_legacy_run(argv: List[str]) -> bool:
    """`run` called with the original flags (``--bed``/``--bam``/... and ``--out <basename>``)."""
    return any(a.split('=')[0] in LEGACY_RUN_FLAGS for a in argv)


def main(argv: Optional[List[str]] = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if not argv:
        sys.stderr.write(USAGE)
        return 1
    cmd, rest = argv[0], argv[1:]
    if cmd in ('-h', '--help'):
        sys.stdout.write(USAGE)
        return 0
    if cmd == '--version':
        print(f'{TOOL} {__version__}')
        return 0
    import matplotlib
    matplotlib.use('PS')
    if cmd == 'run':
        if is_legacy_run(rest):
            warn(f'{TOOL}: `run --bed/--bam/--fasta/--out` is the deprecated 0.3 interface; '
                 f'prefer `{TOOL} run <bam> -p <bed> -f <fasta> -o <dir>`')
            return run_legacy(argv)
        return run_new(rest)
    if cmd in STEP_COMMANDS:
        return run_legacy(argv)
    warn(f'{TOOL}: unknown command {cmd!r}')
    sys.stderr.write(USAGE)
    return 1


if __name__ == '__main__':
    sys.exit(main())
