"""The full NucleoATAC pipeline: occ -> vprocess -> nuc -> merge -> nfr.

Each step is driven through the original argparse definitions (``nucleoatac.cli``), so the
steps receive exactly the arguments the original ``nucleoatac run`` passed them.
"""

from typing import Callable, Optional

STEPS = ('occ', 'vprocess', 'nuc', 'merge', 'nfr')


def run_pipeline(bam: str, bed: str, fasta: str, out: str, cores: int = 1, pwm: str = 'Human',
                 write_all: bool = False, exact_variance: bool = False,
                 log: Callable[[str], None] = print, timings: Optional[dict] = None) -> None:
    """Run all five steps for one sample; outputs are written as ``<out>.<suffix>``.

    ``timings`` (if given) receives the wall time in seconds of every step.
    """
    import time
    from nucleoatac.cli import nucleoatac_parser
    from nucleoatac.run_occ import run_occ
    from nucleoatac.run_vprocess import run_vprocess
    from nucleoatac.run_nuc import run_nuc
    from nucleoatac.merge import run_merge
    from nucleoatac.run_nfr import run_nfr

    parser = nucleoatac_parser()
    occ_args = parser.parse_args(['occ', '--bed', bed, '--bam', bam, '--fasta', fasta, '--pwm', pwm,
                                  '--out', out, '--cores', str(cores)])
    vprocess_args = parser.parse_args(['vprocess', '--sizes', out + '.nuc_dist.txt', '--out', out])
    nuc_list = ['nuc', '--bed', bed, '--bam', bam, '--out', out, '--cores', str(cores),
                '--occ_track', out + '.occ.bedgraph.gz', '--vmat', out + '.VMat',
                '--fasta', fasta, '--pwm', pwm, '--sizes', out + '.fragmentsizes.txt']
    if write_all:
        nuc_list.append('--write_all')
    if exact_variance:
        nuc_list.append('--exact_variance')
    nuc_args = parser.parse_args(nuc_list)
    merge_args = parser.parse_args(['merge', '--occpeaks', out + '.occpeaks.bed.gz',
                                    '--nucpos', out + '.nucpos.bed.gz', '--out', out])
    nfr_args = parser.parse_args(['nfr', '--bed', bed, '--occ_track', out + '.occ.bedgraph.gz',
                                  '--calls', out + '.nucmap_combined.bed.gz', '--out', out,
                                  '--fasta', fasta, '--pwm', pwm, '--bam', bam])
    plan = [
        ('occ', 'Step1: Computing Occupancy and Nucleosomal Insert Distribution', run_occ, occ_args),
        ('vprocess', 'Step2: Processing Vplot', run_vprocess, vprocess_args),
        ('nuc', 'Step3: Obtaining nucleosome signal and calling positions', run_nuc, nuc_args),
        ('merge', 'Step4: Making combined nucleosome position map', run_merge, merge_args),
        ('nfr', 'Step5: Calling NFR positions', run_nfr, nfr_args),
    ]
    for name, title, func, args in plan:
        log(('---------' + title + ' ').ljust(80, '-'))
        t = time.time()
        func(args)
        if timings is not None:
            timings[name] = time.time() - t
