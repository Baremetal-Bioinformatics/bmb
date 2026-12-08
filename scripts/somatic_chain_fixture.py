#!/usr/bin/env python3
"""Small, optional fixture differential test; no third-party packages."""
import gzip
import os
import re
from pathlib import Path
import subprocess
import sys
import tarfile
import tempfile

binary = sys.argv[1]
home = Path.home()
fixture = Path(os.environ.get('NOMICS_CHAIN_FIXTURE', home / 'omics/runs/somatic/m2-multi'))
ref = Path(os.environ.get('NOMICS_CHAIN_REFERENCE', home / 'omics/ref/GATK.GRCh38/Sequence/WholeGenomeFasta/Homo_sapiens_assembly38.fasta'))
if not fixture.is_dir() or not ref.is_file():
    print('SKIP chain fixture: m2-multi or reference absent')
    sys.exit(0)

def run(*args):
    result = subprocess.run([binary, 'somatic', *map(str, args)], check=True, stderr=subprocess.PIPE, text=True)
    return result.stderr

def content(p):
    if str(p).endswith('.tar.gz'):
        with tarfile.open(p) as t:
            return [(m.name, t.extractfile(m).read()) for m in t if m.isfile()]
    if str(p).endswith('.vcf.gz'):
        with gzip.open(p) as f:
            return [l for l in f if not l.startswith(b'##GATKCommandLine=')]
    return p.read_bytes()

def changed_fields(left_tar, right_tar):
    return sum(
        a != b
        for (_, left), (_, right) in zip(left_tar, right_tar)
        for lrow, rrow in zip(left.splitlines(), right.splitlines())
        for a, b in zip(lrow.split(b'\t'), rrow.split(b'\t'))
    )

with tempfile.TemporaryDirectory(prefix='nomics-chain-fixture-') as tmp:
    tmp = Path(tmp)
    fai_lengths = {}
    fai_path = Path(f'{ref}.fai')
    if fai_path.is_file():
        for line in fai_path.read_text().splitlines():
            fields = line.split('\t')
            if len(fields) >= 2:
                fai_lengths[fields[0]] = int(fields[1])
    # Collect merged 1-kb slices around oracle calls per chromosome (up to 40
    # non-overlapping windows per contig) so multi-group F1R2 contexts overlap
    # and make --orientation-order observable.
    oracle = next((fixture / 'oracle').glob('*.vcf.gz'))
    windows = {}
    with gzip.open(oracle, 'rt') as f:
        for line in f:
            if not line.startswith('#'):
                fields = line.split('\t')
                chrom, pos = fields[0], int(fields[1])
                start = max(0, pos - 500)
                end = pos + 500
                if chrom in fai_lengths:
                    end = min(end, fai_lengths[chrom])
                if end <= start:
                    continue
                chrom_wins = windows.setdefault(chrom, [])
                if chrom_wins and start <= chrom_wins[-1][1]:
                    chrom_wins[-1] = (chrom_wins[-1][0], max(chrom_wins[-1][1], end))
                elif len(chrom_wins) < 40:
                    chrom_wins.append((start, end))
    assert len(windows) >= 2
    beds = []
    for i, (chrom, chrom_wins) in enumerate(windows.items()):
        bed = tmp / f'g{i}.bed'
        bed.write_text(''.join(f'{chrom}\t{s}\t{e}\n' for s, e in chrom_wins))
        beds.append(bed)
    if len(beds) >= 3:
        beds[0].write_text(beds[0].read_text() + beds[1].read_text())
        beds.pop(1)  # exercise a summed multi-contig block as well as a single contig
    tumour = fixture / 'HCC1395_WES.multi.bam'
    normal = fixture / 'HCC1395BL_WES.multi.bam'
    pon = fixture / '1000g_pon.multi.vcf.gz'
    germ = fixture / 'af-only-gnomad.multi.vcf.gz'
    common = ['--reference', ref, '--panel-of-normals', pon, '--germline-resource', germ]

    def chain_args(outdir, order_beds, keep):
        cmd = ['--tumour', tumour, '--normal', normal, *common, '--pileup-resource', germ,
               '--tumour-label', 'T', '--normal-label', 'N', '--outdir', outdir]
        if keep:
            cmd.append('--keep-intermediates')
        for bed in beds:
            cmd += ['--intervals', bed]
        for bed in order_beds:
            cmd += ['--orientation-order', bed.stem]
        return cmd

    rev_order = list(reversed(beds))
    fwd_order = list(beds)

    chain_log = run('chain', *chain_args(tmp/'chain', rev_order, keep=True))
    serial_log = run('chain', *chain_args(tmp/'chain-serial', rev_order, keep=True), '--threads', 1)
    fused_log = run('chain', *chain_args(tmp/'chain-fused', rev_order, keep=False))
    fused_serial_log = run('chain', *chain_args(tmp/'chain-fused-serial', rev_order, keep=False), '--threads', 1)
    fwd_kept_log = run('chain', *chain_args(tmp/'chain-forward', fwd_order, keep=True))
    fwd_fused_log = run('chain', *chain_args(tmp/'chain-fused-forward', fwd_order, keep=False))

    expected_blocks = {}
    assert any(not row.startswith(b'#') for row in content(tmp/'chain/variant_calling/mutect2/T_vs_N/T_vs_N.mutect2.vcf.gz')), 'fixture must exercise nonempty calls'
    separate = tmp/'separate'
    separate.mkdir()
    p = 'T_vs_N.mutect2'
    vcfs, stats, archives, tp, np = [], [], {}, [], []
    for bed in beds:
        v = separate/f'{p}.{bed.stem}.vcf.gz'
        ar = separate/f'{p}.{bed.stem}.f1r2.tar.gz'
        expected_blocks[f'chain: calling and collecting pileups for {bed.stem}'] = run('mutect2', '--input', normal, '--input', tumour, '--normal-sample', 'HCC1395_HCC1395BL_WES', *common, '--intervals', bed, '--output', v, '--f1r2-tar-gz', ar)
        vcfs.append(v); stats.append(Path(str(v)+'.stats')); archives[bed.stem] = ar
        for bam, label, tables in [(tumour,'T',tp),(normal,'N',np)]:
            table = separate/f'{label}.mutect2.{bed.stem}.pileups.table'
            expected_blocks[f'chain: pileup {label}.{bed.stem}'] = run('get-pileup-summaries','--input',bam,'--reference',ref,'--variant',germ,'--intervals',bed,'--output',table)
            tables.append(table)
    def filter_counts(text):
        # Same block delimiter and filtered-by selection as somatic_chain_gate.sh.
        rows = [line.rstrip() for line in text.splitlines() if 'filtered by' in line]
        names = [line.split('filtered by: ')[1] for line in rows]
        assert rows and len(set(names)) == len(names), 'missing/duplicate filter rows'
        totals = [line for line in text.splitlines() if re.fullmatch(r'\d+ total reads filtered out of \d+ reads processed(?:; \d+ rows)?', line)]
        assert len(totals) == 1, 'missing/duplicate total'
        return rows, totals

    def check_log(log):
        blocks = {}
        key = None
        for line in log.splitlines():
            if line.startswith('chain:'):
                key = line
                if key in expected_blocks:
                    assert key not in blocks, f'duplicate block: {key}'
                    blocks[key] = []
            elif key in expected_blocks:
                blocks[key].append(line)
        assert blocks.keys() == expected_blocks.keys(), 'missing blocks'
        for key, expected in expected_blocks.items():
            actual = filter_counts('\n'.join(blocks[key]))
            assert len(actual[0]) == (12 if 'calling and collecting' in key else 11), key
            assert actual == filter_counts(expected), key
    for log in [chain_log, serial_log, fused_log, fused_serial_log, fwd_kept_log, fwd_fused_log]:
        check_log(log)
    # Prove the parser rejects the two historical failure modes and an incomplete block.
    first_key = next(iter(expected_blocks))
    for broken in [chain_log.replace(first_key, 'unlabelled', 1),
                   chain_log + '\n' + first_key + '\n' + expected_blocks[first_key],
                   chain_log.replace('read(s) filtered by:', 'missing row:', 1)]:
        try:
            check_log(broken)
        except AssertionError:
            pass
        else:
            raise AssertionError('log parser accepted a broken contract')
    print(f'PASS log contract: {len(expected_blocks)} unique complete blocks, parallel and serial')
    def repeated(flag, values):
        return [v for p in values for v in (flag,p)]
    raw = separate/f'{p}.vcf.gz'
    stat = Path(str(raw)+'.stats')
    priors = separate/f'{p}.artifactprior.tar.gz'
    run('merge-vcfs', *repeated('--input',vcfs), '--sequence-dictionary',ref.with_suffix('.dict'),'--output',raw)
    run('merge-mutect-stats', *repeated('--stats',stats),'--output',stat)
    run('learn-read-orientation-model',*repeated('--input',[archives[b.stem] for b in rev_order]),'--output',priors)
    for label, tables in [('T',tp),('N',np)]:
        run('gather-pileup-summaries',*repeated('--input',tables),'--sequence-dictionary',ref.with_suffix('.dict'),'--output',separate/f'{label}.mutect2.pileups.table')
    contam = separate/f'{p}.contamination.table'; seg = separate/f'{p}.segmentation.table'
    run('calculate-contamination','--input',separate/'T.mutect2.pileups.table','--matched-normal',separate/'N.mutect2.pileups.table','--output',contam,'--tumor-segmentation',seg)
    run('filter-mutect-calls','--variant',raw,'--stats',stat,'--reference',ref,'--orientation-bias-artifact-priors',priors,'--contamination-table',contam,'--tumor-segmentation',seg,'--output',separate/f'{p}.filtered.vcf.gz')

    # Explicitly assert the exact set of published (and, for --keep-intermediates,
    # work/) artifacts exists so a silently dropped output file cannot pass.
    expected_published = {
        f'variant_calling/mutect2/T_vs_N/{p}.vcf.gz',
        f'variant_calling/mutect2/T_vs_N/{p}.vcf.gz.stats',
        f'variant_calling/mutect2/T_vs_N/{p}.artifactprior.tar.gz',
        f'variant_calling/mutect2/T_vs_N/{p}.contamination.table',
        f'variant_calling/mutect2/T_vs_N/{p}.segmentation.table',
        f'variant_calling/mutect2/T_vs_N/{p}.filtered.vcf.gz',
        f'variant_calling/mutect2/T_vs_N/{p}.filtered.vcf.gz.filteringStats.tsv',
        'variant_calling/mutect2/T/T.mutect2.pileups.table',
        'variant_calling/mutect2/N/N.mutect2.pileups.table',
    }
    expected_work = {
        name
        for b in beds
        for name in (
            f'work/{p}.{b.stem}.vcf.gz',
            f'work/{p}.{b.stem}.vcf.gz.stats',
            f'work/{p}.{b.stem}.f1r2.tar.gz',
            f'work/T.mutect2.{b.stem}.pileups.table',
            f'work/N.mutect2.{b.stem}.pileups.table',
        )
    }

    def assert_exact_tree(root, expect_work):
        actual_files = {
            actual.relative_to(root).as_posix()
            for actual in root.rglob('*')
            if actual.is_file()
        }
        expected_files = expected_published | {'chain-timings.tsv'} | (expected_work if expect_work else set())
        assert actual_files == expected_files, (
            f'{root.name}: file set mismatch: missing={sorted(expected_files - actual_files)}, '
            f'unexpected={sorted(actual_files - expected_files)}'
        )
        if expect_work:
            assert not (root / 'work' / '.contigs').exists(), f'scratch .contigs left behind: {root}'
        else:
            assert not (root / 'work').exists(), f'fused run must leave no work/ dir: {root}'
        return expected_files

    for root, expect_work in (
        (tmp/'chain', True),
        (tmp/'chain-serial', True),
        (tmp/'chain-fused', False),
        (tmp/'chain-fused-serial', False),
    ):
        expected_files = assert_exact_tree(root, expect_work)
        for rel in sorted(expected_files - {'chain-timings.tsv'}):
            actual = root / rel
            assert content(actual) == content(separate / actual.name), f'{root.name}/{rel}'

    # Reverse all four reduction inputs: table/VCF/stats invariance in the gated regime;
    # orientation is compared separately and must match across fused, --keep-intermediates,
    # and standalone learn-read-orientation-model in BOTH orders.
    for tool, flag, files, output in [('merge-vcfs','--input',vcfs,raw),('merge-mutect-stats','--stats',stats,stat),('gather-pileup-summaries','--input',tp,separate/'T.mutect2.pileups.table')]:
        before = content(output)
        extra = [] if tool == 'merge-mutect-stats' else ['--sequence-dictionary',ref.with_suffix('.dict')]
        run(tool,*repeated(flag,reversed(files)),*extra,'--output',output)
        assert before == content(output), tool

    reversed_priors = content(priors)
    run('learn-read-orientation-model',*repeated('--input',[archives[b.stem] for b in fwd_order]),'--output',priors)
    forward_priors = content(priors)
    priors_rel = f'variant_calling/mutect2/T_vs_N/{p}.artifactprior.tar.gz'
    for root, expect_work in ((tmp/'chain-forward', True), (tmp/'chain-fused-forward', False)):
        assert_exact_tree(root, expect_work)
        assert content(root / priors_rel) == forward_priors, f'{root.name} forward priors mismatch'
    assert content(tmp/'chain-fused-forward'/f'variant_calling/mutect2/T_vs_N/{p}.filtered.vcf.gz') == content(tmp/'chain-forward'/f'variant_calling/mutect2/T_vs_N/{p}.filtered.vcf.gz')
    assert content(tmp/'chain-fused-forward'/f'variant_calling/mutect2/T_vs_N/{p}.filtered.vcf.gz.filteringStats.tsv') == content(tmp/'chain-forward'/f'variant_calling/mutect2/T_vs_N/{p}.filtered.vcf.gz.filteringStats.tsv')
    fused_rev_priors = content(tmp/'chain-fused' / priors_rel)
    fused_fwd_priors = content(tmp/'chain-fused-forward' / priors_rel)
    assert fused_rev_priors == reversed_priors, 'fused reversed priors mismatch'
    assert fused_fwd_priors == forward_priors, 'fused forward priors mismatch'
    assert forward_priors != reversed_priors, 'fixture must produce order-sensitive orientation priors'
    assert fused_fwd_priors != fused_rev_priors, 'fused path must preserve orientation-order sensitivity'
    print(f'PASS orientation reversal on fused path: {changed_fields(fused_fwd_priors, fused_rev_priors)} table fields changed in lockstep with --keep-intermediates and standalone reducer')
    print('PASS chain: exact published/intermediate file sets match separate subcommands; merge-order and orientation-order checks passed')

    # The two reference orientation archives are small and independent of full BAMs.
    golden = home/'omics/runs/somatic/S1-r1/golden'
    x = 'HCC1395_WES_vs_HCC1395BL_WES'
    directories = [golden/f'MUTECT2_PAIRED-{x}', golden/f'MUTECT2_PAIRED-{x}.2']
    inputs = [list(d.glob('*.f1r2.tar.gz')) for d in directories]
    if all(len(paths) == 1 for paths in inputs):
        inputs = [paths[0] for paths in inputs]
        run('learn-read-orientation-model',*repeated('--input',inputs),'--output',priors)
        forward = content(priors)
        run('learn-read-orientation-model',*repeated('--input',reversed(inputs)),'--output',priors)
        backward = content(priors)
        assert forward != backward, 'reference orientation order must remain observable'
        print(f'PASS reference orientation reversal changes {changed_fields(forward, backward)} table fields')
    else:
        print('SKIP reference orientation reversal: S1-r1 archives absent')
