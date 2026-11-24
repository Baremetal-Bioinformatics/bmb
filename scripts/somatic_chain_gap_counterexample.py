#!/usr/bin/env python3
"""Audit fixture: compare one traversal with independent left/right traversals.
Run under lockf -k /tmp/nomics-heavy.lock. Requires samtools, bgzip and tabix only
for fixture construction. Fresh output directory required. No source-data writes.
"""
import argparse
import json
import re
from pathlib import Path
import subprocess
import tarfile


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('binary', type=Path)
    p.add_argument('out', type=Path)
    p.add_argument('--read-length', type=int, choices=[150, 500], default=500)
    p.add_argument('--right-start', type=int, default=1_000_000)
    p.add_argument('--gatk-jar', type=Path, help='also verify with the GATK 4.6.2.0 reference jar')
    p.add_argument('--java', default='java', help='Java 17 executable for the reference check')
    args = p.parse_args()
    if args.right_start < 1000:
        p.error('right-start must be at least 1000')
    right_start = args.right_start
    read_length = args.read_length
    left_length = min(200, read_length)
    pair_start = right_start + (100 if read_length == 150 else -20)
    offsets = [0, 101, *range(202,212)] if read_length == 150 else range(0,1010,101)
    expected_whole, expected_right = (4,2) if read_length == 150 else (5,3)
    length = max(2_000_000, ((right_start + 2099)//100)*100)
    args.out.mkdir()
    root = args.out.resolve()
    def run(*cmd):
        subprocess.run(list(map(str, cmd)), check=True)
    ref = root/'ref.fa'
    ref.write_text('>chr1\n' + ('A'*100+'\n')*(length//100))
    run('samtools', 'faidx', ref)
    run('samtools', 'dict', '-o', root/'ref.dict', ref)
    for sample in ['T', 'N']:
        sam = root/f'{sample}.sam'
        with sam.open('w') as f:
            f.write(f'@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:{length}\n@RG\tID:{sample}\tSM:{sample}\n')
            if sample == 'T':
                # Activity at 100 gives inactive/active/inactive left regions.
                for i in range(4):
                    bases = 'A'*99+'C'+'A'*(left_length-100)
                    f.write(f'left{i}\t0\tchr1\t1\t60\t{left_length}M\t*\t0\t0\t{bases}\t'+('D'*left_length)+f'\tRG:Z:{sample}\n')
                # Shared overlapping mates: clean_pairs caps equal BQ at 20,
                # making their later reference observations fail the F1R2 BQ>20 gate.
                for flag, tlen in [(99,read_length),(147,-read_length)]:
                    f.write(f'right\t{flag}\tchr1\t{pair_start}\t60\t{read_length}M\t=\t{pair_start}\t{tlen}\t'+('A'*read_length)+'\t'+('D'*read_length)+f'\tRG:Z:{sample}\n')
        run('samtools', 'view', '--no-PG', '-b', '-o', root/f'{sample}.bam', sam)
        run('samtools', 'index', root/f'{sample}.bam')
    plain = root/'resource.vcf'
    plain.write_text(f'##fileformat=VCFv4.2\n##contig=<ID=chr1,length={length}>\n##INFO=<ID=AF,Number=A,Type=Float,Description="AF">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
    resource = root/'resource.vcf.gz'
    with resource.open('wb') as out:
        subprocess.run(['bgzip', '-c', str(plain)], stdout=out, check=True)
    run('tabix', '-p', 'vcf', resource)
    left = 'chr1\t0\t300\n'
    right = ''.join(f'chr1\t{pos-1}\t{pos}\n' for pos in (right_start+offset for offset in offsets))
    for name, bed in [('whole',left+right),('left',left),('right',right)]:
        path = root/f'{name}.bed'
        path.write_text(bed)
        cmd = [args.binary.resolve(),'somatic','mutect2','--input',root/'N.bam','--input',root/'T.bam',
               '--normal-sample','N','--reference',ref,'--intervals',path,'--panel-of-normals',resource,
               '--germline-resource',resource,'--output',root/f'{name}.vcf.gz','--f1r2-tar-gz',root/f'{name}.tar.gz']
        with (root/f'{name}.log').open('w') as log:
            subprocess.run(list(map(str,cmd)),stderr=log,stdout=log,check=True)
    def members(name):
        with tarfile.open(root/f'{name}.tar.gz') as ar:
            return {m.name:ar.extractfile(m).read() for m in ar if m.isfile()}
    # Sum every histogram bin, excluding the depth coordinate column.
    def histograms(name):
        return {key:[tuple(map(int,line.split('\t')[1:])) for line in value.decode().splitlines()
                     if line and line.split('\t')[0].isdigit()]
                for key,value in members(name).items() if key.endswith('_histogram')}
    whole, l, r = map(histograms, ['whole','left','right'])
    assert whole and whole.keys() == l.keys() == r.keys()
    changed = []
    for key in whole:
        header = next(line.split('\t')[1:] for line in members('whole')[key].decode().splitlines() if line.startswith('depth\t'))
        assert len(whole[key]) == len(l[key]) == len(r[key])
        for i,(a,b,c) in enumerate(zip(whole[key],l[key],r[key])):
            for column, (x,y,z) in enumerate(zip(a,b,c)):
                if x != y+z:
                    changed.append(dict(member=key, depth=i+1, context=header[column],
                                        whole=x, left=y, right=z))
    # Six reads total cannot trigger the >50-read reservoir under any clipping.
    # This audit deliberately has zero draws; the determinism fixtures must not.
    total_reads = sum(sum(not line.startswith('@') for line in (root/f'{sample}.sam').read_text().splitlines())
                      for sample in ['T','N'])
    assert total_reads == 6 and total_reads <= 50
    for name, count in [('whole',6),('left',4),('right',2)]:
        totals = re.findall(r'(\d+) total reads filtered out of (\d+) reads processed',
                            (root/f'{name}.log').read_text())
        assert totals == [('0', str(count))], (name, totals)
    assert changed == [dict(member='./T.ref_histogram', depth=2, context='AAA', whole=expected_whole, left=0, right=expected_right)], changed
    result = dict(gap=right_start-301, longest_read_span=read_length, generator_calls=0, differences=changed)
    if args.gatk_jar:
        for name in ['whole','left','right']:
            cmd = [args.java, '-Xmx2g', '-jar', args.gatk_jar.resolve(), 'Mutect2',
                   '-R', ref, '-I', root/'N.bam', '-I', root/'T.bam', '-normal', 'N',
                   '-L', root/f'{name}.bed', '--panel-of-normals', resource,
                   '--germline-resource', resource, '--native-pair-hmm-threads', '1',
                   '-O', root/f'gatk-{name}.vcf.gz', '--f1r2-tar-gz', root/f'gatk-{name}.tar.gz']
            with (root/f'gatk-{name}.log').open('w') as log:
                subprocess.run(list(map(str, cmd)), stdout=log, stderr=log, check=True)
        def reference_count(name):
            data = next(v for k,v in members(f'gatk-{name}').items() if k.endswith('.ref_histogram'))
            rows = data.decode().splitlines()
            col = next(row.split('\t').index('AAA') for row in rows if row.startswith('depth\t'))
            return int(next(row.split('\t')[col] for row in rows if row.startswith('2\t')))
        counts = {name:reference_count(name) for name in ['whole','left','right']}
        assert counts == dict(whole=expected_whole, left=0, right=expected_right), counts
        result['gatk_depth2_AAA'] = counts
    (root/'result.json').write_text(json.dumps(result,indent=2)+'\n')
    print('PASS gap-only fresh-start counterexample:', json.dumps(result))

if __name__ == '__main__':
    main()
