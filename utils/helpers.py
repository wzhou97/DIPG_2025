#!/usr/bin/env python3
"""Input validation and FASTQ names for run.sh."""
from pathlib import Path
import argparse, csv, gzip, hashlib, json, math, os, shutil, subprocess, sys
HERE = Path(__file__).resolve().parent

ROOT = HERE.parent
KD_IDS = [f'{group}_H3K27me3_rep{rep}'
          for group in ('WT', 'H3K27MKD1', 'H3K27MKD2') for rep in (1, 2)]
PPC_IDS = ['EV1', 'EV2', 'OE1', 'OE2']
KD_COLUMNS = ['sample', 'group', 'replicate', 'gsm', 'run', 'r1', 'r2']


def select_samples(path, ids, columns):
    """Read a shared or workflow-specific TSV in the required replicate order."""
    selected = {}
    with Path(path).open(encoding='utf-8-sig', newline='') as stream:
        rows = csv.DictReader(stream, delimiter='\t')
        missing = set(columns) - set(rows.fieldnames or [])
        if missing:
            raise ValueError(f'{path}: missing columns {sorted(missing)}')
        for row in rows:
            name = row['sample']
            if name not in ids:
                continue
            if name in selected:
                raise ValueError(f'{path}: duplicate sample {name}')
            if None in row or any(not (row[c] or '').strip() or
                                  any(ch in row[c] for ch in '\t\r\n') for c in columns):
                raise ValueError(f'{path}: invalid fields for {name}')
            selected[name] = row
    missing = [name for name in ids if name not in selected]
    if missing:
        raise ValueError(f'{path}: missing samples {missing}')
    return [selected[name] for name in ids]


def file_info(path):
    path = Path(path).resolve()
    if not path.is_file() or not path.stat().st_size:
        raise ValueError(f'Missing or empty input: {path}')
    return [str(path), path.stat().st_size, path.stat().st_mtime_ns]

def prepare():
    ap = argparse.ArgumentParser()
    ap.add_argument('action', choices=['check', 'prepare'])
    for arg in ['samples', 'out', 'hg', 'fasta', 'raw-dir', 'scope', 'names']:
        ap.add_argument('--'+arg, required=True)
    ap.add_argument('--scale-factor', type=float, required=True)
    ap.add_argument('--threads', type=int, required=True)
    args = ap.parse_args()
    if args.threads < 1 or not math.isfinite(args.scale_factor) or args.scale_factor <= 0:
        raise ValueError('THREADS and SCALE_FACTOR must be positive')
    samples_path = Path(args.samples).resolve()
    samples = select_samples(samples_path, PPC_IDS, ['sample', 'r1', 'r2'])
    stats = []
    for sample in samples:
        for key in ['r1', 'r2']:
            path = Path(sample[key])
            if not path.is_absolute():
                path = (Path(args.raw_dir).resolve() if args.raw_dir else samples_path.parent)/path
            sample[key] = str(path.resolve())
            if any(c in sample[key] for c in '\t\r\n'):
                raise ValueError('Paths cannot contain tabs or newlines')
            stats.append(file_info(path))
            with gzip.open(path, 'rt') as f:
                lines = [f.readline().rstrip('\n\r') for _ in range(4)]
            if not lines[0].startswith('@') or not lines[2].startswith('+') or not lines[1] or len(lines[1]) != len(lines[3]):
                raise ValueError(f'Invalid first FASTQ record: {path}')
        if sample['r1'] == sample['r2']:
            raise ValueError('R1 and R2 must be different files')
    hg = str(Path(args.hg).resolve())
    if args.fasta:
        reference = [file_info(args.fasta)]
    else:
        suffixes = ['1', '2', '3', '4', 'rev.1', 'rev.2']
        reference = None
        for ext in ['bt2', 'bt2l']:
            paths = [Path(f'{hg}.{suffix}.{ext}') for suffix in suffixes]
            if all(path.is_file() and path.stat().st_size for path in paths):
                reference = [file_info(path) for path in paths]
                break
        if reference is None:
            raise ValueError('HG must be a complete Bowtie2 index prefix, or supply FASTA to build one')
    tools = ['SAMTOOLS', 'BAMCOVERAGE', 'BOWTIE2', 'TRIM_GALORE', 'CUTADAPT', 'FASTQC']
    if args.fasta: tools.append('BOWTIE2_BUILD')
    versions = {}
    for key in tools:
        tool = shutil.which(os.environ[key])
        if tool is None: raise ValueError(f'Missing tool: {os.environ[key]}')
        output = subprocess.check_output([tool, '--version'], stderr=subprocess.STDOUT).decode(errors='replace').strip()
        versions[key] = dict(path=str(Path(tool).resolve()), version=output)
    config = dict(samples=samples, input_stats=stats, reference=reference, hg=hg,
                  reference_mode='build' if args.fasta else 'index', scope=args.scope,
                  scale_factor=args.scale_factor, names=args.names,
                  bin_size=50, normalization='None', mapq=20, versions=versions,
                  code={p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                        for p in (ROOT / 'scripts/PPC_OE/run.sh', HERE / 'helpers.py')})
    print(json.dumps(config, indent=2), flush=True)
    if args.action == 'check':
        print('CHECK PASS: input headers, reference and tools available; no analysis started.')
        return
    out = Path(args.out).resolve()
    manifest = out/'results/config.json'
    if manifest.exists() and json.loads(manifest.read_text()) != config:
        raise ValueError('Configuration/input changed: use a new OUT directory.')
    manifest.write_text(json.dumps(config, indent=2))
    with (out/'results/samples.resolved.tsv').open('w') as f:
        for sample in samples:
            f.write('{sample}\t{r1}\t{r2}\n'.format(**sample))

def normalize_names(r1, r2, out1, out2, mode):
    # Restore original Illumina names from ENA comments when present.
    count = 0
    with gzip.open(r1, 'rt') as a, gzip.open(r2, 'rt') as b, gzip.open(out1+'.part','wt') as x, gzip.open(out2+'.part','wt') as y:
        while True:
            h1, h2 = a.readline(), b.readline()
            if not h1 and not h2: break
            records = []
            for h, stream in [(h1,a),(h2,b)]:
                seq, plus, qual = stream.readline(), stream.readline(), stream.readline()
                if not h.startswith('@') or not plus.startswith('+') or not seq.strip() or len(seq.strip()) != len(qual.strip()):
                    raise ValueError(f'Invalid or unequal paired FASTQ at pair {count+1}')
                fields = h.strip().split()
                name = fields[1] if mode == 'auto' and len(fields)>1 and ':' in fields[1] else fields[0][1:]
                if name.endswith(('/1','/2')): name = name[:-2]
                records.append((name,seq,qual))
            if records[0][0] != records[1][0]:
                raise ValueError(f'R1/R2 name mismatch at pair {count+1}')
            for dest, (name,seq,qual) in zip([x,y], records):
                dest.write('@'+name+'\n'+seq+'+\n'+qual)
            count += 1
    if not count: raise ValueError('No read pairs remain after trimming')
    Path(out1+'.part').replace(out1); Path(out2+'.part').replace(out2)
    print(f'Validated read pairs: {count}')

if __name__ == '__main__':
    if sys.argv[1] == 'kd-samples':
        rows = select_samples(sys.argv[2], KD_IDS, KD_COLUMNS)
        writer = csv.DictWriter(sys.stdout, KD_COLUMNS, delimiter='\t',
                                lineterminator='\n', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    elif sys.argv[1] == 'names':
        normalize_names(*sys.argv[2:])
    else:
        prepare()
