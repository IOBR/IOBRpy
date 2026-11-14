"""Human SUPPA workflow using bundled event annotations and an optional GTF."""

import argparse
import csv
import gzip
import itertools
import json
import shutil
import subprocess
import sys
import tempfile
from importlib import resources
from contextlib import contextmanager, ExitStack
from pathlib import Path

import numpy as np
import pandas as pd
from iobrpy.utils.print_colorful_message import print_colorful_message


def _print_banner():
    print_colorful_message('#########################################################', 'blue')
    print_colorful_message(' IOBRpy: Immuno-Oncology Biological Research using Python', 'cyan')
    print_colorful_message(' If you encounter any issues, please report them at', 'cyan')
    print_colorful_message(' https://github.com/IOBR/IOBRpy/issues', 'cyan')
    print_colorful_message('#########################################################', 'blue')
    print(' Author: Haonan Huang, Dongqiang Zeng')
    print(' Email: interlaken@smu.edu.cn')
    print_colorful_message('#########################################################', 'blue')
    sys.stdout.flush()


def add_arguments(parser):
    parser.add_argument('-i', '--input', required=True,
                        help='Salmon root directory: read <input>/*/quant.sf and use each sample subdirectory name as its ID. Also accepts transcript TPM CSV/TSV/TXT[.gz].')
    parser.add_argument('-o', '--output', required=True, help='Output directory; existing result files are overwritten on rerun.')
    parser.add_argument('--gtf', help='Optional human GTF[.gz]; enables isoform PSI. Use matching GENCODE v44 annotation with the bundled IOE.')
    parser.add_argument('--ioe', help='Custom human IOE; default: bundled GENCODE v44 events.')


def _open_text(path):
    return gzip.open(path, 'rt', encoding='utf-8-sig', newline='') if str(path).endswith('.gz') else open(path, encoding='utf-8-sig', newline='')


@contextmanager
def _table_reader(path):
    with _open_text(path) as handle:
        header = handle.readline()
        try:
            delimiter = csv.Sniffer().sniff(header, delimiters=',\t').delimiter
        except csv.Error:
            delimiter = ',' if str(path).removesuffix('.gz').lower().endswith('.csv') else '\t'
        handle.seek(0)
        yield csv.reader(handle, delimiter=delimiter)


def _normalize(frame):
    frame.index = frame.index.astype(str).str.split('|', n=1).str[0]
    if frame.index.has_duplicates or (frame.index.str.strip() == '').any():
        raise ValueError('Transcript IDs must be nonempty and unique after removing pipe annotations.')
    if frame.columns.has_duplicates or any(not str(x).strip() for x in frame.columns):
        raise ValueError('Sample names must be nonempty and unique.')
    frame = frame.apply(pd.to_numeric, errors='raise')
    if frame.empty or not np.isfinite(frame.to_numpy()).all() or (frame < 0).any().any():
        raise ValueError('Transcript TPM must contain finite, nonnegative values without missing entries.')
    return frame


def read_tpm(path):
    path = Path(path)
    if path.is_dir():
        files = sorted(path.glob('*/quant.sf'))
        if not files:
            raise ValueError('No quant.sf files found at <input>/*/quant.sf in the Salmon directory.')
        samples = []
        transcript_ids = None
        for quant in files:
            data = pd.read_csv(quant, sep='\t', usecols=['Name', 'TPM'], dtype={'Name': str})
            frame = _normalize(data.set_index('Name').rename(columns={'TPM': quant.parent.name}))
            ids = set(frame.index)
            if transcript_ids is not None and ids != transcript_ids:
                raise ValueError('Salmon samples have different transcript sets; check reference consistency.')
            transcript_ids = ids
            samples.append(frame)
        return _normalize(pd.concat(samples, axis=1))
    with _table_reader(path) as reader:
        header = next(reader, None)
        first = next(reader, None)
        if header is None or first is None:
            raise ValueError('The transcript TPM matrix is empty.')
        if len(header) == len(first):
            columns = header[1:]
        elif len(header) + 1 == len(first):
            columns = header  # Native SUPPA header omits the transcript-ID column.
        else:
            raise ValueError('TPM header and data columns do not match.')
        ids, rows = [], []
        for row in itertools.chain([first], reader):
            if len(row) != len(columns) + 1:
                raise ValueError('Inconsistent number of columns in TPM matrix.')
            ids.append(row[0])
            rows.append(row[1:])
    return _normalize(pd.DataFrame(rows, index=ids, columns=columns))


def write_matrix(frame, path):
    with open(path, 'w', encoding='utf-8', newline='') as handle:
        handle.write('\t'.join(frame.columns) + '\n')
        frame.to_csv(handle, sep='\t', header=False, index=True, na_rep='nan')


def check_ioe(path, transcript_ids):
    required, event_ids = set(), set()
    complete = 0
    repeated_headers = 0
    with _open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        fields = {'event_id', 'alternative_transcripts', 'total_transcripts'}
        if not fields.issubset(reader.fieldnames or []):
            raise ValueError('IOE is missing required event/transcript columns.')
        for row in reader:
            if all(row.get(field) == field for field in reader.fieldnames):
                repeated_headers += 1
                continue
            event = row['event_id']
            if not event or event in event_ids:
                raise ValueError('IOE event IDs must be nonempty and unique; check merged headers/events.')
            event_ids.add(event)
            ids = set(row['total_transcripts'].split(','))
            alt = set(row['alternative_transcripts'].split(','))
            if '' in ids or not alt.issubset(ids):
                raise ValueError('Invalid alternative/total transcript lists in IOE.')
            required.update(ids)
            complete += ids.issubset(transcript_ids)
    if not complete:
        raise ValueError('No IOE events have all required transcripts in the TPM matrix. Check transcript-level input, annotation release and ID versions.')
    result = {'events': len(event_ids), 'complete_events': complete, 'removed_header_rows': repeated_headers,
              'required_transcripts': len(required), 'matched_transcripts': len(required & transcript_ids)}
    if complete != len(event_ids):
        print(f'Warning: only {complete}/{len(event_ids)} events have complete transcript coverage; unmatched events produce NA.', file=sys.stderr)
    return result


def _write_ioe(source, target):
    with _open_text(source) as handle, open(target, 'w', encoding='utf-8', newline='') as output:
        reader = csv.reader(handle, delimiter='\t')
        writer = csv.writer(output, delimiter='\t', lineterminator='\n')
        header = next(reader)
        writer.writerow(header)
        for row in reader:
            if row != header:
                writer.writerow(row)


def _check_gtf(path, transcript_ids):
    matched = set()
    with _open_text(path) as handle:
        for line in handle:
            if line.startswith('#'):
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) != 9 or fields[2] != 'exon':
                continue
            attrs = {}
            for item in fields[8].split(';'):
                pair = item.strip().split(None, 1)
                if len(pair) == 2:
                    attrs[pair[0]] = pair[1].strip('"')
            transcript = attrs.get('transcript_id')
            if attrs.get('gene_id') and transcript in transcript_ids:
                matched.add(transcript)
    if not matched:
        raise ValueError('GTF has no matching exon transcript IDs; use the same human annotation release as Salmon.')
    return len(matched)


def _run(script, arguments, log, expected):
    with open(log, 'w', encoding='utf-8') as handle:
        result = subprocess.run([sys.executable, str(script), *map(str, arguments)],
                                stdout=handle, stderr=subprocess.STDOUT, check=False)
    if result.returncode:
        raise RuntimeError(f'SUPPA failed (exit {result.returncode}); see {log}')
    for path in expected:
        if not path.is_file() or path.stat().st_size == 0:
            raise RuntimeError(f'SUPPA did not create {path}; see {log}')


def run(args):
    _print_banner()
    output = Path(args.output).resolve()
    if output.exists() and not output.is_dir():
        raise ValueError('Output path must be a directory.')
    tpm = read_tpm(args.input)
    gtf = Path(args.gtf).resolve() if args.gtf else None
    matched_gtf = _check_gtf(gtf, set(tpm.index)) if gtf else None
    with resources.as_file(resources.files('iobrpy.SUPPA').joinpath('suppa.py')) as script:
        with resources.as_file(resources.files('iobrpy.resources').joinpath('gencode.v44.all.events.ioe')) as bundled_ioe, ExitStack() as temporary:
            ioe = Path(args.ioe).resolve() if args.ioe else bundled_ioe
            if ioe.suffix != '.ioe':
                raise ValueError('Custom event annotation must be an uncompressed .ioe file.')
            coverage = check_ioe(ioe, set(tpm.index))
            annotation = ioe
            if coverage['removed_header_rows']:
                scratch = temporary.enter_context(tempfile.TemporaryDirectory(prefix='suppa-ioe-'))
                annotation = Path(scratch) / 'events.ioe'
                _write_ioe(ioe, annotation)
            output.mkdir(parents=True, exist_ok=True)
            tpm_path = output / 'transcript_tpm.tsv'
            write_matrix(tpm, tpm_path)
            event_dir = output / 'psiPerEvent'
            event_dir.mkdir(exist_ok=True)
            events = event_dir / 'events'
            print('Calculating event PSI...')
            _run(script, ['psiPerEvent', '-i', annotation, '-e', tpm_path, '-o', events, '-s'],
                 event_dir / 'psiPerEvent.log', [event_dir / 'events.psi', event_dir / 'events.tpm'])
            psi = pd.read_csv(event_dir / 'events.psi', sep='\t', index_col=0,
                              names=['event_id', *tpm.columns], header=0)
            if psi.empty or not np.isfinite(psi.to_numpy(dtype=float)).any():
                raise RuntimeError('SUPPA returned no finite event PSI values; inspect reference matching and expression.')
            if gtf:
                isoform_dir = output / 'psiPerIsoform'
                isoform_dir.mkdir(exist_ok=True)
                print('Calculating isoform PSI from supplied GTF...')
                with tempfile.TemporaryDirectory(prefix='suppa-gtf-', dir=isoform_dir) as scratch:
                    gtf_input = gtf
                    if gtf.suffix == '.gz':
                        gtf_input = Path(scratch) / 'annotation.gtf'
                        with gzip.open(gtf, 'rb') as source, open(gtf_input, 'wb') as target:
                            shutil.copyfileobj(source, target)
                    _run(script, ['psiPerIsoform', '-g', gtf_input, '-e', tpm_path,
                                  '-o', isoform_dir / 'isoforms'], isoform_dir / 'psiPerIsoform.log',
                         [isoform_dir / 'isoforms_isoform.psi'])
                    (isoform_dir / 'isoforms_isoform.psi').replace(isoform_dir / 'isoforms.psi')
            else:
                print('Skipping isoform PSI: --gtf was not supplied.')
            summary = {'input': str(Path(args.input).resolve()), 'ioe': str(ioe),
                       'reference': 'custom human IOE' if args.ioe else 'human GENCODE v44 / GRCh38 (bundled IOE)',
                       'gtf': str(gtf) if gtf else None, 'matched_gtf_transcripts': matched_gtf,
                       'coverage': coverage, 'samples': list(tpm.columns), 'sample_count': len(tpm.columns),
                       'event_psi': 'completed', 'isoform_psi': 'completed' if gtf else 'skipped'}
            summary['result_directories'] = {'psiPerEvent': 'psiPerEvent',
                                             'psiPerIsoform': 'psiPerIsoform' if gtf else None}
            (output / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n', encoding='utf-8')
    print(f'SUPPA results: {output}')
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    add_arguments(parser)
    args = parser.parse_args(argv)
    try:
        run(args)
    except (ValueError, OSError, RuntimeError) as exc:
        parser.exit(1, f'SUPPA error: {exc}\n')


if __name__ == '__main__':
    main()
