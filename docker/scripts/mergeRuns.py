"""mergeRuns.py -- the tables of several runs of one cohort (release 0.4.1).

This module holds the one registry of a run folder's files: how each file is laid out, what its key is, which columns
hold paths, and how one sample's part of it is taken. `merge` (below) joins batches with it, and the developers'
comparison of two runs of a sample uses it too. Layouts:

  wide        one column per sample, a key column first (readcounts, classcounts, ...)
  rows        one row per sample (mappingstats, trimstats, samples.trimmed.csv)
  long        a `sample` column, key columns and value columns (classlengths, spike-in tables)
  annotation  one row per feature or gene, no sample column; a sample's part = the keys with reads in that sample
              (the counts come from the wide table named in `counts_from`)
  metrics     qc/metrics_long.tsv
  checks      qc/consistency_checks.tsv
  per_sample  one file per sample (BAMs, bedgraphs, trimmed reads, logs of the trimming and alignment)
  run         one file per run, the same in every run of a cohort (tables/)
"""
import argparse
import csv
import datetime as dt
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path


@dataclass(frozen=True)
class Table:
    path: str                       # relative to the run folder; {run} = the run id
    layout: str
    key: tuple = ()                 # key columns (wide/annotation: the first column; long: after `sample`)
    paths: tuple = ()               # columns that hold file paths (compared by file name only)
    counts_from: str = ''           # annotation: the wide table whose sample column tells which keys the sample has
    header: bool = True
    columns: tuple = field(default=())   # rows layout without a header: the column names
    merged: bool = True             # written by merge; False: not written, not compared in a merged folder
    sort: bool = False              # merge: rows sorted by key (as the pipeline writes it), else first occurrence


TABLES = (
    Table('{run}-readcounts.csv', 'wide', key=('feature',), sort=True),
    Table('{run}-classcounts.csv', 'wide', key=('rna_class',)),
    Table('{run}-classdistinctseqs.csv', 'wide', key=('rna_class',)),
    Table('{run}-featuredistinctseqs.csv', 'wide', key=('feature',)),
    Table('{run}-genecounts.csv', 'wide', key=('gene',)),
    Table('ribospike/{run}-readorigin.csv', 'wide', key=('read_origin',)),
    Table('ribospike/{run}-ribospike.csv', 'wide', key=('spike',)),
    Table('{run}-classlengths.csv', 'long', key=('rna_class',)),
    Table('ribospike/{run}-spikelengths.csv', 'long', key=('spike_type',)),
    Table('ribospike/{run}-ribospikeends.csv', 'long', key=('spike', 'end')),
    Table('ribospike/{run}-ribospikeends_exact.csv', 'long', key=('spike', 'end')),
    Table('{run}-mappingstats.csv', 'rows'),
    Table('{run}-trimstats.csv', 'rows',
          paths=('fastq', 'fastq_2', 'trimmed_fastq', 'trimmed_fastq2', 'merged_fastq')),
    Table('samples.trimmed.csv', 'rows', header=False, columns=('sample', 'group', 'trimmed_fastq'),
          paths=('trimmed_fastq',)),
    Table('{run}-featureclasses.csv', 'annotation', key=('feature',), counts_from='{run}-readcounts.csv', sort=True),
    Table('{run}-genelengths.csv', 'annotation', key=('gene',), counts_from='{run}-genecounts.csv'),
    Table('qc/metrics_long.tsv', 'metrics'),
    Table('qc/consistency_checks.tsv', 'checks'),
)

# One file per sample, found by name: <folder>/<sample>.<anything>. Files that compare_runs.py skips (logs with
# times, BAM indexes, HTML) are skipped here too (SKIPPED_ENDINGS).
PER_SAMPLE_FOLDERS = ('alignments', 'alignments/logs', 'bedgraph', 'bedgraph_full', 'trimmed', 'trimmed/logs')
SKIPPED_ENDINGS = ('.log', '.dimerlog', '.trimlog', '.bai', '.html')
UNORDERED_FOLDERS = ('bedgraph', 'bedgraph_full')     # the same lines in any order count as equal
RUN_FOLDER_FILES = 'tables'                            # identical in every run of a cohort
# merge: the folders whose files merge puts into the cohort folder as hard links (every <sample>.* file),
# the batch's own record kept under batches/<run_id>/, and what the cohort's QC report may differ in from a batch's
LINKED_FOLDERS = ('alignments', 'alignments/logs', 'alignments/unal', 'bedgraph', 'bedgraph_full', 'trimmed',
                  'trimmed/logs', 'metrics')
BATCH_RECORD = ('run_status.json', 'run_config.yaml', 'run.log', 'samples.csv', 'samples.trimmed.csv',
                'sample_sheet.csv', 'qc')
QC_RUN_OWN = ('prov.config', 'prov.samples', 'prov.sample_sheet', 'prov.pipeline_version')
SNAKEMAKE_START = 'Building DAG of jobs'               # written once by each snakemake call of run

# Not compared, not merged: run-level or with times and paths (the run's own record of itself).
NOT_COMPARED = ('run_status.json', 'run.log', 'run_config.yaml', 'samples.csv', 'sample_sheet.csv', 'check_truth.tsv',
                'qc/qc_metrics.json', 'qc/report_technical.html', 'qc/run_config.yaml', 'qc/mqc', 'logs', 'metrics',
                '.snakemake', 'ribospike/.snakemake_timestamp')

METRICS_KEY = ('section', 'metric_id', 'unit')         # qc/metrics_long.tsv: a sample's row is found by these
METRICS_IGNORED = ('run_id', 'pipeline_version')
CHECKS_KEY = ('check', 'subject')                      # qc/consistency_checks.tsv
RUN_SAMPLE = 'run'                                     # the `sample` of the run-level checks (C8, C9, ...)


def run_id(run_dir):
    """The run id: the run folder's name (it is also the prefix of the run's tables)."""
    return os.path.basename(os.path.normpath(run_dir))


def table_path(run_dir, table):
    return os.path.join(run_dir, table.path.format(run=run_id(run_dir)))


def read_table(path, table):
    """(header, rows as lists of strings) of a csv/tsv file; a file without a header gets table.columns."""
    delimiter = '\t' if path.endswith('.tsv') else ','
    with open(path, newline='') as f:
        rows = list(csv.reader(f, delimiter=delimiter))
    if table.header:
        return rows[0], rows[1:]
    return list(table.columns), rows


def read_once(path, table, cache):
    """read_table, kept in cache (a dict) when one is given, so that a table asked for many samples is read once."""
    if cache is None:
        return read_table(path, table)
    if path not in cache:
        cache[path] = read_table(path, table)
    return cache[path]


def number(value):
    """A table cell as a number when it is one ('' and 'nan' count as 0), else the string itself."""
    if value in ('', 'nan', 'NaN'):
        return 0.0
    try:
        return float(value)
    except ValueError:
        return value


def file_name(value):
    """A path column compared by its file name only (the folders differ between runs)."""
    return os.path.basename(value) if value else value


def samples_of(run_dir):
    """The samples of a run, in the order of its mappingstats table."""
    table = next(t for t in TABLES if t.path == '{run}-mappingstats.csv')
    header, rows = read_table(table_path(run_dir, table), table)
    return [row[header.index('sample')] for row in rows]


def sample_part(run_dir, table, sample, cache=None):
    """A sample's part of a registry table, in a form that compares as the plan's item 2 says:
    wide        {key: number}                  (rows of the union absent in one run count 0: see compare)
    long        {key: {column: number}}
    rows        {column: value}                (path columns by file name)
    annotation  {key: row}                     (only the keys with reads in the sample; numbers as numbers)
    metrics     {(section, metric_id, unit): value}
    checks      {(check, subject): row}        (without the run-level rows)
    None when the file does not exist. cache: see read_once."""
    path = table_path(run_dir, table)
    if not os.path.exists(path):
        return None
    header, rows = read_once(path, table, cache)
    if table.layout == 'wide':
        if sample not in header:
            return {}
        column = header.index(sample)
        return {row[0]: number(row[column]) for row in rows}
    if table.layout == 'long':
        keys = [header.index(k) for k in table.key]
        values = [i for i, name in enumerate(header) if name != 'sample' and name not in table.key]
        part = {}
        for row in rows:
            if row[header.index('sample')] == sample:
                part[tuple(row[i] for i in keys)] = {header[i]: number(row[i]) for i in values}
        return part
    if table.layout == 'rows':
        for row in rows:
            if row[header.index('sample')] == sample:
                return {name: file_name(value) if name in table.paths else number(value)
                        for name, value in zip(header, row)}
        return {}
    if table.layout == 'annotation':
        counts = sample_part(run_dir, Table(table.counts_from, 'wide'), sample, cache) or {}
        with_reads = {key for key, value in counts.items() if value != 0}
        # numbers as numbers: pandas writes a length as 1981.0 when another row of the run has none (seen 2026-11-19)
        return {row[0]: [number(value) if value else value for value in row] for row in rows if row[0] in with_reads}
    if table.layout == 'metrics':
        part = {}
        for row in rows:
            record = dict(zip(header, row))
            if record['sample'] == sample:
                part[tuple(record[k] for k in METRICS_KEY)] = number(record['value'])
        return part
    if table.layout == 'checks':
        part = {}
        for row in rows:
            record = dict(zip(header, row))
            if record['sample'] == sample:
                part[tuple(record[k] for k in CHECKS_KEY)] = row
        return part
    raise ValueError(f'unknown layout {table.layout}')


def compare_parts(table, a, b):
    """The differences between two parts of one sample (empty list: they agree), as the plan's item 2 says:
    wide and metrics: a key on one side only must be 0; long: missing keys and columns count 0."""
    if a is None and b is None:
        return []
    if a is None or b is None:
        return ['the file exists in one run only']
    differences = []
    if table.layout in ('wide', 'metrics'):
        for key in sorted(set(a) | set(b), key=str):
            va, vb = a.get(key, 0.0), b.get(key, 0.0)
            if va != vb:
                differences.append(f'{key}: {va} vs {vb}')
    elif table.layout == 'long':
        for key in sorted(set(a) | set(b), key=str):
            ra, rb = a.get(key, {}), b.get(key, {})
            for column in sorted(set(ra) | set(rb), key=str):
                va, vb = ra.get(column, 0.0), rb.get(column, 0.0)
                if va != vb:
                    differences.append(f'{key} {column}: {va} vs {vb}')
    elif table.layout == 'rows':
        if a != b:
            differences.append(f'{a} vs {b}')
    else:                                             # annotation, checks: the same keys, identical rows
        for key in sorted(set(a) | set(b), key=str):
            if a.get(key) != b.get(key):
                differences.append(f'{key}: {a.get(key)} vs {b.get(key)}')
    return differences


def per_sample_files(run_dir, sample):
    """{relative path: absolute path} of the files of one sample (PER_SAMPLE_FOLDERS), without the skipped ones."""
    found = {}
    for folder in PER_SAMPLE_FOLDERS:
        directory = os.path.join(run_dir, folder)
        if not os.path.isdir(directory):
            continue
        for name in sorted(os.listdir(directory)):
            path = os.path.join(directory, name)
            if os.path.isfile(path) and name.startswith(sample + '.') and not name.endswith(SKIPPED_ENDINGS):
                found[os.path.join(folder, name)] = path
    return found


# =============================================================================================================== merge
# merge OUT --sheet COHORT_SHEET RUN_DIR ... [--allow-missing S1,S2] [--copy]   (release 0.4.1)
# The batches of a cohort into one cohort folder laid out as a run folder: first every check (refusals
# M1-M14, nothing written), then in OUT.tmp/<name>/ the tables, the samples' files (hard links), the logs and the
# batches' records, the QC report made from them, the check of each sample against its batch, merge_status.json and the
# cohort summary, and only then the rename to OUT.

SETTINGS = ('species', 'paired_end', 'multimap', 'keep_classes', 'remove_multimap', 'remove_antisense',
            'count_ribospike')                                    # M7: result-relevant settings of run_config.yaml
SPIKE_TABLES = tuple(t.path for t in TABLES if t.path.startswith('ribospike/'))
GENE_TABLES = ('{run}-genecounts.csv', '{run}-genelengths.csv')
from sampleValues import SUMMARY_CLASSES  # noqa: E402  (the summary's classes; tests use mr.SUMMARY_CLASSES)
NAME = re.compile(r'^[A-Za-z][A-Za-z0-9_-]*$')                 # run's run-id rule (runCommand.NAME)


class Refused(Exception):
    """merge refuses: nothing is written (exit 2)."""


class Failed(Exception):
    """merge failed after its checks: OUT.tmp is removed (exit 1)."""


def say(message=''):
    print(message, flush=True)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def written(value):
    """A cell as merge writes it: a whole-valued number as an integer, anything else as read."""
    try:
        number_value = float(value)
    except ValueError:
        return value
    return str(int(number_value)) if number_value.is_integer() else value


def read_sheet_table(path):
    """(header, rows) of a sample sheet in run's dialect; qcCollect's reader, so that run's own is not touched."""
    import qcCollect
    return qcCollect.sheet_table(path)


@dataclass
class Batch:
    dir: str
    run_id: str
    status: dict
    config: dict
    qc: dict
    sheet: dict          # sample -> {column: value}, from the batch's sample_sheet.csv
    samples: list        # in the batch's order, from samples.csv


def load_batch(run_dir):
    import yaml
    run = Path(run_dir)
    qc_path = run / 'qc' / 'qc_metrics.json'
    header, rows = read_sheet_table(run / 'sample_sheet.csv')
    with open(run / 'samples.csv', newline='') as f:
        samples = [row[0] for row in csv.reader(f) if row]
    return Batch(dir=str(run), run_id=run_id(run), status=json.loads((run / 'run_status.json').read_text()),
                 config=yaml.safe_load((run / 'run_config.yaml').read_text()) or {},
                 qc=json.loads(qc_path.read_text()) if qc_path.exists() else {},
                 sheet={dict(zip(header, row)).get('sample'): dict(zip(header, row)) for row in rows},
                 samples=samples)


def resumed(batch):
    """True when the batch's run.log holds more than one Snakemake start, i.e. the run was resumed.
    (first_started_utc and started_utc differ in every run: they are taken before and after the preparation.)"""
    log = Path(batch.dir) / 'run.log'
    return log.exists() and log.read_text(errors='replace').count(SNAKEMAKE_START) > 1


def provenance(batch, key):
    return batch.qc.get('provenance', {}).get(key)


def merge_version():
    """The version of this merge (runCommand.pipeline_version: VERSION, the code fingerprint, the commit)."""
    import runCommand
    return runCommand.pipeline_version()


def find_run_dirs(paths):
    """The run folders as given (resolved); M11 for a path that is not one, naming an inner run folder if there is."""
    problems, found = [], []
    for given in paths:
        path = Path(given).resolve()
        if not (path / 'run_status.json').exists():
            inner = [p for p in path.glob('*/run_status.json')] if path.is_dir() else []
            hint = f' (did you mean {inner[0].parent}?)' if len(inner) == 1 else ''
            problems.append(f'M11: {given} is not a run folder: no run_status.json{hint}')
        elif path in found:
            problems.append(f'M11: {given} is given twice')
        else:
            found.append(path)
    return found, problems


def check_cohort_sheet(path):
    """(header, rows by sample in sheet order, M12 problems) of the cohort sheet; rows are None if it is unusable."""
    try:
        header, rows = read_sheet_table(path)
    except (OSError, UnicodeDecodeError, ValueError) as error:
        return [], None, [f'M12: the cohort sheet {path} cannot be read: {error}']
    missing = [c for c in ('sample', 'fastq_file') if c not in header]
    if missing:
        return header, None, [f'M12: the cohort sheet {path} has no column {", ".join(missing)}']
    sheet, seen = {}, {}
    for row in rows:
        record = dict(zip(header, row))
        name = record.get('sample', '')
        seen.setdefault(name.lower(), []).append(name)
        sheet[name] = record
    twice = [' / '.join(names) for names in seen.values() if len(names) > 1]
    problems = ['M12: sample names given more than once in the cohort sheet (also differing only in case): '
                + '; '.join(twice)] if twice else []
    return header, sheet, problems


def same_values(batches, label, value_of, problems):
    """One problem naming the first two batches whose values differ."""
    first = batches[0]
    for batch in batches[1:]:
        if value_of(batch) != value_of(first):
            problems.append(f'{label} differs: {first.run_id} {value_of(first)!r}, {batch.run_id} {value_of(batch)!r}')
            return


def tables_files(batch):
    folder = Path(batch.dir) / RUN_FOLDER_FILES
    return {p.name: sha256(p) for p in sorted(folder.iterdir())} if folder.is_dir() else {}


def expected_tables(config):
    """The registry tables merge writes that the settings call for."""
    tables = [t for t in TABLES if t.merged and t.layout != 'checks']
    if not config.get('count_ribospike', True):
        tables = [t for t in tables if t.path not in SPIKE_TABLES]
    if not (config.get('remove_multimap') and config.get('remove_antisense')):
        tables = [t for t in tables if t.path not in GENE_TABLES]
    return tables


def refusals(batches, sheet, allow_missing, version):
    """Every problem of M1-M10 (M11 and M12 are found before, and reported with these), as a list of strings."""
    problems = []
    for b in batches:                                                                  # M1, M2
        status, verdict = b.status.get('status'), b.status.get('verdict', '')
        if status == 'running':
            problems.append(f'M1: {b.run_id} is running, or was stopped hard (see sacct)')
        elif status != 'finished':
            problems.append(f'M1: {b.run_id} is not finished ({status})')
        elif verdict.startswith('RESULTS NOT CHECKED'):
            problems.append(f'M2: {b.run_id} ran with the QC report switched off (qc_report: false); '
                            'merge needs its checks and metrics')
        elif not verdict.startswith('RESULTS VALID'):
            problems.append(f'M2: {b.run_id}: {verdict}')
    in_batches = {}                                                                    # M3
    for b in batches:
        for s in b.samples:
            in_batches.setdefault(s.lower(), []).append((s, b.run_id))
    for entries in in_batches.values():
        if len(entries) > 1:
            problems.append('M3: a sample in two batches: ' + ', '.join(f'{s} ({r})' for s, r in entries))
    if sheet is not None:                                                              # unusable: M12 says why
        for s, r in (e[0] for e in in_batches.values()):
            if s not in sheet:
                problems.append(f'M3: {s} ({r}) is not in the cohort sheet')
        present = {s for entries in in_batches.values() for s, _ in entries}
        for s in sheet:
            if s not in present and s not in allow_missing:
                problems.append(f'M3: {s} is in no batch (name it in --allow-missing if it is knowingly absent)')
        for s in allow_missing:
            if s not in sheet:
                problems.append(f'M3: --allow-missing {s} is not in the cohort sheet')
            elif s in present:
                problems.append(f'M3: --allow-missing {s} is in a batch')
        for b in batches:                                                                  # M4
            for s in b.samples:
                for column in ('fastq_file', 'fastq_file2'):
                    if s in sheet and b.sheet.get(s, {}).get(column, '') != sheet[s].get(column, ''):
                        problems.append(f'M4: {s} {column}: {b.sheet.get(s, {}).get(column, "")!r} in {b.run_id}, '
                                        f'{sheet[s].get(column, "")!r} in the cohort sheet')
    versions = {b.status.get('pipeline_version', {}).get('version') for b in batches}  # M5
    if len(versions) > 1 or version['version'] not in versions:
        problems.append('M5: version differs: ' + ', '.join(
            f'{b.run_id} {b.status.get("pipeline_version", {}).get("version")}' for b in batches)
            + f', merge {version["version"]}')
    same_values(batches, 'M5: code fingerprint', lambda b: b.status.get('pipeline_version', {}).get('code_fingerprint'),
                problems)
    for b in batches:
        fingerprint = str(b.status.get('pipeline_version', {}).get('code_fingerprint'))
        if fingerprint == 'unknown' or fingerprint.startswith('unavailable'):
            problems.append(f'M5: {b.run_id} has no code fingerprint ({fingerprint})')
    for b in batches:                                                                  # M6
        if not provenance(b, 'prov.reference_build'):
            problems.append(f'M6: {b.run_id}: its references have no MANIFEST, so they cannot be identified')
    same_values(batches, 'M6: references (MANIFEST)', lambda b: provenance(b, 'prov.reference_build'), problems)
    for key in SETTINGS:                                                               # M7
        same_values(batches, f'M7: {key}', lambda b: b.config.get(key), problems)
    same_values(batches, 'M8: tables/', tables_files, problems)                       # M8
    same_values(batches, 'M8: the gene-symbol table',
                lambda b: (provenance(b, 'prov.class_tables') or {}).get('gene_symbols', {}).get('sha256'), problems)
    for table in [t for t in TABLES if t.merged and t.layout != 'checks']:          # M9
        lacking = [b for b in batches if not os.path.exists(table_path(b.dir, table))]
        if lacking and len(lacking) < len(batches):
            problems.append(f'M9: {table.path} is missing in {", ".join(b.dir for b in lacking)}')
        elif lacking and table in expected_tables(batches[0].config):
            problems.append(f'M9: {table.path} is missing in every batch, but the settings call for it')
    annotation = next(t for t in TABLES if t.path == '{run}-featureclasses.csv')       # M10
    rows = {}
    for b in batches:
        path = table_path(b.dir, annotation)
        if os.path.exists(path):
            for row in read_table(path, annotation)[1]:
                as_numbers = [number(v) if v else v for v in row]
                if rows.setdefault(row[0], (as_numbers, b.run_id))[0] != as_numbers:
                    problems.append(f'M10: feature {row[0]} differs between {rows[row[0]][1]} and {b.run_id}')
    return problems


# ----------------------------------------------------------------------------- writing
def write_csv(path, header, rows, delimiter=','):
    """header None: no header line (samples.trimmed.csv)."""
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, 'w', newline='') as f:
        writer = csv.writer(f, delimiter=delimiter, lineterminator='\n')
        if header is not None:
            writer.writerow(header)
        writer.writerows(rows)


def join_wide(table, batches, samples, out):
    """One column per sample (sheet order); rows sorted or in first occurrence; a row a batch lacks = 0."""
    key_name, keys, values = None, [], {}
    for b in batches:
        header, rows = read_table(table_path(b.dir, table), table)
        key_name = key_name or header[0]
        for row in rows:
            if row[0] not in values:
                keys.append(row[0])
                values[row[0]] = {}
            values[row[0]].update(zip(header[1:], row[1:]))
    if table.sort:
        keys = sorted(keys)
    write_csv(table_path(out, table), [key_name] + samples,
              [[k] + [written(values[k].get(s, '0')) for s in samples] for k in keys])


def join_long(table, batches, batch_of, samples, out):
    """The samples' rows in sheet order; the union of value columns (numeric names in numeric order), missing = 0."""
    key_columns, value_columns, rows_of = ['sample'] + list(table.key), [], {s: [] for s in samples}
    for b in batches:
        header, rows = read_table(table_path(b.dir, table), table)
        value_columns += [c for c in header if c not in key_columns and c not in value_columns]
        for row in rows:
            record = dict(zip(header, row))
            if batch_of.get(record['sample']) is b:
                rows_of[record['sample']].append(record)
    if value_columns and all(c.isdigit() for c in value_columns):
        value_columns.sort(key=int)
    write_csv(table_path(out, table), key_columns + value_columns,
              [[r[c] for c in key_columns] + [written(r.get(c, '0')) for c in value_columns]
               for s in samples for r in rows_of[s]])


def join_rows(table, batches, batch_of, samples, out, delimiter=','):
    """One row (or, metrics, several) per sample, in sheet order; the batches must have the same columns."""
    header, rows_of = None, {s: [] for s in samples}
    for b in batches:
        their_header, rows = read_table(table_path(b.dir, table), table)
        if header is None:
            header = their_header
        elif their_header != header:
            raise Failed(f'{table.path}: the columns of {b.run_id} differ from those of {batches[0].run_id}')
        for row in rows:
            s = row[header.index('sample')]
            if batch_of.get(s) is b:
                rows_of[s].append(row)
    write_csv(table_path(out, table), header if table.header else None, [r for s in samples for r in rows_of[s]],
              delimiter)


def join_annotation(table, batches, out):
    """The union of rows, sorted by key; overlapping rows agree (M10)."""
    header, rows = None, {}
    for b in batches:
        their_header, their_rows = read_table(table_path(b.dir, table), table)
        header = header or their_header
        for row in their_rows:
            rows.setdefault(row[0], [written(v) for v in row])
    write_csv(table_path(out, table), header, [rows[k] for k in sorted(rows)])


def make_gene_tables(name, out):
    """The gene tables of the cohort from its merged counts, as the Snakefile's rule collapse_genes makes them."""
    command = [sys.executable, str(Path(__file__).with_name('collapseGenes.py')),
               '--readcounts', str(Path(out) / f'{name}-readcounts.csv'),
               '--featureclasses', str(Path(out) / f'{name}-featureclasses.csv'),
               '--rna-classes', str(Path(out) / 'tables' / 'rna_classes.tsv'), '--output', str(Path(out) / name)]
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        raise Failed('collapseGenes.py failed: ' + (result.stderr or result.stdout).strip()[-500:])


def write_tables(batches, batch_of, samples, sheet_header, sheet, out):
    name = run_id(out)
    for table in TABLES:
        if not table.merged or table.layout in ('metrics', 'checks') or not os.path.exists(table_path(batches[0].dir, table)):
            continue                                     # qc/: made by make_qc from the cohort folder
        if table.path in GENE_TABLES:
            continue                                     # made from the merged counts below
        if table.layout == 'wide':
            join_wide(table, batches, samples, out)
        elif table.layout == 'long':
            join_long(table, batches, batch_of, samples, out)
        elif table.layout == 'rows':
            join_rows(table, batches, batch_of, samples, out)
        elif table.layout == 'annotation':
            join_annotation(table, batches, out)
    shutil.copytree(Path(batches[0].dir) / RUN_FOLDER_FILES, Path(out) / RUN_FOLDER_FILES)
    config = batches[0].config
    if config.get('remove_multimap') and config.get('remove_antisense'):
        make_gene_tables(name, out)
    write_csv(Path(out) / 'sample_sheet.csv', sheet_header, [[sheet[s].get(c, '') for c in sheet_header] for s in samples])
    rows = {}
    for b in batches:                                    # samples.csv as run writes it, the cohort's samples in sheet order
        for line in (Path(b.dir) / 'samples.csv').read_text().splitlines():
            if line.strip():
                rows.setdefault(line.split(',')[0], line)
    (Path(out) / 'samples.csv').write_text(''.join(rows[s] + '\n' for s in samples))


def record_names(batches):
    """The folder of each batch's record under batches/: its run id, with _<position> when run ids repeat (test runs)."""
    ids = [b.run_id for b in batches]
    return [r if ids.count(r) == 1 else f'{r}_{i + 1}' for i, r in enumerate(ids)]


def put(source, target, copy):
    """target as a hard link to source, or (copy) as a copy of it."""
    target.parent.mkdir(parents=True, exist_ok=True)
    if copy:
        shutil.copy2(source, target)
        return
    try:
        os.link(source, target)
    except OSError as error:
        raise Failed(f'cannot hard-link {source} ({error.strerror}); give --copy to copy the files instead')


def write_run_files(batches, batch_of, samples, out, copy):
    """The samples' files (LINKED_FOLDERS), the logs and the batches' records.
    Returns [(source, target)] of every file linked or copied."""
    out, done = Path(out), []
    for folder in LINKED_FOLDERS:
        if any((Path(b.dir) / folder).is_dir() for b in batches):
            (out / folder).mkdir(parents=True, exist_ok=True)          # also an empty one, as in a run folder
        for s in samples:
            directory = Path(batch_of[s].dir) / folder
            if directory.is_dir():
                for source in sorted(directory.iterdir()):
                    if source.is_file() and source.name.startswith(s + '.'):
                        done.append((source, out / folder / source.name))
    for b, record in zip(batches, record_names(batches)):             # batches/<run_id>/: the batch's own record
        for name in BATCH_RECORD:
            source = Path(b.dir) / name
            files = sorted(p for p in source.rglob('*') if p.is_file()) if source.is_dir() else [source]
            done += [(f, out / 'batches' / record / f.relative_to(b.dir)) for f in files if f.exists()]
    for source, target in done:
        put(source, target, copy)
    names = sorted({p.name for b in batches if (Path(b.dir) / 'logs').is_dir() for p in (Path(b.dir) / 'logs').iterdir()
                    if p.is_file()})
    for name in names:                                                 # logs/: one block per batch, in batch order
        (out / 'logs').mkdir(exist_ok=True)
        with open(out / 'logs' / name, 'w') as f:
            for b in batches:
                if (Path(b.dir) / 'logs' / name).is_file():
                    f.write((Path(b.dir) / 'logs' / name).read_text(errors='replace'))
    return done


def make_qc(batches, out, final):
    """qc/ of the cohort folder out: qcCollect and qcReport run on it as the Snakefile's rules qc_collect and qc_report
    run them on a run folder. final: the folder's path after the rename, for qc/run_config.yaml.
    Returns qcCollect's summary line."""
    import runCommand
    import yaml
    out, name, pipeline = Path(out), Path(out).name, runCommand.PIPELINE_DIR
    source = Path(batches[0].dir) / 'qc' / 'run_config.yaml'
    if not source.exists():
        raise Failed(f'{source} is missing: the QC report of the cohort is made with the settings the batches ran with')
    config = dict(yaml.safe_load(source.read_text()), output_prefix=name, report_title=name, samples='samples.csv')
    (out / 'qc').mkdir(exist_ok=True)
    (out / 'qc' / 'run_config.yaml').write_text(yaml.safe_dump(dict(config, input_dir=str(final)), sort_keys=False))
    work_config = out.parent / 'qc_config.yaml'                       # in OUT.tmp, removed with it
    work_config.write_text(yaml.safe_dump(dict(config, input_dir=str(out)), sort_keys=False))
    scripts, lines = Path(__file__).resolve().parent, []
    for script, options in (('qcCollect.py', ['--config', str(work_config), '--qc-dir', str(pipeline / 'qc'),
                                              '--version-file', str(pipeline / 'VERSION')]),
                            ('qcReport.py', ['--qc-dir', str(pipeline / 'qc'), '--title', name])):
        result = subprocess.run([sys.executable, str(scripts / script), '--output', name, *options], cwd=out.parent,
                                capture_output=True, text=True)
        if result.returncode != 0:
            raise Failed(f'{script} failed: ' + (result.stderr or result.stdout).strip()[-500:])
        lines += result.stdout.splitlines()[:1]
    work_config.unlink()
    return lines[0] if lines else ''


def check_merged(batches, batch_of, samples, out):
    """Each sample's part of every merged table equals its part in its batch (as two runs of a sample are compared)."""
    problems = []
    for table in TABLES:
        if not table.merged:
            continue
        cache = {}                  # this table's files (merged and batches), each read once; dropped at the next table
        for s in samples:
            merged, batch = sample_part(out, table, s, cache), sample_part(batch_of[s].dir, table, s, cache)
            for text in compare_parts(table, merged, batch):
                problems.append(f'{table.path} {s}: {text}')
        if table.layout == 'wide' and os.path.exists(table_path(out, table)):
            header = read_table(table_path(out, table), table)[0]
            if header[1:] != samples:
                problems.append(f'{table.path}: the sample columns are not the merged samples')
    # qc/metrics_long.tsv is made by qcCollect (make_qc), which writes 0 rows for classes only other samples
    # have, so it can have more rows than the batches together; the comparison above counts a missing row as 0
    if problems:
        raise Failed('the merged tables differ from the batches:\n  ' + '\n  '.join(problems[:20]))
    return ['each sample\'s part of every merged table equals its part in its batch (mergeRuns.compare_parts)',
            'every wide table has one column per sample']


def qc_differences(batches, batch_of, samples, out):
    """How the cohort's qc_metrics.json differs from the batches'; empty: it agrees."""
    merged = json.loads((Path(out) / 'qc' / 'qc_metrics.json').read_text())
    problems = []

    def own(qc, s):                         # a sample's warnings
        return [w for w in qc.get('warnings', []) if w.get('sample') == s]

    def run_level(qc):                      # the run-level warnings, as a set
        return {json.dumps(w, sort_keys=True) for w in qc.get('warnings', []) if not w.get('sample')}

    def run_checks(qc):
        return {(c['id'], str(c.get('subject'))): c['status'] for c in qc.get('checks', []) if not c.get('sample')}

    def records(qc, s, kind):
        return {r['id']: r for r in qc.get('samples', {}).get(s, {}).get(kind, [])}

    def empty(record):                      # a 0 metric, an empty top list, a histogram of zeros
        return record.get('value') in (0, []) if 'value' in record else not any(record.get('y', []))

    for s in samples:
        b = batch_of[s]
        for kind in ('metrics', 'distributions'):
            mine, theirs = records(merged, s, kind), records(b.qc, s, kind)
            # qcCollect writes empty records for classes and spike-ins that only other samples have, as one run of all
            # samples does (tested on the synthetic level A samples, 2026-12-17); every other record must be the batch's
            if any(mine.get(k) != r for k, r in theirs.items()) or not all(empty(mine[k]) for k in set(mine) - set(theirs)):
                problems.append(f'{s}: its {kind} differ from those in {b.run_id}')
        if own(merged, s) != own(b.qc, s):
            problems.append(f'{s}: its warnings differ from those in {b.run_id}')
    first, mine = batches[0].qc.get('provenance', {}), merged.get('provenance', {})
    for key in sorted(set(first) | set(mine)):
        if key not in QC_RUN_OWN and first.get(key) != mine.get(key):
            problems.append(f'{key} differs from {batches[0].run_id}\'s')
    if run_level(merged) != set().union(*(run_level(b.qc) for b in batches)):
        problems.append('the run-level warnings are not those of the batches')
    if run_checks(merged) != run_checks(batches[0].qc):
        problems.append(f'the run-level checks differ from {batches[0].run_id}\'s')
    return problems


def check_qc_and_files(batches, batch_of, samples, out, done, copy):
    """The cohort's qc_metrics.json against the batches', the linked files against theirs, and the report made."""
    problems = [f'qc/qc_metrics.json: {p}' for p in qc_differences(batches, batch_of, samples, out)]
    for source, target in done:
        same = target.stat().st_size == source.stat().st_size if copy else os.path.samefile(source, target)
        if not same:
            problems.append(f'{target.relative_to(out)} is not {"a copy of" if copy else "the same file as"} {source}')
    if not (Path(out) / 'qc' / 'report_technical.html').exists():
        problems.append('qc/report_technical.html was not made')
    if problems:
        raise Failed('the cohort folder differs from the batches:\n  ' + '\n  '.join(problems[:20]))
    return ['qc/qc_metrics.json: every sample\'s metrics, distributions and warnings equal its batch\'s; the run-level '
            'provenance, warnings and checks equal the batches\'', f'{len(done)} files of the batches '
            f'{"copied" if copy else "hard-linked"}, each checked', 'qc/report_technical.html made']


# ----------------------------------------------------------------------------- the cohort summary
def summary(batches, batch_of, samples, sheet_header, sheet, out):
    """One row per sample: run id, warnings, the sheet's other columns, and the summary metrics (sampleValues.py)."""
    import refTables
    import sampleValues
    config = batches[0].config
    pe = bool(config.get('paired_end'))
    genes = bool(config.get('remove_multimap') and config.get('remove_antisense'))
    spikes = bool(config.get('count_ribospike', True))
    classes = refTables.ClassTable(str(Path(out) / 'tables' / 'rna_classes.tsv'), config.get('species', 'human'))
    metrics = sampleValues.read_metrics(table_path(out, next(t for t in TABLES if t.layout == 'metrics')))

    def is_spike_class(name):
        return name.startswith('RiboSpike') or classes.group(name) == 'spike-ins'

    def cell(name, value):
        if value is None:
            return ''
        return f'{value:.4f}' if name in sampleValues.ROUNDED else written(str(value))

    fixed = ['sample', 'run_id', 'warnings']
    measured = list(sampleValues.MEASURED)
    extra = [c for c in sheet_header if c not in ('sample', 'fastq_file', 'fastq_file2')]
    extra_names = [f'sheet_{c}' if c in fixed + measured else c for c in extra]
    lines = []
    for s in samples:
        found = sampleValues.values(metrics.get(s, {}), pe, spikes, genes, is_spike_class)
        warnings = [w for w in batch_of[s].qc.get('warnings', []) if w.get('sample') in (s, None)]
        lines.append([s, batch_of[s].run_id, str(len(warnings))] + [sheet[s].get(c, '') for c in extra]
                     + [cell(c, found[c]) for c in measured])
    write_csv(Path(out) / f'{run_id(out)}-cohort_summary.tsv', fixed + extra_names + measured, lines, delimiter='\t')


# ----------------------------------------------------------------------------- command
def state_table(batches):
    say(f'{"run_id":<24} {"status":<11} {"samples":>7} {"version":<12} {"threads":>7} {"resumed":<7} warnings  verdict')
    for b in batches:
        s = b.status
        say(f'{b.run_id:<24} {str(s.get("status")):<11} {len(b.samples):>7} '
            f'{str(s.get("pipeline_version", {}).get("version")):<12} {str(b.config.get("threads")):>7} '
            f'{"yes" if resumed(b) else "no":<7} '
            f'{len(b.qc.get("warnings", [])):>8}  {s.get("verdict", "")}')


def sheet_differences(batches, sheet_header, sheet):
    """Decision I: columns other than sample and FASTQ files that differ between a batch's copy and the cohort sheet."""
    found = []
    for b in batches:
        for s in b.samples:
            for column in sheet_header:
                if column in ('sample', 'fastq_file', 'fastq_file2') or s not in sheet:
                    continue
                if b.sheet.get(s, {}).get(column, '') != sheet[s].get(column, ''):
                    found.append(f'{s} {column}: {b.sheet.get(s, {}).get(column, "")!r} in {b.run_id}, '
                                 f'{sheet[s].get(column, "")!r} in the cohort sheet (taken)')
    return found


def qc_settings(batch):
    """The settings a batch's QC report was made with (qc/run_config.yaml; empty without it)."""
    import yaml
    path = Path(batch.dir) / 'qc' / 'run_config.yaml'
    return (yaml.safe_load(path.read_text()) or {}) if path.exists() else {}


def file_system(path):
    """st_dev of path, or of its nearest existing parent."""
    path = Path(path)
    while not path.exists():
        path = path.parent
    return os.stat(path).st_dev


def merge(out, sheet_path, run_dirs, allow_missing=(), copy=False):
    """The whole command. Raises Refused (nothing written) or Failed (OUT.tmp removed); returns merge_status.
    copy: the batches' files are copied into the cohort folder, not hard-linked."""
    out = Path(out).resolve()
    tmp = Path(str(out) + '.tmp')
    paths, problems = find_run_dirs(run_dirs)
    if out.exists():
        problems.append(f'M11: {out} exists; give a new name')
    if not NAME.match(out.name):
        problems.append(f'M11: {out.name!r}: the cohort name must use letters, digits, "_" and "-", starting with a letter')
    if any(p == out or p in out.parents for p in paths):
        problems.append(f'M11: {out} lies inside a batch run folder')
    if tmp.exists():
        problems.append(f'M11: {tmp} exists: a merge was stopped hard or is running; remove it if none is running')
    if not copy:                                                         # M13: hard links need one file system
        for p in paths:
            if os.stat(p).st_dev != file_system(out.parent):
                problems.append(f'M13: {p} is on another file system than {out.parent}: hard links are impossible; '
                                'write the output next to the batches, or give --copy (the files are then copied)')
    sheet_header, sheet, sheet_problems = check_cohort_sheet(sheet_path)
    problems += sheet_problems
    batches = [load_batch(p) for p in paths]                             # the folders that are run folders
    for b in batches:                                                    # M14: what make_qc reads besides the batches
        for key in ('dbdir', 'passes', 'gene_symbols'):
            path = (Path(b.dir) / 'qc' / 'run_config.yaml').exists() and qc_settings(b).get(key)
            if path and not os.path.exists(path):
                problems.append(f'M14: {b.run_id}: its {key} {path} is not readable here: merge makes the cohort\'s '
                                f'QC report with the batches\' references; bind that folder (read-only) as for run')
                break
    state_table(batches)                                                 # always, also when refusing
    version = merge_version()
    if batches:                                                          # M1-M10 (the sheet's own when usable)
        problems += refusals(batches, sheet, list(allow_missing), version)
    if problems:
        raise Refused('\n'.join(problems))

    batch_of = {s: b for b in batches for s in b.samples}
    samples = [s for s in sheet if s in batch_of]                       # cohort-sheet order
    batches = sorted(batches, key=lambda b: samples.index(b.samples[0]))   # the batch of the first sample first
    warnings = sheet_differences(batches, sheet_header, sheet)
    fingerprints = {b.status['pipeline_version']['code_fingerprint'] for b in batches}
    if version['code_fingerprint'] not in fingerprints:
        warnings.append(f'the code fingerprint of merge ({version["code_fingerprint"][:12]}) differs from the '
                        f'batches\' ({", ".join(f[:12] for f in sorted(fingerprints))}): same version, other code')
    threads = sorted({str(b.config.get('threads')) for b in batches})
    if len(threads) > 1:
        warnings.append(f'the batches ran with different threads ({", ".join(threads)}): the rows '
                        'trim.insert_size_peak of qc/metrics_long.tsv may differ for that reason only '
                        '(tests at 2 to 16 threads)')

    tmp.parent.mkdir(parents=True, exist_ok=True)
    try:
        tmp.mkdir()                                                      # exclusive: two merges cannot share it
    except FileExistsError:
        raise Refused(f'M11: {tmp} exists: another merge is running')
    cohort = tmp / out.name                                              # the final name: the tables' prefix
    try:
        cohort.mkdir()
        write_tables(batches, batch_of, samples, sheet_header, sheet, cohort)
        done = write_run_files(batches, batch_of, samples, cohort, copy)
        qc_line = make_qc(batches, cohort, out)
        checks = check_merged(batches, batch_of, samples, cohort)
        checks += check_qc_and_files(batches, batch_of, samples, cohort, done, copy)
        summary(batches, batch_of, samples, sheet_header, sheet, cohort)
        linked = {target for _, target in done}
        counts = {}
        for target in linked:
            folder = target.parent.relative_to(cohort).as_posix()
            folder = 'batches' if folder.startswith('batches') else folder
            counts[folder] = counts.get(folder, 0) + 1
        status = {
            'merge': dict(version, merged_utc=dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')),
            'cohort_sheet': {'path': str(sheet_path), 'sha256': sha256(sheet_path)},
            'allow_missing': list(allow_missing), 'samples': len(samples),
            'batches': [{'run_folder': b.dir, 'run_id': b.run_id, 'record': f'batches/{record}', 'samples': b.samples,
                         'status': b.status.get('status'), 'verdict': b.status.get('verdict'),
                         'warnings': len(b.qc.get('warnings', [])),
                         'version': b.status['pipeline_version'].get('version'),
                         'code_fingerprint': b.status['pipeline_version'].get('code_fingerprint'),
                         'threads': b.config.get('threads'),
                         'first_started_utc': b.status.get('first_started_utc'),
                         'started_utc': b.status.get('started_utc'), 'finished_utc': b.status.get('finished_utc'),
                         'resumed': resumed(b),
                         'run_status_sha256': sha256(Path(b.dir) / 'run_status.json')}
                        for b, record in zip(batches, record_names(batches))],
            'sample_batch': {s: batch_of[s].dir for s in samples},
            'settings': {**{k: batches[0].config.get(k) for k in SETTINGS},
                         'reference_build': provenance(batches[0], 'prov.reference_build'),
                         'tables': tables_files(batches[0])},
            'sheet_differences': [w for w in warnings if 'in the cohort sheet' in w],
            'warnings': warnings, 'checks': checks, 'qc': qc_line,
            'linked': 'copies' if copy else 'hard links', 'linked_files': dict(sorted(counts.items())),
            'files': {p.relative_to(cohort).as_posix(): sha256(p) for p in sorted(cohort.rglob('*'))
                      if p.is_file() and p not in linked},
        }
        (cohort / 'merge_status.json').write_text(json.dumps(status, indent=1) + '\n')
        cohort.rename(out)
        tmp.rmdir()
    except Exception as error:                                           # nothing half-written is kept
        shutil.rmtree(tmp, ignore_errors=True)
        raise Failed(f'{type(error).__name__}: {error}' if not isinstance(error, Failed) else str(error)) from error
    for warning in warnings:
        say(f'WARNING: {warning}')
    return status


def main(argv=None):
    ap = argparse.ArgumentParser(prog='merge', description='Joins the batch run folders of one cohort into one cohort '
                                 'folder (release 0.4.1; user guide, "Cohorts in batches"). The starters do not take '
                                 'this command. Exit codes: 0 merged, 2 refused (nothing written), 1 failed.')
    ap.add_argument('output', help='the cohort folder to create (must not exist); its name is the tables\' prefix')
    ap.add_argument('--sheet', required=True, help='the cohort sample sheet (all samples of the cohort)')
    ap.add_argument('run_dirs', nargs='+', metavar='RUN_DIR', help='the batch run folders')
    ap.add_argument('--allow-missing', default='', help='samples of the sheet knowingly absent, comma-separated')
    ap.add_argument('--copy', action='store_true', help='copy the batches\' BAM, coverage, trimmed-read and log files '
                    'into the cohort folder instead of hard-linking them (needs that much disk space again)')
    args = ap.parse_args(argv)
    allow = [s for s in args.allow_missing.split(',') if s]
    try:
        status = merge(args.output, args.sheet, args.run_dirs, allow, args.copy)
    except Refused as error:
        say('REFUSED, nothing written:\n  ' + str(error).replace('\n', '\n  '))
        return 2
    except Failed as error:
        say(f'FAILED, nothing kept: {error}')
        return 1
    say(f'merged {status["samples"]} samples of {len(status["batches"])} batches into {args.output}')
    say(f'QC report of the cohort: {Path(args.output) / "qc" / "report_technical.html"}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
