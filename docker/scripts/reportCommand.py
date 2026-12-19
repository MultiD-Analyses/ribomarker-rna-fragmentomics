"""reportCommand.py -- `report`: a run's QC report made again with a metadata sheet (release 0.4.1; the user guide,
"The QC report").

    main.py report RUN_DIR --sheet METADATA.csv [--report-group COLUMN]

RUN_DIR is a finished run folder or a cohort folder made by merge. The sheet has a column `sample` with every sample of
the run, and any other columns. `report` copies the run's rows of it to qc/metadata.csv and makes the report,
qc/mqc/ and qc/group_summary.tsv again from it (MultiQC only: no step of the pipeline runs again). qc_metrics.json, the
tables, run_status.json and the run's own sample_sheet.csv are not changed; the files before are kept in
qc/previous/<time>/, and each call is logged in qc/report.log. In a cohort folder the cohort summary's sheet columns
are replaced too. Exit codes: 0 written; 2 refused, nothing written; 1 failed, nothing changed.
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
from pathlib import Path

import runCommand
import sampleValues
from qcCollect import sheet_table

FASTQ_COLUMNS = ('sample', 'fastq_file', 'fastq_file2')
REPLACED = ('report_technical.html', 'mqc', 'group_summary.tsv', 'metadata.csv', 'metadata.json')   # in qc/


class Refused(Exception):
    """Reasons to write nothing (exit 2)."""


class Failed(Exception):
    """A failure after the checks; nothing has changed (exit 1)."""


def say(text=''):
    print(text, flush=True)


def sha256(path):
    with open(path, 'rb') as f:
        return hashlib.sha256(f.read()).hexdigest()


def base_version(version):
    """0.4.1.dev3 -> 0.4.1: development builds of a release read and write the same files."""
    return re.sub(r'\.dev\d+$', '', str(version))


def folder_kind(run):
    """('run' | 'cohort', its version and code fingerprint); Refused for any other folder."""
    if (run / 'merge_status.json').exists():
        merge = json.loads((run / 'merge_status.json').read_text()).get('merge', {})
        return 'cohort', merge.get('version'), merge.get('code_fingerprint')
    if (run / 'run_status.json').exists():
        status = json.loads((run / 'run_status.json').read_text())
        if status.get('status') != 'finished':
            raise Refused(f'{run} is not a finished run ({status.get("status")}); report only takes finished runs')
        version = status.get('pipeline_version', {})
        return 'run', version.get('version'), version.get('code_fingerprint')
    raise Refused(f'{run} is neither a run folder (run_status.json) nor a cohort folder (merge_status.json)')


def read_metadata(path, samples, report_group):
    """(header, rows of the run's samples in the run's order, the report_group to use, notes); Refused on a problem."""
    try:
        header, rows = sheet_table(path)
    except (OSError, UnicodeDecodeError, ValueError) as error:
        raise Refused(f'{path}: {error}')
    if 'sample' not in header:
        raise Refused(f'{Path(path).name} has no column "sample"')
    index = header.index('sample')
    by_sample, seen = {}, {}
    for row in rows:
        row = row + [''] * (len(header) - len(row))
        name = row[index]
        if name.lower() in seen:
            raise Refused(f'{Path(path).name}: the sample {name} is there twice (also counting upper and lower case '
                          f'as the same: {seen[name.lower()]})')
        seen[name.lower()] = name
        by_sample[name] = row
    missing = [s for s in samples if s not in by_sample]
    if missing:
        near = [f'{s} (the sheet has {seen[s.lower()]})' for s in missing if s.lower() in seen]
        raise Refused(f'{len(missing)} sample(s) of the run are not in {Path(path).name}: {", ".join(missing[:10])}'
                      + (f'; differing in case: {", ".join(near)}' if near else ''))
    if report_group is not None and report_group not in header:
        raise Refused(f'--report-group {report_group}: {Path(path).name} has no such column')
    other = [s for s in by_sample if s not in samples]
    notes = [f'{len(other)} row(s) of samples the run does not have were left out'
             + (f', e.g. {", ".join(other[:5])}' if other else '')] if other else []
    return header, [by_sample[s] for s in samples], report_group, notes


def write_csv(path, header, rows, delimiter=','):
    with open(path, 'w', newline='', encoding='utf-8') as f:
        writer = csv.writer(f, delimiter=delimiter, lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)


def new_summary(run, header, rows, tmp):
    """A cohort folder: its summary with the sheet columns replaced from the metadata; the measured columns copied as
    they are. Returns the summary's file name. Found by its ending, not by the folder's name: the starters mount the
    folder as /data/run."""
    found = sorted(run.glob('*-cohort_summary.tsv'))
    if len(found) != 1:
        raise Failed(f'the cohort folder has {len(found)} files *-cohort_summary.tsv, not one')
    name = found[0].name
    with open(run / name, newline='') as f:
        old = list(csv.reader(f, delimiter='\t'))
    measured = list(sampleValues.MEASURED)
    fixed = ['sample', 'run_id', 'warnings']
    if old[0][:3] != fixed or old[0][-len(measured):] != measured:
        raise Failed(f'{name} does not have the columns of this version: it cannot be updated')
    extra = [c for c in header if c not in FASTQ_COLUMNS]
    names = [f'sheet_{c}' if c in fixed + measured else c for c in extra]
    by_sample = {row[header.index('sample')]: row for row in rows}
    lines = [r[:3] + [by_sample[r[0]][header.index(c)] for c in extra] + r[-len(measured):] for r in old[1:]]
    write_csv(tmp / name, fixed + names + measured, lines, delimiter='\t')
    return name


def make(run, sheet, report_group, kind, version):
    """Builds everything in qc/.report.tmp/, then swaps it in; returns [(file, sha256)] of the files written."""
    qc = run / 'qc'
    tmp = qc / '.report.tmp'
    if tmp.exists():
        shutil.rmtree(tmp)                  # left by a call stopped hard (the lock is ours now)
    tmp.mkdir()
    collected = json.loads((qc / 'qc_metrics.json').read_text())
    samples = list(collected['samples'])
    header, rows, report_group, notes = read_metadata(sheet, samples, report_group)
    if report_group is None:                    # the run's own report_group, if the new sheet has that column
        own = (collected.get('provenance', {}).get('prov.sample_sheet') or {}).get('report_group')
        report_group = own if own in header else None
    write_csv(tmp / 'metadata.csv', header, rows)
    (tmp / 'metadata.json').write_text(json.dumps({
        'source': Path(sheet).name, 'sha256': sha256(sheet), 'report_group': report_group,
        'added_utc': dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'), 'version': version}, indent=1)
        + '\n')
    config = qc / 'run_config.yaml'
    title = run.name
    if config.exists():
        import yaml
        title = (yaml.safe_load(config.read_text()) or {}).get('report_title') or run.name
    command = [sys.executable, str(Path(__file__).resolve().with_name('qcReport.py')), '--output', str(run),
               '--qc-dir', str(runCommand.PIPELINE_DIR / 'qc'), '--title', str(title), '--qc-out', str(tmp)]
    result = subprocess.run(command, capture_output=True, text=True)
    if result.returncode != 0:
        raise Failed('the report could not be made: ' + (result.stderr or result.stdout).strip()[-800:])
    moved = [(tmp / n, qc / n) for n in REPLACED]
    if kind == 'cohort':
        summary = new_summary(run, header, rows, tmp)
        moved.append((tmp / summary, run / summary))
    swap(qc, moved)
    for note in notes:
        say(f'note: {note}')
    return [(target, sha256(target) if target.is_file() else 'folder') for _, target in moved]


def swap(qc, moved):
    """The files before into qc/previous/<UTC>[_N]/, the new ones into place; on a failure the ones before back."""
    stamp = dt.datetime.now(dt.timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    previous, n = qc / 'previous' / stamp, 1
    while previous.exists():
        n += 1
        previous = qc / 'previous' / f'{stamp}_{n}'
    previous.mkdir(parents=True)
    done = []                                   # (target, its copy in previous or None)
    try:
        for new, target in moved:
            kept = None
            if target.exists():
                kept = previous / target.name
                os.replace(target, kept)
            done.append((target, kept))
            os.replace(new, target)
    except OSError as error:
        for target, kept in reversed(done):
            if target.exists():
                shutil.rmtree(target) if target.is_dir() else target.unlink()
            if kept is not None:
                os.replace(kept, target)
        raise Failed(f'the files could not be swapped ({error}); the ones before are back in place')


def report(run_dir, sheet, report_group=None):
    run = Path(run_dir).resolve()
    if not run.is_dir():
        raise Refused(f'{run_dir} is not a folder')
    kind, their_version, their_fingerprint = folder_kind(run)
    if not (run / 'qc' / 'qc_metrics.json').exists():
        raise Refused(f'{run} has no qc/qc_metrics.json: its QC report was switched off')
    own = runCommand.pipeline_version()
    if base_version(their_version) != base_version(own['version']):
        raise Refused(f'{run} was made with version {their_version}; this is {own["version"]}: report takes runs of '
                      f'its own version only')
    if their_fingerprint != own.get('code_fingerprint'):
        say(f'WARNING: the code fingerprint of report ({str(own.get("code_fingerprint"))[:12]}) differs from the '
            f'run\'s ({str(their_fingerprint)[:12]}): same version, other code')
    if not Path(sheet).is_file():
        raise Refused(f'the sheet {sheet} is not a file')
    lock = run / 'qc' / '.report.lock'
    try:
        os.close(os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY))
    except FileExistsError:
        raise Refused(f'{lock} exists: another report is running, or one was stopped hard (remove it if none runs)')
    try:
        try:
            written = make(run, sheet, report_group, kind, own['version'])
        except (Refused, Failed):
            raise
        except Exception as error:              # anything unforeseen: nothing has been swapped yet
            raise Failed(f'{type(error).__name__}: {error}') from error
        finally:
            shutil.rmtree(run / 'qc' / '.report.tmp', ignore_errors=True)
        with open(run / 'qc' / 'report.log', 'a') as f:
            stamp = dt.datetime.now(dt.timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ')
            f.write(f'{stamp}\tversion {own["version"]}\tsheet {Path(sheet).name} {sha256(sheet)}\t'
                    f'report_group {report_group}\t'
                    + ', '.join(f'{t.relative_to(run).as_posix()} {h}' for t, h in written) + '\n')
    finally:
        lock.unlink()
    return run


def main(argv=None):
    ap = argparse.ArgumentParser(prog='report', description='Makes the QC report of a finished run or cohort folder '
                                 'again with a metadata sheet, so that its columns colour and group the samples '
                                 '(release 0.4.1; user guide, "The QC report"). Exit codes: 0 written, 2 refused '
                                 '(nothing written), 1 failed (nothing changed).')
    ap.add_argument('run_dir', metavar='RUN_DIR', help='a finished run folder, or a cohort folder made by merge')
    ap.add_argument('--sheet', required=True, help='the metadata sheet: a column "sample" with every sample of the '
                                                   'run, and any other columns')
    ap.add_argument('--report-group', help='the column the report opens with (default: the run\'s own report_group '
                                           'when the sheet has that column)')
    args = ap.parse_args(argv)
    try:
        run = report(args.run_dir, args.sheet, args.report_group)
    except Refused as error:
        say(f'REFUSED, nothing written: {error}')
        return 2
    except Failed as error:
        say(f'FAILED, nothing changed: {error}')
        return 1
    say(f'report: {run / "qc" / "report_technical.html"} (the one before: qc/previous/)')
    return 0


if __name__ == '__main__':
    sys.exit(main())
