"""The command report (release 0.4.1): a finished run's QC report made again with a metadata sheet, on the level A
fixture (four samples, paired-end). What it writes, what it keeps, what it refuses, and that a failure changes nothing."""
import csv
import hashlib
import json
import shutil
import subprocess
import sys

import pytest

from conftest import REPO, prepare_run, run_collector

REPORTER = REPO / 'docker' / 'scripts' / 'qcReport.py'
import reportCommand as rc  # noqa: E402  (conftest puts docker/scripts on the path)
import runCommand  # noqa: E402
import sampleValues  # noqa: E402

META = 'sample,plate,site\nS1,P1,A\nS2,P1,A\nS3,P2,B\nS4,P2,B\nS9,P3,C\n'     # S9: not in the run


@pytest.fixture(scope='module')
def made(tmp_path_factory):
    """A finished level A run folder with its report, made once; each test works on a copy."""
    tmp = tmp_path_factory.mktemp('report_cmd')
    run, config_file = prepare_run(tmp, 'pe')
    run_collector(run, config_file)
    result = subprocess.run([sys.executable, str(REPORTER), '--output', str(run)], cwd=REPO, capture_output=True,
                            text=True)
    assert result.returncode == 0, result.stderr
    version = runCommand.pipeline_version()
    (run / 'run_status.json').write_text(json.dumps({'status': 'finished', 'pipeline_version': version}))
    return run


@pytest.fixture
def run(made, tmp_path):
    copy = tmp_path / made.name
    shutil.copytree(made, copy)
    return copy


def sheet(tmp_path, text=META, name='metadata.csv'):
    path = tmp_path / 'meta' / name
    path.parent.mkdir(exist_ok=True)
    path.write_text(text)
    return path


def checksums(folder, skip_qc=True):
    return {p.relative_to(folder).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in folder.rglob('*') if p.is_file() and not (skip_qc and p.relative_to(folder).parts[0] == 'qc')}


def test_report_writes_the_metadata_and_keeps_everything_else(run, tmp_path, capsys):
    before, metrics = checksums(run), (run / 'qc' / 'qc_metrics.json').read_bytes()
    old_report = (run / 'qc' / 'report_technical.html').read_bytes()
    assert rc.main([str(run), '--sheet', str(sheet(tmp_path))]) == 0
    out = capsys.readouterr().out
    assert '1 row(s) of samples the run does not have were left out, e.g. S9' in out
    assert checksums(run) == before and (run / 'qc' / 'qc_metrics.json').read_bytes() == metrics
    rows = list(csv.reader(open(run / 'qc' / 'metadata.csv')))
    assert rows == [['sample', 'plate', 'site'], ['S1', 'P1', 'A'], ['S2', 'P1', 'A'], ['S3', 'P2', 'B'],
                    ['S4', 'P2', 'B']]                                        # the run's samples only
    (previous,) = (run / 'qc' / 'previous').iterdir()
    assert (previous / 'report_technical.html').read_bytes() == old_report and (previous / 'mqc').is_dir()
    assert (run / 'qc' / 'group_summary.tsv').exists() and not (run / 'qc' / '.report.lock').exists()
    assert not (run / 'qc' / '.report.tmp').exists()
    log = (run / 'qc' / 'report.log').read_text().splitlines()
    assert len(log) == 1 and 'sheet metadata.csv' in log[0] and 'qc/report_technical.html' in log[0]
    mqc = (run / 'qc' / 'mqc' / 'ribomarker_samples_mqc.yaml').read_text()
    assert 'plate' in mqc and 'site' in mqc


def test_the_run_report_group_is_kept_when_the_sheet_has_it(run, tmp_path):
    """The fixture's report_group is 'group'; a sheet with that column keeps it, one without has none."""
    assert rc.main([str(run), '--sheet', str(sheet(tmp_path, 'sample,group\nS1,a\nS2,a\nS3,b\nS4,b\n'))]) == 0
    assert json.loads((run / 'qc' / 'metadata.json').read_text())['report_group'] == 'group'
    assert rc.main([str(run), '--sheet', str(sheet(tmp_path))]) == 0
    assert json.loads((run / 'qc' / 'metadata.json').read_text())['report_group'] is None
    assert len(list((run / 'qc' / 'previous').iterdir())) == 2                # one per call


@pytest.mark.parametrize('text, words', [
    ('name,plate\nS1,P1\n', 'has no column "sample"'),
    ('sample,plate\nS1,a\nS2,a\nS3,b\n', '1 sample(s) of the run are not in metadata.csv: S4'),
    ('sample,plate\nS1,a\ns1,a\nS2,a\nS3,b\nS4,b\n', 'is there twice'),
    ('sample,plate\ns1,a\nS2,a\nS3,b\nS4,b\n', 'differing in case: S1 (the sheet has s1)'),
])
def test_refusals_of_the_sheet_write_nothing(run, tmp_path, capsys, text, words):
    before = checksums(run, skip_qc=False)
    assert rc.main([str(run), '--sheet', str(sheet(tmp_path, text))]) == 2
    assert words in capsys.readouterr().out and checksums(run, skip_qc=False) == before


def test_a_report_group_not_in_the_sheet_is_refused(run, tmp_path, capsys):
    assert rc.main([str(run), '--sheet', str(sheet(tmp_path)), '--report-group', 'arm']) == 2
    assert '--report-group arm' in capsys.readouterr().out


def test_an_unfinished_run_and_another_folder_are_refused(run, tmp_path, capsys):
    status = json.loads((run / 'run_status.json').read_text())
    (run / 'run_status.json').write_text(json.dumps(dict(status, status='running')))
    assert rc.main([str(run), '--sheet', str(sheet(tmp_path))]) == 2
    assert rc.main([str(tmp_path / 'meta'), '--sheet', str(sheet(tmp_path))]) == 2
    out = capsys.readouterr().out
    assert 'is not a finished run (running)' in out and 'neither a run folder' in out


@pytest.mark.parametrize('theirs, accepted', [('0.4.1', True), ('0.4.1.dev3', True), ('0.4.0', False)])
def test_the_version_rule(run, tmp_path, monkeypatch, capsys, theirs, accepted):
    monkeypatch.setattr(runCommand, 'pipeline_version', lambda: {'version': '0.4.1', 'code_fingerprint': 'f' * 64})
    (run / 'run_status.json').write_text(json.dumps({'status': 'finished', 'pipeline_version':
                                                     {'version': theirs, 'code_fingerprint': 'e' * 64}}))
    assert rc.main([str(run), '--sheet', str(sheet(tmp_path))]) == (0 if accepted else 2)
    out = capsys.readouterr().out
    assert ('other code' in out) == accepted and ('made with version 0.4.0' in out) == (not accepted)


def test_a_held_lock_is_refused(run, tmp_path, capsys):
    (run / 'qc' / '.report.lock').write_text('')
    assert rc.main([str(run), '--sheet', str(sheet(tmp_path))]) == 2
    assert 'another report is running' in capsys.readouterr().out


def test_a_failing_report_changes_nothing(run, tmp_path, monkeypatch, capsys):
    before = checksums(run, skip_qc=False)
    monkeypatch.setattr(rc.subprocess, 'run', lambda *a, **k: subprocess.CompletedProcess(a, 1, '', 'MultiQC failed'))
    assert rc.main([str(run), '--sheet', str(sheet(tmp_path))]) == 1
    assert 'MultiQC failed' in capsys.readouterr().out and checksums(run, skip_qc=False) == before


def test_a_failure_during_the_swap_puts_the_files_back(run, tmp_path, monkeypatch, capsys):
    before = checksums(run, skip_qc=False)
    real, calls = rc.os.replace, []

    def flaky(a, b):
        calls.append(b)
        if len(calls) == 4:                       # after the old report and its new one, the old mqc/ moved away
            raise OSError('disk full')
        real(a, b)
    monkeypatch.setattr(rc.os, 'replace', flaky)
    assert rc.main([str(run), '--sheet', str(sheet(tmp_path))]) == 1
    monkeypatch.setattr(rc.os, 'replace', real)
    assert 'the ones before are back in place' in capsys.readouterr().out
    after = {k: v for k, v in checksums(run, skip_qc=False).items() if not k.startswith('qc/previous/')}
    assert after == before


@pytest.mark.parametrize('folder', ['cohort', 'run'])
def test_a_cohort_folder_gets_its_summary_sheet_columns_replaced(run, tmp_path, folder):
    # folder 'run': as the starters mount it (/data/run); the summary keeps the cohort's name (found 2026-12-19 with
    # the release image: the summary was looked for as run-cohort_summary.tsv)
    cohort = tmp_path / 'merged' / folder
    cohort.parent.mkdir()
    shutil.move(str(run), str(cohort))
    (cohort / 'run_status.json').unlink()
    (cohort / 'merge_status.json').write_text(json.dumps({'merge': runCommand.pipeline_version()}))
    measured = list(sampleValues.MEASURED)
    header = ['sample', 'run_id', 'warnings', 'group'] + measured
    lines = [[s, 'cohort_b01', '0', 'g'] + [str(i)] * len(measured) for i, s in enumerate(['S1', 'S2', 'S3', 'S4'])]
    with open(cohort / 'cohort-cohort_summary.tsv', 'w', newline='') as f:
        csv.writer(f, delimiter='\t', lineterminator='\n').writerows([header] + lines)
    assert rc.main([str(cohort), '--sheet', str(sheet(tmp_path))]) == 0
    rows = list(csv.reader(open(cohort / 'cohort-cohort_summary.tsv'), delimiter='\t'))
    assert rows[0] == ['sample', 'run_id', 'warnings', 'plate', 'site'] + measured
    assert rows[1] == ['S1', 'cohort_b01', '0', 'P1', 'A'] + ['0'] * len(measured)   # measured columns as they were
    (previous,) = (cohort / 'qc' / 'previous').iterdir()
    assert (previous / 'cohort-cohort_summary.tsv').exists()
