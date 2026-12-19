"""merge (release 0.4.1) on real level A run folders.

fixtures/b1 (samples S1, S2) and fixtures/b2 (S3, S4) are two batches of one test cohort, fixtures/all the run of S1-S4 in
one go (synthetic data). They are trimmed copies: no per-sample files, a shortened qc_metrics.json, and a stand-in
prov.reference_build (level A's mini references have no MANIFEST; see fixtures/README.md). Each refusal test changes one
field of a copy. Run from the repository root: python -m pytest docker/tests/merge

The QC report of the cohort is made by qcCollect and qcReport, which need the references and every
log of a real run; the fixtures have neither. So the tests replace mergeRuns.make_qc with fake_qc below, which builds
qc/ from the batches' own qc/ as qcCollect would for these samples. make_qc itself is tested with its two commands
replaced (test_make_qc_runs_qccollect_and_qcreport_as_the_snakefile); the real commands run in the developers' test runs."""
import csv
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[3]
FIXTURES = Path(__file__).parent / 'fixtures'
sys.path.insert(0, str(REPO / 'docker' / 'scripts'))
sys.path.insert(0, str(REPO / 'internal' / 'levels'))
import mergeRuns as mr  # noqa: E402
import compare_batches  # noqa: E402

RUN = 'levelA_pe'
MAKE_QC = mr.make_qc                  # the real one; the tests use fake_qc (module docstring)


# ----------------------------------------------------------------------------- helpers
def fake_qc(batches, out, final):
    """qc/ of the cohort from the batches' qc/: metrics_long.tsv with the cohort's run id, the samples' check rows, and
    qc_metrics.json with every sample's records and warnings, as qcCollect writes them for these samples."""
    out, qc = Path(out), Path(out) / 'qc'
    qc.mkdir(exist_ok=True)
    samples = [line.split(',')[0] for line in (out / 'samples.csv').read_text().splitlines() if line]
    batch_of = {s: b for b in batches for s in b.samples}
    metrics, checks = [], []
    for s in samples:
        rows = table(Path(batch_of[s].dir) / 'qc' / 'metrics_long.tsv', '\t')
        metrics += [[out.name] + r[1:] for r in rows[1:] if r[1] == s]
        rows = table(Path(batch_of[s].dir) / 'qc' / 'consistency_checks.tsv', '\t')
        checks += [r for r in rows[1:] if r[2] == s]
    first = Path(batches[0].dir) / 'qc'
    run_rows = [r for r in table(first / 'consistency_checks.tsv', '\t')[1:] if r[2] == 'run']
    for name, header, rows in (('metrics_long.tsv', table(first / 'metrics_long.tsv', '\t')[0], metrics),
                               ('consistency_checks.tsv', table(first / 'consistency_checks.tsv', '\t')[0],
                                checks + run_rows)):
        with open(qc / name, 'w', newline='') as f:
            csv.writer(f, delimiter='\t', lineterminator='\n').writerows([header] + rows)
    report = dict(batches[0].qc, run_id=out.name, samples={s: batch_of[s].qc['samples'][s] for s in samples
                                                           if s in batch_of[s].qc.get('samples', {})})
    report['warnings'] = [w for s in samples for w in batch_of[s].qc.get('warnings', []) if w.get('sample') == s]
    for w in (w for b in batches for w in b.qc.get('warnings', []) if not w.get('sample')):
        if w not in report['warnings']:                             # the run-level warnings, once each
            report['warnings'].append(w)
    (qc / 'qc_metrics.json').write_text(json.dumps(report))
    (qc / 'report_technical.html').write_text('<html></html>')
    return 'qcCollect: (fake_qc of the tests)'


@pytest.fixture(autouse=True)
def no_real_qc(monkeypatch):
    monkeypatch.setattr(mr, 'make_qc', fake_qc)


# The fixtures were run with 0.4.1.dev0, and M5 refuses batches of another version than merge's own (docker/VERSION).
# At a release VERSION changes, and every merge test would then stop at M5. These tests are about merging, not about the checkout's version: merge runs with the fixtures' version and
# its real fingerprint and commit. M5 itself stays tested (test_r5_*, which set merge's version themselves).
FIXTURE_VERSION = json.loads((FIXTURES / 'all' / RUN / 'run_status.json').read_text())['pipeline_version']['version']


@pytest.fixture(autouse=True)
def merge_has_the_fixtures_version(monkeypatch):
    real = mr.merge_version()
    monkeypatch.setattr(mr, 'merge_version', lambda: {**real, 'version': FIXTURE_VERSION})


def batch(tmp_path, part, name=RUN):
    """A copy of fixture part (b1, b2, all) as the run folder tmp_path/<part>/<name>, tables renamed to name."""
    folder = tmp_path / part / name
    shutil.copytree(FIXTURES / part / RUN, folder, copy_function=shutil.copyfile)   # writable copies, whatever the fixtures' mode
    if name != RUN:
        for path in list(folder.rglob(f'{RUN}-*')):
            path.rename(path.with_name(path.name.replace(f'{RUN}-', f'{name}-', 1)))
    return folder


def two_batches(tmp_path, names=(RUN, RUN)):
    return batch(tmp_path, 'b1', names[0]), batch(tmp_path, 'b2', names[1])


def sheet(tmp_path, order=('S1', 'S2', 'S3', 'S4'), extra=None):
    """The cohort sheet: the samples of fixtures/all, in the given order; extra: {sample: {column: value}}."""
    rows = {r['sample']: r for r in csv.DictReader(open(FIXTURES / 'all' / RUN / 'sample_sheet.csv'))}
    header = list(next(iter(rows.values())))
    if extra:
        header += [c for c in next(iter(extra.values())) if c not in header]
    path = tmp_path / 'cohort.csv'
    with open(path, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(header)
        for s in order:
            writer.writerow([{**rows.get(s, {'sample': s, 'fastq_file': f'{s}_R1.fastq.gz'}),
                              **(extra or {}).get(s, {})}.get(c, '') for c in header])
    return path


def edit_json(path, change):
    data = json.loads(Path(path).read_text())
    change(data)
    Path(path).write_text(json.dumps(data))


def edit_yaml(path, **values):
    data = yaml.safe_load(Path(path).read_text())
    data.update(values)
    Path(path).write_text(yaml.safe_dump(data))


def merge(tmp_path, batches, cohort=None, out=None, extra=()):
    out = out or tmp_path / 'cohort' / RUN
    return mr.main([str(out), '--sheet', str(cohort or sheet(tmp_path)), *map(str, batches), *extra]), out


def table(path, delimiter=','):
    with open(path, newline='') as f:
        return list(csv.reader(f, delimiter=delimiter))


# ----------------------------------------------------------------------------- the merge itself
def test_two_batches_merge_into_the_combined_run(tmp_path, capsys):
    code, out = merge(tmp_path, two_batches(tmp_path))
    assert code == 0 and not Path(str(out) + '.tmp').exists()
    assert compare_batches.compare_whole(str(out), str(FIXTURES / 'all' / RUN)) == []
    for s in ('S1', 'S2', 'S3', 'S4'):
        assert compare_batches.compare_sample(s, str(out), str(FIXTURES / 'all' / RUN), merged=True) == []
    assert 'merged 4 samples of 2 batches' in capsys.readouterr().out


def per_sample_files(folder, samples):
    """Small stand-ins of a run's per-sample files and logs (the fixtures have none), as the pipeline names them."""
    for s in samples:
        for name in (f'alignments/{s}.bam', f'alignments/{s}.bam.bai', f'alignments/{s}.merged.bam',
                     f'alignments/logs/{s}.p1.human-mirna.log', f'alignments/logs/{s}.cells.tsv',
                     f'bedgraph/{s}.bedgraph', f'bedgraph_full/{s}.bedgraph', f'trimmed/{s}.merged.fq.gz',
                     f'trimmed/logs/{s}.trim.cutadapt.json', f'metrics/{s}.log'):
            (folder / name).parent.mkdir(parents=True, exist_ok=True)
            (folder / name).write_text(f'{name} of {folder.name}\n')
    (folder / 'alignments' / 'unal').mkdir(exist_ok=True)
    (folder / 'logs').mkdir(exist_ok=True)
    (folder / 'logs' / 'map.log').write_text(f'###\nmodule: mapReads\noutput: {folder.name}/alignments\n')
    (folder / 'run.log').write_text('Building DAG of jobs...\n')
    (folder / 'qc' / 'report_technical.html').write_text('<html></html>')


def test_the_cohort_folder_is_laid_out_as_a_run_folder(tmp_path):
    """Since 2026-12-17 (release 0.4.1): replaces the test that the folder held no per-sample files."""
    b1, b2 = two_batches(tmp_path, ('cohort_b01', 'cohort_b02'))
    per_sample_files(b1, ('S1', 'S2'))
    per_sample_files(b2, ('S3', 'S4'))
    code, out = merge(tmp_path, (b1, b2), out=tmp_path / 'merged' / 'cohort')
    assert code == 0
    names = {p.relative_to(out).as_posix() for p in out.rglob('*') if p.is_file()}
    assert {'cohort-genecounts.csv', 'cohort-cohort_summary.tsv', 'merge_status.json', 'qc/metrics_long.tsv',
            'qc/consistency_checks.tsv', 'qc/qc_metrics.json', 'qc/report_technical.html', 'tables/rna_classes.tsv',
            'sample_sheet.csv', 'samples.csv', 'samples.trimmed.csv', 'logs/map.log'} <= names
    for s in ('S1', 'S2', 'S3', 'S4'):
        assert {f'alignments/{s}.bam', f'alignments/{s}.bam.bai', f'bedgraph_full/{s}.bedgraph',
                f'trimmed/logs/{s}.trim.cutadapt.json', f'metrics/{s}.log'} <= names
    assert (out / 'alignments' / 'unal').is_dir()                                 # an empty folder, as in a run
    assert os.path.samefile(out / 'alignments' / 'S3.bam', b2 / 'alignments' / 'S3.bam')      # a hard link
    for b in ('cohort_b01', 'cohort_b02'):                                        # the batches' own records
        assert {f'batches/{b}/run_status.json', f'batches/{b}/run.log', f'batches/{b}/qc/report_technical.html',
                f'batches/{b}/samples.csv'} <= names
    assert not names & {'run_status.json', 'run_config.yaml', 'run.log'}         # not a run: merge refuses it (M11)
    assert (out / 'logs' / 'map.log').read_text().count('###') == 2               # one block per batch, in order
    assert [line.split(',')[0] for line in (out / 'samples.csv').read_text().splitlines()] == ['S1', 'S2', 'S3', 'S4']
    status = json.loads((out / 'merge_status.json').read_text())
    assert status['linked'] == 'hard links' and status['linked_files']['alignments'] == 12
    assert 'alignments/S1.bam' not in status['files'] and 'samples.csv' in status['files']


def test_copy_copies_instead_of_linking(tmp_path):
    b1 = batch(tmp_path, 'b1')
    per_sample_files(b1, ('S1', 'S2'))
    code, out = merge(tmp_path, [b1], cohort=sheet(tmp_path, order=('S1', 'S2')), extra=['--copy'])
    assert code == 0 and not os.path.samefile(out / 'alignments' / 'S1.bam', b1 / 'alignments' / 'S1.bam')
    assert (out / 'alignments' / 'S1.bam').read_text() == (b1 / 'alignments' / 'S1.bam').read_text()
    assert json.loads((out / 'merge_status.json').read_text())['linked'] == 'copies'


def test_m13_batches_on_another_file_system(tmp_path, capsys, monkeypatch):
    b1, b2 = two_batches(tmp_path)
    monkeypatch.setattr(mr, 'file_system', lambda path: -1)                     # the output's file system: another
    refused(tmp_path, capsys, (b1, b2), 'M13: ')
    capsys.readouterr()
    code, _ = merge(tmp_path, (b1, b2), extra=['--copy'])                        # --copy needs no common file system
    assert code == 0


def test_a_failing_hard_link_names_copy_and_keeps_nothing(tmp_path, capsys, monkeypatch):
    b1 = batch(tmp_path, 'b1')
    per_sample_files(b1, ('S1', 'S2'))

    def no_links(source, target):
        raise OSError(1, 'Operation not permitted')
    monkeypatch.setattr(mr.os, 'link', no_links)
    code, out = merge(tmp_path, [b1], cohort=sheet(tmp_path, order=('S1', 'S2')))
    text = capsys.readouterr().out
    assert code == 1 and 'cannot hard-link' in text and '--copy' in text
    assert not out.exists() and not Path(str(out) + '.tmp').exists()


def test_the_check_after_writing_finds_a_qc_report_that_differs_from_a_batch(tmp_path, capsys, monkeypatch):
    """A sample whose metrics in the cohort's qc_metrics.json are not its batch's."""
    b1, b2 = two_batches(tmp_path)
    for b, samples in ((b1, ('S1', 'S2')), (b2, ('S3', 'S4'))):
        edit_json(b / 'qc' / 'qc_metrics.json',
                  lambda d: d.update(samples={s: {'metrics': [{'id': 'trim.pairs_in', 'value': 10}]} for s in samples}))

    def changed(batches, out, final):
        line = fake_qc(batches, out, final)
        edit_json(Path(out) / 'qc' / 'qc_metrics.json', lambda d: d['samples']['S3']['metrics'][0].update(value=11))
        return line
    monkeypatch.setattr(mr, 'make_qc', changed)
    code, out = merge(tmp_path, (b1, b2))
    text = capsys.readouterr().out
    assert code == 1 and 'S3: its metrics differ from those in levelA_pe' in text
    assert not out.exists()


def test_make_qc_runs_qccollect_and_qcreport_as_the_snakefile(tmp_path, monkeypatch):
    """The two commands (Snakefile rules qc_collect and qc_report), their working folder and the cohort's settings."""
    b1 = batch(tmp_path, 'b1', 'cohort_b01')
    (b1 / 'qc' / 'run_config.yaml').write_text(yaml.safe_dump({'output_prefix': 'cohort_b01', 'report_title':
                                                                'cohort_b01', 'input_dir': '/x/', 'species': 'human'}))
    cohort = tmp_path / 'OUT.tmp' / 'cohort'
    cohort.mkdir(parents=True)
    calls = []

    def run(command, cwd, capture_output, text):
        calls.append((command, cwd, yaml.safe_load(Path(command[command.index('--config') + 1]).read_text())
                      if '--config' in command else None))
        return subprocess.CompletedProcess(command, 0, 'qcCollect: 1 metrics for 2 samples\n', '')
    monkeypatch.setattr(mr.subprocess, 'run', run)
    line = MAKE_QC([mr.load_batch(b1)], cohort, tmp_path / 'merged' / 'cohort')
    (collect, cwd, config), (report, cwd2, _) = calls
    assert Path(collect[1]).name == 'qcCollect.py' and Path(report[1]).name == 'qcReport.py'
    assert cwd == cwd2 == cohort.parent and collect[2:4] == report[2:4] == ['--output', 'cohort']
    assert report[-2:] == ['--title', 'cohort'] and '--version-file' in collect
    assert config['output_prefix'] == config['report_title'] == 'cohort' and config['samples'] == 'samples.csv'
    assert config['input_dir'] == str(cohort) and config['species'] == 'human'
    kept = yaml.safe_load((cohort / 'qc' / 'run_config.yaml').read_text())
    assert kept['input_dir'] == str(tmp_path / 'merged' / 'cohort')             # the final folder, not OUT.tmp
    assert not (cohort.parent / 'qc_config.yaml').exists() and line.startswith('qcCollect: ')


def test_resumed_is_read_from_run_log(tmp_path):
    """first_started_utc and started_utc differ in every run."""
    b1 = batch(tmp_path, 'b1')
    edit_json(b1 / 'run_status.json', lambda d: d.update(first_started_utc='2026-12-17T10:00:00Z',
                                                         started_utc='2026-12-17T10:01:00Z'))
    (b1 / 'run.log').write_text('Building DAG of jobs...\nFinished job 0.\n')
    assert mr.resumed(mr.load_batch(b1)) is False
    (b1 / 'run.log').write_text('Building DAG of jobs...\nKeyboardInterrupt\nBuilding DAG of jobs...\n')
    assert mr.resumed(mr.load_batch(b1)) is True


def test_batches_with_their_own_run_ids_merge_into_a_cohort_name(tmp_path):
    """The production layout: batches cohort_b01, cohort_b02; the cohort folder named cohort."""
    b1, b2 = two_batches(tmp_path, ('cohort_b01', 'cohort_b02'))
    code, out = merge(tmp_path, (b2, b1), out=tmp_path / 'merged' / 'cohort')     # order on the command line: free
    assert code == 0 and (out / 'cohort-readcounts.csv').exists()
    combined = batch(tmp_path, 'all', 'cohort')                                     # the combined run, renamed
    assert compare_batches.compare_whole(str(out), str(combined)) == []
    runs = {row[0] for row in table(out / 'qc' / 'metrics_long.tsv', '\t')[1:]}
    assert runs == {'cohort'}            # the cohort's name, as one run's (before 2026-12-17: each row's batch)
    status = json.loads((out / 'merge_status.json').read_text())
    assert [b['run_id'] for b in status['batches']] == ['cohort_b01', 'cohort_b02']
    assert status['sample_batch']['S3'].endswith('cohort_b02')


def test_merge_of_one_batch_reproduces_it(tmp_path):
    b1 = batch(tmp_path, 'b1')
    code, out = merge(tmp_path, [b1], cohort=sheet(tmp_path, order=('S1', 'S2')))
    assert code == 0
    assert compare_batches.compare_whole(str(out), str(b1)) == []


def test_samples_follow_the_cohort_sheet_also_when_it_interleaves_the_batches(tmp_path):
    code, out = merge(tmp_path, two_batches(tmp_path), cohort=sheet(tmp_path, order=('S3', 'S1', 'S4', 'S2')))
    assert code == 0
    assert table(out / f'{RUN}-readcounts.csv')[0] == ['feature', 'S3', 'S1', 'S4', 'S2']
    assert [r[0] for r in table(out / f'{RUN}-mappingstats.csv')[1:]] == ['S3', 'S1', 'S4', 'S2']
    assert [r[0] for r in table(out / f'{RUN}-cohort_summary.tsv', '\t')[1:]] == ['S3', 'S1', 'S4', 'S2']


def test_rows_a_batch_lacks_are_zero_and_numbers_are_written_as_integers(tmp_path):
    _, out = merge(tmp_path, two_batches(tmp_path))
    rows = {r[0]: r[1:] for r in table(out / f'{RUN}-readcounts.csv')[1:]}
    only_in_b2 = [k for k, v in rows.items() if v[0] == v[1] == '0' and v[2:] != ['0', '0']]
    assert only_in_b2                                       # features only S3/S4 have: 0 for S1 and S2
    lengths = {r[0]: r[2] for r in table(out / f'{RUN}-featureclasses.csv')[1:]}
    assert lengths['BTG3'] == '1981'                        # 1981.0 in the batches: written as a number


def test_a_length_column_only_one_batch_has_is_zero_elsewhere_and_in_numeric_order(tmp_path):
    b1, b2 = two_batches(tmp_path)
    path = b2 / f'{RUN}-classlengths.csv'
    rows = table(path)
    with open(path, 'w', newline='') as f:              # a read of 200 nt in S3 (level A reads are at most 150 nt)
        csv.writer(f, lineterminator='\n').writerows([rows[0] + ['200']] + [r + ['1'] for r in rows[1:]])
    _, out = merge(tmp_path, (b1, b2))
    merged = table(out / f'{RUN}-classlengths.csv')
    assert merged[0][-2:] == ['150', '200'] and merged[0][2:5] == ['0', '1', '2']
    assert {r[-1] for r in merged[1:] if r[0] in ('S1', 'S2')} == {'0'}


def test_without_spike_in_counting_there_is_no_ribospike_folder(tmp_path):
    b1, b2 = two_batches(tmp_path)
    for b in (b1, b2):
        shutil.rmtree(b / 'ribospike')
        edit_yaml(b / 'run_config.yaml', count_ribospike=False)
    code, out = merge(tmp_path, (b1, b2))
    assert code == 0 and not (out / 'ribospike').exists()
    summary = {r[0]: r for r in table(out / f'{RUN}-cohort_summary.tsv', '\t')}
    column = summary['sample'].index('spike_ins')
    assert summary['S1'][column] == ''


def test_allow_missing(tmp_path):
    cohort = sheet(tmp_path, order=('S1', 'S2', 'S3', 'S4', 'S5'))
    code, _ = merge(tmp_path, two_batches(tmp_path), cohort=cohort)
    assert code == 2
    code, out = merge(tmp_path, [tmp_path / 'b1' / RUN, tmp_path / 'b2' / RUN], cohort=cohort,
                      extra=['--allow-missing', 'S5'])
    assert code == 0
    assert 'S5' not in table(out / f'{RUN}-readcounts.csv')[0]
    assert json.loads((out / 'merge_status.json').read_text())['allow_missing'] == ['S5']


def test_merge_status_keys(tmp_path):
    _, out = merge(tmp_path, two_batches(tmp_path))
    status = json.loads((out / 'merge_status.json').read_text())
    assert list(status) == ['merge', 'cohort_sheet', 'allow_missing', 'samples', 'batches', 'sample_batch', 'settings',
                            'sheet_differences', 'warnings', 'checks', 'qc', 'linked', 'linked_files', 'files']
    assert status['samples'] == 4 and len(status['batches']) == 2 and status['batches'][0]['threads'] == 8
    assert f'{RUN}-readcounts.csv' in status['files'] and 'merge_status.json' not in status['files']


# ----------------------------------------------------------------------------- refusals (nothing written)
def refused(tmp_path, capsys, batches, words, **kwargs):
    code, out = merge(tmp_path, batches, **kwargs)
    text = capsys.readouterr().out
    assert code == 2 and 'REFUSED, nothing written' in text and words in text, text
    assert not out.exists() and not Path(str(out) + '.tmp').exists()
    return text


def test_r1_a_batch_not_finished(tmp_path, capsys):
    b1, b2 = two_batches(tmp_path)
    edit_json(b2 / 'run_status.json', lambda d: d.update(status='running'))
    text = refused(tmp_path, capsys, (b1, b2), 'M1: levelA_pe is running, or was stopped hard')
    assert 'run_id' in text and 'verdict' in text                    # the state table is printed when refusing


def test_r2_a_batch_not_valid_or_not_checked(tmp_path, capsys):
    b1, b2 = two_batches(tmp_path)
    edit_json(b2 / 'run_status.json', lambda d: d.update(verdict='RESULTS NOT VALID: 1 of 52 checks failed'))
    refused(tmp_path, capsys, (b1, b2), 'M2: levelA_pe: RESULTS NOT VALID')
    edit_json(b2 / 'run_status.json', lambda d: d.update(verdict='RESULTS NOT CHECKED: the QC report is switched off'))
    refused(tmp_path, capsys, (b1, b2), 'qc_report: false')


def test_r3_samples_missing_twice_or_not_in_the_sheet(tmp_path, capsys):
    b1, b2 = two_batches(tmp_path)
    refused(tmp_path, capsys, (b1, b2), 'M3: S9 is in no batch', cohort=sheet(tmp_path, order=('S1', 'S2', 'S3', 'S4', 'S9')))
    refused(tmp_path, capsys, (b1, b2), 'M3: S4 (levelA_pe) is not in the cohort sheet', cohort=sheet(tmp_path, order=('S1', 'S2', 'S3')))
    b3 = batch(tmp_path, 'b1', 'again')                              # S1 and S2 a second time
    refused(tmp_path, capsys, (b1, b2, b3), 'M3: a sample in two batches: S1')
    refused(tmp_path, capsys, (b1, b2), '--allow-missing S9 is not in the cohort sheet', extra=['--allow-missing', 'S9'])


def test_r4_fastq_files_differ_from_the_cohort_sheet(tmp_path, capsys):
    b1, b2 = two_batches(tmp_path)
    cohort = sheet(tmp_path, extra={s: {'fastq_file': f'{s}_other.fastq.gz'} for s in ('S1',)} | {
        s: {} for s in ('S2', 'S3', 'S4')})
    refused(tmp_path, capsys, (b1, b2), 'M4: S1 fastq_file', cohort=cohort)


def test_other_sheet_columns_are_taken_from_the_cohort_sheet_with_a_warning(tmp_path, capsys):
    cohort = sheet(tmp_path, extra={s: {'age': str(50 + i)} for i, s in enumerate(('S1', 'S2', 'S3', 'S4'))})
    code, out = merge(tmp_path, two_batches(tmp_path), cohort=cohort)
    assert code == 0 and 'WARNING: S1 age' in capsys.readouterr().out
    assert table(out / 'sample_sheet.csv')[1][-1] == '50'
    summary = table(out / f'{RUN}-cohort_summary.tsv', '\t')
    assert summary[0][3] == 'age' and summary[1][3] == '50'


def test_r5_versions_and_fingerprints(tmp_path, capsys):
    b1, b2 = two_batches(tmp_path)
    edit_json(b2 / 'run_status.json', lambda d: d['pipeline_version'].update(version='0.4.2'))
    refused(tmp_path, capsys, (b1, b2), 'M5: version differs')
    edit_json(b2 / 'run_status.json', lambda d: d['pipeline_version'].update(version='0.4.1.dev0', code_fingerprint='x' * 64))
    refused(tmp_path, capsys, (b1, b2), 'M5: code fingerprint differs')
    for b in (b1, b2):
        edit_json(b / 'run_status.json', lambda d: d['pipeline_version'].update(code_fingerprint='unknown'))
    refused(tmp_path, capsys, (b1, b2), 'has no code fingerprint (unknown)')


def test_r5_the_version_of_merge_itself(tmp_path, capsys, monkeypatch):
    monkeypatch.setattr(mr, 'merge_version', lambda: {'version': '0.5.0', 'code_fingerprint': 'y', 'git_commit': 'z'})
    refused(tmp_path, capsys, two_batches(tmp_path), 'merge 0.5.0')


def test_a_different_fingerprint_of_merge_is_a_warning(tmp_path, capsys, monkeypatch):
    monkeypatch.setattr(mr, 'merge_version', lambda: {'version': '0.4.1.dev0', 'code_fingerprint': 'y' * 64,
                                                      'git_commit': 'z'})
    code, out = merge(tmp_path, two_batches(tmp_path))
    assert code == 0 and 'code fingerprint of merge' in capsys.readouterr().out
    assert json.loads((out / 'merge_status.json').read_text())['merge']['code_fingerprint'] == 'y' * 64


def test_r6_references(tmp_path, capsys):
    b1, b2 = two_batches(tmp_path)
    edit_json(b2 / 'qc' / 'qc_metrics.json', lambda d: d['provenance']['prov.reference_build'].update(build='v2'))
    refused(tmp_path, capsys, (b1, b2), 'M6: references (MANIFEST) differs')
    edit_json(b2 / 'qc' / 'qc_metrics.json', lambda d: d['provenance'].pop('prov.reference_build'))
    refused(tmp_path, capsys, (b1, b2), 'M6: levelA_pe: its references have no MANIFEST')


@pytest.mark.parametrize('key, value', [('multimap', 50), ('remove_antisense', False), ('species', 'mouse'),
                                        ('keep_classes', 'miRNA'), ('paired_end', False), ('count_ribospike', False)])
def test_r7_settings(tmp_path, capsys, key, value):
    b1, b2 = two_batches(tmp_path)
    edit_yaml(b2 / 'run_config.yaml', **{key: value})
    refused(tmp_path, capsys, (b1, b2), f'M7: {key} differs')


def test_threads_are_not_refused_but_warned(tmp_path, capsys):
    b1, b2 = two_batches(tmp_path)
    edit_yaml(b2 / 'run_config.yaml', threads=16)
    code, out = merge(tmp_path, (b1, b2))
    assert code == 0 and 'different threads (16, 8)' in capsys.readouterr().out
    assert any('trim.insert_size_peak' in w for w in json.loads((out / 'merge_status.json').read_text())['warnings'])


def test_r8_tables_and_gene_symbols(tmp_path, capsys):
    b1, b2 = two_batches(tmp_path)
    with open(b2 / 'tables' / 'order.tsv', 'a') as f:
        f.write('extra\n')
    refused(tmp_path, capsys, (b1, b2), 'M8: tables/ differs')
    shutil.copy(b1 / 'tables' / 'order.tsv', b2 / 'tables' / 'order.tsv')
    edit_json(b2 / 'qc' / 'qc_metrics.json',
              lambda d: d['provenance']['prov.class_tables']['gene_symbols'].update(sha256='0' * 64))
    refused(tmp_path, capsys, (b1, b2), 'M8: the gene-symbol table differs')


def test_r9_a_table_missing_in_some_batches_or_called_for_but_missing_in_all(tmp_path, capsys):
    b1, b2 = two_batches(tmp_path)
    (b2 / f'{RUN}-classlengths.csv').unlink()
    refused(tmp_path, capsys, (b1, b2), f'M9: {{run}}-classlengths.csv is missing in {b2}')
    shutil.copy(b1 / f'{RUN}-classlengths.csv', b2 / f'{RUN}-classlengths.csv')
    for b in (b1, b2):
        (b / f'{RUN}-genecounts.csv').unlink()
    refused(tmp_path, capsys, (b1, b2), 'M9: {run}-genecounts.csv is missing in every batch, but the settings call')


def test_r10_a_feature_annotated_differently(tmp_path, capsys):
    b1, b2 = two_batches(tmp_path)
    rows = table(b2 / f'{RUN}-featureclasses.csv')
    shared = {r[0] for r in table(b1 / f'{RUN}-featureclasses.csv')[1:]} & {r[0] for r in rows[1:]}
    assert shared                                          # level A batches share some features
    for r in rows[1:]:
        if r[0] in shared:
            r[1] = 'other_class'
    with open(b2 / f'{RUN}-featureclasses.csv', 'w', newline='') as f:
        csv.writer(f, lineterminator='\n').writerows(rows)
    refused(tmp_path, capsys, (b1, b2), 'M10: feature')


def test_r11_folders(tmp_path, capsys):
    b1, b2 = two_batches(tmp_path)
    refused(tmp_path, capsys, (b1, b1), 'is given twice')
    refused(tmp_path, capsys, (b1.parent, b2), f'(did you mean {b1}?)')
    (tmp_path / 'cohort' / RUN).mkdir(parents=True)
    code, _ = merge(tmp_path, (b1, b2))
    assert code == 2 and 'exists; give a new name' in capsys.readouterr().out
    shutil.rmtree(tmp_path / 'cohort')
    (tmp_path / 'cohort' / f'{RUN}.tmp').mkdir(parents=True)
    code, _ = merge(tmp_path, (b1, b2))
    assert code == 2 and 'a merge was stopped hard or is running' in capsys.readouterr().out
    refused(tmp_path, capsys, (b1, b2), 'cohort name must use letters', out=tmp_path / 'x' / '1cohort')
    refused(tmp_path, capsys, (b1, b2), 'lies inside a batch run folder', out=b1 / 'cohort')


def test_r12_the_cohort_sheet(tmp_path, capsys):
    b1, b2 = two_batches(tmp_path)
    bad = tmp_path / 'bad.csv'
    bad.write_text('name,fastq_file\nS1,a.fastq.gz\n')
    refused(tmp_path, capsys, (b1, b2), 'M12: the cohort sheet', cohort=bad)
    bad.write_text('sample,fastq_file\nS1,a.fastq.gz\ns1,b.fastq.gz\n')
    refused(tmp_path, capsys, (b1, b2), 'M12: sample names given more than once', cohort=bad)


def test_every_refusal_is_reported_together_with_the_state_table(tmp_path, capsys):
    """The state table is printed also when refusing, and every refusal at once; before release 0.4.1's review a
    folder or sheet problem (M11, M12) stopped merge before the table and the other checks."""
    b1, b2 = two_batches(tmp_path)
    edit_json(b2 / 'run_status.json', lambda d: d.update(status='running'))
    existing = tmp_path / 'merged' / 'cohort'
    existing.mkdir(parents=True)
    code, _ = merge(tmp_path, (b1, b2), out=existing)
    text = capsys.readouterr().out
    assert code == 2 and 'M11:' in text and 'exists' in text and 'M1: levelA_pe is running' in text
    assert 'run_id' in text and 'verdict' in text and list(existing.iterdir()) == []
    bad = tmp_path / 'bad.csv'
    bad.write_text('sample,fastq\nS1,a.fastq.gz\n')
    text = refused(tmp_path, capsys, (b1, b2), 'M12: the cohort sheet', cohort=bad)
    assert 'M1: levelA_pe is running' in text and 'run_id' in text and 'M3' not in text   # no M3 from a bad sheet


# ----------------------------------------------------------------------------- failures after the checks
def test_a_failing_gene_table_step_leaves_nothing(tmp_path, capsys, monkeypatch):
    def fail(name, out):
        raise mr.Failed('collapseGenes.py failed: test')
    monkeypatch.setattr(mr, 'make_gene_tables', fail)
    code, out = merge(tmp_path, two_batches(tmp_path))
    assert code == 1 and 'FAILED, nothing kept: collapseGenes.py failed' in capsys.readouterr().out
    assert not out.exists() and not Path(str(out) + '.tmp').exists()


def test_the_check_after_writing_finds_a_lost_count(tmp_path, capsys, monkeypatch):
    original = mr.join_wide

    def lossy(kind, batches, samples, out):
        original(kind, batches, samples, out)
        if kind.path == '{run}-classcounts.csv':
            rows = table(mr.table_path(out, kind))                 # plant a wrong count: one more in S1's first class
            rows[1][1] = str(int(float(rows[1][1])) + 1)
            with open(mr.table_path(out, kind), 'w', newline='') as f:
                csv.writer(f, lineterminator='\n').writerows(rows)
    monkeypatch.setattr(mr, 'join_wide', lossy)
    code, out = merge(tmp_path, two_batches(tmp_path))
    assert code == 1 and 'the merged tables differ from the batches' in capsys.readouterr().out
    assert not out.exists() and not Path(str(out) + '.tmp').exists()


# ----------------------------------------------------------------------------- the cohort summary
def metrics_of(folder, sample):
    rows = table(folder / 'qc' / 'metrics_long.tsv', '\t')
    return {r[3]: float(r[4]) for r in rows[1:] if r[1] == sample}


def summary_of(out):
    rows = table(out / f'{RUN}-cohort_summary.tsv', '\t')
    return {r[0]: dict(zip(rows[0], r)) for r in rows[1:]}


def test_summary_formulas_paired_end(tmp_path):
    _, out = merge(tmp_path, two_batches(tmp_path))
    s, m = summary_of(out)['S1'], metrics_of(FIXTURES / 'b1' / RUN, 'S1')
    assert s['run_id'] == RUN and s['reads_in'] == str(int(m['trim.pairs_in']))
    assert s['adapter_dimers'] == f"{m['trim.adapter_dimer_pairs'] / m['trim.pairs_in']:.4f}"
    assert s['mapped'] == f"{m['assign.mapped'] / m['map.total_in']:.4f}"
    assert s['miRNA'] == f"{m['assign.class.miRNA.reads'] / m['assign.kept']:.4f}"
    assert s['spike_ins'] == f"{m['spike.reads'] / m['map.total_in']:.4f}"
    listed = sum(m.get(f'assign.class.{c}.reads', 0) for c in mr.SUMMARY_CLASSES)
    spikes = sum(v for k, v in m.items() if k.startswith('assign.class.RiboSpike') and k.endswith('.reads'))
    assert s['other_classes'] == f"{(m['assign.kept'] - listed - spikes) / m['assign.kept']:.4f}"
    assert s['Mt_tRNA'] == '0.0000'                     # a class S1 has no row for counts 0
    assert s['warnings'] == '2' and s['library_size'] == str(int(m['counts.library_size']))


def test_summary_single_end_ids_and_empty_cells(tmp_path):
    b1, b2 = two_batches(tmp_path)
    renamed = {'trim.pairs_in': 'trim.reads_in', 'trim.adapter_dimer_pairs': 'trim.adapter_dimer_reads',
               'trim.short_insert_pairs': 'trim.short_insert_reads'}
    for b in (b1, b2):
        edit_yaml(b / 'run_config.yaml', paired_end=False)
        rows = table(b / 'qc' / 'metrics_long.tsv', '\t')
        for r in rows[1:]:
            r[3] = renamed.get(r[3], r[3])
            if r[1] == 'S3' and r[3] == 'map.total_in':
                r[4] = '0'                                  # a zero denominator gives an empty cell
        with open(b / 'qc' / 'metrics_long.tsv', 'w', newline='') as f:
            csv.writer(f, delimiter='\t', lineterminator='\n').writerows(rows)
    _, out = merge(tmp_path, (b1, b2))
    summary, m = summary_of(out), metrics_of(b1, 'S1')
    assert summary['S1']['reads_in'] == str(int(m['trim.reads_in']))
    assert summary['S1']['short_inserts'] == f"{m['trim.short_insert_reads'] / m['trim.reads_in']:.4f}"
    assert summary['S3']['mapped'] == '' and summary['S3']['spike_ins'] == ''


def test_a_sheet_column_named_like_a_summary_column_gets_a_prefix(tmp_path):
    cohort = sheet(tmp_path, extra={s: {'warnings': 'none', 'run_id': 'plate7'} for s in ('S1', 'S2', 'S3', 'S4')})
    _, out = merge(tmp_path, two_batches(tmp_path), cohort=cohort)
    header = table(out / f'{RUN}-cohort_summary.tsv', '\t')[0]
    assert header[:5] == ['sample', 'run_id', 'warnings', 'sheet_warnings', 'sheet_run_id']


def test_written_numbers():
    assert [mr.written(v) for v in ('1981.0', '7', '16.5', '', 'abc', '0.0', 'nan')] == \
        ['1981', '7', '16.5', '', 'abc', '0', 'nan']


def test_m14_references_not_readable(tmp_path, capsys):
    """The cohort's QC report is made with the batches' references (dbdir of qc/run_config.yaml): test run of
    2026-12-17: batches made with --references failed in merge's check after writing; now refused first."""
    b1, b2 = two_batches(tmp_path)
    (b1 / 'qc' / 'run_config.yaml').write_text(yaml.safe_dump({'dbdir': str(tmp_path / 'nowhere') + '/'}))
    refused(tmp_path, capsys, (b1, b2), 'M14: levelA_pe: its dbdir ')
