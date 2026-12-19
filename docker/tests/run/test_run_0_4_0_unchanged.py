"""Release 0.4.1: without --fastq-dir, run behaves exactly as in 0.4.0.

The same inputs go to the frozen 0.4.0 runCommand.py (fixtures/runCommand_0_4_0.py, the file of public-v0.4.0) and to
today's; prepare() must return the same values and refuse with the same messages, and the help text may differ only
by the --fastq-dir option. The modules runCommand imports were unchanged since 0.4.0 when the copy was frozen.
Run from the repository root: python -m pytest docker/tests/run"""
import gzip
import importlib.util
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / 'docker' / 'scripts'))
import runCommand as new  # noqa: E402
from test_run_command import args, fastq, references, write_sheet  # noqa: E402

spec = importlib.util.spec_from_file_location('runCommand_0_4_0', Path(__file__).parent / 'fixtures' / 'runCommand_0_4_0.py')
old = importlib.util.module_from_spec(spec)
spec.loader.exec_module(old)
old.PIPELINE_DIR, old.REFERENCES, old.DEMO = new.PIPELINE_DIR, new.REFERENCES, new.DEMO   # the copy lies elsewhere


def outcome(module, namespace):
    """prepare()'s values (without the start time) or its refusal message, as one comparable value."""
    try:
        p = module.prepare(namespace)
    except module.RunError as error:
        return 'refused: ' + str(error)
    p.pop('first_start')
    return p


def with_the_approved_changes(expected):
    """0.4.0's outcome with the two changes release 0.4.1 makes on purpose (CHANGELOG.md), and no
    other: the time estimate uses the new rate (113 instead of 165 minutes per GB of R1), and the class-table warning
    says "references" where 0.4.0 said "tiers ... tier list". Everything else must still be equal."""
    if isinstance(expected, str):
        return expected
    expected = dict(expected)
    expected['minutes'] = pytest.approx(expected['minutes'] * 113 / 165)
    expected['warnings'] = [w.replace('names tiers that the tier list does not have',
                                      "names references that this run's references do not have")
                            for w in expected['warnings']]
    return expected


# Each case makes its inputs in tmp_path and returns the arguments of prepare().
def pe_sample(t):
    fastq(t / 'in', 'A_R1.fastq.gz', 'A_R2.fastq.gz')
    write_sheet(t / 'in', 'sample,fastq_file,fastq_file2\nA,A_R1.fastq.gz,A_R2.fastq.gz\n')
    references(t / 'refs', with_manifest=True)
    return args(t, run_id='batch1')


def se_excel_sheet(t):
    fastq(t / 'in', 'B.fq.gz', 'A.fq.gz')
    (t / 'in' / 'samples.csv').write_bytes('﻿age;fastq_file;sample\n54;B.fq.gz;B\n61;A.fq.gz;A\n'.encode())
    references(t / 'refs')
    return args(t, run_id='batch1')


def sheet_with_many_problems(t):
    fastq(t / 'in', 'A_R1.fastq.gz')
    write_sheet(t / 'in', 'sample,fastq_file,fastq_file2\nA,A_R1.fastq.gz,sub/A_R2.fastq.gz\n001,missing.fastq.gz,\n'
                          'a b,A_R1.fastq.gz,x.fastq\n')
    references(t / 'refs')
    return args(t)


def missing_file(t):
    fastq(t / 'in', 'A_R1.fastq.gz')
    write_sheet(t / 'in', 'sample,fastq_file\nA,A_R1.fastq.gz\nB,B_R1.fastq.gz\n')
    references(t / 'refs')
    return args(t)


def output_inside_input(t):
    pe_sample(t)
    return args(t, output=str(t / 'in' / 'results'))


def output_is_input(t):
    pe_sample(t)
    return args(t, output=str(t / 'in'))


def space_in_sheet_folder(t):
    fastq(t / 'my in', 'A_R1.fastq.gz')
    write_sheet(t / 'my in', 'sample,fastq_file\nA,A_R1.fastq.gz\n')
    references(t / 'refs')
    return args(t, sheet=str(t / 'my in' / 'samples.csv'))


def bad_run_id(t):
    pe_sample(t)
    return args(t, run_id='2026 run')


def sheet_not_found(t):
    references(t / 'refs')
    return args(t)


def damaged_file(t):
    fastq(t / 'in', 'A_R1.fastq.gz')
    (t / 'in' / 'A_R1.fastq.gz').write_bytes(gzip.compress(b'@r\nACGT\n+\nIIII\n')[:-6])
    write_sheet(t / 'in', 'sample,fastq_file\nA,A_R1.fastq.gz\n')
    references(t / 'refs')
    return args(t)


def report_group_not_a_column(t):
    pe_sample(t)
    (t / 'c.yaml').write_text('report_group: treatment\n')
    return args(t, config=str(t / 'c.yaml'))


def missing_tiers_file(t):
    pe_sample(t)
    return args(t, tiers=str(t / 'order.tsv'))


CASES = [pe_sample, se_excel_sheet, sheet_with_many_problems, missing_file, output_inside_input, output_is_input,
         space_in_sheet_folder, bad_run_id, sheet_not_found, damaged_file, report_group_not_a_column, missing_tiers_file]


@pytest.mark.parametrize('case', CASES, ids=[c.__name__ for c in CASES])
def test_prepare_as_in_0_4_0(tmp_path, case):
    namespace = case(tmp_path)
    expected = with_the_approved_changes(outcome(old, namespace))
    assert outcome(new, namespace) == expected


def test_the_approved_changes_are_seen_by_the_cases(tmp_path):
    """The two changes above must actually show up in a case, or the comparison would not be checking them."""
    namespace = pe_sample(tmp_path)
    p_old, p_new = outcome(old, namespace), outcome(new, namespace)
    assert p_new['minutes'] != pytest.approx(p_old['minutes'])
    assert any('names tiers that the tier list' in w for w in p_old['warnings'])
    assert not any('tier list' in w for w in p_new['warnings'])


def test_the_cases_cover_runs_and_refusals(tmp_path):
    """The comparison above is only worth something if it covers both kinds of outcome."""
    results = [outcome(old, case(tmp_path / case.__name__)) for case in CASES]
    assert sum(isinstance(r, dict) for r in results) == 2
    assert sum(isinstance(r, str) for r in results) == len(CASES) - 2


def help_text(module, capsys):
    with pytest.raises(SystemExit):
        module.parse_args(['--help'])
    return capsys.readouterr().out


def test_help_differs_only_by_the_fastq_dir_option(capsys):
    before, after = help_text(old, capsys), help_text(new, capsys)
    assert '--fastq-dir' not in before and '--fastq-dir FASTQ_DIR' in after
    lines = after.splitlines()
    start = next(i for i, line in enumerate(lines) if line.strip().startswith('--fastq-dir FASTQ_DIR'))
    end = next(i for i in range(start + 1, len(lines)) if lines[i].strip().startswith('--'))
    without_option = ' '.join(lines[:start] + lines[end:]).replace('[--fastq-dir FASTQ_DIR]', '')
    assert without_option.split() == before.split()      # the same words; the usage lines may wrap differently
