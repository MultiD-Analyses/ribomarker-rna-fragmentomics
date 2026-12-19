"""run --fastq-dir DIR (release 0.4.1): the sheet in one folder, the FASTQ files
in another. Run from the repository root: python -m pytest docker/tests/run"""
import sys
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / 'docker' / 'scripts'))
import runCommand as rc  # noqa: E402
from runCommand import RunError  # noqa: E402
from test_run_command import args, command, fastq, references, write_sheet  # noqa: E402


def apart(t, sheet_folder='sheets', fastq_folder='fastq'):
    """A paired-end sample A: its sheet in t/<sheet_folder>, its FASTQ files in t/<fastq_folder>."""
    fastq(t / fastq_folder, 'A_R1.fastq.gz', 'A_R2.fastq.gz')
    write_sheet(t / sheet_folder, 'sample,fastq_file,fastq_file2,age\nA,A_R1.fastq.gz,A_R2.fastq.gz,54\n')
    references(t / 'refs', with_manifest=True)
    return args(t, sheet=str(t / sheet_folder / 'samples.csv'), fastq_dir=str(t / fastq_folder))


def test_the_files_are_read_from_the_fastq_folder(tmp_path):
    p = rc.prepare(apart(tmp_path))
    assert p['input_dir'] == (tmp_path / 'fastq').resolve() and p['mode'] == 'pe'
    assert yaml.safe_load(p['config_text'])['input_dir'] == str((tmp_path / 'fastq').resolve()) + '/'
    assert p['sheet_text'] == 'A,RiboMarker,A_R1.fastq.gz,A_R2.fastq.gz\n'            # as without the option
    assert p['sheet_path'] == (tmp_path / 'sheets' / 'samples.csv').resolve()     # copied to the run as in 0.4.0


def test_the_same_run_without_the_option_differs_only_in_input_dir(tmp_path):
    with_option = rc.prepare(apart(tmp_path / 'a'))
    fastq(tmp_path / 'b' / 'in', 'A_R1.fastq.gz', 'A_R2.fastq.gz')
    write_sheet(tmp_path / 'b' / 'in', 'sample,fastq_file,fastq_file2,age\nA,A_R1.fastq.gz,A_R2.fastq.gz,54\n')
    references(tmp_path / 'b' / 'refs', with_manifest=True)
    without = rc.prepare(args(tmp_path / 'b'))
    a, b = yaml.safe_load(with_option['config_text']), yaml.safe_load(without['config_text'])
    differ = {k for k in a if a[k] != b.get(k)}
    assert differ <= {'input_dir', 'dbdir', 'samples', 'report_title'}             # the folders of each tmp tree


def test_a_missing_fastq_folder_is_refused(tmp_path):
    namespace = apart(tmp_path)
    namespace.fastq_dir = str(tmp_path / 'nowhere')
    with pytest.raises(RunError, match='--fastq-dir: folder not found'):
        rc.prepare(namespace)
    namespace.fastq_dir = str(tmp_path / 'fastq' / 'A_R1.fastq.gz')                 # a file, not a folder
    with pytest.raises(RunError, match='--fastq-dir: folder not found'):
        rc.prepare(namespace)


def test_a_file_only_in_the_sheet_folder_is_not_found(tmp_path):
    namespace = apart(tmp_path)
    (tmp_path / 'fastq' / 'A_R2.fastq.gz').rename(tmp_path / 'sheets' / 'A_R2.fastq.gz')
    with pytest.raises(RunError, match=f'not found in {(tmp_path / "fastq").resolve()}: A_R2.fastq.gz'):
        rc.prepare(namespace)


def test_a_file_named_with_a_path_names_the_fastq_folder(tmp_path):
    namespace = apart(tmp_path)
    write_sheet(tmp_path / 'sheets', 'sample,fastq_file\nA,fastq/A_R1.fastq.gz\n')
    with pytest.raises(RunError, match=r'names of files in the FASTQ folder \(.*fastq\), without a path'):
        rc.prepare(namespace)


@pytest.mark.parametrize('output', ['fastq', 'fastq/results', 'sheets', 'sheets/results'])
def test_the_output_folder_must_not_be_or_lie_in_either_folder(tmp_path, output):
    namespace = apart(tmp_path)
    namespace.output = str(tmp_path / output)
    with pytest.raises(RunError, match='must not be the (FASTQ folder|folder of the sample sheet)'):
        rc.prepare(namespace)


def test_a_space_counts_in_the_fastq_folder_only(tmp_path):
    with pytest.raises(RunError, match='the FASTQ folder path contains a space'):
        rc.prepare(apart(tmp_path / 'a', fastq_folder='my fastq'))
    assert rc.prepare(apart(tmp_path / 'b', sheet_folder='my sheets'))['mode'] == 'pe'


def test_a_resume_needs_the_same_fastq_folder(tmp_path, monkeypatch):
    monkeypatch.setattr(rc, 'run_snakemake', lambda p, unlock: 1)                  # the pipeline "fails"
    namespace = apart(tmp_path)
    base = [namespace.sheet, str(tmp_path / 'out'), '--references', str(tmp_path / 'refs'), '--threads', '1']
    assert rc.main(base + ['--fastq-dir', str(tmp_path / 'fastq')]) == 1          # a failed, resumable run
    assert rc.main(base + ['--fastq-dir', str(tmp_path / 'fastq')]) == 1          # resumed: same failure, not refused
    fastq(tmp_path / 'fastq2', 'A_R1.fastq.gz', 'A_R2.fastq.gz')
    assert rc.main(base + ['--fastq-dir', str(tmp_path / 'fastq2')]) == 2         # refused: other settings


def test_the_demo_does_not_take_the_option(capsys):
    with pytest.raises(SystemExit):
        rc.run_demo(['out', '--fastq-dir', 'x'])
    assert 'unrecognized arguments: --fastq-dir' in capsys.readouterr().err


def test_command_line_option_reaches_prepare(tmp_path):
    namespace = apart(tmp_path)
    parsed = rc.parse_args([namespace.sheet, str(tmp_path / 'out'), '--fastq-dir', str(tmp_path / 'fastq')])
    assert parsed.fastq_dir == str(tmp_path / 'fastq')
    assert rc.parse_args(command(tmp_path)).fastq_dir is None
