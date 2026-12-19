"""`batches` (release 0.4.1), test layer 1: the command itself.
On made-up sheets and FASTQ files (sizes only matter: large ones are sparse files). Run as a normal user, from the
repository root: python -m pytest docker/tests/batches"""
import csv
import re
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / 'docker' / 'scripts'))
import batchesCommand as bc  # noqa: E402

MB = 10 ** 6
GB = 10 ** 9


def cohort(tmp_path, r1_sizes, pe=True, extra_column=True, lines=None):
    """FASTQ files with the given R1 sizes in bytes (R2: 1 MB) and a sheet; returns (sheet, fastq_dir)."""
    fq = tmp_path / 'fq'
    fq.mkdir(exist_ok=True)
    rows = ['sample,fastq_file' + (',fastq_file2' if pe else '') + (',age' if extra_column else '')]
    for k, size in enumerate(r1_sizes, 1):
        for read, n in (('R1', size), ('R2', MB)):
            if read == 'R2' and not pe:
                continue
            with open(fq / f'S{k}_{read}.fastq.gz', 'wb') as f:
                f.truncate(n)                       # a sparse file: only its size is read
        rows.append(f'S{k},S{k}_R1.fastq.gz' + (f',S{k}_R2.fastq.gz' if pe else '') + (f',{40 + k}' if extra_column else ''))
    sheet = tmp_path / 'cohort.csv'
    sheet.write_text('\n'.join(lines or rows) + '\n')
    return sheet, fq


def run(tmp_path, sheet, fq, *more, out=None, cohort_name='cohort', max_samples='2', time='1-00:00:00'):
    out = out or tmp_path / 'out' / cohort_name
    argv = [str(sheet), str(out), '--fastq-dir', str(fq), '--cohort', cohort_name, '--max-samples', max_samples,
            '--time', time, '--sif', '/proj/x/ribomarker.sif', *more]
    return bc.main(argv), out


def batch_samples(out):
    return [row['samples'].split(';') for row in csv.DictReader(open(out / 'batches.tsv'), delimiter='\t')]


# ----------------------------------------------------------------------------- the batching rule
def sizes(*r1):
    return [(f'S{k}', size, size + MB) for k, size in enumerate(r1, 1)]


def names(batches):
    return [[s[0] for s in b] for b in batches]


def test_max_samples_alone():
    assert names(bc.make_batches(sizes(1, 1, 1, 1, 1), 2, None)) == [['S1', 'S2'], ['S3', 'S4'], ['S5']]


def test_max_gb_alone():
    batches = bc.make_batches(sizes(4 * GB, 4 * GB, 4 * GB, 1 * GB), 100, 8.5)
    assert names(batches) == [['S1', 'S2'], ['S3', 'S4']]


def test_both_limits_the_first_reached_wins():
    batches = bc.make_batches(sizes(1 * GB, 1 * GB, 1 * GB, 5 * GB, 1 * GB), 3, 6)
    assert names(batches) == [['S1', 'S2', 'S3'], ['S4', 'S5']]


def test_a_sample_over_max_gb_gets_a_batch_of_its_own():
    batches = bc.make_batches(sizes(1 * GB, 9 * GB, 1 * GB), 10, 5)
    assert names(batches) == [['S1'], ['S2'], ['S3']]


def test_one_sample_and_max_samples_over_the_cohort():
    assert names(bc.make_batches(sizes(5), 3, None)) == [['S1']]
    assert names(bc.make_batches(sizes(5, 5, 5), 10, None)) == [['S1', 'S2', 'S3']]


def test_batches_are_contiguous_in_the_sheets_order(tmp_path):
    sheet, fq = cohort(tmp_path, [MB] * 7)
    code, out = run(tmp_path, sheet, fq, max_samples='3')
    assert code == 0
    assert batch_samples(out) == [['S1', 'S2', 'S3'], ['S4', 'S5', 'S6'], ['S7']]


@pytest.mark.parametrize('n, last', [(99, 'cohort_b99'), (100, 'cohort_b100')])
def test_batch_ids_are_zero_padded_to_two_digits_and_to_three_from_100_batches(tmp_path, n, last):
    sheet, fq = cohort(tmp_path, [1000] * n, extra_column=False)
    code, out = run(tmp_path, sheet, fq, max_samples='1')
    assert code == 0
    ids = sorted(p.stem for p in (out / 'sheets').glob('cohort_b*.csv'))
    assert ids[0] == ('cohort_b01' if n < 100 else 'cohort_b001') and ids[-1] == last and len(ids) == n
    assert f"printf '%s_b%0{2 if n < 100 else 3}d'" in (out / 'run_batches.slurm').read_text()


# ----------------------------------------------------------------------------- what is written
def test_the_sheets_keep_the_cohort_sheets_lines_unchanged(tmp_path):
    lines = ['sample;fastq_file;fastq_file2;note', 'S1;S1_R1.fastq.gz;S1_R2.fastq.gz; first ', '',
             'S2;S2_R1.fastq.gz;S2_R2.fastq.gz;"a; b"', 'S3;S3_R1.fastq.gz;S3_R2.fastq.gz;x']
    sheet, fq = cohort(tmp_path, [MB, MB, MB], lines=lines)
    sheet.write_bytes(b'\xef\xbb\xbf' + '\r\n'.join(lines).encode())        # BOM, CRLF, no newline at the end
    code, out = run(tmp_path, sheet, fq)
    assert code == 0
    assert (out / 'sheets' / 'cohort.csv').read_bytes() == sheet.read_bytes()
    assert (out / 'sheets' / 'cohort_b01.csv').read_bytes() == (
        'sample;fastq_file;fastq_file2;note\r\nS1;S1_R1.fastq.gz;S1_R2.fastq.gz; first \r\n'
        'S2;S2_R1.fastq.gz;S2_R2.fastq.gz;"a; b"\r\n').encode()
    assert (out / 'sheets' / 'cohort_b02.csv').read_bytes() == (      # the last line gets a newline
        b'sample;fastq_file;fastq_file2;note\r\nS3;S3_R1.fastq.gz;S3_R2.fastq.gz;x\n')
    sys.path.insert(0, str(REPO / 'docker' / 'scripts'))
    import runCommand
    assert runCommand.read_sheet(out / 'sheets' / 'cohort_b01.csv', fq)[0] == [
        ('S1', 'S1_R1.fastq.gz', 'S1_R2.fastq.gz'), ('S2', 'S2_R1.fastq.gz', 'S2_R2.fastq.gz')]


def test_the_folder_and_batches_tsv(tmp_path):
    sheet, fq = cohort(tmp_path, [500 * MB, 300 * MB, 200 * MB])
    code, out = run(tmp_path, sheet, fq)
    assert code == 0 and not Path(f'{out}.tmp').exists()
    # next_steps.txt: the printed next steps, kept (usability test 2026-12-17)
    assert sorted(p.name for p in out.iterdir()) == ['batches.tsv', 'logs', 'next_steps.txt', 'run_batches.slurm', 'sheets']
    assert list((out / 'logs').iterdir()) == []
    rows = list(csv.DictReader(open(out / 'batches.tsv'), delimiter='\t'))
    first = rows[0]
    assert first['batch'] == 'cohort_b01' and first['n_samples'] == '2' and first['samples'] == 'S1;S2'
    assert first['r1_gb'] == '0.800' and first['input_gb'] == '0.802' and first['largest_sample'] == 'S1'
    assert first['hours_8_threads'] == f'{(0.8 * 98 + 1) / 60:.1f}-{(0.8 * 113 + 1) / 60:.1f}'
    assert first['peak_disk_gb'] == f'{1.5 * 0.802 + 3.3 * 0.501:.1f}' and first['final_disk_gb'] == f'{2.9 * 0.8:.1f}'
    assert first['extrapolated'] == ''


def test_other_cores_give_no_time_estimate(tmp_path):
    sheet, fq = cohort(tmp_path, [MB, MB])
    code, out = run(tmp_path, sheet, fq, '--cores', '16')
    rows = list(csv.DictReader(open(out / 'batches.tsv'), delimiter='\t'))
    assert code == 0 and rows[0]['hours_8_threads'] == 'not measured'
    assert '#SBATCH --cpus-per-task=16' in (out / 'run_batches.slurm').read_text()


def test_estimates_beyond_g3_are_flagged(tmp_path, capsys):
    sheet, fq = cohort(tmp_path, [2 * GB, 1 * GB, 1 * GB, 1 * GB])      # batch 1: 3 GB of R1, its largest 2 GB
    code, out = run(tmp_path, sheet, fq)
    rows = list(csv.DictReader(open(out / 'batches.tsv'), delimiter='\t'))
    assert code == 0
    # rounded up to one decimal (usability test 2026-12-17: a batch just beyond showed "x1.0"): 1.74 -> x1.8, 1.16 -> x1.2
    assert rows[0]['extrapolated'] == 'x1.8' and rows[1]['extrapolated'] == 'x1.2'
    assert 'beyond tests' in capsys.readouterr().out


def test_a_sample_deeper_than_measured_is_flagged_alone(tmp_path):
    """The deepest sample measured had 1.397 GB of R1 (the limit was 1.6 GB before release 0.4.1's review)."""
    sheet, fq = cohort(tmp_path, [int(1.5 * GB), int(1.3 * GB)])
    code, out = run(tmp_path, sheet, fq, '--max-samples', '1')
    rows = list(csv.DictReader(open(out / 'batches.tsv'), delimiter='\t'))
    assert code == 0 and rows[0]['extrapolated'] == 'x1.1' and rows[1]['extrapolated'] == ''      # 1.07, rounded up


def test_just_beyond_the_measurements_is_never_shown_as_x1_0():
    """The usability test (2026-12-17) saw "x1.0" for a batch just over the largest run measured."""
    assert bc.estimate([('S1', int(1.41 * GB), int(1.41 * GB))], 8)['extrapolated'] == 'x1.1'   # 1.41 / 1.4
    assert bc.estimate([('S1', int(1.0 * GB), int(1.0 * GB))], 8)['extrapolated'] == ''


def test_the_printout_is_an_aligned_table_then_the_next_steps(tmp_path, capsys):
    """The usability test (2026-12-17): an aligned table; no disk total, estimate or memory lines; numbered next
    steps that say what SLURM answers and where to follow a batch, also in next_steps.txt."""
    sheet, fq = cohort(tmp_path, [MB] * 3)
    code, out = run(tmp_path, sheet, fq)
    text = capsys.readouterr().out
    table = [line for line in text.splitlines() if line.startswith(('batch ', 'cohort_b'))]
    assert code == 0 and len(table) == 3
    assert table[1].index('  2 ') + 2 == table[0].index('samples')            # the columns line up
    assert 'Disk the project' not in text and 'Memory:' not in text and 'Estimates measured' not in text
    assert 'sbatch: Job ... to start at' in text and f'tail -f {out}/logs/cohort_1_<JOB>.log' in text
    assert (out / 'next_steps.txt').read_text().startswith('Next steps')


def test_the_printed_commands(tmp_path, capsys):
    sheet, fq = cohort(tmp_path, [MB] * 5)
    code, out = run(tmp_path, sheet, fq, '--max-parallel', '2')
    text = capsys.readouterr().out
    assert code == 0
    assert f'sbatch --array=1 {out}/run_batches.slurm' in text
    assert f'sbatch --array=2-3%2 {out}/run_batches.slurm' in text          # %J kept
    assert f'merge {out}/merged/cohort --sheet {out}/sheets/cohort.csv {out}/runs/*/*/' in text


# ----------------------------------------------------------------------------- the script's text
def script(tmp_path, *more):
    sheet, fq = cohort(tmp_path, [MB] * 3)
    code, out = run(tmp_path, sheet, fq, *more)
    assert code == 0
    return (out / 'run_batches.slurm').read_text(), out, fq


def test_the_script_is_valid_bash_with_its_sbatch_lines_together_at_the_top(tmp_path):
    text, out, fq = script(tmp_path, '--mem', '16G', '--account', 'sens2026', '--partition', 'core',
                           '--max-parallel', '4')
    assert subprocess.run(['bash', '-n', str(out / 'run_batches.slurm')]).returncode == 0
    lines = text.splitlines()
    sbatch = [k for k, line in enumerate(lines) if line.startswith('#SBATCH')]
    assert sbatch == list(range(1, len(sbatch) + 1))                       # from line 2, none after a command
    assert lines[1:len(sbatch) + 1] == [
        '#SBATCH --job-name=cohort', '#SBATCH --array=1-2%4', '#SBATCH --ntasks=1', '#SBATCH --cpus-per-task=8',
        '#SBATCH --time=1-00:00:00', '#SBATCH --mem=16G', '#SBATCH --account=sens2026', '#SBATCH --partition=core',
        f'#SBATCH --output={out}/logs/%x_%a_%A.log', '#SBATCH --signal=B:USR1@900']
    assert f'OUT={out}\n' in text and f'DIR={fq}\n' in text and 'SIF=/proj/x/ribomarker.sif\n' in text
    assert not re.search(r'@[A-Z]+@', text)                                  # every field filled in


def test_optional_sbatch_lines_are_absent_when_not_given(tmp_path):
    text, _, _ = script(tmp_path)
    assert '--mem' not in text.split('# Written by')[0] and '--account' not in text and '--partition' not in text
    assert '#SBATCH --array=1-2\n' in text


# ----------------------------------------------------------------------------- refusals, nothing written
def refused(tmp_path, capsys, words, *more, sheet=None, fq=None, **kw):
    if sheet is None:
        sheet, fq = cohort(tmp_path, [MB, MB])
    code, out = run(tmp_path, sheet, fq, *more, **kw)
    text = capsys.readouterr().out
    assert code == 2 and 'REFUSED, nothing written' in text and words in text, text
    assert not out.exists() and not Path(f'{out}.tmp').exists()
    return text


def test_b1_a_problem_of_the_sheet(tmp_path, capsys):
    sheet, fq = cohort(tmp_path, [MB, MB])
    (fq / 'S2_R1.fastq.gz').unlink()
    refused(tmp_path, capsys, 'B1: the sample sheet', sheet=sheet, fq=fq)


def test_b2_out_or_out_tmp_exists(tmp_path, capsys):
    sheet, fq = cohort(tmp_path, [MB, MB])
    (tmp_path / 'out' / 'cohort').mkdir(parents=True)
    code, _ = run(tmp_path, sheet, fq)
    assert code == 2 and 'B2:' in capsys.readouterr().out
    (tmp_path / 'out' / 'cohort').rmdir()
    (tmp_path / 'out' / 'cohort.tmp').mkdir()
    code, _ = run(tmp_path, sheet, fq)
    assert code == 2 and 'cohort.tmp exists' in capsys.readouterr().out


def test_b3_out_and_the_fastq_folder_overlap(tmp_path, capsys):
    sheet, fq = cohort(tmp_path, [MB, MB])
    refused(tmp_path, capsys, 'B3:', sheet=sheet, fq=fq, out=fq / 'cohort')


@pytest.mark.parametrize('bad', ['relative/out', '/proj/with space/out', '/proj/a:b/out', '/proj/a,b/out'])
def test_b4_paths(tmp_path, capsys, bad):
    refused(tmp_path, capsys, 'B4:', out=Path(bad))


def test_b5_the_cohort_name(tmp_path, capsys):
    refused(tmp_path, capsys, 'B5:', cohort_name='1cohort')


@pytest.mark.parametrize('more', [('--max-gb', '0'), ()])
def test_b6_limits(tmp_path, capsys, more):
    refused(tmp_path, capsys, 'B6:', *more, max_samples='0' if not more else '2')


@pytest.mark.parametrize('time', ['abc', '0', '19', '1-xx'])
def test_b7_time(tmp_path, capsys, time):
    refused(tmp_path, capsys, 'B7:', time=time)


@pytest.mark.parametrize('more', [('--cores', '0'), ('--max-parallel', '0'), ('--mem', '16GB')])
def test_b8_cores_parallel_memory(tmp_path, capsys, more):
    refused(tmp_path, capsys, 'B8:', *more)


def test_all_refusals_are_reported_together(tmp_path, capsys):
    text = refused(tmp_path, capsys, 'B5:', '--cores', '0', cohort_name='1x', time='abc')
    assert 'B7:' in text and 'B8:' in text


# ----------------------------------------------------------------------------- warnings, written anyway
def test_warnings(tmp_path, capsys):
    sheet, fq = cohort(tmp_path, [3 * GB, 100, 1 * GB])
    code, out = run(tmp_path, sheet, fq, '--max-gb', '2', '--mem', '8G', time='5:00:00')
    text = capsys.readouterr().out
    assert code == 0 and out.exists()
    assert 'WARNING: over --max-gb 2.0, each in a batch of its own: S1' in text
    assert 'WARNING: --time 5:00:00 leaves less than 1.5 x' in text
    assert 'WARNING: --mem 8G is under 12 GB' in text
    assert 'note: R1 under 1 MB' in text and 'S2' in text.split('note: R1 under 1 MB')[1]


# ----------------------------------------------------------------------------- the merge glob
def test_the_merge_glob_selects_exactly_the_run_folders(tmp_path):
    out = tmp_path / 'out'
    for bid, state in (('c_b01', 'done'), ('c_b02', 'done'), ('c_b03', 'never started'), ('c_b04', 'failed')):
        (out / 'runs' / bid).mkdir(parents=True)
        if state != 'never started':
            (out / 'runs' / bid / bid).mkdir()
            (out / 'runs' / bid / bid / 'run_status.json').write_text('{}')
            (out / 'runs' / bid / '.snakemake').mkdir()
    (out / 'work' / 'c_b01').mkdir(parents=True)
    (out / 'failed').mkdir()
    (out / 'runs' / 'c_b04').rename(out / 'failed' / 'c_b04')              # the guide's step after a failed library
    found = subprocess.run(['bash', '-c', f'printf "%s\\n" {out}/runs/*/*/'], capture_output=True, text=True).stdout
    assert found.split() == [f'{out}/runs/c_b01/c_b01/', f'{out}/runs/c_b02/c_b02/']
