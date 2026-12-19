"""The job-array script of `batches` (release 0.4.1), test layers 2 and 3.

Layer 2: its bash logic, by script_tests.sh with fakes of apptainer and squeue (bash 5 here; bash 4.2 by
run_bash42.sh). Layer 3: the whole chain without SLURM: the script, a fake apptainer that runs the real `run`, and a
fake Snakemake; USR1 to the script must stop Snakemake and leave the run `interrupted`. Run as a normal user, from the
repository root: python -m pytest docker/tests/batches"""
import gzip
import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path


REPO = Path(__file__).resolve().parents[3]
HERE = Path(__file__).parent
sys.path.insert(0, str(REPO / 'docker' / 'scripts'))
import batchesCommand as bc  # noqa: E402


def fastq(folder, *names):
    folder.mkdir(parents=True, exist_ok=True)
    for name in names:
        with gzip.open(folder / name, 'wt') as f:
            f.write('@r1\nACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIII\n')


def make_cohort(work, samples=('S1', 'S2')):
    """A cohort of tiny valid FASTQ files, a SIF stand-in and `batches` output in work/out/cohort (one sample a batch)."""
    fastq(work / 'fq', *[f'{s}_{r}.fastq.gz' for s in samples for r in ('R1', 'R2')])
    sheet = work / 'cohort.csv'
    sheet.write_text('sample,fastq_file,fastq_file2\n' + ''.join(f'{s},{s}_R1.fastq.gz,{s}_R2.fastq.gz\n' for s in samples))
    (work / 'rm.sif').write_text('')
    code = bc.main([str(sheet), str(work / 'out' / 'cohort'), '--fastq-dir', str(work / 'fq'), '--cohort', 'cohort',
                    '--max-samples', '1', '--time', '2:00:00', '--sif', str(work / 'rm.sif')])
    assert code == 0
    return work / 'out' / 'cohort'


# ----------------------------------------------------------------------------- layer 2
def test_the_scripts_bash_logic(tmp_path):
    make_cohort(tmp_path)
    result = subprocess.run([os.environ.get('TEST_BASH', 'bash'), str(HERE / 'script_tests.sh'), str(tmp_path)],
                            capture_output=True, text=True, timeout=300)
    assert result.returncode == 0, result.stdout + result.stderr
    assert ', 0 failed' in result.stdout


# ----------------------------------------------------------------------------- layer 3
FAKE_APPTAINER = '''#!/bin/bash
# drops its own options and runs the pipeline's command (after the last "run") with the real main.py
[ "$1" = --version ] && { echo "apptainer version fake"; exit 0; }
args=("$@"); i=$#
while [ $i -gt 0 ]; do i=$((i - 1)); [ "${args[$i]}" = run ] && break; done
if [ -n "${RESET_SIGINT:-}" ]; then     # as Apptainer 1.5.5 was measured to do
  exec env --default-signal=INT "@PYTHON@" "@MAIN@" "${args[@]:$i}"
fi
exec "@PYTHON@" "@MAIN@" "${args[@]:$i}"
'''
FAKE_SNAKEMAKE = '''#!/bin/bash
echo "fake snakemake $(grep SigIgn /proc/$$/status)"
trap 'echo "stopping on SIGINT"; exit 1' INT
echo started; touch "$FAKE_STARTED"                 # run writes run.log in blocks: a marker of its own
for i in $(seq 100); do sleep 0.1; done
echo "ran to the end"
'''


def references(folder):
    (folder / 'genome').mkdir(parents=True)
    (folder / 'genome' / 'human-genome.1.bt2').write_text('x')
    (folder / 'human.dbpaths.csv').write_text('bowtie2,genome/human-genome,T\n')
    (folder / 'human.bed').write_text('c\t1\t2\tf\tpre-mRNA\t+\n')
    (folder / 'MANIFEST_human.json').write_text('{}')


def chain(tmp_path, reset_sigint):
    """Starts batch 1 through the script; returns (exit code, seconds from USR1 to the end, run folder)."""
    out = make_cohort(tmp_path)
    references(tmp_path / 'refs')
    script = out / 'run_batches.slurm'
    script.write_text(script.read_text().replace('RUN_OPTIONS=()', f'RUN_OPTIONS=(--references {tmp_path}/refs)', 1))
    bin_dir = tmp_path / 'bin'
    bin_dir.mkdir()
    for name, text in (('apptainer', FAKE_APPTAINER.replace('@PYTHON@', sys.executable)
                        .replace('@MAIN@', str(REPO / 'docker' / 'scripts' / 'main.py'))),
                       ('snakemake', FAKE_SNAKEMAKE), ('squeue', '#!/bin/bash\nexit 0\n')):
        (bin_dir / name).write_text(text)
        (bin_dir / name).chmod(0o755)
    env = dict(os.environ, PATH=f'{bin_dir}{os.pathsep}{os.environ["PATH"]}', SLURM_ARRAY_TASK_ID='1',
               SLURM_CPUS_PER_TASK='1', SLURM_ARRAY_JOB_ID='77', SLURM_JOB_ID='78', SLURM_JOB_NAME='cohort',
               USER='tester', FAKE_STARTED=str(tmp_path / 'snakemake_started'))
    if reset_sigint:
        env['RESET_SIGINT'] = '1'
    run_dir = out / 'runs' / 'cohort_b01' / 'cohort_b01'
    # started from a non-interactive shell with "&", as SLURM's batch shell starts the script's own "&" job
    shell = subprocess.Popen(['bash', '-c', f'bash {script} > {tmp_path}/task.log 2>&1 & echo $!; wait $!; echo $?'],
                             env=env, stdout=subprocess.PIPE, text=True)
    task = int(shell.stdout.readline())
    for _ in range(300):                                  # until the fake Snakemake runs, its trap set
        if (tmp_path / 'snakemake_started').exists():
            break
        time.sleep(0.1)
    else:
        shell.kill()
        raise AssertionError('Snakemake never started:\n' + (tmp_path / 'task.log').read_text())
    t0 = time.time()
    os.kill(task, signal.SIGUSR1)
    code = int(shell.communicate(timeout=60)[0].strip())
    return code, time.time() - t0, run_dir


def test_usr1_stops_snakemake_through_the_real_run(tmp_path):
    code, seconds, run_dir = chain(tmp_path, reset_sigint=True)
    log = (run_dir / 'run.log').read_text()
    assert code == 130 and seconds < 5, (code, seconds, (tmp_path / 'task.log').read_text())
    assert 'stopping on SIGINT' in log and 'ran to the end' not in log
    assert json.loads((run_dir / 'run_status.json').read_text())['status'] == 'interrupted'


def test_usr1_stops_snakemake_also_when_run_starts_with_sigint_ignored(tmp_path):
    # fails with 0.4.0's run_snakemake, which passed an ignored SIGINT on to Snakemake; passes since release 0.4.1
    code, seconds, run_dir = chain(tmp_path, reset_sigint=False)
    assert code == 130 and seconds < 5 and 'stopping on SIGINT' in (run_dir / 'run.log').read_text()
