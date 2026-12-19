"""batchesCommand.py -- `batches`: a cohort's sample sheet split into batches, and one SLURM job-array script that runs
each batch with `run` inside the SIF (release 0.4.1; the user guide explains the steps).

    main.py batches SHEET OUT --fastq-dir DIR --cohort NAME --max-samples K [--max-gb G] --time T --sif SIF
                    [--cores C] [--mem M] [--account A] [--partition P] [--max-parallel J]

Writes OUT/sheets/ (cohort.csv and one sheet per batch), OUT/run_batches.slurm, OUT/batches.tsv, OUT/next_steps.txt
(what is printed under "Next steps") and an empty OUT/logs/.
Reads only the sheet and the sizes of the FASTQ files; runs nothing. Exit codes: 0 written; 2 refused, nothing
written. `run` itself is not changed.
"""
import argparse
import csv
import datetime as dt
import math
import os
import re
import shutil
import sys
from pathlib import Path

import runCommand

SAFE_PATH = re.compile(r'^/[A-Za-z0-9_./-]*$')     # absolute; no spaces, ':' or ',' (--bind separators)
TIME = re.compile(r'^(?:(\d+)-)?(\d+)(?::(\d+))?(?::(\d+))?$')   # sbatch --time forms (checked further below)
MEM = re.compile(r'^(\d+)([KMGT]?)$')
GB = 1e9                                          # as run counts (runCommand.py:549)

# measured for release 0.4.1 on a laptop (Docker, 8 threads; 11 runs of 0.05 to 1.7 GB of R1)
MINUTES_PER_GB = (98, 113)        # time per GB of R1
MINUTES_FIXED = 1                 # tables, QC, report
PEAK_INPUT, PEAK_LARGEST = 1.5, 3.3   # disk at the peak: x batch input (R1+R2) + y largest sample's input
FINAL_PER_R1 = 2.9                # the final run folder per GB of R1 (2.8-2.9)
MEASURED_BATCH_R1, MEASURED_SAMPLE_R1 = 1.72, 1.4   # the largest run and the deepest sample (1.397) measured, GB of R1
MEM_ADVICE_GB = 12                # 1.5 x the 8.1 GB peak measured; a margin
USR1_LEAD_MIN = 15                # --signal=B:USR1@900
SMALL_R1 = 1e6                    # a note for samples under 1 MB of R1


class Refused(Exception):
    """Reasons to write nothing, for the user."""


def say(text=''):
    print(text, flush=True)


# ----------------------------------------------------------------------------- reading
def sheet_lines(path):
    """The sheet's header line and each sample's line, unchanged (line endings kept), by sample name.
    The same reading as runCommand.read_sheet: UTF-8 with or without a byte-order mark, comma or semicolon, blank
    rows skipped, the `sample` column found by name."""
    with open(path, encoding='utf-8-sig', newline='') as f:     # newline='': CRLF kept as it is
        lines = f.read().splitlines(keepends=True)
    first = lines[0] if lines else ''
    delimiter = ';' if first.count(';') > first.count(',') else ','
    kept = [(line, [c.strip() for c in row]) for line, row in zip(lines, csv.reader(lines, delimiter=delimiter))
            if any(c.strip() for c in row)]
    kept = [(line if line.endswith(('\n', '\r')) else line + '\n', row) for line, row in kept]   # the last line too
    header, cells = kept[0]
    column = cells.index('sample')
    return header, {row[column]: line for line, row in kept[1:]}


def minutes(text):
    """sbatch's --time forms in minutes: M, M:S, H:M:S, D-H, D-H:M, D-H:M:S; None if none of them."""
    m = TIME.match(text)
    if not m:
        return None
    d, a, b, c = m.groups()
    if d is None:                                   # M, M:S, H:M:S
        if c is not None:
            return int(a) * 60 + int(b) + int(c) / 60
        return int(a) + (int(b) / 60 if b is not None else 0)
    hours, mins, secs = int(a), int(b or 0), int(c or 0)   # D-H, D-H:M, D-H:M:S
    return int(d) * 1440 + hours * 60 + mins + secs / 60


def mem_gb(text):
    """sbatch's --mem (default unit M) in GB of 1024 MB, or None if not in its form."""
    m = MEM.match(text)
    if not m:
        return None
    return int(m.group(1)) * {'K': 1 / 1024 ** 2, '': 1 / 1024, 'M': 1 / 1024, 'G': 1, 'T': 1024}[m.group(2)]


def check(args):
    """All refusals (B1-B8), reported together; returns the samples [(name, r1, r2)] and the mode."""
    problems = []
    for name in ('sheet', 'out', 'fastq_dir', 'sif'):
        value = getattr(args, name)
        if not SAFE_PATH.match(value):
            problems.append(f'B4: {value}: give an absolute path made only of letters, digits, "_", ".", "/" and "-"')
    if not runCommand.NAME.match(args.cohort):
        problems.append(f'B5: --cohort {args.cohort!r}: use letters, digits, "_" and "-" only, starting with a letter')
    if args.max_samples < 1 or (args.max_gb is not None and args.max_gb <= 0):
        problems.append('B6: --max-samples must be 1 or more and --max-gb more than 0')
    t = minutes(args.time)
    if t is None:
        problems.append(f'B7: --time {args.time!r}: use a form sbatch takes (M, M:S, H:M:S, D-H, D-H:M, D-H:M:S)')
    elif t < 20:
        problems.append(f'B7: --time {args.time}: at least 20 minutes '
                        f'(the stop signal comes {USR1_LEAD_MIN} min before the limit)')
    if args.cores < 1 or (args.max_parallel is not None and args.max_parallel < 1):
        problems.append('B8: --cores and --max-parallel must be 1 or more')
    if args.mem is not None and mem_gb(args.mem) is None:
        problems.append(f'B8: --mem {args.mem!r}: a number with K, M, G or T, e.g. 16G')
    out, fastq_dir = Path(args.out), Path(args.fastq_dir)
    if out.exists() or Path(f'{out}.tmp').exists():
        problems.append(f'B2: {out if out.exists() else str(out) + ".tmp"} exists; give a new name')
    if not any(p.startswith('B4') for p in problems):
        o, d = Path(os.path.realpath(out)), Path(os.path.realpath(fastq_dir))
        if o == d or d in o.parents or o in d.parents:
            problems.append(f'B3: {out} and the FASTQ folder {fastq_dir} must not lie in each other')
    samples, mode = [], None
    if not any(p.startswith('B4') for p in problems):
        try:
            samples, mode = runCommand.read_sheet(args.sheet, fastq_dir)
        except runCommand.RunError as error:
            problems.append(f'B1: {error}')
    if problems:
        raise Refused('\n'.join(problems))
    return samples, mode


# ----------------------------------------------------------------------------- batching and estimates
def make_batches(sizes, max_samples, max_gb):
    """Contiguous batches in the sheet's order. sizes: [(name, r1_bytes, input_bytes)]. A new batch starts when the
    next sample would make more than max_samples samples or more than max_gb GB of R1; a sample over max_gb alone."""
    batches, current = [], []
    for sample in sizes:
        r1 = sum(s[1] for s in current) + sample[1]
        if current and (len(current) + 1 > max_samples or (max_gb is not None and r1 / GB > max_gb)):
            batches.append(current)
            current = []
        current.append(sample)
    if current:
        batches.append(current)
    return batches


def estimate(batch, cores):
    """The estimates for one batch: r1 and input GB, the largest sample, time (min) or None, peak and final GB."""
    r1 = sum(s[1] for s in batch) / GB
    largest = max(batch, key=lambda s: s[1])
    peak = PEAK_INPUT * sum(s[2] for s in batch) / GB + PEAK_LARGEST * largest[2] / GB
    final = FINAL_PER_R1 * r1
    time = None if cores != 8 else tuple(r1 * m + MINUTES_FIXED for m in MINUTES_PER_GB)
    k = max(r1 / MEASURED_BATCH_R1, largest[1] / GB / MEASURED_SAMPLE_R1)
    return {'r1_gb': r1, 'input_gb': sum(s[2] for s in batch) / GB, 'largest': largest[0],
            'largest_r1_gb': largest[1] / GB, 'minutes': time, 'peak_gb': peak, 'final_gb': final,
            'extrapolated': f'x{math.ceil(k * 10) / 10:.1f}' if k > 1 else ''}   # rounded up: never x1.0


# ----------------------------------------------------------------------------- the SLURM script
SCRIPT = r'''#!/bin/bash
#SBATCH --job-name=@NAME@
#SBATCH --array=@ARRAY@
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=@CORES@
#SBATCH --time=@TIME@
@OPTIONAL@#SBATCH --output=@OUT@/logs/%x_%a_%A.log
#SBATCH --signal=B:USR1@900
# Written by `batches` (RiboMarker @VERSION@) on @DATE@. Edit only RUN_OPTIONS and EXTRA_BINDS.
# Usage: sbatch [--array=K] run_batches.slurm [--unlock]       (the user guide explains the steps)
# No `set -e` (wait returns above 128 when the trap runs) and no `set -u` (empty arrays under bash before 4.4).
pid=; stop=0; trapped=0
trap 'trapped=1; [ $stop = 1 ] || { stop=1; echo "signal at $(date): stopping run"; [ -n "$pid" ] && kill -TERM "$pid" 2> /dev/null; }' USR1 TERM
RUN_OPTIONS=()        # more options of `run` for every batch, e.g. (--species mouse --config /proj/x/c.yaml)
EXTRA_BINDS=()        # folders of the files named in RUN_OPTIONS, e.g. (/proj/x); bound read-only
SIF=@SIF@
OUT=@OUT@
DIR=@DIR@
id=$(printf '%s_b%0@WIDTH@d' @NAME@ "${SLURM_ARRAY_TASK_ID:-0}")
unlock=(); [ "${1:-}" = --unlock ] && unlock=(--unlock)

fail() { echo "ERROR: $*"; exit 2; }
[ -n "${SLURM_ARRAY_TASK_ID:-}" ] || fail "not a task of a SLURM job array (submit with sbatch)"
[ -n "${SLURM_CPUS_PER_TASK:-}" ] || fail "SLURM_CPUS_PER_TASK is not set (--cpus-per-task)"
[ -r "$SIF" ] || fail "the SIF cannot be read: $SIF"
[ -f "$OUT/sheets/$id.csv" ] || fail "there is no batch $SLURM_ARRAY_TASK_ID ($OUT/sheets/$id.csv)"
for o in "${RUN_OPTIONS[@]}"; do              # options this script sets, also abbreviated or as --opt=value
  n=${o%%=*}
  case $n in --*) for f in --run-id --threads --fastq-dir --unlock --demo; do
    [ ${#n} -ge 3 ] && [ "${f#"$n"}" != "$f" ] && fail "RUN_OPTIONS must not hold $o: the script sets $f"
  done ;; esac
done
jobs=$(squeue -h -r -u "${USER:-$(id -un)}" -n "${SLURM_JOB_NAME:-@NAME@}" -t RUNNING,COMPLETING -o '%i') \
  || fail "squeue failed, so it cannot be checked that no other task runs batch $id"
for j in $jobs; do                            # another running task of this batch, e.g. the array submitted twice:
  case $j in *_"$SLURM_ARRAY_TASK_ID")          # the earlier submission (lower job id) keeps it, the later one stops
    other=${j%_*}
    [ "$other" -lt "${SLURM_ARRAY_JOB_ID:-0}" ] 2> /dev/null && fail "batch $id is already running as job $j" ;;
  esac
done

mkdir -p "$OUT/runs/$id" "$OUT/work/$id"
binds=()
for b in "${EXTRA_BINDS[@]}"; do binds+=(--bind "$b:$b:ro"); done
binds+=(--bind "$DIR:$DIR:ro" --bind "$OUT")    # OUT last: an EXTRA_BINDS folder above it stays read-only
cmd=(apptainer run --containall --workdir "$OUT/work/$id" "${binds[@]}" "$SIF" run "$OUT/sheets/$id.csv"
         "$OUT/runs/$id" --fastq-dir "$DIR" --run-id "$id" --threads "$SLURM_CPUS_PER_TASK" "${unlock[@]}"
         "${RUN_OPTIONS[@]}")
echo "batch $id: job ${SLURM_JOB_ID:-?} (array ${SLURM_ARRAY_JOB_ID:-?}, task $SLURM_ARRAY_TASK_ID) on $(hostname) at $(date)"
echo "SIF: $SIF ($(stat -c '%s bytes, modified %y' "$SIF")); $(apptainer --version)"
echo "threads: $SLURM_CPUS_PER_TASK; CPUs seen here (nproc): $(nproc)"
echo "command: ${cmd[*]}"
[ $stop = 1 ] && { echo "a signal came before the start: nothing started"; exit 130; }
"${cmd[@]}" &
pid=$!; [ $stop = 1 ] && kill -TERM "$pid"
while :; do trapped=0; wait "$pid"; rc=$?; [ $trapped = 1 ] || break; done
echo "exit $rc at $(date)"; exit $rc
'''


def script_text(args, n_batches, width, version):
    optional = ''.join(f'#SBATCH --{key}={value}\n' for key, value in
                       (('mem', args.mem), ('account', args.account), ('partition', args.partition)) if value)
    array = f'1-{n_batches}' + (f'%{args.max_parallel}' if args.max_parallel else '')
    fields = {'@NAME@': args.cohort, '@ARRAY@': array, '@CORES@': str(args.cores), '@TIME@': args.time,
              '@OPTIONAL@': optional, '@OUT@': args.out, '@SIF@': args.sif, '@DIR@': args.fastq_dir,
              '@WIDTH@': str(width), '@VERSION@': version, '@DATE@': dt.date.today().isoformat()}
    text = SCRIPT
    for key, value in fields.items():
        text = text.replace(key, value)
    return text


# ----------------------------------------------------------------------------- writing and printing
def write(args, batches, estimates, version):
    """Everything into OUT.tmp (an exclusive mkdir), then renamed to OUT."""
    out = Path(args.out)
    tmp = Path(f'{out}.tmp')
    tmp.parent.mkdir(parents=True, exist_ok=True)
    try:
        tmp.mkdir()
    except FileExistsError:
        raise Refused(f'B2: {tmp} exists: another batches command is writing, or one was stopped hard')
    try:
        width = 3 if len(batches) >= 100 else 2
        (tmp / 'sheets').mkdir()
        (tmp / 'logs').mkdir()
        shutil.copyfile(args.sheet, tmp / 'sheets' / 'cohort.csv')
        header, lines = sheet_lines(args.sheet)
        rows = []
        for k, (batch, e) in enumerate(zip(batches, estimates), 1):
            bid = f'{args.cohort}_b{k:0{width}d}'
            with open(tmp / 'sheets' / f'{bid}.csv', 'w', encoding='utf-8', newline='') as f:
                f.write(header + ''.join(lines[s[0]] for s in batch))
            time = '' if e['minutes'] is None else f'{e["minutes"][0] / 60:.1f}-{e["minutes"][1] / 60:.1f}'
            rows.append([bid, len(batch), ';'.join(s[0] for s in batch), f'{e["r1_gb"]:.3f}', f'{e["input_gb"]:.3f}',
                         e['largest'], f'{e["largest_r1_gb"]:.3f}', time or 'not measured',
                         f'{e["peak_gb"]:.1f}', f'{e["final_gb"]:.1f}', e['extrapolated']])
        with open(tmp / 'batches.tsv', 'w', newline='') as f:
            writer = csv.writer(f, delimiter='\t', lineterminator='\n')
            writer.writerow(['batch', 'n_samples', 'samples', 'r1_gb', 'input_gb', 'largest_sample', 'largest_r1_gb',
                             'hours_8_threads', 'peak_disk_gb', 'final_disk_gb', 'extrapolated'])
            writer.writerows(rows)
        script = tmp / 'run_batches.slurm'
        script.write_text(script_text(args, len(batches), width, version))
        script.chmod(0o755)
        (tmp / 'next_steps.txt').write_text('\n'.join(next_steps(args, rows)) + '\n')
        tmp.rename(out)
    except BaseException:
        shutil.rmtree(tmp, ignore_errors=True)
        raise
    return rows


def table_lines(header, rows):
    """The table with its columns aligned: each column as wide as its widest cell."""
    rows = [header] + [[str(cell) for cell in row] for row in rows]
    widths = [max(len(row[i]) for row in rows) for i in range(len(header))]
    return ['  '.join(cell.ljust(width) for cell, width in zip(row, widths)).rstrip() for row in rows]


def next_steps(args, rows):
    """The steps after batches, with what SLURM answers and where to look (also written to OUT/next_steps.txt)."""
    script, n = f'{args.out}/run_batches.slurm', len(rows)
    first = rows[0][0]
    j = f'%{args.max_parallel}' if args.max_parallel else ''
    lines = ['Next steps (the user guide, "Cohorts in batches", explains each):',
             '',
             '1. Check that SLURM accepts the script; nothing runs:',
             f'     sbatch --test-only {script}',
             '   Accepted: "sbatch: Job ... to start at ...". Go to step 2.',
             '   Refused, e.g. "Requested node configuration is not available": the cluster has no node with',
             f'   {args.cores} cores{" and " + args.mem if args.mem else ""} in that partition; change the #SBATCH lines'
             ' of the script, or give the option to sbatch',
             '   (options given to sbatch override the script\'s), e.g. sbatch --test-only --cpus-per-task=4 ...',
             '',
             '2. Run the first batch alone:',
             f'     sbatch --array=1 {script}',
             '   SLURM answers "Submitted batch job <JOB>". Follow it with:',
             '     squeue -u $USER                                   (waiting: PD, running: R)',
             f'     tail -f {args.out}/logs/{args.cohort}_1_<JOB>.log',
             f'   Done when the log ends with "exit 0" and "RESULTS VALID" is in it. Its results and QC report:',
             f'     {args.out}/runs/{first}/{first}/qc/report_technical.html']
    if n > 1:
        lines += ['',
                  '3. Run the other batches (never the whole array again: batch 1 would be refused as finished):',
                  f'     sbatch --array=2-{n}{j} {script}',
                  f'   Each writes {args.out}/logs/{args.cohort}_<batch>_<JOB>.log.']
    lines += ['',
              f'{4 if n > 1 else 3}. When every batch is finished, join them into one cohort folder with one QC report:',
              f'     apptainer run --containall --bind {args.out} {args.sif} merge {args.out}/merged/{args.cohort} '
              f'--sheet {args.out}/sheets/cohort.csv {args.out}/runs/*/*/',
              f'   The cohort: {args.out}/merged/{args.cohort}/ (its tables are named {args.cohort}-*.csv); its report:',
              f'     {args.out}/merged/{args.cohort}/qc/report_technical.html']
    return lines


def report(args, rows, n_samples, mode):
    say(f'{n_samples} samples ({mode}) in {len(rows)} batches, written to {args.out}')
    say()
    header = ['batch', 'samples', 'R1 GB', 'largest sample', 'its R1 GB', 'hours (8 threads)', 'peak disk GB',
              'final GB', 'beyond tests']
    for line in table_lines(header, [[r[0], r[1], r[3], r[5], r[6], r[7], r[8], r[9], r[10]] for r in rows]):
        say(line)
    say()


def warnings(args, batches, estimates, sizes):
    found = []
    if args.max_gb is not None:
        alone = [b[0][0] for b in batches if len(b) == 1 and b[0][1] / GB > args.max_gb]
        if alone:
            found.append(f'over --max-gb {args.max_gb}, each in a batch of its own: {", ".join(alone)}')
    longest = max((e['minutes'][1] for e in estimates if e['minutes']), default=None)
    if longest is not None and minutes(args.time) - USR1_LEAD_MIN < 1.5 * longest:
        found.append(f'--time {args.time} leaves less than 1.5 x the largest batch\'s estimate ({longest / 60:.1f} h) '
                     f'before the stop signal {USR1_LEAD_MIN} min ahead of the limit')
    if args.mem is not None and mem_gb(args.mem) < MEM_ADVICE_GB:
        found.append(f'--mem {args.mem} is under {MEM_ADVICE_GB} GB (about 8 GB per batch was measured on a laptop)')
    if any(e['extrapolated'] for e in estimates):
        found.append('"beyond tests": that batch, or its largest sample, is that many times larger than any measured; '
                     'its hours and disk are extrapolated')
    small = [s[0] for s in sizes if s[1] < SMALL_R1]
    if small:
        found.append('note: R1 under 1 MB (left in their batches; tests showed such samples are safe): '
                     + ', '.join(small))
    for text in found:
        say(f'WARNING: {text}' if not text.startswith('note:') else text)
    return found


# ----------------------------------------------------------------------------- main
def parser():
    ap = argparse.ArgumentParser(prog='batches',
                                 description='Split a cohort sample sheet into batches and write a SLURM job-array '
                                             'script that runs each with run inside the SIF (release 0.4.1).',
                                 epilog='Run it inside the SIF with every folder bound at its own path, e.g. '
                                        'apptainer run --containall --bind <folder of SHEET> --bind DIR:DIR:ro '
                                        '--bind <folder above OUT> SIF batches ... (see the user guide).')
    ap.add_argument('sheet', help='the cohort sample sheet (absolute path)')
    ap.add_argument('out', help='the cohort folder to create (absolute path; must not exist)')
    ap.add_argument('--fastq-dir', required=True, help='the folder of the FASTQ files (absolute path)')
    ap.add_argument('--cohort', required=True, help='the cohort name; batch k is <NAME>_b<k>')
    ap.add_argument('--max-samples', type=int, required=True, help='at most K samples per batch')
    ap.add_argument('--max-gb', type=float, help='at most G GB (10^9 bytes) of R1 per batch')
    ap.add_argument('--time', required=True, help='the SLURM time limit of every task, e.g. 1-00:00:00')
    ap.add_argument('--sif', required=True, help='the SIF\'s absolute path on the cluster')
    ap.add_argument('--cores', type=int, default=8, help='cores per task, also run --threads (default 8)')
    ap.add_argument('--mem', help='memory per task, e.g. 16G (written only when given)')
    ap.add_argument('--account', help='the SLURM account (written only when given)')
    ap.add_argument('--partition', help='the SLURM partition (written only when given)')
    ap.add_argument('--max-parallel', type=int, help='at most J tasks at once (--array=1-N%%J)')
    return ap


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        samples, mode = check(args)
        size = lambda name: os.path.getsize(Path(args.fastq_dir) / name) if name else 0
        sizes = [(name, size(r1), size(r1) + size(r2)) for name, r1, r2 in samples]   # (sample, R1, input) bytes
        batches = make_batches(sizes, args.max_samples, args.max_gb)
        estimates = [estimate(b, args.cores) for b in batches]
        version = runCommand.pipeline_version()['version']
        rows = write(args, batches, estimates, version)
    except Refused as error:
        say(f'REFUSED, nothing written:\n{error}')
        return 2
    report(args, rows, len(samples), mode)
    if warnings(args, batches, estimates, sizes):
        say()
    for line in next_steps(args, rows):
        say(line)
    return 0


if __name__ == '__main__':
    sys.exit(main())
