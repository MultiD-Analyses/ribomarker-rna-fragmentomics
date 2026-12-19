#!/usr/bin/env bash
# Test layer 2 of `batches`: the bash logic of run_batches.slurm, without SLURM or Apptainer (fakes on PATH).
# Written for bash 4.2 as well as 5 (no namerefs, no ${x@Q}, no wait -n), so that it can also run in the bash:4.2
# image (docker/tests/batches/run_bash42.sh). Called by test_batches_script.py.
#
#   bash docker/tests/batches/script_tests.sh WORK
#     WORK holds out/cohort/run_batches.slurm, written by `batches` with --sif WORK/rm.sif and two batches.
# Prints "ok"/"FAIL" per check; exits 1 if any check failed.
W=$1
S=$W/out/cohort/run_batches.slurm
OUT=$W/out/cohort
DIR=$(sed -n 's/^DIR=//p' "$S")
SIF=$(sed -n 's/^SIF=//p' "$S")
B=$W/fakebin
mkdir -p "$B"
export W_ARGS=$W/args W_EVENTS=$W/events
passed=0; failed=0
ok() { echo "ok   $1"; passed=$((passed + 1)); }
bad() { echo "FAIL $1: $2"; failed=$((failed + 1)); }
check() { if [ "$2" = "$3" ]; then ok "$1"; else bad "$1" "expected [$3], got [$2]"; fi; }

# fake apptainer: writes its arguments, one per line, to $W_ARGS. FAKE=exit0 (default), exit130, or sleep: waits up
# to 10 s, and on TERM notes it in $W_EVENTS and exits 130 half a second later.
cat > "$B/apptainer" <<'EOF'
#!/usr/bin/env bash
[ "$1" = --version ] && { echo "apptainer version fake"; exit 0; }
printf '%s\n' "$@" > "$W_ARGS"
case ${FAKE:-exit0} in
  exit0) exit 0 ;;
  exit130) exit 130 ;;
  sleep) trap 'echo TERM >> "$W_EVENTS"; sleep 0.5; exit 130' TERM
         echo started >> "$W_EVENTS"
         i=0; while [ $i -lt 100 ]; do sleep 0.1; i=$((i + 1)); done; exit 0 ;;
esac
EOF
# fake squeue: prints $FAKE_SQUEUE after $FAKE_SQUEUE_SLEEP seconds, exits $FAKE_SQUEUE_RC
cat > "$B/squeue" <<'EOF'
#!/usr/bin/env bash
sleep "${FAKE_SQUEUE_SLEEP:-0}"
for j in $FAKE_SQUEUE; do echo "$j"; done
exit "${FAKE_SQUEUE_RC:-0}"
EOF
chmod +x "$B/apptainer" "$B/squeue"

export PATH="$B:$PATH" SLURM_ARRAY_TASK_ID=1 SLURM_CPUS_PER_TASK=4 SLURM_ARRAY_JOB_ID=77 SLURM_JOB_ID=78 \
       SLURM_JOB_NAME=cohort USER=tester
reset() { rm -f "$W_ARGS" "$W_EVENTS" "$W/log"; unset FAKE FAKE_SQUEUE FAKE_SQUEUE_RC FAKE_SQUEUE_SLEEP; }
edited() {                 # edited NAME 'RUN_OPTIONS=(...)' 'EXTRA_BINDS=(...)' : a copy of the script, as a user edits it
  local copy=$W/$1.slurm
  sed -e "s|^RUN_OPTIONS=().*|$2|" -e "s|^EXTRA_BINDS=().*|$3|" "$S" > "$copy"
  echo "$copy"
}
run_task() { bash "$@" > "$W/log" 2>&1; echo $?; }
events() { local n; n=$(grep -c "^$1\$" "$W_EVENTS" 2> /dev/null); echo "${n:-0}"; }
wait_started() { local i=0; while [ $i -lt 50 ] && ! grep -q started "$W_EVENTS" 2> /dev/null; do sleep 0.1; i=$((i + 1)); done; }

# --- the arguments
reset
check "a task runs and exits with apptainer's code" "$(run_task "$S")" 0
expected="run
--containall
--workdir
$OUT/work/cohort_b01
--bind
$DIR:$DIR:ro
--bind
$OUT
$SIF
run
$OUT/sheets/cohort_b01.csv
$OUT/runs/cohort_b01
--fastq-dir
$DIR
--run-id
cohort_b01
--threads
4"
check "the arguments, with empty arrays adding nothing" "$(cat "$W_ARGS")" "$expected"
check "run folder and workdir made" "$( [ -d "$OUT/runs/cohort_b01" ] && [ -d "$OUT/work/cohort_b01" ] && echo yes)" yes

reset
run_task "$S" --unlock > /dev/null
check "--unlock as the script's argument reaches run" "$(tail -1 "$W_ARGS")" "--unlock"
reset
export UNLOCK=1; run_task "$S" > /dev/null; unset UNLOCK
check "an exported UNLOCK does nothing" "$(grep -c -- --unlock "$W_ARGS")" 0

reset
copy=$(edited opts "RUN_OPTIONS=(--species mouse '/x/*')" "EXTRA_BINDS=(/x/refs /proj)")
check "edited RUN_OPTIONS and EXTRA_BINDS: runs" "$(run_task "$copy")" 0
check "EXTRA_BINDS first and read-only, OUT bound last" \
  "$(sed -n '5,12p' "$W_ARGS" | tr '\n' ' ')" "--bind /x/refs:/x/refs:ro --bind /proj:/proj:ro --bind $DIR:$DIR:ro --bind $OUT "
check "RUN_OPTIONS at the end, a glob character kept literally" "$(tail -3 "$W_ARGS" | tr '\n' ' ')" "--species mouse /x/* "

for o in "--threads=2" "--thr 2" "--run x" "--unl" "--fastq-dir=/y" "--demo" "--t"; do
  reset
  copy=$(edited refused "RUN_OPTIONS=($o)" "EXTRA_BINDS=()")
  check "RUN_OPTIONS ($o) refused" "$(run_task "$copy"):$( [ -f "$W_ARGS" ] && echo started || echo nothing)" "2:nothing"
done
reset
copy=$(edited allowed "RUN_OPTIONS=(--tiers /x/t.tsv --references /x/refs)" "EXTRA_BINDS=(/x)")
check "RUN_OPTIONS (--tiers, --references) allowed" "$(run_task "$copy")" 0

# --- the checks before the start
reset
check "not a SLURM array task: exit 2" "$(SLURM_ARRAY_TASK_ID= run_task "$S")" 2
reset
check "a batch that does not exist: exit 2" "$(SLURM_ARRAY_TASK_ID=9 run_task "$S")" 2
reset
sed "s|^SIF=.*|SIF=$W/missing.sif|" "$S" > "$W/nosif.slurm"
check "a missing SIF: exit 2" "$(run_task "$W/nosif.slurm")" 2
reset
check "squeue lists only this task: runs" "$(FAKE_SQUEUE='77_1 77_2' run_task "$S")" 0
reset
check "an earlier submission runs this batch: exit 2" "$(FAKE_SQUEUE='66_1 77_1' run_task "$S")" 2
grep -q "already running as job 66_1" "$W/log" && ok "the message names the other job" || bad "message" "$(cat "$W/log")"
reset
check "a later submission of this batch: this one runs (the later one stops)" "$(FAKE_SQUEUE='77_1 88_1' run_task "$S")" 0
reset
check "a task of batch 11 does not block batch 1" "$(FAKE_SQUEUE='88_11 88_2' run_task "$S")" 0
reset
check "squeue failing: exit 2" "$(FAKE_SQUEUE_RC=1 run_task "$S")" 2
reset
check "USER unset: runs" "$(env -u USER bash "$S" > "$W/log" 2>&1; echo $?)" 0

# --- exit codes and signals
reset
check "the program's own exit code 130 survives" "$(FAKE=exit130 run_task "$S")" 130

reset; export FAKE=sleep
bash "$S" > "$W/log" 2>&1 & pid=$!
wait_started; kill -USR1 $pid; wait $pid; rc=$?
check "one USR1: exit 130 from the stopped program" "$rc" 130
check "one USR1: TERM sent once" "$(events TERM)" 1
check "one USR1: the last line" "$(tail -1 "$W/log" | cut -d' ' -f1-2)" "exit 130"

reset; export FAKE=sleep
bash "$S" > "$W/log" 2>&1 & pid=$!
wait_started; kill -USR1 $pid; sleep 0.1; kill -USR1 $pid; wait $pid; rc=$?
check "two USR1s: the script waits for the program (exit 130)" "$rc" 130
check "two USR1s: TERM sent once" "$(events TERM)" 1

reset; export FAKE=sleep
bash "$S" > "$W/log" 2>&1 & pid=$!
wait_started; kill -TERM $pid; wait $pid; rc=$?
check "TERM to the shell (time limit): it waits, exit 130" "$rc" 130
check "TERM to the shell: TERM passed on once" "$(events TERM)" 1

reset; export FAKE=sleep FAKE_SQUEUE_SLEEP=1
bash "$S" > "$W/log" 2>&1 & pid=$!
sleep 0.3; kill -USR1 $pid; wait $pid; rc=$?
check "USR1 before the start: exit 130" "$rc" 130
check "USR1 before the start: nothing started" "$( [ -f "$W_ARGS" ] && echo started || echo nothing)" nothing
unset FAKE FAKE_SQUEUE_SLEEP

echo "bash $BASH_VERSION: $passed passed, $failed failed"
[ $failed = 0 ]
