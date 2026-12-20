#!/usr/bin/env bash
set -euo pipefail

# MG5 executable. Resolution order:
#   1. the MG5_BIN environment variable, if set
#   2. mg5_aMC on your PATH
# Set MG5_BIN explicitly if you keep several MG5 installations around.
MG5_BIN="${MG5_BIN:-$(command -v mg5_aMC || true)}"
if [[ -z "$MG5_BIN" || ! -x "$MG5_BIN" ]]; then
  echo "ERROR: mg5_aMC not found." >&2
  echo "  Set MG5_BIN=/path/to/MG5_aMC_vX_Y_Z/bin/mg5_aMC, or put mg5_aMC on your PATH." >&2
  exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# ─────────────────────────────────────────────────────────────────────────────
# Positional arguments (all optional with defaults)
#   $1  PROCESS_GEN   full MG5 string, e.g. "p p > mu+ mu- NP^2==1"
#   $2  MASSLESS      "true" / "false"             (default: false)
#   $3  WC_VALUE      Wilson coefficient value      (default: 1)
#   $4  LAMBDA        new-physics scale in GeV      (default: 1000)
#   $5  N_EVENTS      events per operator run       (default: 10000)
#   $6  OUTPUT_DIR    MG5 output directory          (default: ./praxis_runs/test)
# ─────────────────────────────────────────────────────────────────────────────
PROCESS_GEN="${1:-p p > mu+ mu- NP^2==1}"
MASSLESS="${2:-false}"
WC_VALUE="${3:-1}"
LAMBDA="${4:-1000}"
N_EVENTS="${5:-10000}"
OUTPUT_DIR="${6:-$PWD/praxis_runs/test}"

# LAMBDA is handed to MG5 verbatim (see LAMBDA_BLOCK below).  MG5's output is
# discarded, so a value it cannot use would fail silently — reject it here.
if ! python3 -c 'import math, sys
x = float(sys.argv[1])
sys.exit(0 if math.isfinite(x) and x > 0 else 1)' "$LAMBDA" 2>/dev/null; then
  echo "ERROR: LAMBDA must be a positive number of GeV, got '${LAMBDA}'." >&2
  exit 1
fi

# MadGraph's "output" and "launch" commands split their argument at white
# space, so a path containing any would be cut short and the run written
# somewhere else.  The full path matters as well as the one given: MadGraph
# turns a relative path into an absolute one before it runs anything there,
# and every launch then fails if that has white space in it.
OUTPUT_FULL="$(python3 -c 'import os, sys
print(os.path.realpath(sys.argv[1]))' "$OUTPUT_DIR")"
if [[ "$OUTPUT_DIR" =~ [[:space:]] || "$OUTPUT_FULL" =~ [[:space:]] ]]; then
  echo "ERROR: the output path contains white space, which MadGraph cannot handle:" >&2
  if [[ "$OUTPUT_DIR" =~ [[:space:]] ]]; then
    echo "  '${OUTPUT_DIR}'" >&2
  else
    echo "  '${OUTPUT_DIR}', which is '${OUTPUT_FULL}'" >&2
  fi
  echo "  Choose an output directory whose full path has no spaces." >&2
  exit 1
fi

# Process key: strip " NP^2==1" suffix for dict storage and SM run
PROCESS_KEY="${PROCESS_GEN/ NP^2==1/}"

# Choose which process dictionary to update
if $MASSLESS; then
  DICT_MODULE="process_dict_massless"
else
  DICT_MODULE="process_dict"
fi
DICT_FILE="${SCRIPT_DIR}/${DICT_MODULE}.py"

# ─────────────────────────────────────────────────────────────────────────────
# Pre-check: skip entirely if this process is already in the dict
#
# The dictionary is read from DICT_FILE itself, by its path.  Importing it by
# module name instead would let Python pick up a file of the same name from
# the current directory whenever the one beside this script does not exist
# yet, and so skip a scan, or copy entries, on the word of an unrelated file.
#
# A dictionary that cannot be read stops the scan here rather than after it.
# ─────────────────────────────────────────────────────────────────────────────
process_in_dict() {
  python3 - "$DICT_FILE" "$PROCESS_KEY" <<'PYEOF'
import os, sys

path, key = sys.argv[1], sys.argv[2]
results = {}
if os.path.exists(path):
    namespace = {}
    try:
        with open(path) as fh:
            exec(compile(fh.read(), path, "exec"), namespace)
    except Exception as exc:
        sys.exit(f"ERROR: cannot read {path}\n"
                 f"  {type(exc).__name__}: {exc}\n"
                 "  Correct the file, or delete it to start afresh. Nothing was run.")
    results = namespace.get("results", {})
print("yes" if key in results else "no")
PYEOF
}

if ! SKIP_RUN="$(process_in_dict)"; then
  exit 1
fi

if [[ "$SKIP_RUN" == "yes" ]]; then
  echo "Process '${PROCESS_KEY}' already in ${DICT_MODULE}; skipping MG5 run."
  exit 0
fi

# ─────────────────────────────────────────────────────────────────────────────
# Stopping early
#
# Ctrl-C reaches MadGraph as well as this script.  MadGraph abandons the run
# it is on and exits normally, after which bash would carry on with the next
# operator and the abandoned run would look like an operator that does not
# contribute.  So an interrupt ends the scan, with nothing recorded.  (bash
# runs the trap as soon as the command it is waiting for has returned.)
# ─────────────────────────────────────────────────────────────────────────────
GEN_LOG=""       # MadGraph's screen output from the step in progress; see below
LAUNCH_LOG=""

on_interrupt() {
  trap - INT TERM
  echo >&2
  echo "INTERRUPTED: the scan of '${PROCESS_KEY}' was stopped before it finished." >&2
  echo "  Nothing was recorded, so running again will scan again." >&2
  if [[ -n "$GEN_LOG" ]]; then rm -f "$GEN_LOG"; fi
  if [[ -n "$LAUNCH_LOG" ]]; then rm -f "$LAUNCH_LOG"; fi
  exit 130
}
trap on_interrupt INT TERM

# ─────────────────────────────────────────────────────────────────────────────
# Output directories
#
# A previous scan's output has to be removed before MG5 can write there
# again, but this script must never delete anything else.  A directory is
# only replaced if it is empty or recognisably MadGraph output.  Both
# directories are checked now, before any run starts, so that a refusal
# cannot come after the scan has already taken its time.
# ─────────────────────────────────────────────────────────────────────────────
SM_OUTPUT_DIR="${OUTPUT_DIR}_sm"

require_replaceable() {
  local d="$1" contents
  [[ -e "$d" || -L "$d" ]] || return 0            # nothing there: fine
  if [[ -d "$d" ]]; then
    # a MadGraph process directory ...
    if [[ -f "$d/Cards/proc_card_mg5.dat" && -d "$d/SubProcesses" ]]; then
      return 0
    fi
    # ... or a directory with nothing in it
    if contents="$(ls -A "$d" 2>/dev/null)" && [[ -z "$contents" ]]; then
      return 0
    fi
  fi
  echo "ERROR: refusing to replace '$d'." >&2
  echo "  It exists and is not MadGraph output, so it will not be deleted." >&2
  echo "  Choose another output directory, or remove it yourself." >&2
  exit 1
}

remove_stale_output() {
  local d="$1"
  [[ -e "$d" || -L "$d" ]] || return 0
  require_replaceable "$d"
  echo "Removing existing output directory: $d"
  rm -rf "$d"
}

require_replaceable "$OUTPUT_DIR"
require_replaceable "$SM_OUTPUT_DIR"

# ─────────────────────────────────────────────────────────────────────────────
# Creating a MadGraph process directory
#
# mg5_generate runs "generate <process>" and "output <directory>".  MadGraph
# exits with status 0 even when a command fails, so success is judged by what
# is on disk.  Its screen output is kept only if the step failed, in GEN_LOG,
# so that show_mg5_error can report what MadGraph itself said.
# ─────────────────────────────────────────────────────────────────────────────
mg5_generate() {   # $1 = process string, $2 = output directory
  GEN_LOG="$(mktemp "${TMPDIR:-/tmp}/praxis_mg5_XXXXXX")"
  "${MG5_BIN}" <<EOF > "$GEN_LOG" 2>&1 || true
import model smeft

generate $1

output $2
EOF
  if [[ -f "$2/Cards/proc_card_mg5.dat" ]]; then
    rm -f "$GEN_LOG"
    return 0
  fi
  return 1
}

show_mg5_error() {   # $1 = log file; print the first error MadGraph reported in it
  python3 - "$1" <<'PYEOF' >&2
import re, sys
with open(sys.argv[1], errors="replace") as fh:
    text = re.sub(r"\x1b\[[0-9;]*m", "", fh.read())
lines = [l.replace("MG5_aMC>", "").rstrip() for l in text.splitlines()]
is_error = lambda l: "Error detected in" in l or "interrupted with error" in l
noise = ("write debug file", "If you need help")
shown = []
for i, line in enumerate(lines):
    if is_error(line):
        # The first error is the cause; later ones only follow from it.
        shown = [line]
        for nxt in lines[i + 1:i + 6]:
            if not nxt.strip() or is_error(nxt):
                break
            if not nxt.startswith(noise):
                shown.append(nxt)
        break
if not shown:
    shown = [l for l in lines if l.strip()][-6:] or ["(MadGraph printed nothing)"]
print("  MadGraph said:")
for line in shown:
    print("    " + line.strip()[:400])
PYEOF
  echo "  MadGraph's full output is in: $1" >&2
}

# ─────────────────────────────────────────────────────────────────────────────
# Telling a run with no interference from a run that failed
#
# Neither leaves an event file, and MadGraph exits with status 0 after both.
# What sets them apart:
#
#   zero result   MadGraph says "Zero result detected" and writes the run's
#                 banner into its run directory, with no events
#   crash         MadGraph reports an error and writes <run>_<tag>_debug.log
#                 into the process directory; there is no run directory
#   interrupted   no run directory and no debug file
#
# Only the first says that the operator does not contribute.  After either of
# the others the scan stops: carrying on would record an operator as
# non-contributing when it was never actually tried.
# ─────────────────────────────────────────────────────────────────────────────
zero_result() {   # $1 = the run directory the launch created, or "" if none
  local run="$1"
  if [[ -n "$run" ]]; then
    if ls "${OUTPUT_DIR}/${run}_"*"_debug.log" > /dev/null 2>&1; then
      return 1
    fi
    if ls "${OUTPUT_DIR}/Events/${run}/"*banner.txt > /dev/null 2>&1; then
      return 0
    fi
  fi
  grep -q "Zero result detected" "$LAUNCH_LOG" 2>/dev/null
}

launch_failed() {   # $1 = the operator whose run failed
  local debug_log
  echo "ERROR: the MadGraph run for ${1} failed, so the scan of '${PROCESS_KEY}' stops here." >&2
  show_mg5_error "$LAUNCH_LOG"
  for debug_log in "${OUTPUT_DIR}"/run_*_debug.log; do
    if [[ -f "$debug_log" ]]; then
      echo "  MadGraph's debug file: $debug_log" >&2
    fi
  done
  echo "  A run that failed says nothing about whether ${1} contributes." >&2
  echo "  Nothing was recorded, so running again will scan again." >&2
  exit 1
}

# ─────────────────────────────────────────────────────────────────────────────
# Wilson coefficient list — read from operators.txt (single source of truth,
# shared with smeft_analysis.py).  Do not inline the list here.
#
# Run-to-operator association is NOT inferred from run numbering; it is
# recorded explicitly in ${OUTPUT_DIR}/scan_manifest.tsv as each launch
# completes (see below).
# ─────────────────────────────────────────────────────────────────────────────
OPS_FILE="${OPS_FILE:-${SCRIPT_DIR}/operators.txt}"
if [[ ! -f "$OPS_FILE" ]]; then
  echo "ERROR: operator list not found: $OPS_FILE" >&2
  echo "  Expected operators.txt beside this script, or set OPS_FILE." >&2
  exit 1
fi

OPS=()
while IFS= read -r line; do
  line="${line%%#*}"                      # strip comments
  line="$(echo "$line" | tr -d '[:space:]')"
  [[ -n "$line" ]] && OPS+=( "$line" )
done < "$OPS_FILE"

if (( ${#OPS[@]} == 0 )); then
  echo "ERROR: no operators parsed from $OPS_FILE" >&2
  exit 1
fi
echo "Loaded ${#OPS[@]} operators from $OPS_FILE"

# run_card settings applied to every launch.  Kept separate from the
# param_card (Wilson coefficient) block, but concatenated into the same
# blank-line-free block below — MG5's launch prompt routes each "set" to the
# right card automatically.
RUNCARD_BLOCK="set nevents ${N_EVENTS}"

# New-physics scale.  LambdaSMEFT is the model's own cutoff parameter (param
# card block SMEFTcutoff, in GeV).  Without this "set", every run would use
# the model default of 1 TeV whatever value was passed as $4.
LAMBDA_BLOCK="set LambdaSMEFT ${LAMBDA}"

# Settings shared by every launch, interference and SM baseline alike.
COMMON_BLOCK="${RUNCARD_BLOCK}"$'\n'"${LAMBDA_BLOCK}"

# Block of massless settings (only used if MASSLESS=true)
MASSLESS_BLOCK=""
if $MASSLESS; then
  MASSLESS_BLOCK=$'set md 0\nset mu 0\nset ms 0\nset mc 0\nset me 0\nset mmu 0\nset ymdo 0\nset ymup 0\nset yms 0\nset ymc 0\nset yme 0\nset ymm 0\nset ymtau 0'
fi

# ─────────────────────────────────────────────────────────────────────────────
# 1) Generate process and output directory (once)
# ─────────────────────────────────────────────────────────────────────────────
remove_stale_output "$OUTPUT_DIR"

if ! mg5_generate "$PROCESS_GEN" "$OUTPUT_DIR"; then
  echo "ERROR: MadGraph did not create a process directory for '${PROCESS_GEN}'." >&2
  show_mg5_error "$GEN_LOG"
  echo "  Usual causes: the SMEFTsim model is not installed as 'smeft' (see" >&2
  echo "  \"Installing the smeft model\" in README.md), or the process string is" >&2
  echo "  not one MadGraph can generate. Nothing was recorded." >&2
  exit 1
fi

# ─────────────────────────────────────────────────────────────────────────────
# 2) Loop over operators: set one WC at a time, all others zero
# ─────────────────────────────────────────────────────────────────────────────
# Explicit run->operator record, written as we go.  Columns:
#   operator <TAB> run_name <TAB> has_lhe
MANIFEST="${OUTPUT_DIR}/scan_manifest.tsv"
printf 'operator\trun_name\thas_lhe\n' > "$MANIFEST"

# MadGraph's screen output from the launch in progress.  Overwritten by each
# launch, and kept only if one fails.
LAUNCH_LOG="$(mktemp "${TMPDIR:-/tmp}/praxis_mg5_XXXXXX")"

# Snapshot the set of existing run_* directory names.
list_runs() {
  if [[ -d "${OUTPUT_DIR}/Events" ]]; then
    find "${OUTPUT_DIR}/Events" -maxdepth 1 -type d -name 'run_*' \
      -exec basename {} \; 2>/dev/null | sort
  fi
}

for op in "${OPS[@]}"; do
  echo ">>> Running with ${op}=${WC_VALUE} (massless=${MASSLESS})"

  RUNS_BEFORE="$(list_runs)"

  SETBLOCK=""
  for p in "${OPS[@]}"; do
    if [[ "$p" == "$op" ]]; then
      SETBLOCK+="set $p ${WC_VALUE}"$'\n'
    else
      SETBLOCK+="set $p 0"$'\n'
    fi
  done

  # Combine run_card + Lambda + massless + WC settings into ONE block with no
  # intervening blank lines.  A blank line at the launch prompt tells MadGraph
  # to proceed with the run immediately, discarding every later "set".
  if $MASSLESS; then
    PARAM_BLOCK="${COMMON_BLOCK}"$'\n'"${MASSLESS_BLOCK}"$'\n'"${SETBLOCK}"
  else
    PARAM_BLOCK="${COMMON_BLOCK}"$'\n'"${SETBLOCK}"
  fi

  # "set automatic_html_opening False" goes before EVERY launch, the first
  # included: otherwise MadGraph opens the run's crossx.html in a browser.
  # The setting lasts for this MG5 session only; it is not saved to the
  # user's MadGraph configuration.
  #
  # Whether the run worked is read from what it leaves behind (below), not
  # from MadGraph's exit status, which is 0 even after an error.
  "${MG5_BIN}" <<EOF > "$LAUNCH_LOG" 2>&1 || true
set automatic_html_opening False

launch ${OUTPUT_DIR}

${PARAM_BLOCK}

EOF

  # ── record which run directory this operator actually produced ────────────
  NEW_RUNS="$(comm -13 <(echo "$RUNS_BEFORE") <(list_runs) | grep -v '^$' || true)"
  N_NEW=$(echo "$NEW_RUNS" | grep -c . || true)

  RUN_NAME=""
  if (( N_NEW > 0 )); then
    if (( N_NEW > 1 )); then
      echo "      WARNING: ${N_NEW} new run dirs for ${op}; using the last"
    fi
    RUN_NAME="$(echo "$NEW_RUNS" | tail -1)"
  fi

  if [[ -n "$RUN_NAME" && -f "${OUTPUT_DIR}/Events/${RUN_NAME}/unweighted_events.lhe.gz" ]]; then
    printf '%s\t%s\ttrue\n'  "$op" "$RUN_NAME" >> "$MANIFEST"
  elif zero_result "$RUN_NAME"; then
    printf '%s\t%s\tfalse\n' "$op" "${RUN_NAME:--}" >> "$MANIFEST"
  else
    launch_failed "$op"
  fi
done

rm -f "$LAUNCH_LOG"
LAUNCH_LOG=""

# ─────────────────────────────────────────────────────────────────────────────
# 3) Collect operators that produced an LHE file (nonzero interference)
#    Read from the manifest, NOT from run numbering.
# ─────────────────────────────────────────────────────────────────────────────
FOUND=()
while IFS=$'\t' read -r m_op m_run m_lhe; do
  [[ "$m_op" == "operator" ]] && continue     # header
  if [[ "$m_lhe" == "true" ]]; then
    FOUND+=( "$m_op" )
  fi
done < "$MANIFEST"

echo "Run->operator map recorded in: $MANIFEST"

echo
if (( ${#FOUND[@]} )); then
  echo "Found LHE output for operators: ${FOUND[*]}"
else
  echo "No LHE output produced for any operator."
fi

# ─────────────────────────────────────────────────────────────────────────────
# 4) SM cross section run (NP^2==0 — pure SM diagrams, all WCs=0)
# ─────────────────────────────────────────────────────────────────────────────
echo
echo ">>> Running SM cross section (NP^2==0, all WCs=0, massless=${MASSLESS})..."

remove_stale_output "$SM_OUTPUT_DIR"

SM_GENERATED=true
if ! mg5_generate "${PROCESS_KEY} NP^2==0" "$SM_OUTPUT_DIR"; then
  SM_GENERATED=false
  echo "WARNING: MadGraph did not create the SM baseline for '${PROCESS_KEY}'." >&2
  show_mg5_error "$GEN_LOG"
fi

ZERO_BLOCK=""
for p in "${OPS[@]}"; do
  ZERO_BLOCK+="set $p 0"$'\n'
done

if $MASSLESS; then
  SM_PARAM_BLOCK="${COMMON_BLOCK}"$'\n'"${MASSLESS_BLOCK}"$'\n'"${ZERO_BLOCK}"
else
  SM_PARAM_BLOCK="${COMMON_BLOCK}"$'\n'"${ZERO_BLOCK}"
fi

if $SM_GENERATED; then
  "${MG5_BIN}" <<EOF > /dev/null 2>&1 || true
set automatic_html_opening False

launch ${SM_OUTPUT_DIR}

${SM_PARAM_BLOCK}

EOF
fi

# Extract and save SM cross section to a text file for the analysis script.
# SM_OK records whether the baseline actually produced a cross section.
SM_OK=false
SM_BANNER=$(ls "${SM_OUTPUT_DIR}/Events/run_01/"*banner.txt 2>/dev/null | head -1 || true)
if [[ -n "$SM_BANNER" ]]; then
  SM_XSEC=$(python3 - "${SM_BANNER}" <<'PYEOF'
import re, sys
with open(sys.argv[1]) as f:
    txt = f.read()
m = re.search(r'Integrated weight \(pb\)\s*:\s*([-+]?\d+\.?\d*(?:[eE][-+]?\d+)?)', txt)
print(m.group(1) if m else "NOT_FOUND")
PYEOF
)
  echo "SM cross section (massless=${MASSLESS}): ${SM_XSEC} pb"
  echo "${SM_XSEC}" > "${SM_OUTPUT_DIR}/sm_xsec.txt"
  NUMBER_RE='^[-+]?[0-9]+\.?[0-9]*([eE][-+]?[0-9]+)?$'
  if [[ "$SM_XSEC" =~ $NUMBER_RE ]]; then
    SM_OK=true
  fi
else
  echo "WARNING: SM banner not found in ${SM_OUTPUT_DIR}/Events/run_01/"
fi

# ─────────────────────────────────────────────────────────────────────────────
# 5) Record the result in process_dict[_massless].py
#
# Done last, once the SM baseline is known, so that a scan which simply
# failed can be told apart from a process that has no interference at all:
#
#   no operator gave events, SM baseline ran     genuine: record an empty list
#   no operator gave events, SM baseline failed  the scan failed: record
#                                                nothing and stop, so that
#                                                running again scans again
#
# Recording an empty list for a failed scan would mark the process as done
# and silently skip it on every later run.
# ─────────────────────────────────────────────────────────────────────────────
if (( ${#FOUND[@]} == 0 )); then
  echo
  if $SM_OK; then
    echo "WARNING: no operator contributes to '${PROCESS_KEY}', although the SM baseline ran."
    echo "  Recording an empty list. If you expected contributions, delete this"
    echo "  process from ${DICT_FILE} and scan again."
  else
    echo "ERROR: the scan of '${PROCESS_KEY}' produced nothing: no operator gave" >&2
    echo "  events and the SM baseline failed too. Nothing was recorded, so running" >&2
    echo "  again will scan again. Usual causes:" >&2
    echo "    - the process has no Standard Model contribution, so there is no" >&2
    echo "      interference to find" >&2
    echo "    - the SM baseline run itself is failing" >&2
    echo "  MadGraph's own messages are not shown here; to see them, reproduce one" >&2
    echo "  run by hand as described under Troubleshooting in README.md." >&2
    exit 1
  fi
fi

# The dictionary is read and written by its path (see the pre-check above).
# The operator names are passed as arguments; "${FOUND[@]+...}" is the form
# that also works for an empty array under "set -u" in the bash that ships
# with macOS.  The new file replaces the old one in a single step, so an
# interruption cannot leave half a dictionary behind.
python3 - "$DICT_FILE" "$PROCESS_KEY" ${FOUND[@]+"${FOUND[@]}"} <<'PYEOF'
import os, pprint, sys

path, key, operators = sys.argv[1], sys.argv[2], sys.argv[3:]

results = {}
if os.path.exists(path):
    namespace = {}
    with open(path) as fh:
        exec(compile(fh.read(), path, "exec"), namespace)
    results = namespace.get("results", {})

if key in results:
    print(f"Key '{key}' already in {path}; skipping.")
else:
    results[key] = operators
    scratch = path + ".tmp"
    with open(scratch, "w") as fh:
        fh.write("results = " + pprint.pformat(results) + "\n")
    os.replace(scratch, path)
    print(f"Added '{key}' to {path}")
PYEOF
