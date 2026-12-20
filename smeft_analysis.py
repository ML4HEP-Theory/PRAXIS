#!/usr/bin/env python3
"""
SMEFT automated analysis: massive + massless MadGraph scans and plots.

Usage
-----
    python smeft_analysis.py --process "p p > mu+ mu-" [OPTIONS]

Options
-------
    --process      Process string WITHOUT NP^2==1, e.g. "p p > mu+ mu-"
    --wc-value     Wilson coefficient value set during each run  (default: 1.0)
    --lambda-val   New-physics scale Lambda in GeV               (default: 1000)
    --n-events     Events per operator run                       (default: 10000)
    --output-base  Base path where MG5 output dirs are created
                   (default: ./praxis_runs)
    --skip-runs    Skip MadGraph runs; only parse existing output + plot
    --script       Path to the shell script
                   (default: same directory as this file)
    --version      Print the PRAXIS version and exit

Output directories created under --output-base
-----------------------------------------------
    test_massive/       interference runs (massive fermions)
    test_massive_sm/    SM cross section run (massive)
    test_massless/      interference runs (massless fermions)
    test_massless_sm/   SM cross section run (massless)

Output files (written to current working directory)
---------------------------------------------------
    smeft_summary_<process>.md/.json
    smeft_wc_checkerboard_massive_vs_massless.pdf/.png
    smeft_pulls_<process>_massive.pdf/.png
    smeft_pulls_<process>_massless.pdf/.png
"""

import argparse
import subprocess
import sys
import os
import io
import re
import glob
import json
import math
import datetime
import signal
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
import matplotlib.patches as mpatches

__version__ = "1.0"

# ─── Wilson coefficient list ─────────────────────────────────────────────────
# Read from operators.txt, which the scan driver reads too.  Its order sets
# the column order of the checkerboard.  Which MadGraph run belongs to which
# operator is NOT inferred from this order: the driver records it in each
# scan's scan_manifest.tsv.

OPS_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "operators.txt")


def load_operator_list(path=OPS_FILE):
    """
    Read the shared operator list (single source of truth, also consumed by
    smeft_test_wcs_auto_wpydict_wmassless.sh).  Blank lines and #-comments
    are ignored; order is preserved.
    """
    if not os.path.isfile(path):
        sys.exit(
            f"[ERROR] Operator list not found: {path}\n"
            "        operators.txt must sit beside this script."
        )
    ops = []
    with open(path) as fh:
        for line in fh:
            line = line.split("#", 1)[0].strip()
            if line:
                ops.append(line)
    if not ops:
        sys.exit(f"[ERROR] No operators parsed from {path}")
    return tuple(ops)


OPS = load_operator_list()
OP_INDEX = {op: i for i, op in enumerate(OPS)}

# ─── LaTeX labels ────────────────────────────────────────────────────────────

CODE_TO_LATEX = {
    "cg":        r"$C_{G}$",
    "cw":        r"$C_{W}$",
    "ch":        r"$C_{\varphi}$",
    "chbox":     r"$C_{\varphi\Box}$",
    "chdd":      r"$C_{\varphi D}$",
    "chg":       r"$C_{\varphi G}$",
    "chw":       r"$C_{\varphi W}$",
    "chb":       r"$C_{\varphi B}$",
    "chwb":      r"$C_{\varphi WB}$",
    "cehre":     r"$C_{e\varphi}$",
    "cuhre":     r"$C_{u\varphi}$",
    "cdhre":     r"$C_{d\varphi}$",
    "cewre":     r"$C_{eW}$",
    "cebre":     r"$C_{eB}$",
    "cugre":     r"$C_{uG}$",
    "cuwre":     r"$C_{uW}$",
    "cubre":     r"$C_{uB}$",
    "cdgre":     r"$C_{dG}$",
    "cdwre":     r"$C_{dW}$",
    "cdbre":     r"$C_{dB}$",
    "chl1":      r"$C_{\varphi\ell}^{(1)}$",
    "chl3":      r"$C_{\varphi\ell}^{(3)}$",
    "che":       r"$C_{\varphi e}$",
    "chq1":      r"$C_{\varphi q}^{(1)}$",
    "chq3":      r"$C_{\varphi q}^{(3)}$",
    "chu":       r"$C_{\varphi u}$",
    "chd":       r"$C_{\varphi d}$",
    "chudre":    r"$C_{\varphi ud}$",
    "cll":       r"$C_{\ell\ell}$",
    "cll1":      r"$C_{\ell\ell}^{(1)}$",
    "cqq1":      r"$C_{qq}^{(1)}$",
    "cqq11":     r"$C_{qq}^{(11)}$",
    "cqq3":      r"$C_{qq}^{(3)}$",
    "cqq31":     r"$C_{qq}^{(31)}$",
    "clq1":      r"$C_{\ell q}^{(1)}$",
    "clq3":      r"$C_{\ell q}^{(3)}$",
    "cee":       r"$C_{ee}$",
    "cuu":       r"$C_{uu}$",
    "cuu1":      r"$C_{uu}^{(1)}$",
    "cdd":       r"$C_{dd}$",
    "cdd1":      r"$C_{dd}^{(1)}$",
    "ceu":       r"$C_{eu}$",
    "ced":       r"$C_{ed}$",
    "cud1":      r"$C_{ud}^{(1)}$",
    "cud8":      r"$C_{ud}^{(8)}$",
    "cle":       r"$C_{\ell e}$",
    "clu":       r"$C_{\ell u}$",
    "cld":       r"$C_{\ell d}$",
    "cqe":       r"$C_{qe}$",
    "cqu1":      r"$C_{qu}^{(1)}$",
    "cqu8":      r"$C_{qu}^{(8)}$",
    "cqd1":      r"$C_{qd}^{(1)}$",
    "cqd8":      r"$C_{qd}^{(8)}$",
    "cledqre":   r"$C_{\ell e q d}$",
    "cquqd1re":  r"$C_{quqd}^{(1)}$",
    "cquqd11re": r"$C_{quqd}^{(11)}$",
    "cquqd8re":  r"$C_{quqd}^{(8)}$",
    "cquqd81re": r"$C_{quqd}^{(81)}$",
    "clequ1re":  r"$C_{\ell e q u}^{(1)}$",
    "clequ3re":  r"$C_{\ell e q u}^{(3)}$",
}

# ─── Process key → LaTeX label ───────────────────────────────────────────────

_PARTICLE_LATEX = {
    "p": "p", "g": "g", "j": "j", "a": r"\gamma",
    "e+": r"e^+", "e-": r"e^-",
    "mu+": r"\mu^+", "mu-": r"\mu^-",
    "ta+": r"\tau^+", "ta-": r"\tau^-",
    "ve": r"\nu_e",  "ve~": r"\bar{\nu}_e",
    "vm": r"\nu_\mu","vm~": r"\bar{\nu}_\mu",
    "vt": r"\nu_\tau","vt~": r"\bar{\nu}_\tau",
    "t": "t", "t~": r"\bar{t}",
    "b": "b", "b~": r"\bar{b}",
    "w+": r"W^+", "w-": r"W^-",
    "z": "Z", "h": "h",
}

_KNOWN_PROC_LATEX = {
    "p p > mu+ mu-":    r"$pp\to\mu^+\mu^-$",
    "p p > mu- mu+":    r"$pp\to\mu^-\mu^+$",
    "p p > e+ e-":      r"$pp\to e^+e^-$",
    "p p > e- e+":      r"$pp\to e^-e^+$",
    "p p > t t~":       r"$pp\to t\bar{t}$",
    "p p > w+ w-":      r"$pp\to W^+W^-$",
    "p p > w- w+":      r"$pp\to W^-W^+$",
    "p p > z z":        r"$pp\to ZZ$",
    "p p > z h":        r"$pp\to Zh$",
    "p p > w+ h":       r"$pp\to W^+h$",
    "p p > w- h":       r"$pp\to W^-h$",
    "p p > z a":        r"$pp\to Z\gamma$",
    "p p > h h":        r"$pp\to hh$",
    "p p > w+ z":       r"$pp\to W^+Z$",
    "p p > w- z":       r"$pp\to W^-Z$",
    "p p > z z z":      r"$pp\to ZZZ$",
    "p p > mu+ vm":     r"$pp\to\mu^+\nu_\mu$",
    "p p > mu- vm~":    r"$pp\to\mu^-\bar{\nu}_\mu$",
    "p p > e+ ve":      r"$pp\to e^+\nu_e$",
    "p p > e- ve~":     r"$pp\to e^-\bar{\nu}_e$",
    "p p > Z j":        r"$pp\to Zj$",
    "p p > w- j":       r"$pp\to W^-j$",
    "e- e+ > e- e+":    r"$e^-e^+\to e^-e^+$",
    "e+ e- > e+ e-":    r"$e^+e^-\to e^+e^-$",
    "e- e+ > w+ w-":    r"$e^-e^+\to W^+W^-$",
    "e+ e- > w+ w-":    r"$e^+e^-\to W^+W^-$",
    "e- e+ > z h":      r"$e^-e^+\to Zh$",
    "e+ e- > z h":      r"$e^+e^-\to Zh$",
    "e- e+ > z z":      r"$e^-e^+\to ZZ$",
    "e+ e- > z z":      r"$e^+e^-\to ZZ$",
    "e- e+ > h h":      r"$e^-e^+\to hh$",
    "e+ e- > h h":      r"$e^+e^-\to hh$",
    "e- e+ > t t~":     r"$e^-e^+\to t\bar{t}$",
    "e+ e- > t t~":     r"$e^+e^-\to t\bar{t}$",
    "e- p > e- j":      r"$e^-p\to e^-j$",
    "e- p > e- a j":    r"$e^-p\to e^-\gamma j$",
    "e- p > ve j":      r"$e^-p\to\nu_e j$",
    "e- p > ve t~":     r"$e^-p\to\nu_e\bar{t}$",
}


def process_key_to_latex(key):
    """Convert a process dict key like 'p p > mu+ mu-' to a LaTeX string."""
    if key in _KNOWN_PROC_LATEX:
        return _KNOWN_PROC_LATEX[key]
    try:
        lhs, rhs = key.split(">")
        def to_latex(side):
            return " ".join(_PARTICLE_LATEX.get(t, t) for t in side.split())
        # Use {} after \to so LaTeX never tries to parse \toXxx as one command.
        return f"${to_latex(lhs.strip())}{{\\to}}{to_latex(rhs.strip())}$"
    except Exception:
        return f"${key}$"


# ─── Banner parsing ───────────────────────────────────────────────────────────

def parse_integrated_weight(banner_path):
    """Return 'Integrated weight (pb)' from a MadGraph banner, or None."""
    with open(banner_path) as f:
        txt = f.read()
    m = re.search(
        r"Integrated weight \(pb\)\s*:\s*([-+]?\d+\.?\d*(?:[eE][-+]?\d+)?)",
        txt,
    )
    return float(m.group(1)) if m else None


def parse_events_per_run(output_dir):
    """
    Read the actual events-per-run from a MadGraph banner.

    Preferred over the --n-events CLI value, which describes what *this*
    invocation would request and can disagree with the data on disk when
    re-analysing with --skip-runs.  Returns None if unavailable.
    """
    for banner in sorted(glob.glob(
            os.path.join(output_dir, "Events", "run_*", "*banner.txt"))):
        try:
            m = re.search(r"Number of Events\s*:\s*(\d+)", open(banner).read())
        except OSError:
            continue
        if m:
            return int(m.group(1))
    return None


def parse_lambda_gev(output_dir):
    """
    Read the new-physics scale MadGraph actually ran with, from the param
    card embedded in a run banner (block SMEFTcutoff, entry 1: LambdaSMEFT).

    Preferred over the --lambda-val CLI value for the same reason as
    parse_events_per_run, and it doubles as a check that the driver's
    "set LambdaSMEFT" reached MadGraph.  Returns None if unavailable.
    """
    for banner in sorted(glob.glob(
            os.path.join(output_dir, "Events", "run_*", "*banner.txt"))):
        try:
            m = re.search(r"^\s*1\s+(\S+)\s*#\s*LambdaSMEFT\b",
                          open(banner).read(), re.IGNORECASE | re.MULTILINE)
        except OSError:
            continue
        if m:
            try:
                return float(m.group(1))
            except ValueError:
                continue
    return None


def parse_wc_value(output_dir):
    """
    Read the value the active Wilson coefficient was actually given, from the
    param card embedded in a run banner.  Preferred over the --wc-value CLI
    value for the same reason as parse_events_per_run.  Returns None if
    unavailable (no manifest, or no banner that lists the operator).
    """
    for op, run_name in sorted((read_manifest(output_dir) or {}).items()):
        for banner in glob.glob(os.path.join(
                output_dir, "Events", run_name, "*banner.txt")):
            try:
                m = re.search(r"^\s*\d+\s+(\S+)\s*#\s*" + re.escape(op) + r"\s*$",
                              open(banner).read(), re.IGNORECASE | re.MULTILINE)
                if m:
                    return float(m.group(1))
            except (OSError, ValueError):
                continue
    return None


def read_manifest(output_dir):
    """
    Read the explicit operator -> run_name map the scan driver writes to
    scan_manifest.tsv.  Returns {op: run_name} for runs that produced an LHE
    file, or None if no manifest exists (pre-manifest output directory).
    """
    path = os.path.join(output_dir, "scan_manifest.tsv")
    if not os.path.isfile(path):
        return None
    mapping = {}
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) != 3 or parts[0] == "operator":
                continue
            op, run_name, has_lhe = parts
            if has_lhe.strip().lower() == "true" and run_name != "-":
                mapping[op] = run_name
    return mapping


def unfinished_operators(output_dir):
    """
    Return the operators of operators.txt that the scan in output_dir never
    got to, i.e. that its manifest does not list.  The driver adds a line to
    the manifest as each run completes, so a scan that was interrupted, or
    that stopped at a failed run, leaves a short one.  Returns [] for a
    complete scan and for output without a manifest.
    """
    path = os.path.join(output_dir, "scan_manifest.tsv")
    if not os.path.isfile(path):
        return []
    with open(path) as fh:
        listed = {line.split("\t", 1)[0].strip() for line in fh}
    return [op for op in OPS if op not in listed]


def collect_interference_xsecs(output_dir):
    """
    Return {op_name: interference cross section (pb)}.

    Association between run directories and operators is taken from the
    scan manifest written by the driver.  Falling back to run-number
    indexing is only done for output produced before manifests existed, and
    is flagged loudly: that inference silently mislabels every subsequent
    operator if MG5 ever skipped creating a run directory.
    """
    results = {}
    events_dir = os.path.join(output_dir, "Events")
    if not os.path.isdir(events_dir):
        print(f"  WARNING: Events directory not found: {events_dir}")
        return results

    manifest = read_manifest(output_dir)

    missing = unfinished_operators(output_dir)
    if missing:
        print(f"  WARNING: the scan in {output_dir} is incomplete:")
        print(f"           {len(missing)} of the {len(OPS)} operators in "
              f"operators.txt were never run there (first: {missing[0]}).")
        print( "           It stopped early, or operators.txt has changed "
               "since. Scan the process again.")

    if manifest is None:
        n_runs = len(glob.glob(os.path.join(events_dir, "run_*")))
        print(f"  WARNING: no scan_manifest.tsv in {output_dir}")
        print(f"           falling back to positional run->operator mapping "
              f"({n_runs} run dirs vs {len(OPS)} operators).")
        if n_runs != len(OPS):
            print( "           run count != operator count, so this mapping is "
                   "NOT reliable — re-run the scan to regenerate a manifest.")
        pairs = []
        for run_dir in sorted(glob.glob(os.path.join(events_dir, "run_*"))):
            run_name = os.path.basename(run_dir)
            try:
                run_num = int(run_name.split("_")[1])
            except (IndexError, ValueError):
                continue
            if 1 <= run_num <= len(OPS):
                pairs.append((OPS[run_num - 1], run_name))
    else:
        pairs = sorted(manifest.items(), key=lambda kv: OP_INDEX.get(kv[0], 1 << 30))

    for op, run_name in pairs:
        run_dir = os.path.join(events_dir, run_name)
        if not os.path.isfile(os.path.join(run_dir, "unweighted_events.lhe.gz")):
            continue
        banners = glob.glob(os.path.join(run_dir, "*banner.txt"))
        if not banners:
            continue
        xsec = parse_integrated_weight(banners[0])
        if xsec is not None:
            results[op] = xsec
    return results


def get_sm_xsec(sm_output_dir):
    """
    Read the SM cross section written by the shell script.
    Falls back to parsing the run_01 banner directly.
    """
    txt_file = os.path.join(sm_output_dir, "sm_xsec.txt")
    if os.path.isfile(txt_file):
        with open(txt_file) as f:
            val = f.read().strip()
        try:
            return float(val)
        except ValueError:
            pass
    banners = glob.glob(
        os.path.join(sm_output_dir, "Events", "run_01", "*banner.txt")
    )
    if banners:
        return parse_integrated_weight(banners[0])
    return None


# ─── Which process does an output directory hold? ────────────────────────────

def recorded_process(output_dir):
    """
    Return the process MadGraph generated in output_dir, as recorded in its
    Cards/proc_card_mg5.dat ("generate ..." line), or None if there is no
    such record (directory missing, or not MadGraph output).
    """
    path = os.path.join(output_dir, "Cards", "proc_card_mg5.dat")
    try:
        with open(path) as fh:
            generated = [line.strip()[len("generate"):].strip() for line in fh
                         if line.strip().lower().startswith("generate ")]
    except OSError:
        return None
    return generated[-1] if generated else None


def same_process(a, b):
    """Compare two MG5 process strings, ignoring spacing and letter case."""
    return " ".join(a.split()).lower() == " ".join(b.split()).lower()


# A coupling-order constraint at the end of a process string, such as
# "QED<=2" or "QCD = 0", with what precedes it.  Modelled on the pattern
# MadGraph itself uses to take the orders off a process, last one first.
_ORDER_AT_END = re.compile(
    r"^(?P<before>.+>.+)\s+(?P<name>\w+(?:\^2)?)\s*"
    r"(?P<type>===|==|!=|<=|>=|=|<|>)\s*(?P<value>-?\d+)$"
)


def normalise_process(text):
    """
    Return the one spelling PRAXIS uses for a process string, so that the
    same process always gets the same dictionary key, summary and plots:

      - runs of white space become single spaces;
      - particle names are lower-cased, since MadGraph ignores their case
        ("P P > MU+ MU-" is "p p > mu+ mu-");
      - coupling orders keep their case, which MadGraph does not ignore
        ("QED" is an order of the model, "qed" is not), and are closed up:
        "QED <= 2" becomes "QED<=2".
    """
    text = " ".join(text.split())
    orders = []
    while True:
        m = _ORDER_AT_END.match(text)
        if not m:
            break
        orders.append(m.group("name") + m.group("type") + m.group("value"))
        text = m.group("before").rstrip()
    return " ".join([text.lower()] + orders[::-1])


def find_foreign_output(expected):
    """
    Return [(output_dir, recorded process)] for each directory that holds
    MadGraph output for a different process from the one expected there.

    'expected' maps an output directory to the process string that should
    have been generated in it.  The directories under --output-base are
    reused by every scan, so one may hold a process scanned there later;
    reading it would file that process's numbers under another's name.
    Directories that are missing, or carry no process record, are skipped.
    """
    foreign = []
    for output_dir, wanted in expected.items():
        found = recorded_process(output_dir)
        if found is not None and not same_process(found, wanted):
            foreign.append((output_dir, found))
    return foreign


# ─── Shell-script runner ──────────────────────────────────────────────────────

def run_sh_script(script_path, process_gen, massless,
                  wc_value, lambda_val, n_events, output_dir):
    """Call the shell script with the given parameters."""
    cmd = [
        "bash", script_path,
        process_gen,
        "true" if massless else "false",
        str(wc_value),
        str(lambda_val),
        str(n_events),
        output_dir,
    ]
    print("Running:", " ".join(f'"{c}"' if " " in c else c for c in cmd))
    sys.stdout.flush()   # keep our output ahead of the driver's in a log file

    driver = subprocess.Popen(cmd)
    interrupted = False
    try:
        status = driver.wait()
    except KeyboardInterrupt:
        interrupted = True
        status = _let_driver_stop(driver)

    if interrupted or status in (130, -signal.SIGINT):
        # The driver records nothing for a scan it did not finish.
        print("\n[INTERRUPTED] The scan was stopped before it finished; "
              "nothing was recorded for it.\n"
              "              No summary or plots were written. Run the same "
              "command to scan again.", file=sys.stderr)
        sys.exit(130)
    if status != 0:
        # The driver has already said what went wrong; a traceback adds nothing.
        sys.exit(f"\n[ERROR] The scan driver stopped (exit status "
                 f"{status}); its message is above.\n"
                 "        No summary or plots were written.")


def _let_driver_stop(driver, patience=60):
    """
    After Ctrl-C: wait for the scan driver to end, and return its exit status.

    Typed at a terminal, Ctrl-C reaches the driver and MadGraph as well as
    this script, and both stop by themselves: MadGraph abandons its run, then
    the driver ends the scan.  Killing the driver at once instead would leave
    MadGraph running on its own in the background.  The signal is passed on
    in case it was sent to this process alone; a driver still going after
    'patience' seconds, or a second Ctrl-C, ends the wait.
    """
    try:
        driver.send_signal(signal.SIGINT)
    except OSError:
        pass                     # it has already gone
    try:
        return driver.wait(timeout=patience)
    except (subprocess.TimeoutExpired, KeyboardInterrupt):
        driver.kill()
        return driver.wait()


# ─── Process-dict helpers ─────────────────────────────────────────────────────

def load_process_dict(module_name, script_dir):
    """
    Return the 'results' dictionary of <script_dir>/<module_name>.py, or {}
    if there is no such file.

    The file is read by its path and never imported: an import by name can
    be satisfied by a file of the same name somewhere else on Python's
    search path, such as the directory PRAXIS happens to be run from.
    """
    path = os.path.join(script_dir, module_name + ".py")
    try:
        with open(path) as fh:
            source = fh.read()
    except FileNotFoundError:
        return {}
    namespace = {}
    try:
        exec(compile(source, path, "exec"), namespace)
    except Exception as exc:
        sys.exit(f"[ERROR] Cannot read {path}\n"
                 f"        {type(exc).__name__}: {exc}\n"
                 "        Correct the file, or delete it to start afresh.")
    return namespace.get("results", {})


def process_in_dict(module_name, process_key, script_dir):
    return process_key in load_process_dict(module_name, script_dir)


# ─── Summary records ──────────────────────────────────────────────────────────

def _pull(xsec, sm):
    return (xsec / abs(sm)) * 100.0 if sm else float("nan")


def write_summary(process_key, variants, meta, outbase):
    """
    Write a per-process summary of the implicated operators, alongside the
    plots.  Two files are produced:

      <outbase>.md    human-readable table, ranked by |pull|
      <outbase>.json  machine-readable, for downstream/agentic consumption

    'variants' maps a label ("massive"/"massless") to
    {"xsecs": {op: xsec_pb}, "sm_xsec": float or None}.
    """
    # ── JSON (machine-readable) ───────────────────────────────────────────────
    payload = {
        "process": process_key,
        "generated": datetime.datetime.now().isoformat(timespec="seconds"),
        "np_order": "NP^2==1",
        "interpretation": (
            "SM-EFT interference term, order Lambda^-2; linear in the Wilson "
            "coefficient, so values may legitimately be negative"
        ),
        "operator_list": list(OPS),
        **meta,
        "variants": {},
    }

    for label, data in variants.items():
        sm = data.get("sm_xsec")
        xs = data.get("xsecs") or {}
        payload["variants"][label] = {
            "sm_xsec_pb": sm,
            "n_contributing": len(xs),
            "operators": {
                op: {"xsec_pb": xs[op],
                     "pull_pct": _pull(xs[op], sm) if sm else None}
                for op in sorted(xs, key=lambda o: OP_INDEX.get(o, 1 << 30))
            },
        }

    mv = set(variants.get("massive", {}).get("xsecs") or {})
    ml = set(variants.get("massless", {}).get("xsecs") or {})
    if mv and ml:
        payload["mass_or_yukawa_suppressed"] = sorted(
            mv - ml, key=lambda o: OP_INDEX.get(o, 1 << 30))
        payload["massless_not_subset_of_massive"] = sorted(ml - mv)

    with open(f"{outbase}.json", "w") as fh:
        json.dump(payload, fh, indent=2)

    # ── Markdown (human-readable) ─────────────────────────────────────────────
    lines = [
        f"# SMEFT operator summary — `{process_key}`",
        "",
        f"- Generated: {payload['generated']}"
        + (f" by PRAXIS {meta['praxis_version']}" if meta.get("praxis_version") else ""),
        f"- NP order: `NP^2==1` — **SM–EFT interference** (order Λ⁻²), linear in",
        f"  the Wilson coefficient, so negative values are physical",
        f"- Model: `{meta.get('model')}`   probe C = {meta.get('wc_value')}   "
        f"Λ = {meta.get('lambda_gev')} GeV   events/run = {meta.get('n_events')}",
        "",
    ]

    for label, data in variants.items():
        sm = data.get("sm_xsec")
        xs = data.get("xsecs") or {}
        lines += [
            f"## {label}",
            "",
            f"SM cross section: **{sm:.6g} pb**" if sm else "SM cross section: *not found*",
            "",
            f"{len(xs)} of {len(OPS)} operators contribute.",
            "",
        ]
        if xs:
            lines += [
                "| operator | σ_int (pb) | pull (%) |",
                "|---|---:|---:|",
            ]
            for op in sorted(xs, key=lambda o: -abs(_pull(xs[o], sm) if sm else 0)):
                p = _pull(xs[op], sm) if sm else float("nan")
                lines.append(f"| `{op}` | {xs[op]:+.6g} | {p:+.4g} |")
            lines.append("")
            absent = [o for o in OPS if o not in xs]
            lines += [f"Non-contributing ({len(absent)}): "
                      + ", ".join(f"`{o}`" for o in absent), ""]

    if "mass_or_yukawa_suppressed" in payload:
        sup = payload["mass_or_yukawa_suppressed"]
        lines += [
            "## Mass / Yukawa suppressed",
            "",
            f"{len(sup)} operators contribute with physical fermion masses but "
            "vanish in the massless limit — expected for Yukawa-proportional and "
            "chirality-flipping operators:",
            "",
            ", ".join(f"`{o}`" for o in sup),
            "",
        ]
        if payload["massless_not_subset_of_massive"]:
            lines += [
                "> **WARNING** — these contribute in the massless scan but not the",
                "> massive one, which should be impossible: "
                + ", ".join(f"`{o}`" for o in payload["massless_not_subset_of_massive"]),
                "",
            ]

    with open(f"{outbase}.md", "w") as fh:
        fh.write("\n".join(lines))

    print(f"  Summary → {outbase}.md / .json")


# ─── Text rendering ───────────────────────────────────────────────────────────

def _latex_usable():
    """
    Try the LaTeX route matplotlib will need for the plots: a PNG and a PDF of
    a label in the plots' own style.  This needs more than the latex program
    itself (dvipng, the Times fonts, a handful of packages), so it is tested
    by doing it rather than by looking for particular files.
    """
    fig = plt.figure(figsize=(1.5, 0.5))
    try:
        fig.text(0.1, 0.3, r"$C_{\varphi\Box}^{(3)}\ \mathcal{O}(\Lambda^{-2})$ +1.00\%")
        for fmt in ("png", "pdf"):
            fig.savefig(io.BytesIO(), format=fmt, dpi=50)
        return True
    except Exception:
        return False
    finally:
        plt.close(fig)


def configure_text_rendering():
    """
    Typeset the plots with LaTeX in Times when that works on this machine,
    and with matplotlib's own text engine when it does not, so that a missing
    or incomplete LaTeX installation costs the typography, not the plots.
    """
    plt.rcParams.update({
        "text.usetex": True,
        "text.latex.preamble": r"\usepackage{amssymb}",
        "font.family": "Times",
    })
    if _latex_usable():
        return
    plt.rcParams.update({
        "text.usetex": False,
        "font.family": "serif",
        "font.serif": ["Times New Roman", "Times", "STIXGeneral", "DejaVu Serif"],
        "mathtext.fontset": "stix",
    })
    print("NOTE: no usable LaTeX installation found (the plots use latex, dvipng "
          "and the Times fonts).\n"
          "      Drawing the plots with matplotlib's built-in text instead.")


def _pct():
    """A literal percent sign for text outside math mode ('%' starts a comment in LaTeX)."""
    return r"\%" if plt.rcParams["text.usetex"] else "%"


def op_label(op):
    """
    Plot label for an operator, in the syntax of the text engine in use.
    matplotlib's own engine has no \\Box, so it is given the character itself.
    """
    label = CODE_TO_LATEX.get(op, op)
    if not plt.rcParams["text.usetex"]:
        label = label.replace(r"\Box", "\u25a1")
    return label


# ─── Checkerboard plot ────────────────────────────────────────────────────────

_CELL_INCH    = 0.30
_EXTRA_W_INCH = 6.0
_EXTRA_H_INCH = 1.5
_SAVE_DPI     = 300


def _add_group_separators(ax):
    """Draw vertical lines between operator groups."""
    group_sizes = [9, 3, 8, 8, 2, 4, 2, 9, 8, 5, 2]
    x = 0
    for gs in group_sizes[:-1]:
        x += gs
        ax.axvline(x - 0.5, linewidth=0.8, alpha=0.6)


def _build_matrix(processes, d):
    """Binary presence matrix: mat[i, j] = 1 if OPS[j] appears for processes[i]."""
    mat = np.zeros((len(processes), len(OPS)), dtype=int)
    for i, proc in enumerate(processes):
        for op in d.get(proc, []):
            if op in OP_INDEX:
                mat[i, OP_INDEX[op]] = 1
    return mat


def plot_checkerboard(massive_dict, massless_dict, outbase):
    """
    Regenerate the combined massive-vs-massless checkerboard for all processes
    currently stored in both process dicts.

    Colour coding:
      grey  = present in both (massless regime)
      blue  = massive-only (mass/Yukawa-suppressed in massless limit)
      white = absent in both
    """
    all_procs = list(dict.fromkeys(
        list(massive_dict.keys()) + list(massless_dict.keys())
    ))
    if not all_procs:
        print("  No processes in dicts — skipping checkerboard.")
        return

    massive_mat  = _build_matrix(all_procs, massive_dict)
    massless_mat = _build_matrix(all_procs, massless_dict)

    combined = np.zeros_like(massive_mat, dtype=int)
    combined[(massive_mat == 1) & (massless_mat == 1)] = 1   # both
    combined[(massive_mat == 1) & (massless_mat == 0)] = 2   # massive-only
    combined[(massless_mat == 1) & (massive_mat == 0)] = 3   # massless-only

    n_rows, n_cols = combined.shape
    fig_w = _CELL_INCH * n_cols + _EXTRA_W_INCH
    fig_h = _CELL_INCH * n_rows + _EXTRA_H_INCH
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))

    cmap = ListedColormap(["white", "0.6", "#1f77b4", "#d62728"])
    norm = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5], cmap.N)
    ax.imshow(combined, interpolation="none", cmap=cmap, norm=norm)
    ax.set_aspect("equal", adjustable="box")

    ax.set_title(
        r"Dim-6 $\mathcal{O}(\Lambda^{-2})$ SMEFT operators per collider process",
        fontsize=13, pad=12,
    )
    ax.set_xticks(np.arange(n_cols))
    ax.set_yticks(np.arange(n_rows))
    ax.set_xticklabels(
        [op_label(op) for op in OPS],
        rotation=90, fontsize=9,
    )
    ax.set_yticklabels(
        [process_key_to_latex(p) for p in all_procs],
        fontsize=11,
    )
    ax.set_xlabel("Dim-6 Wilson coefficient")
    ax.set_ylabel("Collider process")

    ax.set_xticks(np.arange(-0.5, n_cols, 1), minor=True)
    ax.set_yticks(np.arange(-0.5, n_rows, 1), minor=True)
    ax.grid(which="minor", linewidth=0.35, alpha=0.35)
    ax.tick_params(which="minor", bottom=False, left=False)
    _add_group_separators(ax)

    handles = [
        mpatches.Patch(facecolor=cmap(1), edgecolor="none", label="Massless"),
        mpatches.Patch(facecolor=cmap(2), edgecolor="none",
                       label="Mass/Yukawa-suppressed"),
    ]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1.0),
              frameon=False, fontsize=10)

    try:
        fig.tight_layout()
    except Exception as e:
        print(f"  Note: tight_layout() skipped ({type(e).__name__}); labels may be clipped.")

    for ext in ("pdf", "png"):
        try:
            fig.savefig(f"{outbase}.{ext}",
                        bbox_inches="tight", dpi=_SAVE_DPI if ext == "png" else None)
        except Exception:
            fig.savefig(f"{outbase}.{ext}",
                        dpi=_SAVE_DPI if ext == "png" else None)
    plt.close(fig)
    print(f"  Checkerboard → {outbase}.pdf / .png  ({n_rows} processes × {n_cols} operators)")


# ─── Pulls plot ───────────────────────────────────────────────────────────────

def _signed_log_ticks(values, max_per_side=3):
    """
    Tick positions for a signed-log axis showing 'values': powers of ten from
    the largest |value| down to the smallest, thinned to at most max_per_side
    on each side of zero and mirrored, so the axis is symmetric.
    """
    nonzero = np.abs(np.asarray(values, dtype=float))
    nonzero = nonzero[nonzero > 0]
    if not len(nonzero):
        return []
    hi = int(math.ceil(math.log10(nonzero.max())))
    lo = int(math.floor(math.log10(nonzero.min())))
    step = max(1, int(math.ceil((hi - lo + 1) / max_per_side)))
    positive = [10.0 ** d for d in range(hi, lo - 1, -step)]
    return [-t for t in positive] + positive[::-1]


def plot_pulls(process_key, xsecs, sm_xsec, outbase, label=""):
    """
    Horizontal bar chart of (sigma_interference / sigma_SM) * 100% per operator.
    Operators with |pull| < 1e-2 (which show as "0.00" at 2 d.p.) are annotated
    in scientific notation and displayed in a signed-log (symlog) inset.

    xsecs   : dict  op_name -> interference cross section (pb)
    sm_xsec : float SM cross section (pb)
    """
    if not xsecs:
        print(f"  No interference cross sections found — skipping pulls ({label}).")
        return
    if sm_xsec is None or sm_xsec == 0.0:
        print(f"  SM cross section unavailable — skipping pulls ({label}).")
        return

    ops    = np.array(list(xsecs.keys()))
    dxs    = np.array(list(xsecs.values()), dtype=float)
    pulls  = (dxs / abs(sm_xsec)) * 100.0
    labels = [op_label(op) for op in ops]

    order    = np.argsort(np.abs(pulls))
    ops_s    = ops[order]
    pulls_s  = pulls[order]
    labels_s = [labels[i] for i in order]
    colors   = np.where(pulls_s >= 0, "tab:blue", "tab:red")

    # Operators whose |pull| < 1e-2% would display as "0.00%" at two decimal places
    small_mask = np.abs(pulls_s) < 1e-2
    has_small  = bool(np.any(small_mask))

    fig_h = max(3.5, 0.35 * len(ops_s) + 1.0)
    fig, ax = plt.subplots(figsize=(8.5, fig_h))

    ax.barh(labels_s, pulls_s, color=colors)
    ax.axvline(0.0, linewidth=1.2, color="k")
    ax.grid(axis="x", alpha=0.25)
    ax.set_xlabel(
        r"Pull on cross section: $(\Delta\sigma/\sigma_{\rm SM})\,[\%]$"
    )

    m = max(np.max(np.abs(pulls_s)), 1e-6)
    ax.set_xlim(-1.22 * m, 1.22 * m)     # room for the value beside the longest bar
    for y, (v, is_small) in enumerate(zip(pulls_s, small_mask)):
        ha = "left" if v >= 0 else "right"
        x  = v + (0.02 * m if v >= 0 else -0.02 * m)
        if is_small:
            # Scientific notation so value is legible; greyed to signal "see inset"
            ax.text(x, y, f"{v:+.2e}{_pct()}", va="center", ha=ha,
                    fontsize=7, color="0.50")
        else:
            ax.text(x, y, f"{v:+.2f}{_pct()}", va="center", ha=ha, fontsize=9)

    # ── Inset: signed-log (symlog) view of the small pulls ────────────────────
    if has_small:
        small_idx    = np.where(small_mask)[0]
        small_labels = [labels_s[i] for i in small_idx]
        small_vals   = pulls_s[small_mask]
        small_colors = colors[small_mask]
        n_small      = len(small_idx)

        # Height proportional to operator count; capped to avoid swamping the axes
        inset_h = min(0.45, max(0.10, 0.07 * n_small + 0.04))
        ax_in   = ax.inset_axes([0.625, 0.055, 0.36, inset_h])

        ax_in.barh(small_labels, small_vals, color=small_colors, height=0.65)
        ax_in.axvline(0.0, linewidth=0.8, color="k")

        # Set linthresh well below the smallest nonzero |pull| so log scale dominates
        abs_nz    = np.abs(small_vals[small_vals != 0.0])
        linthresh = float(np.min(abs_nz)) * 0.1 if len(abs_nz) else 1e-15
        ax_in.set_xscale("symlog", linthresh=linthresh, linscale=1.7)
        ax_in.grid(axis="x", alpha=0.25)
        ax_in.tick_params(axis="both", labelsize=6)
        ax_in.set_xlabel(f"[{_pct()}]", fontsize=6)
        # A few decade ticks spanning the data on each side of zero; one per
        # decade would overprint when the pulls cover many orders of magnitude.
        ticks = _signed_log_ticks(small_vals)
        if ticks:
            ax_in.set_xticks(ticks)
            ax_in.set_xlim(1.6 * ticks[0], 1.6 * ticks[-1])
        ax_in.minorticks_off()
        ax_in.set_title(
            r"$|\mathrm{pull}|<10^{-2}\%$, signed log", fontsize=6.5
        )
        ax_in.patch.set_facecolor("white")
        ax_in.patch.set_alpha(0.90)

    proc_latex = process_key_to_latex(process_key)
    title = (
        rf"Dim-6 $\mathcal{{O}}(\Lambda^{{-2}})$ SMEFT pulls for {proc_latex}"
        + (f" ({label})" if label else "")
    )
    ax.set_title(title)

    try:
        plt.tight_layout()
    except Exception as e:
        print(f"  Note: tight_layout() skipped ({type(e).__name__}); labels may be clipped.")

    for ext in ("pdf", "png"):
        try:
            fig.savefig(f"{outbase}.{ext}",
                        bbox_inches="tight", dpi=_SAVE_DPI if ext == "png" else None)
        except Exception:
            fig.savefig(f"{outbase}.{ext}",
                        dpi=_SAVE_DPI if ext == "png" else None)
    plt.close(fig)
    print(f"  Pulls → {outbase}.pdf / .png  (SM = {sm_xsec:.4g} pb, {len(ops_s)} operators)")


# ─── Main ─────────────────────────────────────────────────────────────────────

def _positive_gev(text):
    """argparse type for --lambda-val: a finite, positive number."""
    try:
        value = float(text)
    except ValueError:
        value = float("nan")
    if not (math.isfinite(value) and value > 0):
        raise argparse.ArgumentTypeError(
            f"must be a positive number of GeV, got {text!r}")
    return value


# An NP or NP^2 coupling-order constraint in a process string (but not the
# model's other orders, such as NPprop or NPshifts).
_NP_ORDER = re.compile(r"(?<![\w^])NP(\^2)?\s*(<=|==|=|>)\s*\d+", re.IGNORECASE)


def _stop_without_results(massive_dict, massless_dict, lines):
    """
    End a run that has no trustworthy numbers for the requested process.
    The checkerboard depends only on the dictionaries, so it is still redrawn;
    the summary and the pulls plots are left exactly as they were.
    """
    print("\nGenerating checkerboard plot...")
    plot_checkerboard(
        massive_dict, massless_dict,
        outbase="smeft_wc_checkerboard_massive_vs_massless",
    )
    sys.stdout.flush()
    sys.exit("\n".join(lines))


def main():
    parser = argparse.ArgumentParser(
        description="Run SMEFT massive + massless analysis and produce plots."
    )
    parser.add_argument("--version", action="version",
                        version=f"PRAXIS {__version__}")
    parser.add_argument(
        "--process", required=True,
        help="Process string WITHOUT NP^2==1, e.g. 'p p > mu+ mu-'",
    )
    parser.add_argument("--wc-value",   type=float, default=1.0,
                        help="Wilson coefficient value (default: 1.0)")
    parser.add_argument("--lambda-val", type=_positive_gev, default=1000.0,
                        help="New-physics scale Lambda in GeV, set as the "
                             "model's LambdaSMEFT (default: 1000.0)")
    parser.add_argument("--n-events",   type=int,   default=10000,
                        help="Events per operator run (default: 10000)")
    parser.add_argument("--output-base", default=os.path.join(os.getcwd(), "praxis_runs"),
                        help="Base directory for MG5 output (default: ./praxis_runs)")
    parser.add_argument("--skip-runs", action="store_true",
                        help="Skip MadGraph runs; parse existing output and plot")
    parser.add_argument("--script", default=None,
                        help="Path to shell script (default: same dir as this file)")
    args = parser.parse_args()

    script_dir  = os.path.dirname(os.path.abspath(__file__))
    script_path = args.script or os.path.join(
        script_dir, "smeft_test_wcs_auto_wpydict_wmassless.sh"
    )

    # One spelling per process (see normalise_process); NP^2==1 is dropped
    # if the user included it.
    process_key = normalise_process(args.process).replace(" NP^2==1", "").strip()
    if _NP_ORDER.search(process_key):
        parser.error(
            f"--process must not set the NP order ({args.process!r}): PRAXIS "
            "adds NP^2==1 for the scan and NP^2==0 for the SM baseline itself."
        )
    process_gen = process_key + " NP^2==1"

    configure_text_rendering()

    output_massive  = os.path.join(args.output_base, "test_massive")
    output_massless = os.path.join(args.output_base, "test_massless")
    sm_massive      = output_massive  + "_sm"
    sm_massless     = output_massless + "_sm"

    # ── MadGraph runs ─────────────────────────────────────────────────────────
    if not args.skip_runs:
        in_massive  = process_in_dict("process_dict",          process_key, script_dir)
        in_massless = process_in_dict("process_dict_massless", process_key, script_dir)

        if in_massive and in_massless:
            print(
                f"'{process_key}' already in both process dicts.\n"
                "Skipping MadGraph runs. Use --skip-runs to go straight to analysis,\n"
                "or remove the key from process_dict.py / process_dict_massless.py to rerun."
            )
        else:
            if not in_massive:
                print(f"\n{'='*60}")
                print("MASSIVE scan")
                print(f"{'='*60}")
                run_sh_script(
                    script_path, process_gen, False,
                    args.wc_value, args.lambda_val, args.n_events, output_massive,
                )
            else:
                print(f"Massive run already in process_dict — skipping.")

            if not in_massless:
                print(f"\n{'='*60}")
                print("MASSLESS scan")
                print(f"{'='*60}")
                run_sh_script(
                    script_path, process_gen, True,
                    args.wc_value, args.lambda_val, args.n_events, output_massless,
                )
            else:
                print(f"Massless run already in process_dict_massless — skipping.")
    else:
        print("Skipping MadGraph runs (--skip-runs).")

    # ── Reload dicts (fresh after shell script may have updated them) ─────────
    massive_dict  = load_process_dict("process_dict",          script_dir)
    massless_dict = load_process_dict("process_dict_massless", script_dir)

    # ── Refuse MadGraph output that belongs to another process ────────────────
    foreign = find_foreign_output({
        output_massive:  process_gen,
        output_massless: process_gen,
        sm_massive:      process_key + " NP^2==0",
        sm_massless:     process_key + " NP^2==0",
    })
    untouched = [
        f"        No summary or pulls plots were written for "
        f"'{process_key}'; existing ones are untouched.",
        "        Pass the --output-base this process was scanned into. If "
        "that output is gone,",
        "        delete the process from process_dict.py and "
        "process_dict_massless.py to scan it again.",
    ]
    if foreign:
        _stop_without_results(massive_dict, massless_dict, [
            f"\n[ERROR] The MadGraph output under {args.output_base} is not "
            f"for '{process_key}':",
            *[f"          {os.path.basename(d)}  holds  '{found}'"
              for d, found in foreign],
            *untouched,
        ])

    # ── Collect cross sections ────────────────────────────────────────────────
    print(f"\nParsing cross sections for '{process_key}'...")

    massive_xsecs  = collect_interference_xsecs(output_massive)
    massless_xsecs = collect_interference_xsecs(output_massless)
    sm_xsec_massive  = get_sm_xsec(sm_massive)
    sm_xsec_massless = get_sm_xsec(sm_massless)

    def _fmt(v):
        return f"{v:.6g} pb" if v is not None else "not found"

    print(f"  Massive  SM xsec : {_fmt(sm_xsec_massive)}")
    print(f"  Massless SM xsec : {_fmt(sm_xsec_massless)}")
    print(f"  Massive  operators: {list(massive_xsecs.keys()) or '(none)'}")
    print(f"  Massless operators: {list(massless_xsecs.keys()) or '(none)'}")

    # ── Nothing to analyse: do not write an empty summary over a good one ─────
    if not (massive_xsecs or massless_xsecs
            or sm_xsec_massive is not None or sm_xsec_massless is not None):
        _stop_without_results(massive_dict, massless_dict, [
            f"\n[ERROR] No MadGraph results for '{process_key}' under "
            f"{args.output_base}.",
            *untouched,
        ])

    # ── Scan settings: trust the banner over the command line ─────────────────
    lambda_used = (parse_lambda_gev(output_massive)
                   or parse_lambda_gev(output_massless))
    if lambda_used is None:
        lambda_used = args.lambda_val
    elif abs(lambda_used - args.lambda_val) > 1e-6 * abs(args.lambda_val):
        print(f"  NOTE: this MadGraph output was generated with Lambda = "
              f"{lambda_used:g} GeV, not the requested {args.lambda_val:g} GeV.\n"
              f"        The summary records {lambda_used:g} GeV.")

    wc_used = parse_wc_value(output_massive)
    if wc_used is None:
        wc_used = parse_wc_value(output_massless)
    if wc_used is None:
        wc_used = args.wc_value
    elif abs(wc_used - args.wc_value) > 1e-6 * abs(args.wc_value):
        print(f"  NOTE: this MadGraph output was generated with C = {wc_used:g}, "
              f"not the requested {args.wc_value:g}.\n"
              f"        The summary records C = {wc_used:g}.")

    # ── Sanitise process key for filenames ────────────────────────────────────
    safe = re.sub(r"[^a-zA-Z0-9+\-]", "_", process_key).strip("_")
    safe = re.sub(r"_+", "_", safe)

    # ── Summary record ────────────────────────────────────────────────────────
    # Written before any plot, so that a plotting failure cannot lose it.
    print("\nWriting summary record...")
    write_summary(
        process_key,
        variants={
            "massive":  {"xsecs": massive_xsecs,  "sm_xsec": sm_xsec_massive},
            "massless": {"xsecs": massless_xsecs, "sm_xsec": sm_xsec_massless},
        },
        meta={
            "praxis_version": __version__,
            "model":      "smeft",
            # Prefer what the data on disk actually says over the CLI values,
            # which can be stale when re-analysing with --skip-runs.
            "wc_value":   wc_used,
            "lambda_gev": lambda_used,
            "n_events":   (parse_events_per_run(output_massive)
                           or parse_events_per_run(output_massless)
                           or args.n_events),
        },
        outbase=f"smeft_summary_{safe}",
    )

    # ── Checkerboard (all processes stored in both dicts) ─────────────────────
    print("\nGenerating checkerboard plot...")
    plot_checkerboard(
        massive_dict, massless_dict,
        outbase="smeft_wc_checkerboard_massive_vs_massless",
    )

    # ── Pulls (for the just-run process only) ─────────────────────────────────
    print("\nGenerating pulls plots...")
    plot_pulls(
        process_key, massive_xsecs, sm_xsec_massive,
        outbase=f"smeft_pulls_{safe}_massive",
        label="massive",
    )
    plot_pulls(
        process_key, massless_xsecs, sm_xsec_massless,
        outbase=f"smeft_pulls_{safe}_massless",
        label="massless",
    )

    print("\nDone.")


if __name__ == "__main__":
    main()
