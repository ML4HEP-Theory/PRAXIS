#!/usr/bin/env python3
"""
test_validate_scan.py — Regression tests for the selection-rule validator.

Self-contained: no pytest required.  Run directly and check the exit status.

    python test_validate_scan.py

These lock in (a) the physics rules encoded in validate_scan.py, so a future
edit to the operator tables that breaks them is caught, and (b) the
empirically observed scan behaviour, so a regression in the scan pipeline
itself shows up as a failing expectation rather than silently corrupt
dictionary entries.
"""

from __future__ import annotations

import contextlib
import io
import os
import shutil
import signal
import subprocess
import sys
import tempfile
from pathlib import Path

from validate_scan import (
    ALLOWED,
    FORBIDDEN,
    UNCONSTRAINED,
    GF_SENTINELS,
    INPUT_SCHEME_OPS,
    OPERATOR_CLASS,
    check_massless_subset,
    completeness_findings,
    parse_process,
    predict,
)

_failures: list[str] = []


def check(label: str, got, want) -> None:
    if got != want:
        _failures.append(f"{label}\n      got:  {got}\n      want: {want}")


def check_verdict(op: str, process: str, want: str) -> None:
    verdict, reason = predict(op, process)
    if verdict != want:
        _failures.append(
            f"predict({op!r}, {process!r})\n"
            f"      got:  {verdict}  ({reason})\n"
            f"      want: {want}"
        )


# ---------------------------------------------------------------------------
# 1. Process parsing
# ---------------------------------------------------------------------------

def test_process_parsing() -> None:
    dy = parse_process("p p > mu+ mu-")
    check("DY quark legs",  dy["max_quark_legs"], 2)
    check("DY lepton legs", dy["max_lepton_legs"], 2)
    check("DY gluon option", dy["has_gluon_option"], True)

    tt = parse_process("p p > t t~")
    check("tt~ quark legs",  tt["max_quark_legs"], 4)
    check("tt~ lepton legs", tt["max_lepton_legs"], 0)

    ee = parse_process("e+ e- > mu+ mu-")
    check("ee quark legs",  ee["max_quark_legs"], 0)
    check("ee lepton legs", ee["max_lepton_legs"], 4)

    # Neutrinos count as lepton legs
    wj = parse_process("p p > mu+ vm")
    check("W-like lepton legs", wj["max_lepton_legs"], 2)

    # Nothing should land in the unknown bucket for standard processes
    for proc in ("p p > t t~", "p p > mu+ mu-", "e+ e- > mu+ mu-",
                 "e- p > e- j", "p p > w+ w-", "p p > z h"):
        check(f"no unknown tokens in {proc!r}",
              parse_process(proc)["unknown_tokens"], [])

    # MadGraph does not distinguish case in particle names; neither may we.
    check("upper case parses like lower case",
          parse_process("P P > MU+ MU-"), dy)
    check("upper-case boson is recognised",
          parse_process("p p > Z H")["unknown_tokens"], [])
    check_verdict("cqq1", "P P > MU+ MU-", FORBIDDEN)
    check_verdict("clq1", "P P > MU+ MU-", ALLOWED)


# ---------------------------------------------------------------------------
# 2. Four-fermion selection rules
# ---------------------------------------------------------------------------

def test_selection_rules() -> None:
    # Drell-Yan: 2 quark + 2 lepton legs -> only LLQQ fits
    check_verdict("clq1", "p p > mu+ mu-", ALLOWED)      # LLQQ
    check_verdict("cqe",  "p p > mu+ mu-", ALLOWED)      # LLQQ
    check_verdict("cqq1", "p p > mu+ mu-", FORBIDDEN)    # QQQQ, needs 4 quarks
    check_verdict("cuu",  "p p > mu+ mu-", FORBIDDEN)    # QQQQ
    check_verdict("cll",  "p p > mu+ mu-", FORBIDDEN)    # LLLL, needs 4 leptons
    check_verdict("cee",  "p p > mu+ mu-", FORBIDDEN)    # LLLL

    # tt~: 4 quark legs, 0 lepton legs -> only QQQQ fits
    check_verdict("cqq1", "p p > t t~", ALLOWED)
    check_verdict("cud8", "p p > t t~", ALLOWED)
    check_verdict("clq1", "p p > t t~", FORBIDDEN)       # needs lepton legs
    check_verdict("cll",  "p p > t t~", FORBIDDEN)
    check_verdict("cle",  "p p > t t~", FORBIDDEN)

    # Purely leptonic collider process -> LLLL fits, QQQQ/LLQQ do not
    check_verdict("cll",  "e+ e- > mu+ mu-", ALLOWED)
    check_verdict("cee",  "e+ e- > mu+ mu-", ALLOWED)
    check_verdict("clq1", "e+ e- > mu+ mu-", FORBIDDEN)
    check_verdict("cqq1", "e+ e- > mu+ mu-", FORBIDDEN)


# ---------------------------------------------------------------------------
# 3. Input-parameter-scheme operators are never forbidden
# ---------------------------------------------------------------------------

def test_input_scheme_ops_always_allowed() -> None:
    # These shift G_F / m_Z / the Higgs sector, so they touch any EW process
    # regardless of whether their own fields can attach to the external legs.
    for op in INPUT_SCHEME_OPS:
        for proc in ("p p > t t~", "p p > mu+ mu-", "e+ e- > mu+ mu-",
                     "p p > e+ ve"):
            check_verdict(op, proc, ALLOWED)

    # cll1 in particular: four-lepton operator, purely hadronic process.
    # It looks like a false positive, and is not one.
    check_verdict("cll1", "p p > t t~", ALLOWED)

    # ...while its non-input-scheme LLLL siblings ARE forbidden there.
    for op in ("cll", "cee", "cle"):
        check_verdict(op, "p p > t t~", FORBIDDEN)


# ---------------------------------------------------------------------------
# 4. Non-four-fermion operators are unconstrained, not forbidden
# ---------------------------------------------------------------------------

def test_non_four_fermion_unconstrained() -> None:
    for op in ("cg", "cw", "chg", "chw", "chb",        # bosonic
               "cuhre", "cdhre", "cehre",              # Yukawa
               "cugre", "cuwre", "cdbre", "cewre",     # dipole
               "chq1", "chq3", "chu", "chd", "che",    # current
               "chl1", "chudre"):
        for proc in ("p p > t t~", "p p > mu+ mu-"):
            check_verdict(op, proc, UNCONSTRAINED)


# ---------------------------------------------------------------------------
# 5. Table integrity
# ---------------------------------------------------------------------------

def test_table_integrity() -> None:
    check("operator table size", len(OPERATOR_CLASS), 60)

    # Every input-scheme operator must also appear in the class table.
    unknown = [op for op in INPUT_SCHEME_OPS if op not in OPERATOR_CLASS]
    check("input-scheme ops all classified", unknown, [])

    # All names lowercase — MG5 matching is case-insensitive but the
    # dictionaries and scan driver use lowercase throughout.
    non_lower = [op for op in OPERATOR_CLASS if op != op.lower()]
    check("all operator names lowercase", non_lower, [])


# ---------------------------------------------------------------------------
# 6. Negative control — planted violations must be caught
# ---------------------------------------------------------------------------

def test_negative_control() -> None:
    planted = [
        ("cee",  "p p > t t~"),
        ("cle",  "p p > t t~"),
        ("cll",  "p p > t t~"),
        ("cqq1", "p p > mu+ mu-"),
        ("cuu",  "p p > mu+ mu-"),
    ]
    for op, proc in planted:
        verdict, _ = predict(op, proc)
        if verdict != FORBIDDEN:
            _failures.append(
                f"negative control failed: {op} in {proc!r} should be "
                f"FORBIDDEN, got {verdict}"
            )


# ---------------------------------------------------------------------------
# 7. Completeness — the failure mode selection rules cannot see
# ---------------------------------------------------------------------------

def test_completeness_empty_scan() -> None:
    """
    An empty result violates no selection rule, so the rule check alone
    passes it.  It is also exactly what a scan that silently ran nothing
    leaves behind, so it must be reported as an ERROR.
    """
    findings = completeness_findings("p p > mu+ mu-", set())
    sev = [s for s, _ in findings]
    if "ERROR" not in sev:
        _failures.append(
            "empty operator set must produce a completeness ERROR, "
            f"got {sev or 'nothing'}"
        )


def test_completeness_missing_gf_sentinels() -> None:
    # A plausible-looking set that is missing both G_F-shift operators
    reported = {"clq1", "clq3", "ceu", "ced", "clu", "cld", "cqe", "chq1"}
    findings = completeness_findings("p p > mu+ mu-", reported)
    if not any(s == "WARN" for s, _ in findings):
        _failures.append("missing G_F sentinels should raise a WARN")

    # ...and a set containing them should not raise the sentinel warning
    ok = reported | set(GF_SENTINELS)
    msgs = [m for s, m in completeness_findings("p p > mu+ mu-", ok) if s == "WARN"]
    if any("G_F-shift" in m for m in msgs):
        _failures.append("G_F sentinels present but still warned about")


def test_completeness_healthy_scan_is_quiet() -> None:
    """A realistic Drell-Yan result should produce no findings at all."""
    reported = {
        "chbox", "chdd", "chg", "chwb", "cehre", "cuhre", "cdhre", "cewre",
        "cebre", "cuwre", "cubre", "cdwre", "cdbre", "chl1", "chl3", "che",
        "chq1", "chq3", "chu", "chd", "cll1", "clq1", "clq3", "ceu", "ced",
        "clu", "cld", "cqe", "cledqre", "clequ1re", "clequ3re",
    }
    findings = completeness_findings("p p > mu+ mu-", reported)
    check("healthy scan produces no completeness findings", findings, [])


def test_massless_subset_invariant() -> None:
    # Zeroing masses/Yukawas can only remove contributions, never add them.
    massive  = {"p p > mu+ mu-": ["chl3", "cll1", "clq1", "cewre", "cehre"]}
    massless = {"p p > mu+ mu-": ["chl3", "cll1", "clq1"]}
    check("valid massless subset", check_massless_subset(massive, massless), [])

    # An operator appearing only in the massless scan is a contradiction.
    bad = {"p p > mu+ mu-": ["chl3", "cll1", "clq1", "cqq1"]}
    if not check_massless_subset(massive, bad):
        _failures.append("massless-only operator should be flagged")


# ---------------------------------------------------------------------------
# 8. Operator list is single-sourced
# ---------------------------------------------------------------------------

def _load_ops_file() -> list[str]:
    path = Path(__file__).parent / "operators.txt"
    if not path.exists():
        return []
    ops = []
    for line in path.read_text().splitlines():
        line = line.split("#", 1)[0].strip()
        if line:
            ops.append(line)
    return ops


def test_operator_file_is_single_source() -> None:
    """
    operators.txt is read at runtime by both the shell driver and the Python
    orchestrator.  It must stay in step with the validator's own table, and
    neither consumer may re-inline the list.
    """
    ops = _load_ops_file()
    check("operators.txt entry count", len(ops), 60)
    check("no duplicate operators", len(ops), len(set(ops)))
    check("operators.txt matches validator table",
          sorted(ops), sorted(OPERATOR_CLASS))

    root = Path(__file__).parent
    # A re-inlined list would show up as several operator names on one line.
    for name in ("smeft_test_wcs_auto_wpydict_wmassless.sh", "smeft_analysis.py"):
        f = root / name
        if not f.exists():
            continue
        for i, line in enumerate(f.read_text().splitlines(), 1):
            if line.lstrip().startswith("#"):
                continue
            hits = sum(1 for op in ("cquqd81re", "cledqre", "clequ3re", "cqd8")
                       if op in line)
            if hits >= 2:
                _failures.append(
                    f"{name}:{i} looks like a re-inlined operator list; "
                    "operators.txt must remain the only copy"
                )


def test_manifest_replaces_positional_mapping() -> None:
    """
    The driver must record run->operator association explicitly rather than
    inferring it from run numbering.
    """
    sh = Path(__file__).parent / "smeft_test_wcs_auto_wpydict_wmassless.sh"
    if not sh.exists():
        return
    text = sh.read_text()
    if "scan_manifest.tsv" not in text:
        _failures.append("driver no longer writes scan_manifest.tsv")
    if "OPS[$((idx-1))]" in text:
        _failures.append("driver still infers operator from run number")

    # And the orchestrator must be able to read it back.
    try:
        import smeft_analysis
    except Exception:
        return  # numpy/matplotlib unavailable; parsing covered by the run itself

    import tempfile
    with tempfile.TemporaryDirectory() as d:
        with open(Path(d) / "scan_manifest.tsv", "w") as fh:
            fh.write("operator\trun_name\thas_lhe\n")
            fh.write("cg\trun_01\ttrue\n")
            fh.write("cw\t-\tfalse\n")
            fh.write("ch\trun_03\tfalse\n")
            fh.write("chbox\trun_04\ttrue\n")
        got = smeft_analysis.read_manifest(d)
        check("manifest keeps only LHE-producing runs",
              got, {"cg": "run_01", "chbox": "run_04"})

        # The driver adds a line per completed run, so a scan that stopped
        # early is recognisable by the operators its manifest lacks.
        ops = list(smeft_analysis.OPS)
        check("unfinished scan: missing operators are found",
              smeft_analysis.unfinished_operators(d),
              [op for op in ops if op not in ("cg", "cw", "ch", "chbox")])
        with open(Path(d) / "scan_manifest.tsv", "w") as fh:
            fh.write("operator\trun_name\thas_lhe\n")
            fh.writelines(f"{op}\trun_01\tfalse\n" for op in ops)
        check("finished scan: nothing missing",
              smeft_analysis.unfinished_operators(d), [])
        check("no manifest: nothing reported",
              smeft_analysis.unfinished_operators(str(Path(d) / "absent")), [])


def test_lambda_reaches_madgraph() -> None:
    """
    --lambda-val was once accepted, passed to the driver, and never handed to
    MG5: every scan silently ran at the model's default 1 TeV.  The driver
    must set LambdaSMEFT, and the orchestrator must read back the value
    MadGraph actually used.
    """
    sh = Path(__file__).parent / "smeft_test_wcs_auto_wpydict_wmassless.sh"
    if sh.exists():
        text = sh.read_text()
        if "set LambdaSMEFT ${LAMBDA}" not in text:
            _failures.append("driver no longer passes LAMBDA to MG5")
        # ...and that setting must be part of both kinds of launch block.
        for block in ("PARAM_BLOCK=", "SM_PARAM_BLOCK="):
            lines = [l for l in text.splitlines() if l.strip().startswith(block)]
            if not lines or not all("COMMON_BLOCK" in l for l in lines):
                _failures.append(f"{block} does not include the Lambda setting")

    try:
        import smeft_analysis
    except Exception:
        return  # numpy/matplotlib unavailable

    import tempfile
    with tempfile.TemporaryDirectory() as d:
        check("no banner -> no Lambda", smeft_analysis.parse_lambda_gev(d), None)
        run = Path(d) / "Events" / "run_01"
        run.mkdir(parents=True)
        (run / "run_01_tag_1_banner.txt").write_text(
            "Block smeft \n"
            "    1 0.000000e+00 # cG \n"
            "Block smeftcutoff \n"
            "    1 2.500000e+03 # LambdaSMEFT \n"
        )
        check("Lambda read from banner", smeft_analysis.parse_lambda_gev(d), 2500.0)


# ---------------------------------------------------------------------------
# Scan-pipeline safeguards
#
# These run the real scan driver against a stand-in for mg5_aMC, so they
# need bash and python3 but not MadGraph.
# ---------------------------------------------------------------------------

DRIVER = "smeft_test_wcs_auto_wpydict_wmassless.sh"

# Just enough of MadGraph to exercise the driver: it honours "output" and
# "launch".  A launch behaves as MadGraph does: with events it writes a banner
# and an event file into a new run directory; with a zero result it says
# "Zero result detected" and writes the banner only.  Environment variables
# choose what the runs produce:
#   FAKE_EVENTS=1   the per-operator interference runs give events
#                   (otherwise each one is a zero result)
#   FAKE_SM=1       the SM baseline gives a cross section
#                   (otherwise it fails, leaving nothing)
#   FAKE_NO_OUTPUT=1     "generate" fails, as for a mistyped process: an error
#                        is printed, no process directory is created, and the
#                        exit status is still 0
#   FAKE_NO_SM_OUTPUT=1  the same, for the SM baseline only
#   FAKE_CRASH_OP=<op>   the run for that operator crashes: an error is
#                        printed and a debug file written, with no run
#                        directory, and the exit status is still 0
#   FAKE_INTERRUPT_OP=<op>  Ctrl-C during the run for that operator: the scan
#                        driver is sent SIGINT, and the run is abandoned
#   FAKE_INTERRUPT_GROUP=1  ... and so is everything else in the process
#                        group, as when Ctrl-C is typed at a terminal
_FAKE_MG5 = r'''#!/usr/bin/env python3
import glob, gzip, os, signal, sys
lines = [l.strip() for l in sys.stdin.read().splitlines()]
for i, line in enumerate(lines):
    if line.startswith("output "):
        d = line.split(None, 1)[1]
        if os.environ.get("FAKE_NO_SM_OUTPUT" if d.endswith("_sm") else "FAKE_NO_OUTPUT"):
            print('MG5_aMC>Command "generate p p > mu+ muu-" interrupted with error:')
            print("InvalidCmd : No particle muu- in model")
            print('MG5_aMC>Command "output somewhere" interrupted with error:')
            print("InvalidCmd : No processes generated. Please generate a process first.")
            continue
        for sub in ("Cards", "SubProcesses", "Events"):
            os.makedirs(os.path.join(d, sub), exist_ok=True)
        gen = [x for x in lines[:i] if x.startswith("generate ")][-1]
        with open(os.path.join(d, "Cards", "proc_card_mg5.dat"), "w") as fh:
            fh.write(gen + "\n")
    elif line.startswith("launch "):
        d = line.split(None, 1)[1]
        sm = d.endswith("_sm")
        # the operator this run switches on: its "set" is the only non-zero one
        active = [x.split()[1] for x in lines[i:]
                  if x.startswith("set c") and x.split()[2] != "0"]
        n = len(glob.glob(os.path.join(d, "Events", "run_*"))) + 1
        name = "run_%02d" % n
        if os.environ.get("FAKE_CRASH_OP") in active:
            print('Error detected in "generate_events %s"' % name)
            print("str : A compilation Error occurs when trying to compile the stand-in.")
            with open(os.path.join(d, name + "_tag_1_debug.log"), "w") as fh:
                fh.write("stand-in debug file\n")
            continue
        if os.environ.get("FAKE_INTERRUPT_OP") in active:
            signal.signal(signal.SIGINT, signal.SIG_IGN)   # MadGraph handles it
            if os.environ.get("FAKE_INTERRUPT_GROUP"):
                os.killpg(os.getpgrp(), signal.SIGINT)
            else:
                os.kill(os.getppid(), signal.SIGINT)
            print("INFO: Stop by the user")
            continue
        if sm and not os.environ.get("FAKE_SM"):
            continue
        run = os.path.join(d, "Events", name)
        os.makedirs(run)
        banner = os.path.join(run, name + "_tag_1_banner.txt")
        if not sm and not os.environ.get("FAKE_EVENTS"):
            print("WARNING: Zero result detected: See the MadGraph FAQ")
            with open(banner, "w") as fh:
                fh.write("# a banner without a cross section\n")
            continue
        with open(banner, "w") as fh:
            fh.write("#  Integrated weight (pb)  :  12.5\n")
        with gzip.open(os.path.join(run, "unweighted_events.lhe.gz"), "wt") as fh:
            fh.write("<LesHouchesEvents></LesHouchesEvents>\n")
'''


def _driver_available() -> bool:
    ok = (shutil.which("bash") and shutil.which("python3")
          and (Path(__file__).parent / DRIVER).exists())
    if not ok:
        print("  (skipped: needs bash, python3 and the scan driver)")
    elif any(c.isspace() for c in tempfile.gettempdir()):
        # The driver rightly refuses output paths that contain white space.
        print("  (skipped: the temporary directory's path contains white space)")
        ok = False
    return bool(ok)


def _default_sigint() -> None:
    """
    Give a child process the default response to SIGINT.  A test run started
    in the background has SIGINT ignored, its children inherit that, and bash
    cannot trap a signal that was ignored when it started.
    """
    signal.signal(signal.SIGINT, signal.SIG_DFL)


def _read_dict(dict_file: Path) -> dict:
    """The 'results' of a process dictionary file; {} if absent or unreadable."""
    if not dict_file.exists():
        return {}
    ns: dict = {}
    try:
        exec(dict_file.read_text(), ns)  # noqa: S102
    except Exception:
        return {}
    return ns.get("results", {})


def _run_driver(tmp: Path, process: str, output_dir: Path, *,
                cwd: Path | None = None, **flags: str):
    """
    Run a private copy of the scan driver against the stand-in MadGraph.
    Returns (exit status, combined output, recorded process dictionary).
    Everything the driver writes stays under tmp.  It is run from cwd if
    that is given; output_dir may then be relative to it.
    """
    work = tmp / "tool"
    if not work.exists():
        work.mkdir()
        shutil.copy(str(Path(__file__).parent / DRIVER), str(work))
        (work / "operators.txt").write_text("chl3\nclq3\n")
        fake = work / "mg5_aMC"
        fake.write_text(_FAKE_MG5)
        fake.chmod(0o755)

    # TMPDIR: the driver keeps MadGraph's output there when a step fails.
    env = dict(os.environ, MG5_BIN=str(work / "mg5_aMC"), TMPDIR=str(tmp), **flags)
    env.pop("OPS_FILE", None)
    proc = subprocess.run(
        ["bash", str(work / DRIVER), process + " NP^2==1", "false", "1", "1000",
         "10", str(output_dir)],
        env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        universal_newlines=True, preexec_fn=_default_sigint,
        cwd=str(cwd) if cwd is not None else None,
    )
    return proc.returncode, proc.stdout, _read_dict(work / "process_dict.py")


def _run_analysis(tmp: Path, process: str, **flags: str):
    """
    Run a private copy of smeft_analysis.py, with the scan driver and the
    stand-in MadGraph, in a process group of its own and from an empty
    working directory.  Returns (exit status, combined output, directory
    holding the scripts, working directory).  Everything stays under tmp.
    """
    tool, work = tmp / "praxis", tmp / "work"
    if not tool.exists():
        tool.mkdir()
        work.mkdir()
        here = Path(__file__).parent
        for name in ("smeft_analysis.py", DRIVER):
            shutil.copy(str(here / name), str(tool))
        (tool / "operators.txt").write_text("chl3\nclq3\n")
        fake = tool / "mg5_aMC"
        fake.write_text(_FAKE_MG5)
        fake.chmod(0o755)

    env = dict(os.environ, MG5_BIN=str(tool / "mg5_aMC"), TMPDIR=str(tmp),
               PYTHONDONTWRITEBYTECODE="1", **flags)
    env.pop("OPS_FILE", None)
    proc = subprocess.run(
        [sys.executable, str(tool / "smeft_analysis.py"), "--process", process,
         "--n-events", "10", "--output-base", str(tmp / "runs")],
        cwd=str(work), env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        universal_newlines=True, preexec_fn=_default_sigint,
        start_new_session=True,
    )
    return proc.returncode, proc.stdout, tool, work


def test_driver_deletes_only_madgraph_output() -> None:
    """
    The driver clears a previous scan's output before reusing a directory.
    It must refuse to remove anything that is not MadGraph output.
    """
    sh = Path(__file__).parent / DRIVER
    if sh.exists():
        check("every deletion goes through the guard",
              sh.read_text().count("rm -rf"), 1)
    if not _driver_available():
        return

    both = {"FAKE_EVENTS": "1", "FAKE_SM": "1"}
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)

        # An unrelated directory given as the output directory.
        mine = tmp / "my_data"
        mine.mkdir()
        (mine / "notes.txt").write_text("keep me")
        rc, out, recorded = _run_driver(tmp, "p p > mu+ mu-", mine, **both)
        check("unrelated output dir: driver stops", rc != 0, True)
        check("unrelated output dir: contents survive",
              (mine / "notes.txt").exists(), True)
        check("unrelated output dir: says why", "refusing to replace" in out, True)
        check("unrelated output dir: nothing recorded", recorded, {})

        # The same, for the SM-baseline directory — caught before any run.
        scan = tmp / "scan"
        sm = tmp / "scan_sm"
        sm.mkdir()
        (sm / "notes.txt").write_text("keep me")
        rc, out, recorded = _run_driver(tmp, "p p > mu+ mu-", scan, **both)
        check("unrelated SM dir: driver stops", rc != 0, True)
        check("unrelated SM dir: contents survive",
              (sm / "notes.txt").exists(), True)
        check("unrelated SM dir: refused before scanning", scan.exists(), False)
        shutil.rmtree(str(sm))

        # An empty directory, and earlier MadGraph output, are both replaced.
        scan.mkdir()
        rc, out, recorded = _run_driver(tmp, "p p > mu+ mu-", scan, **both)
        check("empty output dir: scan runs", rc, 0)
        check("empty output dir: result recorded",
              recorded, {"p p > mu+ mu-": ["chl3", "clq3"]})
        rc, out, recorded = _run_driver(tmp, "p p > e+ e-", scan, **both)
        check("stale MadGraph output: scan runs", rc, 0)
        check("stale MadGraph output: replaced",
              "Removing existing output directory" in out, True)


def test_empty_scan_is_not_mistaken_for_a_result() -> None:
    """
    A scan in which no operator gives events is recorded only if the SM
    baseline ran.  If that failed too, the scan itself failed: recording an
    empty list would mark the process as done and skip it ever after.
    """
    if not _driver_available():
        return
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)

        rc, out, recorded = _run_driver(tmp, "g g > g g", tmp / "failed")
        check("failed scan: driver reports failure", rc != 0, True)
        check("failed scan: nothing recorded", recorded, {})
        check("failed scan: says so", "produced nothing" in out, True)
        check("failed scan: no shell error", "unbound variable" in out, False)

        rc, out, recorded = _run_driver(tmp, "g g > g g", tmp / "genuine",
                                        FAKE_SM="1")
        check("genuinely empty scan: driver succeeds", rc, 0)
        check("genuinely empty scan: empty list recorded",
              recorded, {"g g > g g": []})
        check("genuinely empty scan: warns", "WARNING: no operator" in out, True)


def test_driver_explains_a_missing_process_folder() -> None:
    """
    When MadGraph cannot generate the process it creates no directory and
    still exits with status 0.  The driver must notice, pass on what
    MadGraph said, and record nothing.
    """
    if not _driver_available():
        return
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)

        rc, out, recorded = _run_driver(tmp, "p p > mu+ muu-", tmp / "scan",
                                        FAKE_NO_OUTPUT="1")
        check("no process folder: driver stops", rc != 0, True)
        check("no process folder: says so",
              "did not create a process directory" in out, True)
        check("no process folder: MadGraph's own error is shown",
              "No particle muu- in model" in out, True)
        check("no process folder: only the first error is shown",
              "No processes generated" in out, False)
        check("no process folder: no bare shell error",
              "No such file or directory" in out, False)
        check("no process folder: nothing recorded", recorded, {})

        # Only the SM baseline cannot be generated: the scan result stands,
        # and the reason there is no baseline is passed on.
        rc, out, recorded = _run_driver(tmp, "p p > e+ e-", tmp / "scan2",
                                        FAKE_EVENTS="1", FAKE_NO_SM_OUTPUT="1")
        check("no SM folder: scan still succeeds", rc, 0)
        check("no SM folder: says so",
              "did not create the SM baseline" in out, True)
        check("no SM folder: MadGraph's own error is shown",
              "No particle muu- in model" in out, True)
        check("no SM folder: operators recorded",
              recorded, {"p p > e+ e-": ["chl3", "clq3"]})

        # MadGraph would cut a path at its first space and write there instead.
        (tmp / "my runs").mkdir()
        rc, out, recorded = _run_driver(tmp, "p p > mu+ mu-",
                                        tmp / "my runs" / "scan",
                                        FAKE_EVENTS="1", FAKE_SM="1")
        check("space in output path: driver stops", rc != 0, True)
        check("space in output path: says why", "white space" in out, True)
        check("space in output path: nothing written at the cut-off path",
              (tmp / "my").exists(), False)
        check("space in output path: nothing written at the real path",
              list((tmp / "my runs").iterdir()), [])
        check("space in output path: nothing recorded",
              "p p > mu+ mu-" in recorded, False)

        # A relative path can hide the space: MadGraph resolves it against
        # the current directory, and then fails at every launch.
        spaced = tmp / "my runs"
        rc, out, recorded = _run_driver(tmp, "p p > mu+ mu-", Path("scan"),
                                        cwd=spaced, FAKE_EVENTS="1", FAKE_SM="1")
        check("space in current directory: driver stops", rc != 0, True)
        check("space in current directory: says why", "white space" in out, True)
        check("space in current directory: shows the full path",
              os.path.realpath(str(spaced / "scan")) in out, True)
        check("space in current directory: nothing written",
              list(spaced.iterdir()), [])
        check("space in current directory: nothing recorded",
              "p p > mu+ mu-" in recorded, False)


def test_failed_run_is_not_a_zero_result() -> None:
    """
    A run that crashed, or was interrupted, leaves no events, exactly like the
    run of an operator that does not contribute.  The driver must tell them
    apart: after a failed run it stops and records nothing, rather than list
    an operator as non-contributing that was never actually tried.
    """
    if not _driver_available():
        return
    both = {"FAKE_EVENTS": "1", "FAKE_SM": "1"}
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)

        # MadGraph's own record of a zero result is still taken at its word.
        rc, out, recorded = _run_driver(tmp, "g g > g g", tmp / "zero", FAKE_SM="1")
        check("zero results: scan completes", rc, 0)
        check("zero results: listed as run, without events",
              (tmp / "zero" / "scan_manifest.tsv").read_text(),
              "operator\trun_name\thas_lhe\n"
              "chl3\trun_01\tfalse\nclq3\trun_02\tfalse\n")

        # A crash in the first run, and in a later one.
        rc, out, recorded = _run_driver(tmp, "p p > mu+ mu-", tmp / "crash",
                                        FAKE_CRASH_OP="chl3", **both)
        check("crashed run: driver stops with an error", rc, 1)
        check("crashed run: names the operator", "run for chl3 failed" in out, True)
        check("crashed run: MadGraph's own error is shown",
              "A compilation Error occurs" in out, True)
        check("crashed run: points to MadGraph's debug file",
              str(tmp / "crash" / "run_01_tag_1_debug.log") in out, True)
        check("crashed run: no further operator is tried",
              ">>> Running with clq3" in out, False)
        check("crashed run: nothing recorded", "p p > mu+ mu-" in recorded, False)

        rc, out, recorded = _run_driver(tmp, "p p > mu+ mu-", tmp / "crash2",
                                        FAKE_CRASH_OP="clq3", **both)
        check("crash in a later run: driver stops with an error", rc, 1)
        check("crash in a later run: names the operator",
              "run for clq3 failed" in out, True)
        check("crash in a later run: the SM baseline is not run",
              (tmp / "crash2_sm").exists(), False)
        check("crash in a later run: nothing recorded, earlier runs included",
              "p p > mu+ mu-" in recorded, False)

        # The same crash when the other runs are zero results.
        rc, out, recorded = _run_driver(tmp, "p p > mu+ mu-", tmp / "crash3",
                                        FAKE_CRASH_OP="clq3", FAKE_SM="1")
        check("crash among zero results: driver stops with an error", rc, 1)
        check("crash among zero results: nothing recorded",
              "p p > mu+ mu-" in recorded, False)

        # Ctrl-C: MadGraph abandons the run and exits normally.
        rc, out, recorded = _run_driver(tmp, "p p > mu+ mu-", tmp / "stopped",
                                        FAKE_INTERRUPT_OP="chl3", **both)
        check("interrupted run: exit status 130", rc, 130)
        check("interrupted run: says so", "INTERRUPTED" in out, True)
        check("interrupted run: no further operator is tried",
              ">>> Running with clq3" in out, False)
        check("interrupted run: the SM baseline is not run",
              (tmp / "stopped_sm").exists(), False)
        check("interrupted run: nothing recorded",
              "p p > mu+ mu-" in recorded, False)

        # After all that, the same process scans normally.
        rc, out, recorded = _run_driver(tmp, "p p > mu+ mu-", tmp / "stopped", **both)
        check("scan after a failed one: succeeds", rc, 0)
        check("scan after a failed one: recorded",
              recorded.get("p p > mu+ mu-"), ["chl3", "clq3"])

    # The same interrupt, arriving through smeft_analysis.py as Ctrl-C does
    # at a terminal: every process in the group receives it.
    try:
        import smeft_analysis  # noqa: F401
    except Exception:
        print("  (skipped in part: needs numpy and matplotlib)")
        return
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        rc, out, tool, work = _run_analysis(
            tmp, "p p > mu+ mu-", FAKE_INTERRUPT_OP="clq3",
            FAKE_INTERRUPT_GROUP="1", **both)
        check("Ctrl-C through smeft_analysis.py: exit status 130", rc, 130)
        check("Ctrl-C through smeft_analysis.py: says so",
              "[INTERRUPTED]" in out, True)
        check("Ctrl-C through smeft_analysis.py: no traceback",
              "Traceback" in out, False)
        check("Ctrl-C through smeft_analysis.py: the massless scan is not started",
              "MASSLESS scan" in out, False)
        check("Ctrl-C through smeft_analysis.py: nothing recorded",
              sorted(p.name for p in tool.glob("process_dict*")), [])
        check("Ctrl-C through smeft_analysis.py: no summary or plots written",
              list(work.iterdir()), [])


def test_dictionary_is_read_from_beside_the_scripts() -> None:
    """
    The process dictionaries live beside the PRAXIS scripts.  A file of the
    same name in the directory PRAXIS is run from must be ignored: it once
    made the driver skip scans, and copy another dictionary's entries, when
    no dictionary existed beside the scripts yet.
    """
    decoy_text = "results = {'p p > mu+ mu-': ['cg'], 'p p > t t~': ['cw']}\n"
    both = {"FAKE_EVENTS": "1", "FAKE_SM": "1"}

    if _driver_available():
        with tempfile.TemporaryDirectory() as d:
            tmp = Path(d)
            elsewhere = tmp / "elsewhere"
            elsewhere.mkdir()
            (elsewhere / "process_dict.py").write_text(decoy_text)

            rc, out, recorded = _run_driver(tmp, "p p > mu+ mu-", tmp / "scan",
                                            cwd=elsewhere, **both)
            check("decoy dictionary: scan succeeds", rc, 0)
            check("decoy dictionary: the scan is not skipped",
                  "already in process_dict" in out, False)
            check("decoy dictionary: only this scan is recorded",
                  recorded, {"p p > mu+ mu-": ["chl3", "clq3"]})
            check("decoy dictionary: left as it was",
                  (elsewhere / "process_dict.py").read_text(), decoy_text)

            # The dictionary beside the driver does count.
            rc, out, recorded = _run_driver(tmp, "p p > mu+ mu-", tmp / "scan",
                                            cwd=elsewhere, **both)
            check("real dictionary: a scanned process is skipped",
                  "already in process_dict" in out, True)

            # An empty result is written as an empty list.
            rc, out, recorded = _run_driver(tmp, "g g > g g", tmp / "scan3",
                                            cwd=elsewhere, FAKE_SM="1")
            check("real dictionary: an empty result joins the others",
                  recorded, {"p p > mu+ mu-": ["chl3", "clq3"], "g g > g g": []})

            # One that cannot be read stops the scan before it starts.
            (tmp / "tool" / "process_dict.py").write_text("results = {'a b > c d': [\n")
            rc, out, recorded = _run_driver(tmp, "p p > e+ e-", tmp / "scan2", **both)
            check("unreadable dictionary: driver stops", rc != 0, True)
            check("unreadable dictionary: says which file",
                  "cannot read " + str(tmp / "tool" / "process_dict.py") in out, True)
            check("unreadable dictionary: stops before scanning",
                  (tmp / "scan2").exists(), False)

    try:
        import smeft_analysis as sa
    except Exception:
        print("  (skipped in part: needs numpy and matplotlib)")
        return
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        (tmp / "elsewhere").mkdir()
        (tmp / "scripts").mkdir()
        (tmp / "elsewhere" / "process_dict.py").write_text(decoy_text)
        sys.path.insert(0, str(tmp / "elsewhere"))
        try:
            check("analysis: a decoy on the search path is ignored",
                  sa.load_process_dict("process_dict", str(tmp / "scripts")), {})
        finally:
            sys.path.remove(str(tmp / "elsewhere"))
            sys.modules.pop("process_dict", None)
        check("analysis: the file beside the scripts is read",
              sa.load_process_dict("process_dict", str(tmp / "elsewhere")),
              {"p p > mu+ mu-": ["cg"], "p p > t t~": ["cw"]})


def test_process_has_one_spelling() -> None:
    """
    The process string is the dictionary key.  Extra spaces or capitals once
    made the same process a different key: a full rescan, and a duplicate row
    in the checkerboard.
    """
    try:
        import smeft_analysis as sa
    except Exception:
        print("  (skipped: needs numpy and matplotlib)")
        return

    cases = {
        "p p > mu+ mu-":                   "p p > mu+ mu-",
        "  p p >  mu+   mu- ":             "p p > mu+ mu-",
        "P P > MU+ MU-":                   "p p > mu+ mu-",
        "p p > Z H":                       "p p > z h",
        "e- p > e- J $ Z":                 "e- p > e- j $ z",
        "p p > 13 -13":                    "p p > 13 -13",
        # coupling orders are case-sensitive in MadGraph: kept, and closed up
        "p p > mu+ mu- QED<=2":            "p p > mu+ mu- QED<=2",
        "P P > MU+ MU-  QED <= 2  QCD=0":  "p p > mu+ mu- QED<=2 QCD=0",
        "p p > t t~ NPprop = 0":           "p p > t t~ NPprop=0",
        "p p > mu+ mu-  NP^2 == 1":        "p p > mu+ mu- NP^2==1",
    }
    for given, want in cases.items():
        check(f"spelling of {given!r}", sa.normalise_process(given), want)
        check(f"spelling of {want!r} is already final",
              sa.normalise_process(want), want)

    # End to end: an unusual spelling lands under the usual key.
    if not _driver_available():
        return
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        rc, out, tool, work = _run_analysis(tmp, "P P >  MU+ MU-",
                                            FAKE_EVENTS="1", FAKE_SM="1")
        check("unusual spelling: scan and analysis succeed", rc, 0)
        for name in ("process_dict.py", "process_dict_massless.py"):
            check(f"unusual spelling: key in {name}",
                  _read_dict(tool / name), {"p p > mu+ mu-": ["chl3", "clq3"]})
        check("unusual spelling: summary under the usual name",
              (work / "smeft_summary_p_p_mu+_mu-.md").exists(), True)


def test_reanalysis_needs_something_to_analyse() -> None:
    """
    Re-analysing where there is no MadGraph output must not replace an
    existing summary with an empty one.
    """
    try:
        import smeft_analysis  # noqa: F401
    except Exception:
        print("  (skipped: needs numpy and matplotlib)")
        return

    here = Path(__file__).parent
    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        (tmp / "tool").mkdir()
        (tmp / "work").mkdir()
        for name in ("smeft_analysis.py", "operators.txt"):
            shutil.copy(str(here / name), str(tmp / "tool"))
        summary = tmp / "work" / "smeft_summary_p_p_mu+_mu-.md"
        summary.write_text("a good summary\n")

        proc = subprocess.run(
            [sys.executable, str(tmp / "tool" / "smeft_analysis.py"),
             "--process", "p p > mu+ mu-", "--skip-runs",
             "--output-base", str(tmp / "nowhere")],
            cwd=str(tmp / "work"), stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT, universal_newlines=True,
            env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"),
        )
        check("nothing to analyse: stops with an error", proc.returncode != 0, True)
        check("nothing to analyse: says so",
              "No MadGraph results" in proc.stdout, True)
        check("nothing to analyse: existing summary untouched",
              summary.read_text(), "a good summary\n")
        check("nothing to analyse: no new summary written",
              sorted(p.name for p in (tmp / "work").iterdir()), [summary.name])


def test_analysis_helpers() -> None:
    """Small pieces of smeft_analysis.py that guard against mislabelled output."""
    try:
        import matplotlib
        import smeft_analysis as sa
    except Exception:
        print("  (skipped: needs numpy and matplotlib)")
        return

    # PRAXIS sets the NP order itself; a process string may not.
    for bad in ("p p > w+ w- NP^2==2", "p p > t t~ NP=1", "p p > t t~ NP<=1",
                "p p > t t~ np^2==0"):
        check(f"NP order rejected in {bad!r}", bool(sa._NP_ORDER.search(bad)), True)
    for fine in ("p p > mu+ mu-", "p p > mu+ mu- QED<=2", "p p > t t~ NPprop=0",
                 "p p > z h NPshifts<=1"):
        check(f"no NP order in {fine!r}", bool(sa._NP_ORDER.search(fine)), False)

    # The probe value recorded in a summary comes from MadGraph's own banner.
    with tempfile.TemporaryDirectory() as d:
        out = Path(d)
        run = out / "Events" / "run_02"
        run.mkdir(parents=True)
        (out / "scan_manifest.tsv").write_text(
            "operator\trun_name\thas_lhe\nchl3\t-\tfalse\nclq3\trun_02\ttrue\n")
        (run / "run_02_tag_1_banner.txt").write_text(
            "BLOCK SMEFT # \n      22 0.000000e+00 # chl3\n"
            "      36 2.500000e+00 # clq3\n")
        check("probe value read from the banner", sa.parse_wc_value(str(out)), 2.5)
        check("no banner, no probe value",
              sa.parse_wc_value(str(out / "absent")), None)

    # Inset axis: a few decade ticks, mirrored, however wide the range.
    ticks = sa._signed_log_ticks([-3.5e-4, 6.6e-5, -9.8e-14])
    check("inset ticks are mirrored", ticks, [-t for t in ticks[::-1]])
    check("inset ticks are few", len(ticks) <= 6, True)
    check("inset ticks reach the largest value", ticks[-1], 1e-3)
    check("inset ticks for no data", sa._signed_log_ticks([0.0]), [])

    # Without LaTeX the plots are still drawn, by matplotlib's own text engine.
    with tempfile.TemporaryDirectory() as d, matplotlib.rc_context():
        real_probe, said = sa._latex_usable, io.StringIO()
        sa._latex_usable = lambda: False
        try:
            with contextlib.redirect_stdout(said):
                sa.configure_text_rendering()
                check("fallback: LaTeX switched off",
                      matplotlib.rcParams["text.usetex"], False)
                check("fallback: plain percent sign", sa._pct(), "%")

                # Every label must be in a form that engine can typeset.
                from matplotlib.mathtext import MathTextParser
                parser, unreadable = MathTextParser("agg"), []
                labels = [sa.op_label(op) for op in sa.CODE_TO_LATEX]
                labels += [sa.process_key_to_latex(p) for p in
                           list(sa._KNOWN_PROC_LATEX) + ["p p > ta+ vt", "g g > g g"]]
                for label in labels:
                    try:
                        parser.parse(label)
                    except Exception:
                        unreadable.append(label)
                check("fallback: every label can be typeset", unreadable, [])

                base = str(Path(d) / "pulls")
                sa.plot_pulls("p p > mu+ mu-",
                              {"chl3": -92.0, "clq3": 4.4, "chbox": -2.3e-3,
                               "cledqre": -6.4e-11}, 655.0, base, label="massive")
                board = str(Path(d) / "board")
                sa.plot_checkerboard({"p p > mu+ mu-": ["chl3", "chbox"]},
                                     {"p p > mu+ mu-": ["chl3"]}, board)
        finally:
            sa._latex_usable = real_probe
        check("fallback: the user is told", "built-in text" in said.getvalue(), True)
        check("fallback: plots written",
              [Path(b + ext).exists() for b in (base, board)
               for ext in (".pdf", ".png")], [True] * 4)


def test_output_of_another_process_is_refused() -> None:
    """
    The directories under --output-base are reused by every scan.  Output
    left there by a different process must be recognised, not read.
    """
    try:
        import smeft_analysis
    except Exception:
        print("  (skipped: needs numpy and matplotlib)")
        return

    with tempfile.TemporaryDirectory() as d:
        out = Path(d) / "test_massive"
        (out / "Cards").mkdir(parents=True)
        (out / "Cards" / "proc_card_mg5.dat").write_text(
            "import model sm\nimport model smeft\n"
            "generate p p > e+ e- NP^2==1\noutput somewhere\n"
        )
        check("process read from MadGraph's record",
              smeft_analysis.recorded_process(str(out)), "p p > e+ e- NP^2==1")
        check("another process's output is reported",
              smeft_analysis.find_foreign_output(
                  {str(out): "p p > mu+ mu- NP^2==1"}),
              [(str(out), "p p > e+ e- NP^2==1")])
        check("spacing and case do not matter",
              smeft_analysis.find_foreign_output(
                  {str(out): "P P >  e+ e-   NP^2==1"}), [])
        check("a missing directory is not reported",
              smeft_analysis.find_foreign_output(
                  {str(Path(d) / "absent"): "p p > mu+ mu- NP^2==1"}), [])


_TINY_LHE = """<LesHouchesEvents version="3.0">
<init>
2212 2212 6.5e+03 6.5e+03 0 0 0 0 -4 1
1.0e+00 1.0e-02 1.0e+00 1
</init>
<event>
 4 1 +2.5e+00 9.1e+01 7.5e-03 1.2e-01
 2 -1 0 0 501 0 0.0 0.0 50.0 50.0 0.0 0.0 1.0
 -2 -1 0 0 0 501 0.0 0.0 -50.0 50.0 0.0 0.0 -1.0
 13 1 1 2 0 0 30.0 0.0 40.0 50.0 0.0 0.0 1.0
 -13 1 1 2 0 0 -30.0 0.0 -40.0 50.0 0.0 0.0 -1.0
</event>
<event>
 4 1 -2.5e+00 9.1e+01 7.5e-03 1.2e-01
 2 -1 0 0 501 0 0.0 0.0 50.0 50.0 0.0 0.0 1.0
 -2 -1 0 0 0 501 0.0 0.0 -50.0 50.0 0.0 0.0 -1.0
 13 1 1 2 0 0 0.0 30.0 40.0 50.0 0.0 0.0 1.0
 -13 1 1 2 0 0 0.0 -30.0 -40.0 50.0 0.0 0.0 -1.0
</event>
</LesHouchesEvents>
"""


def test_lhe2csv_keeps_event_weights() -> None:
    """
    Interference samples contain events of both signs.  The converter must
    write each event's weight, row-aligned with the feature CSV.
    """
    try:
        import numpy as np
        import lhe2csv
    except Exception:
        print("  (skipped: needs numpy and pylhe)")
        return

    with tempfile.TemporaryDirectory() as d:
        tmp = Path(d)
        (tmp / "events.lhe").write_text(_TINY_LHE)
        said = io.StringIO()
        with contextlib.redirect_stdout(said):
            n = lhe2csv.lhe_to_csv(tmp / "events.lhe", tmp / "events.csv",
                                   max_particles=2,
                                   weights_path=tmp / "events_weights.csv")
        check("events converted", n, 2)
        check("feature CSV shape",
              np.loadtxt(str(tmp / "events.csv"), delimiter=",").shape, (2, 8))
        check("weights kept, with their signs, in row order",
              np.loadtxt(str(tmp / "events_weights.csv")).tolist(), [2.5, -2.5])
        check("negative weights are pointed out",
              "negative weight" in said.getvalue(), True)

        # A file without MadGraph's header line: the <init> block is used.
        check("cross section read from the init block",
              lhe2csv.get_cross_section(tmp / "events.lhe"), 1.0)

        # From the command line, the exit status says whether it worked.
        def convert(*args: str):
            return subprocess.run(
                [sys.executable, str(Path(lhe2csv.__file__)), *args],
                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                universal_newlines=True,
                env=dict(os.environ, PYTHONDONTWRITEBYTECODE="1"))

        run = tmp / "Events" / "run_01"
        run.mkdir(parents=True)
        (run / "unweighted_events.lhe").write_text(_TINY_LHE)
        done = convert(str(tmp / "Events"))
        check("command line: a conversion succeeds", done.returncode, 0)
        check("command line: files written",
              sorted(p.name for p in run.iterdir()),
              ["cross_section.txt", "unweighted_events.csv",
               "unweighted_events.lhe", "unweighted_events_weights.csv"])

        (tmp / "Events" / "run_02").mkdir()
        (tmp / "Events" / "run_02" / "unweighted_events.lhe").write_text("not LHE\n")
        done = convert(str(tmp / "Events"))
        check("command line: an unreadable file is an error",
              done.returncode != 0, True)
        check("command line: ... and is counted", "1 of 2 LHE file" in done.stdout, True)

        (tmp / "nothing").mkdir()
        done = convert(str(tmp / "nothing"))
        check("command line: nothing to convert is an error",
              done.returncode != 0, True)


# ---------------------------------------------------------------------------
# 9. Real-data regression — archived scans must stay clean
# ---------------------------------------------------------------------------

def test_archived_scans_clean() -> None:
    """
    A process dictionary from scans known to be good must stay free of
    selection-rule violations.  If this starts failing, either the operator
    tables changed or the archived dictionary was edited.

    No such archive ships with PRAXIS.  To run the check, set the environment
    variable PRAXIS_ARCHIVED_DICT to the path of a process dictionary.
    """
    path = os.environ.get("PRAXIS_ARCHIVED_DICT")
    if not path:
        print("  (skipped: PRAXIS_ARCHIVED_DICT is not set)")
        return
    archived = Path(path)
    if not archived.exists():
        _failures.append(f"PRAXIS_ARCHIVED_DICT points to a missing file: {path}")
        return

    ns: dict = {}
    exec(archived.read_text(), ns)  # noqa: S102
    results = ns.get("results", {})
    if not results:
        _failures.append(f"no 'results' dictionary in {path}")

    for process, entry in results.items():
        ops = entry.get("operators", []) if isinstance(entry, dict) else entry
        for op in ops:
            verdict, reason = predict(op.lower(), process)
            if verdict == FORBIDDEN:
                _failures.append(
                    f"archived scan regression: {op} reported for "
                    f"{process!r} but {reason}"
                )


# ---------------------------------------------------------------------------

def main() -> None:
    tests = [
        ("process parsing",                 test_process_parsing),
        ("four-fermion selection rules",    test_selection_rules),
        ("input-scheme ops always allowed", test_input_scheme_ops_always_allowed),
        ("non-4F ops unconstrained",        test_non_four_fermion_unconstrained),
        ("table integrity",                 test_table_integrity),
        ("negative control",                test_negative_control),
        ("completeness: empty scan",        test_completeness_empty_scan),
        ("completeness: G_F sentinels",     test_completeness_missing_gf_sentinels),
        ("completeness: healthy is quiet",  test_completeness_healthy_scan_is_quiet),
        ("massless subset invariant",       test_massless_subset_invariant),
        ("operator list single-sourced",    test_operator_file_is_single_source),
        ("manifest replaces positional map", test_manifest_replaces_positional_mapping),
        ("Lambda reaches MadGraph",         test_lambda_reaches_madgraph),
        ("driver deletes only MG5 output",  test_driver_deletes_only_madgraph_output),
        ("empty scan vs failed scan",       test_empty_scan_is_not_mistaken_for_a_result),
        ("missing process folder explained", test_driver_explains_a_missing_process_folder),
        ("failed run is not a zero result", test_failed_run_is_not_a_zero_result),
        ("dictionary read from beside scripts", test_dictionary_is_read_from_beside_the_scripts),
        ("process has one spelling",        test_process_has_one_spelling),
        ("re-analysis needs output",        test_reanalysis_needs_something_to_analyse),
        ("analysis helpers",                test_analysis_helpers),
        ("other process's output refused",  test_output_of_another_process_is_refused),
        ("lhe2csv keeps event weights",     test_lhe2csv_keeps_event_weights),
        ("archived scans clean",            test_archived_scans_clean),
    ]

    print("=" * 64)
    print("  test_validate_scan.py")
    print("=" * 64)

    for name, fn in tests:
        before = len(_failures)
        fn()
        status = "ok" if len(_failures) == before else "FAIL"
        print(f"  [{status:>4s}]  {name}")

    print("=" * 64)
    if _failures:
        print(f"\n{len(_failures)} failure(s):\n")
        for f in _failures:
            print(f"  - {f}\n")
        sys.exit(1)
    print("  All checks passed.")


if __name__ == "__main__":
    main()
