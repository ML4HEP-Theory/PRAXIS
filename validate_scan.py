#!/usr/bin/env python3
"""
validate_scan.py — Independent physics cross-check of SMEFT scan results.

Purpose
-------
The scan driver (smeft_test_wcs_auto_wpydict_wmassless.sh) decides that an
operator "contributes" to a process if MadGraph wrote an LHE file for that
operator's run.  That is a purely operational signal: it says MG5 produced
events, not that a contribution is physically expected.

This module provides an *independent* check, derived from operator field
content and the model's input-parameter scheme rather than from MG5 output.
It answers, for each (process, operator) pair: is a tree-level contribution
FORBIDDEN, ALLOWED, or UNCONSTRAINED by selection rules?  Disagreements
between that prediction and the scan's report are then flagged.

Two mechanisms let an operator contribute
-----------------------------------------
1. DIRECT — the operator's own vertex attaches to the external legs.
   For four-fermion operators this is sharply constrained: all four fermion
   fields must connect to external fermion legs at tree level, so the
   operator's (quark, lepton) field content must be placeable on the
   process's external fermions.

2. INPUT-PARAMETER SHIFT — the operator enters the extraction of an SM
   input parameter, rescaling couplings in *every* electroweak process even
   with no direct vertex.  In SMEFTsim's {m_W, m_Z, G_F} (MwScheme) these
   are, read directly from the model's parameters.py:

       dGf  = ((2*cHl3 - cll1) * vevhat^2) / LambdaSMEFT^2
       dMZ2 = ((cHDD/2 + 2*cHWB*cth*sth) * vevhat^2) / LambdaSMEFT^2
       dkH  = ((cHbox - cHDD/4) * vevhat^2) / LambdaSMEFT^2
       dMH2 = 2*dkH - (3*cH*vevhat^2)/(2*lam*LambdaSMEFT^2)

   dGf in turn feeds vevT, dgw, dg1, the Yukawa shifts and the Higgs width,
   so cll1 and cHl3 in particular touch essentially everything.

   This is why, e.g., cll1 — a purely leptonic four-lepton operator —
   legitimately returns a non-zero cross section for a quark-initiated
   process such as p p > t t~.  It is not a spurious result and not a bug:
   it shifts G_F, which is an input, which rescales the couplings of every
   EW process.

Usage
-----
    # Validate the massive dictionary
    python validate_scan.py --dict-file process_dict.py

    # Validate both, as produced by smeft_analysis.py
    python validate_scan.py --dict-file process_dict.py \\
                            --dict-file process_dict_massless.py

    # Just print the prediction table for one process, no dictionary needed
    python validate_scan.py --explain "p p > mu+ mu-"

Exit status is non-zero if any FORBIDDEN operator was reported as
contributing, so this can be used as a regression gate.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path


# ---------------------------------------------------------------------------
# Operator field content
# ---------------------------------------------------------------------------
# For each operator: the number of quark-type fermion fields (Q, u, d) and
# lepton-type fermion fields (L, e) appearing in the operator, plus a coarse
# class label.  Warsaw basis, following Grzadkowski et al., JHEP 10 (2010) 085.
#
# Only the four-fermion classes give sharp tree-level selection rules; the
# other classes are recorded for completeness and reporting but are treated
# as UNCONSTRAINED (they act through propagator and coupling modifications
# that are not excluded by simple leg counting).

# class -> (n_quark_fields, n_lepton_fields)
_FF_CONTENT = {
    "LLLL": (0, 4),
    "QQQQ": (4, 0),
    "LLQQ": (2, 2),
}

OPERATOR_CLASS: dict[str, str] = {
    # ── Bosonic (X^3, H^6, H^4D^2, X^2H^2) ────────────────────────────────
    "cg": "bosonic",     "cw": "bosonic",     "ch": "bosonic",
    "chbox": "bosonic",  "chdd": "bosonic",   "chg": "bosonic",
    "chw": "bosonic",    "chb": "bosonic",    "chwb": "bosonic",

    # ── Yukawa-type (psi^2 H^3) ───────────────────────────────────────────
    "cehre": "yukawa",   "cuhre": "yukawa",   "cdhre": "yukawa",

    # ── Dipole (psi^2 X H) ────────────────────────────────────────────────
    "cewre": "dipole",   "cebre": "dipole",
    "cugre": "dipole",   "cuwre": "dipole",   "cubre": "dipole",
    "cdgre": "dipole",   "cdwre": "dipole",   "cdbre": "dipole",

    # ── Higgs-current (psi^2 H^2 D) ───────────────────────────────────────
    "chl1": "current",   "chl3": "current",   "che": "current",
    "chq1": "current",   "chq3": "current",   "chu": "current",
    "chd": "current",    "chudre": "current",

    # ── Four-fermion: four leptons ────────────────────────────────────────
    "cll": "LLLL",       "cll1": "LLLL",
    "cee": "LLLL",       "cle": "LLLL",

    # ── Four-fermion: four quarks ─────────────────────────────────────────
    "cqq1": "QQQQ",      "cqq11": "QQQQ",     "cqq3": "QQQQ",
    "cqq31": "QQQQ",     "cuu": "QQQQ",       "cuu1": "QQQQ",
    "cdd": "QQQQ",       "cdd1": "QQQQ",      "cud1": "QQQQ",
    "cud8": "QQQQ",      "cqu1": "QQQQ",      "cqu8": "QQQQ",
    "cqd1": "QQQQ",      "cqd8": "QQQQ",
    "cquqd1re": "QQQQ",  "cquqd11re": "QQQQ",
    "cquqd8re": "QQQQ",  "cquqd81re": "QQQQ",

    # ── Four-fermion: two leptons + two quarks ────────────────────────────
    "clq1": "LLQQ",      "clq3": "LLQQ",
    "ceu": "LLQQ",       "ced": "LLQQ",
    "clu": "LLQQ",       "cld": "LLQQ",       "cqe": "LLQQ",
    "cledqre": "LLQQ",
    "clequ1re": "LLQQ",  "clequ3re": "LLQQ",
}

# Operators entering the {m_W, m_Z, G_F} input-parameter extraction.
# Verified against models/smeft/parameters.py (dGf, dMZ2, dkH, dMH2).
# These contribute to essentially any electroweak process regardless of
# whether their own vertex can attach to the external legs.
INPUT_SCHEME_OPS: dict[str, str] = {
    "cll1":  "dGf  (G_F from muon decay)",
    "chl3":  "dGf  (G_F from muon decay)",
    "chdd":  "dMZ2 (Z mass / weak mixing), dkH",
    "chwb":  "dMZ2 (Z mass / weak mixing)",
    "chbox": "dkH  (Higgs kinetic normalisation), dMH2",
    "ch":    "dMH2 (Higgs mass)",
}


# ---------------------------------------------------------------------------
# Process parsing
# ---------------------------------------------------------------------------

# MG5 multiparticle labels, expanded to what they can stand for.
_QUARK_LIKE = {
    "u", "c", "d", "s", "b", "t",
    "u~", "c~", "d~", "s~", "b~", "t~",
}
_GLUON_LIKE = {"g"}
_CHARGED_LEPTONS = {"e-", "e+", "mu-", "mu+", "ta-", "ta+"}
_NEUTRINOS = {
    "ve", "vm", "vt", "ve~", "vm~", "vt~", "vl", "vl~",
}
# p and j are {g, u, c, d, s, u~, c~, d~, s~}: either a quark or a gluon leg.
_HADRONIC_MULTI = {"p", "j"}
_LEPTON_MULTI = {"l+", "l-"}


def parse_process(process: str) -> dict:
    """
    Parse an MG5 process string into external-leg counts.

    Returns a dict with the *maximum* number of quark-type and lepton-type
    external fermion legs the process can have.  Multiparticle labels like
    'p'/'j' can be either a quark or a gluon, so they contribute to the
    quark maximum but are not required to be quarks.

    Particle names are matched without regard to case, as MadGraph does.
    """
    if ">" in process:
        lhs, rhs = process.split(">", 1)
    else:
        lhs, rhs = process, ""

    tokens = lhs.split() + rhs.split()

    max_quarks = 0
    max_leptons = 0
    has_gluon_option = False
    unknown: list[str] = []

    for tok in tokens:
        t = tok.strip().lower()
        if not t:
            continue
        if t in _HADRONIC_MULTI:
            max_quarks += 1          # can be a quark leg
            has_gluon_option = True  # ...or a gluon leg
        elif t in _QUARK_LIKE:
            max_quarks += 1
        elif t in _GLUON_LIKE:
            has_gluon_option = True
        elif t in _CHARGED_LEPTONS or t in _NEUTRINOS or t in _LEPTON_MULTI:
            max_leptons += 1
        elif t in {"a", "z", "w+", "w-", "h"}:
            pass                     # bosonic external leg
        else:
            unknown.append(t)

    return {
        "max_quark_legs":  max_quarks,
        "max_lepton_legs": max_leptons,
        "has_gluon_option": has_gluon_option,
        "unknown_tokens":  unknown,
    }


# ---------------------------------------------------------------------------
# Prediction
# ---------------------------------------------------------------------------

ALLOWED       = "ALLOWED"
FORBIDDEN     = "FORBIDDEN"
UNCONSTRAINED = "UNCONSTRAINED"

# Operators that shift G_F, which normalises every electroweak amplitude.
# Empirically present in 9/9 of the processes scanned to date, which makes
# their *absence* a reliable signal that a scan silently produced nothing.
# (chdd/chwb/chbox also shift inputs but appear in only 4/9 — they can
# legitimately vanish, e.g. in charged-current processes — so they are not
# used as sentinels.)
GF_SENTINELS = ("cll1", "chl3")


def predict(operator: str, process: str) -> tuple[str, str]:
    """
    Predict whether *operator* can contribute to *process* at tree level.

    Returns (verdict, reason).  Only four-fermion operators that are not
    input-scheme operators can be declared FORBIDDEN; everything else is
    ALLOWED or UNCONSTRAINED, since propagator- and coupling-level effects
    are not excluded by leg counting alone.
    """
    op = operator.lower()

    if op in INPUT_SCHEME_OPS:
        return ALLOWED, f"input-parameter shift via {INPUT_SCHEME_OPS[op]}"

    cls = OPERATOR_CLASS.get(op)
    if cls is None:
        return UNCONSTRAINED, "operator not in field-content table"

    if cls not in _FF_CONTENT:
        return UNCONSTRAINED, f"{cls} operator; acts via propagator/coupling shifts"

    n_q, n_l = _FF_CONTENT[cls]
    legs = parse_process(process)

    if n_q > legs["max_quark_legs"]:
        return (
            FORBIDDEN,
            f"{cls} needs {n_q} quark legs, process offers at most "
            f"{legs['max_quark_legs']}",
        )
    if n_l > legs["max_lepton_legs"]:
        return (
            FORBIDDEN,
            f"{cls} needs {n_l} lepton legs, process offers at most "
            f"{legs['max_lepton_legs']}",
        )

    return ALLOWED, f"{cls} field content fits the external legs"


# ---------------------------------------------------------------------------
# Dictionary loading and validation
# ---------------------------------------------------------------------------

def load_results(dict_file: Path) -> dict:
    """Load the `results` dict from a process-dictionary Python file."""
    if not dict_file.exists():
        sys.exit(f"[ERROR] Dictionary file not found: {dict_file}")
    ns: dict = {}
    try:
        exec(dict_file.read_text(), ns)  # noqa: S102 (controlled, local file)
    except Exception as exc:
        sys.exit(f"[ERROR] Could not parse {dict_file}: {exc}")
    return ns.get("results", {})


def operators_of(entry) -> list[str]:
    """Handle both the plain-list format and the older metadata-dict format."""
    if isinstance(entry, dict):
        return list(entry.get("operators", []))
    if isinstance(entry, (list, tuple)):
        return list(entry)
    return []


def completeness_findings(process: str, reported: set) -> list[tuple[str, str]]:
    """
    Look for signs that a scan silently produced *too little* — the failure
    mode the selection-rule check cannot see, because an empty result
    violates no selection rule.

    Returns a list of (severity, message) with severity in {"ERROR", "WARN"}.
    """
    findings: list[tuple[str, str]] = []

    if not reported:
        findings.append((
            "ERROR",
            "no operators contribute at all — almost certainly a failed scan "
            "(MG5 not launching, wrong model, or the launch card never advanced) "
            "rather than real physics",
        ))
        return findings  # everything below would be noise

    missing_gf = [op for op in GF_SENTINELS if op not in reported]
    if missing_gf:
        findings.append((
            "WARN",
            f"G_F-shift operator(s) {', '.join(missing_gf)} absent. These "
            "normalise every electroweak amplitude and were present in every "
            "process scanned so far; absence suggests an incomplete scan "
            "(expected only for a process with no electroweak content)",
        ))

    if len(reported) < 5:
        findings.append((
            "WARN",
            f"only {len(reported)} contributing operator(s) — implausibly few "
            "for a typical collider process; check the run log for MG5 errors",
        ))

    return findings


def check_massless_subset(massive: dict, massless: dict) -> list[str]:
    """
    Setting light fermion masses and Yukawas to zero can only *remove*
    contributions (chirality-flip and Yukawa-proportional terms switch off),
    never add them.  So the massless operator set should be a subset of the
    massive one for the same process.  A violation means one of the two scans
    is unreliable.
    """
    problems: list[str] = []
    for process, ml_entry in sorted(massless.items()):
        if process not in massive:
            problems.append(f"{process!r}: present in massless dict but not massive")
            continue
        ml = {o.lower() for o in operators_of(ml_entry)}
        mv = {o.lower() for o in operators_of(massive[process])}
        extra = sorted(ml - mv)
        if extra:
            problems.append(
                f"{process!r}: {', '.join(extra)} contribute in the massless "
                "scan but not the massive one — massless should be a subset"
            )
    return problems


def validate_dict(dict_file: Path, verbose: bool = False) -> tuple[int, int]:
    """
    Validate one process dictionary.

    Returns (hard_violations, warnings): hard violations are operators
    reported as contributing that selection rules forbid, plus completeness
    ERRORs; warnings are softer completeness findings.
    """
    results = load_results(dict_file)
    if not results:
        print(f"  (no processes in {dict_file.name})")
        return 0, 0

    total_violations = 0
    total_warnings = 0

    for process, entry in sorted(results.items()):
        reported = {op.lower() for op in operators_of(entry)}
        legs = parse_process(process)

        violations: list[tuple[str, str]] = []
        missing_allowed: list[str] = []

        for op in OPERATOR_CLASS:
            verdict, reason = predict(op, process)
            is_reported = op in reported

            if verdict == FORBIDDEN and is_reported:
                violations.append((op, reason))
            elif verdict == ALLOWED and not is_reported and op in INPUT_SCHEME_OPS:
                # Input-scheme operators are expected in essentially any EW
                # process; absence is worth noting but is not a hard error
                # (it can be a genuinely vanishing or numerically tiny shift).
                missing_allowed.append(op)

        completeness = completeness_findings(process, reported)
        errors = [m for sev, m in completeness if sev == "ERROR"]
        warns  = [m for sev, m in completeness if sev == "WARN"]

        if violations or errors:
            status = "FAIL"
        elif warns:
            status = "warn"
        else:
            status = "ok"

        print(f"\n  [{status}] {process}")
        print(f"        external legs: up to {legs['max_quark_legs']} quark, "
              f"{legs['max_lepton_legs']} lepton"
              + ("  (+gluon option)" if legs["has_gluon_option"] else ""))
        print(f"        reported contributing: {len(reported)}")

        if legs["unknown_tokens"]:
            print(f"        NOTE: unrecognised tokens {legs['unknown_tokens']} "
                  "— leg counts may be wrong, treat verdicts with care")

        for op, reason in violations:
            print(f"        VIOLATION  {op:<12s} reported, but {reason}")
        for msg in errors:
            print(f"        INCOMPLETE  {msg}")
        for msg in warns:
            print(f"        WARNING     {msg}")
        if missing_allowed and verbose:
            print(f"        note: input-scheme operators not reported: "
                  f"{', '.join(sorted(missing_allowed))}")

        total_violations += len(violations) + len(errors)
        total_warnings   += len(warns)

    return total_violations, total_warnings


def explain(process: str) -> None:
    """Print the full per-operator prediction table for one process."""
    legs = parse_process(process)
    print(f"\nProcess: {process}")
    print(f"  external legs: up to {legs['max_quark_legs']} quark, "
          f"{legs['max_lepton_legs']} lepton"
          + ("  (+gluon option)" if legs["has_gluon_option"] else ""))
    if legs["unknown_tokens"]:
        print(f"  NOTE: unrecognised tokens {legs['unknown_tokens']}")
    print()

    buckets: dict[str, list[tuple[str, str]]] = {
        ALLOWED: [], FORBIDDEN: [], UNCONSTRAINED: [],
    }
    for op in OPERATOR_CLASS:
        verdict, reason = predict(op, process)
        buckets[verdict].append((op, reason))

    for verdict in (FORBIDDEN, ALLOWED, UNCONSTRAINED):
        ops = buckets[verdict]
        print(f"  {verdict}  ({len(ops)})")
        for op, reason in sorted(ops):
            print(f"    {op:<12s}  {reason}")
        print()


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main() -> None:
    p = argparse.ArgumentParser(
        description="Independent physics validation of SMEFT scan results.",
    )
    p.add_argument("--dict-file", action="append", type=Path, default=None,
                   help="Process dictionary to validate (repeatable).")
    p.add_argument("--explain", metavar="PROCESS", default=None,
                   help="Print the prediction table for one process and exit.")
    p.add_argument("--verbose", action="store_true",
                   help="Also report input-scheme operators that were not flagged.")
    p.add_argument("--compare-massless", nargs=2, metavar=("MASSIVE", "MASSLESS"),
                   type=Path, default=None,
                   help="Check that each massless operator set is a subset of "
                        "its massive counterpart.")
    p.add_argument("--strict", action="store_true",
                   help="Treat completeness warnings as failures too.")
    args = p.parse_args()

    if args.explain:
        explain(args.explain)
        return

    dict_files = args.dict_file or [Path("process_dict.py")]

    print("=" * 68)
    print("  validate_scan.py — selection-rule and completeness check")
    print("=" * 68)

    total_v = total_w = 0
    for df in dict_files:
        print(f"\n{df}")
        print("-" * 68)
        v, w = validate_dict(df.expanduser().resolve(), verbose=args.verbose)
        total_v += v
        total_w += w

    if args.compare_massless:
        mv_path, ml_path = (p_.expanduser().resolve() for p_ in args.compare_massless)
        print(f"\nmassive/massless consistency")
        print("-" * 68)
        problems = check_massless_subset(load_results(mv_path), load_results(ml_path))
        if problems:
            for msg in problems:
                print(f"  WARNING  {msg}")
            total_w += len(problems)
        else:
            print("  ok — every massless operator set is a subset of its massive one")

    print("\n" + "=" * 68)
    if total_v:
        print(f"  {total_v} failure(s): an operator was reported despite being")
        print("  forbidden by tree-level selection rules, and/or a scan produced")
        print("  no results at all. Investigate before trusting these entries.")
    if total_w:
        print(f"  {total_w} warning(s): results look incomplete — see above.")
    if not total_v and not total_w:
        print("  No violations and no completeness warnings.")
    print("=" * 68)

    if total_v or (total_w and args.strict):
        sys.exit(1)


if __name__ == "__main__":
    main()
