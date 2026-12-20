#!/usr/bin/env python3
"""
lhe2csv.py — Convert MadGraph5 LHE event files to CSV feature matrices.

Walks a directory tree produced by MG5 (Events/run_*/unweighted_events.lhe.gz),
extracts final-state particle kinematics from each event, and writes one CSV
per run together with a cross-section record.

Feature encoding
----------------
For each event, the N highest-pT final-state particles are selected (N = --max-particles,
default 4).  Their four-momenta (E, px, py, pz) are laid out in a flat row:

    [ E_1, px_1, py_1, pz_1,  E_2, px_2, py_2, pz_2,  …  (zero-padded if < N particles) ]

giving 4N features per event.

Event weights
-------------
Each event's weight is written, one per row and in the same order, to
<name>_weights.csv beside the feature CSV.  The rows of the feature CSV are
NOT equally weighted in general: a sample generated at NP^2==1 (SM-EFT
interference, as every PRAXIS operator run is) contains events of both signs,
and that sign is essential to any distribution built from the events.
Weights are in pb as MadGraph wrote them; with its default normalisation
their mean over the sample estimates the cross section.

The total cross section is also stored as plain text (cross_section.txt)
alongside each CSV.

Usage
-----
  # Convert all runs under Events/
  python lhe2csv.py /path/to/mg5_output/Events

  # Limit to 6 final-state particles, write CSVs into a separate directory
  python lhe2csv.py /path/to/mg5_output/Events --max-particles 6 --output-dir /path/to/csvs

  # Process a single LHE file
  python lhe2csv.py /path/to/run_01/unweighted_events.lhe.gz --single-file
"""

from __future__ import annotations

import argparse
import gzip
import re
import sys
import textwrap
from pathlib import Path

import numpy as np
import pylhe


# ---------------------------------------------------------------------------
# Reading LHE files with whichever pylhe is installed
#
# pylhe 1.0 introduced LHEFile.fromfile() and deprecated the module-level
# read_lhe*() functions; pylhe 2.0 removed them.  Using the one this
# installation provides keeps every pylhe release from 0.7 on working.
# ---------------------------------------------------------------------------

def _open_lhe(lhe_path: str | Path):
    """Return pylhe's LHEFile for lhe_path, or None with a pylhe older than 1.0."""
    fromfile = getattr(getattr(pylhe, "LHEFile", None), "fromfile", None)
    if fromfile is None:
        return None
    return fromfile(str(lhe_path), with_attributes=False)


def _read_events(lhe_path: str | Path):
    """Iterate over the events of an LHE file (.lhe or .lhe.gz)."""
    lhe_file = _open_lhe(lhe_path)
    if lhe_file is not None:
        return lhe_file.events
    return pylhe.read_lhe(str(lhe_path))


# ---------------------------------------------------------------------------
# Cross-section extraction
# ---------------------------------------------------------------------------

def _xsec_from_lhe_header(lhe_path: str | Path) -> float | None:
    """
    Parse the cross section from the LHE init block header.
    Looks for the line:  #  Integrated weight (pb) :  <value>
    Stops reading at the first <event> tag to avoid scanning the full file.
    """
    lhe_path = str(lhe_path)
    opener   = gzip.open if lhe_path.endswith(".gz") else open
    try:
        with opener(lhe_path, "rt", errors="replace") as fh:
            for line in fh:
                if "Integrated weight (pb)" in line:
                    tokens = line.strip().split()
                    if tokens:
                        try:
                            return float(tokens[-1])
                        except ValueError:
                            continue
                if "<event>" in line:
                    break
    except OSError as exc:
        print(f"  [WARNING] Could not open {lhe_path} for header parsing: {exc}")
    return None


def _xsec_from_pylhe(lhe_path: str | Path) -> float | None:
    """
    Read the cross section from the LHE <init> block: the sum of XSECUP over
    the processes listed there.  Used for files that lack MadGraph's
    "Integrated weight" header line.  Returns None if it cannot be read.
    """
    try:
        lhe_file = _open_lhe(lhe_path)
        if lhe_file is not None:
            values = [proc.xSection for proc in lhe_file.init.procInfo]
        else:
            init = pylhe.read_lhe_init(str(lhe_path))
            values = [proc["xSection"] for proc in init["procInfo"]]
        return float(sum(values)) if values else None
    except Exception:
        return None


def get_cross_section(lhe_path: str | Path) -> float | None:
    """
    Return the cross section (pb) for *lhe_path*, trying multiple strategies.
    Returns None if the value cannot be determined.
    """
    xsec = _xsec_from_lhe_header(lhe_path)
    if xsec is None:
        xsec = _xsec_from_pylhe(lhe_path)
    return xsec


# ---------------------------------------------------------------------------
# Event conversion
# ---------------------------------------------------------------------------

def lhe_to_csv(
    lhe_path: str | Path,
    csv_path: str | Path,
    xsec_path: str | Path | None = None,
    max_particles: int = 4,
    sort_by_pt: bool = True,
    weights_path: str | Path | None = None,
) -> int:
    """
    Convert one LHE file to a CSV of kinematic features.

    Parameters
    ----------
    lhe_path      : path to .lhe or .lhe.gz file
    csv_path      : destination CSV path
    xsec_path     : if given, write the cross section (pb) here as plain text
    max_particles : number of final-state particles to keep per event
    sort_by_pt    : if True, sort final-state particles by pT (descending) before selection
    weights_path  : if given, write each event's weight here, one per line,
                    in the same order as the rows of the CSV

    Returns
    -------
    Number of events written.
    """
    lhe_path = str(lhe_path)
    csv_path = str(csv_path)

    # Cross section
    xsec = get_cross_section(lhe_path)
    if xsec_path is not None:
        if xsec is not None:
            Path(xsec_path).write_text(f"{xsec:.10e}\n")
        else:
            print(f"  [WARNING] Cross section not found for {lhe_path}; skipping xsec file.")

    # Event loop
    rows = []
    weights = []
    try:
        for event in _read_events(lhe_path):
            weights.append(float(event.eventinfo.weight))
            finals = [p for p in event.particles if p.status == 1]

            if sort_by_pt:
                finals.sort(key=lambda p: (p.px ** 2 + p.py ** 2) ** 0.5, reverse=True)

            finals = finals[:max_particles]

            features = []
            for p in finals:
                features.extend([p.e, p.px, p.py, p.pz])
            # Zero-pad to fixed width
            pad = max_particles - len(finals)
            features.extend([0.0] * (4 * pad))

            rows.append(features)

    except Exception as exc:
        print(f"  [ERROR] Failed to parse events from {lhe_path}: {exc}")
        return 0

    if not rows:
        print(f"  [WARNING] No events found in {lhe_path}")
        return 0

    arr = np.array(rows, dtype=np.float32)
    np.savetxt(csv_path, arr, delimiter=",")
    n_events = arr.shape[0]
    xsec_str = f"{xsec:.4e} pb" if xsec is not None else "unknown"
    print(f"  {Path(lhe_path).name}  →  {n_events} events × {arr.shape[1]} features"
          f"  |  xsec = {xsec_str}")

    # Per-event weights, row-aligned with the CSV.  The sign matters: see the
    # module docstring.
    w = np.array(weights, dtype=np.float64)
    if weights_path is not None:
        np.savetxt(str(weights_path), w, fmt="%.10e")
    n_negative = int(np.count_nonzero(w < 0))
    if n_negative:
        where = (f"use {Path(weights_path).name}" if weights_path is not None
                 else "pass weights_path to keep them")
        print(f"  [NOTE] {n_negative} of {n_events} events have negative weight, as "
              f"expected for an interference sample.\n"
              f"         The CSV rows are not equally weighted — {where}.")
    return n_events


# ---------------------------------------------------------------------------
# Directory traversal
# ---------------------------------------------------------------------------

def process_directory(
    root_dir: Path,
    output_dir: Path | None,
    max_particles: int,
    sort_by_pt: bool,
) -> tuple[int, int]:
    """
    Walk root_dir/run_*/  looking for LHE files and convert each one.
    If output_dir is given, CSVs are written there (mirroring the run_* structure);
    otherwise they are written alongside the LHE files.

    Returns (number of LHE files found, number that gave no events).
    """
    run_dirs = sorted(
        d for d in root_dir.iterdir()
        if d.is_dir() and re.match(r"run_\d+", d.name)
    )

    if not run_dirs:
        print(f"[WARNING] No run_* directories found under {root_dir}")
        return 0, 0

    total_events = 0
    n_files = n_failed = 0

    for run_dir in run_dirs:
        lhe_files = (
            list(run_dir.glob("*.lhe.gz")) +
            list(run_dir.glob("*.lhe"))
        )
        # Deduplicate: prefer .lhe.gz over plain .lhe for the same stem
        seen_stems: set = set()
        deduped = []
        for f in sorted(lhe_files, key=lambda p: (p.stem, 0 if p.suffix == ".gz" else 1)):
            if f.stem not in seen_stems:
                seen_stems.add(f.stem)
                deduped.append(f)

        if not deduped:
            continue

        for lhe_path in deduped:
            if output_dir is not None:
                dest_dir = output_dir / run_dir.name
                dest_dir.mkdir(parents=True, exist_ok=True)
            else:
                dest_dir = run_dir

            stem     = lhe_path.name.replace(".lhe.gz", "").replace(".lhe", "")
            csv_path  = dest_dir / (stem + ".csv")
            xsec_path = dest_dir / "cross_section.txt"

            n = lhe_to_csv(
                lhe_path      = lhe_path,
                csv_path      = csv_path,
                xsec_path     = xsec_path,
                max_particles = max_particles,
                sort_by_pt    = sort_by_pt,
                weights_path  = dest_dir / (stem + "_weights.csv"),
            )
            total_events += n
            n_files += 1
            n_failed += (n == 0)

    print(f"\nTotal events converted: {total_events}")
    return n_files, n_failed


def process_single_file(
    lhe_path: Path,
    output_dir: Path | None,
    max_particles: int,
    sort_by_pt: bool,
) -> tuple[int, int]:
    """Convert one LHE file.  Returns (1, 0), or (1, 1) if it gave no events."""
    stem     = lhe_path.name.replace(".lhe.gz", "").replace(".lhe", "")
    dest_dir = output_dir if output_dir is not None else lhe_path.parent
    dest_dir.mkdir(parents=True, exist_ok=True)

    csv_path  = dest_dir / (stem + ".csv")
    xsec_path = dest_dir / "cross_section.txt"

    n = lhe_to_csv(
        lhe_path      = lhe_path,
        csv_path      = csv_path,
        xsec_path     = xsec_path,
        max_particles = max_particles,
        sort_by_pt    = sort_by_pt,
        weights_path  = dest_dir / (stem + "_weights.csv"),
    )
    return 1, int(n == 0)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Convert MG5 LHE event files to CSV kinematic feature matrices.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=textwrap.dedent("""\
            Examples
            --------
            # Convert all runs under Events/
            python lhe2csv.py /path/to/mg5_output/Events

            # Write CSVs into a separate directory, keep 6 particles per event
            python lhe2csv.py /path/to/mg5_output/Events \\
                --max-particles 6 --output-dir /tmp/csvs

            # Single file
            python lhe2csv.py /path/to/run_01/unweighted_events.lhe.gz --single-file
        """),
    )
    p.add_argument("input", type=Path,
                   help="Root directory containing run_* subdirectories, "
                        "OR a single LHE file (use with --single-file).")
    p.add_argument("--single-file", action="store_true",
                   help="Treat INPUT as a single LHE file rather than a directory.")
    p.add_argument("--max-particles", type=int, default=4,
                   help="Number of final-state particles to include per event (default: 4).")
    p.add_argument("--no-pt-sort", action="store_true",
                   help="Do NOT sort final-state particles by pT before selection.")
    p.add_argument("--output-dir", type=Path, default=None,
                   help="Write CSVs here instead of alongside the LHE files.")
    return p.parse_args()


def main() -> None:
    args       = parse_args()
    sort_by_pt = not args.no_pt_sort
    input_path = args.input.expanduser().resolve()
    output_dir = args.output_dir.expanduser().resolve() if args.output_dir else None

    if args.single_file:
        if not input_path.is_file():
            sys.exit(f"[ERROR] Not a file: {input_path}")
        n_files, n_failed = process_single_file(
            input_path, output_dir, args.max_particles, sort_by_pt)
    else:
        if not input_path.is_dir():
            sys.exit(f"[ERROR] Not a directory: {input_path}\n"
                     "Use --single-file to process a single LHE file.")
        n_files, n_failed = process_directory(
            input_path, output_dir, args.max_particles, sort_by_pt)

    # A conversion that produced nothing must not look like a success to a
    # calling script.
    if n_files == 0:
        sys.exit(f"[ERROR] No LHE files found under {input_path}")
    if n_failed:
        sys.exit(f"[ERROR] {n_failed} of {n_files} LHE file(s) gave no events; "
                 "see the messages above.")


if __name__ == "__main__":
    main()
