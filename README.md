# PRAXIS

**PR**ocess-**A**ware e**X**ploration **I**n **S**MEFT

**Find out which dimension-6 SMEFT operators affect a collider process —
automatically, with MadGraph5_aMC@NLO.**

Give PRAXIS a process such as `p p > mu+ mu-`. It switches on each
Warsaw-basis Wilson coefficient one at a time, asks MadGraph for the SM–EFT
interference cross section, and tells you

- **which** operators contribute to the process,
- **how strongly** each one shifts the cross section relative to the Standard
  Model, and
- **which** of them only contribute through light-fermion masses and Yukawa
  couplings.

No Feynman diagrams drawn by hand, no literature search: the answer comes
straight from the matrix elements.

![Checkerboard of contributing operators for two processes](docs/example_checkerboard.png)

*Which of the 60 operators contribute to each scanned process. Grey: the
operator contributes even with massless light fermions. Blue: it contributes
only through fermion masses or Yukawa couplings. White: no interference with
the SM.*

<p align="center">
  <img src="docs/example_pulls_drell_yan.png" width="520"
       alt="Per-operator pulls on the Drell-Yan cross section">
</p>

*Per-operator "pull" on the cross section, σ_int / σ_SM × 100 %, for
`p p > mu+ mu-`. Operators with a pull below 0.01 % are shown in the inset on
a signed-log axis.*

---

## Requirements

| Dependency | Notes |
|---|---|
| Python ≥ 3.8 | with `numpy`, `matplotlib`, `pylhe` and `six` (see `requirements.txt`) |
| bash | the scan driver is a shell script; the macOS system bash is fine |
| [MadGraph5_aMC@NLO](https://launchpad.net/mg5amcnlo) | 3.5.x, tested with v3.5.9; needs a working Fortran compiler and the Python package `six` |
| [SMEFTsim](https://github.com/SMEFTsim/SMEFTsim) UFO model | the `U35_MwScheme` variant, installed under the name `smeft` — see below |
| LaTeX *(optional)* | plot labels are typeset in Times with LaTeX when `latex`, `dvipng`, the `amssymb` package and the Times fonts are installed; otherwise PRAXIS says so and draws the plots with matplotlib's built-in text |

PRAXIS has been tested on macOS. It relies only on bash, Python and standard
Unix tools, and is expected to run unchanged on Linux.

## Installation

### 1. Get PRAXIS

```bash
git clone https://github.com/ML4HEP-Theory/PRAXIS.git
cd PRAXIS
pip install -r requirements.txt
```

One of those packages, `six`, is there for MadGraph rather than for PRAXIS.
MadGraph runs under the `python3` found on your `PATH` and will not start
without it, so keep the environment you installed into active when you scan.

### 2. Point PRAXIS at MadGraph

PRAXIS looks for the MadGraph executable in the `MG5_BIN` environment
variable, then for `mg5_aMC` on your `PATH`.

```bash
export MG5_BIN=/path/to/MG5_aMC_v3_5_9/bin/mg5_aMC
```

### 3. Installing the `smeft` model

PRAXIS imports a MadGraph model called `smeft`. That is a local name, not an
upstream one: you create it by copying one specific SMEFTsim variant into
MadGraph's `models/` directory.

```bash
git clone --branch v3.0.2 https://github.com/SMEFTsim/SMEFTsim.git
cp -r SMEFTsim/UFO_models/SMEFTsim_U35_MwScheme_UFO /path/to/MG5_aMC_v3_5_9/models/smeft
```

The variant matters. SMEFTsim ships ten of them (five flavour assumptions ×
two electroweak input schemes) and they expose *different* Wilson-coefficient
names. With the wrong one, most coefficients are silently never set. To check
that your installed model knows every operator PRAXIS scans, run this from the
PRAXIS directory:

```bash
python3 - /path/to/MG5_aMC_v3_5_9/models/smeft/parameters.py <<'EOF'
import re, sys
ops = [line.split("#")[0].strip() for line in open("operators.txt")]
ops = [op for op in ops if op]
names = {n.lower() for n in re.findall(r"name\s*=\s*'([^']+)'", open(sys.argv[1]).read())}
missing = [op for op in ops if op not in names]
print(f"{len(ops) - len(missing)}/{len(ops)} operators found; missing: {missing}")
EOF
```

You want `60/60 operators found`.

If MadGraph then fails to import the model under Python 3, see
[Troubleshooting](#troubleshooting).

## Quick start

```bash
python smeft_analysis.py --process "p p > mu+ mu-" --output-base ./praxis_runs/drell_yan
```

The process is written in ordinary MadGraph syntax (`p p > t t~`,
`e- p > e- j`, `p p > z h`, …) **without** any `NP` order tag — PRAXIS adds
that itself. Extra spaces and the letter case of particle names make no
difference: `P P >  MU+ MU-` is the same process as `p p > mu+ mu-`, and is
stored and reported under that spelling.

A scan is 122 MadGraph launches: 60 operators with physical fermion masses,
the same 60 with light fermions made massless, and one SM baseline for each.
Expect it to take a while. Ctrl-C stops it; nothing is recorded for a scan
that did not finish, so the same command starts it again.

When it finishes you will find, in the directory you ran it from:

| File | What it is |
|---|---|
| `smeft_summary_<process>.md` | Readable report: SM cross section, every contributing operator with its interference cross section and pull (ranked by size), the non-contributing operators, and the mass/Yukawa-suppressed set |
| `smeft_summary_<process>.json` | The same content, machine-readable, with the run settings |
| `smeft_pulls_<process>_massive.pdf` / `.png` | Pull of each contributing operator, physical fermion masses |
| `smeft_pulls_<process>_massless.pdf` / `.png` | The same, with light fermions massless |
| `smeft_wc_checkerboard_massive_vs_massless.pdf` / `.png` | Operator × process grid covering **every** process you have scanned so far |

and, next to the PRAXIS scripts:

| File | What it is |
|---|---|
| `process_dict.py` | Contributing operators per process, physical masses |
| `process_dict_massless.py` | Contributing operators per process, massless light fermions |

The raw MadGraph output goes under `--output-base`, in `test_massive/`,
`test_massive_sm/`, `test_massless/` and `test_massless_sm/`. Each scan
directory holds a `scan_manifest.tsv` recording which MadGraph run belongs to
which operator.

### Three things worth knowing

- **Scanned processes are remembered.** If a process is already in both
  process dictionaries, PRAXIS does not run MadGraph for it again. To rescan,
  delete its entry from `process_dict.py` and `process_dict_massless.py` (or
  delete the two files).
- **Use one `--output-base` per process.** A new scan deletes and recreates
  the `test_*` directories under `--output-base`, so scanning a second process
  into the same place discards the first one's MadGraph output. The
  dictionaries, summaries and plots are kept either way. PRAXIS checks which
  process a directory holds before reading it: asked for a process whose
  output has since been replaced, it stops and says so rather than report
  another process's numbers. It only ever deletes directories that are empty
  or are MadGraph output; pointed at anything else, it refuses to start.
- **Re-plotting is free.** `--skip-runs` re-reads existing MadGraph output and
  regenerates the summary and plots without launching anything. Pass the same
  `--process` and `--output-base` as the original scan.

### Options

| Flag | Default | Description |
|---|---|---|
| `--process` | *(required)* | MadGraph process string. Leave out the `NP` order: PRAXIS sets it, and rejects a process that sets its own |
| `--output-base` | `./praxis_runs` | Where MadGraph output is written |
| `--wc-value` | `1.0` | Value given to the one active Wilson coefficient; all others are zero |
| `--lambda-val` | `1000.0` | New-physics scale Λ in GeV, set as the model's `LambdaSMEFT` for every run |
| `--n-events` | `10000` | Events generated per MadGraph run |
| `--skip-runs` | off | Do not launch MadGraph; re-analyse existing output |
| `--script` | *(beside `smeft_analysis.py`)* | Path to the shell scan driver |
| `--version` | | Print the PRAXIS version and exit |

The interference term is linear in C/Λ², so you rarely need to rescan just to
change either value: pull(C, Λ) = pull(1, 1 TeV) × C × (1 TeV / Λ)².

The summary files record the coefficient value, the Λ and the number of
events that MadGraph actually ran with, read back from its own output, so a
`--skip-runs` re-analysis cannot mislabel them. They also record the PRAXIS
version that wrote them.

## How it works

```
smeft_analysis.py --process "p p > mu+ mu-"
  │
  ├─▶ massive scan     one MadGraph run per operator at NP^2==1, that operator
  │                    set to --wc-value, the other 59 to zero, Λ = --lambda-val
  │                    → process_dict.py
  │
  ├─▶ massless scan    the same, with the u, d, s, c, e and μ masses and the
  │                    light-fermion and τ Yukawa couplings set to zero
  │                    → process_dict_massless.py
  │
  ├─▶ SM baselines     one NP^2==0 run for each variant, to normalise the pulls
  │
  └─▶ summary (.md / .json), pulls plots, checkerboard
```

- **`NP^2==1` is the interference term.** It selects SM × EFT, of order Λ⁻².
  The pure EFT-squared term (`NP^2==2`, order Λ⁻⁴) is not computed.
- **"Contributes" means MadGraph produced events** for that operator's run,
  i.e. the interference term is non-zero. It says nothing about size — read
  the pull for that.
- **"Does not contribute" means MadGraph reported a zero result** for that
  run. A run that crashed or was interrupted is not counted as one: the scan
  stops there, with MadGraph's error message, and records nothing.
- **The massive/massless comparison** separates operators that genuinely
  interfere with the SM from those that only do so through a chirality flip or
  a Yukawa coupling. The latter vanish in the massless scan and are usually
  numerically negligible.
- **What "massless" sets to zero.** The masses of u, d, s, c, e and μ, their
  Yukawa couplings, and the τ Yukawa coupling. The τ mass itself, and
  everything about b and t, keep their physical values.
- **The SM baseline uses `NP^2==0`, not `NP==0`.** The two are not equivalent
  in SMEFTsim, where SM-like vertices can carry a separate `NPshifts` order.
  If you cross-check PRAXIS by hand, use `NP^2==0`.

## Checking a scan: `validate_scan.py`

An independent check that needs no MadGraph run. It catches the two ways a
scan can go wrong.

```bash
python validate_scan.py --dict-file process_dict.py \
                        --dict-file process_dict_massless.py \
                        --compare-massless process_dict.py process_dict_massless.py
```

- **False positives — selection rules.** Each four-fermion operator needs all
  four of its fermion fields attached to external legs. An operator reported
  for a process that cannot supply those legs (a four-quark operator in
  `p p > mu+ mu-`, say) is flagged as a violation.
- **False negatives — completeness.** An empty result breaks no selection
  rule, yet it is exactly what a silently failed scan looks like. So the
  validator also reports an error if no operator contributes at all, and warns
  if there are implausibly few, if `cll1` or `chl3` is missing (they shift
  G_F, which normalises every electroweak amplitude), or if an operator
  appears in the massless scan but not in the massive one.

The exit status is non-zero on any failure, and on warnings too with
`--strict`, so it can gate an automated pipeline.

To see what the selection rules predict for a process before scanning it:

```bash
python validate_scan.py --explain "p p > mu+ mu-"
```

Each operator is labelled `FORBIDDEN`, `ALLOWED` or `UNCONSTRAINED`. The last
covers bosonic, dipole, Yukawa and Higgs-current operators, which act through
propagator and coupling shifts that leg counting cannot exclude. Selection
rules settle roughly a third of the operator space; the rest needs the scan.

The validator has its own self-contained test suite (no pytest needed):

```bash
python test_validate_scan.py
```

It also covers the scan pipeline's safeguards, by running the scan driver
against a small stand-in for MadGraph. One check compares against an archive
of earlier scans, which is not part of this release; it reports itself as
skipped unless the environment variable `PRAXIS_ARCHIVED_DICT` names a
process dictionary to check.

## Converting events to CSV: `lhe2csv.py`

A helper for downstream analysis and machine-learning pipelines. It turns
MadGraph's LHE event files into flat CSV tables of final-state four-momenta.

```bash
# every run under an Events/ directory
python lhe2csv.py ./praxis_runs/drell_yan/test_massive/Events

# keep six particles per event, write the CSVs somewhere else
python lhe2csv.py ./praxis_runs/drell_yan/test_massive/Events --max-particles 6 --output-dir ./csv

# a single file
python lhe2csv.py path/to/run_01/unweighted_events.lhe.gz --single-file
```

Each row is one event: the `--max-particles` highest-pT final-state particles,
written as `E, px, py, pz` for each, zero-padded to a fixed width. Two more
files are written beside each CSV:

| File | Contents |
|---|---|
| `<name>_weights.csv` | The weight of each event in pb, one per line, in the same order as the rows of `<name>.csv` |
| `cross_section.txt` | The cross section of the run, one number, in pb |

**Use the weights.** Every PRAXIS operator run is an interference sample, and
an interference term is not positive-definite: its events carry weights of
both signs. Any distribution built from the CSV has to be filled with those
weights — treating the rows as equally weighted gives the wrong shape, and
often the wrong sign. `lhe2csv.py` prints a note for each file that contains
negative weights. The weights are as MadGraph wrote them, so their mean over
a run estimates that run's cross section. In the SM baseline runs
(`test_*_sm/`) all weights are equal and positive.

| Flag | Default | Description |
|---|---|---|
| `--max-particles` | `4` | Final-state particles kept per event |
| `--no-pt-sort` | off | Keep MadGraph's particle order instead of sorting by pT |
| `--output-dir` | beside the LHE files | Where the CSVs are written |
| `--single-file` | off | Treat the input as one LHE file rather than a directory |

The exit status is non-zero if there was nothing to convert or a file could
not be read. Any `pylhe` release from 0.7 on works, 2.x included.

## The operator list

PRAXIS scans the real parts of the Warsaw-basis dimension-6 operators as
parameterised in SMEFTsim — 60 coefficients, listed in
[operators.txt](operators.txt):

| Class | Count | Coefficients |
|---|---:|---|
| Bosonic | 9 | `cg` `cw` `ch` `chbox` `chdd` `chg` `chw` `chb` `chwb` |
| Yukawa | 3 | `cehre` `cuhre` `cdhre` |
| Dipole | 8 | `cewre` `cebre` `cugre` `cuwre` `cubre` `cdgre` `cdwre` `cdbre` |
| Higgs–current | 8 | `chl1` `chl3` `che` `chq1` `chq3` `chu` `chd` `chudre` |
| Four-fermion | 32 | `cll` `cll1` `cqq1` `cqq11` `cqq3` `cqq31` `clq1` `clq3` `cee` `cuu` `cuu1` `cdd` `cdd1` `ceu` `ced` `cud1` `cud8` `cle` `clu` `cld` `cqe` `cqu1` `cqu8` `cqd1` `cqd8` `cledqre` `cquqd1re` `cquqd11re` `cquqd8re` `cquqd81re` `clequ1re` `clequ3re` |

`operators.txt` is the only copy of this list. Both the scan driver and the
analysis script read it at run time, so adding, removing or reordering lines
is all it takes to change what is scanned. Names are lowercase because
MadGraph matches parameter names case-insensitively.

If you add operators, note that the validator's field-content table, the
plot labels and the `test_validate_scan.py` checks describe the default 60.
New names are scanned normally but are treated as `UNCONSTRAINED` and
labelled with their raw name.

## Reading the results

- **Negative values are physics, not a bug.** Interference is linear in the
  Wilson coefficient, so a negative cross section or pull means destructive
  interference with the SM.
- **An operator can contribute without a vertex.** `cll1`, `chl3`, `chdd`,
  `chwb`, `chbox` and `ch` enter the extraction of the electroweak input
  parameters {m_W, m_Z, G_F}. They therefore shift essentially every
  electroweak process, including ones their own fields cannot attach to — a
  four-lepton operator such as `cll1` legitimately appears for `p p > t t~`.
- **Pull sizes depend on beam energy and cuts.** PRAXIS uses MadGraph's
  default run card and changes only the number of events. *Which* operators
  contribute does not depend on that, but *how much* they contribute does.
  The pulls are not tuned to any particular experiment.
- **Flavour-universal.** The U(3)⁵ model variant has one coefficient per
  operator. It cannot tell an electron–quark contact term from a muon–quark
  one, or third-generation operators from light-generation ones. That needs a
  different SMEFTsim variant and a matching `operators.txt`.
- **Real parts only.** Imaginary parts of complex coefficients and operators
  beyond dimension six are not scanned.
- **Results are tied to the model.** Note the SMEFTsim version you used
  alongside your results; it is not recorded automatically.

## Troubleshooting

PRAXIS does not show MadGraph's screen output while a scan is running. If
MadGraph cannot set the process up, or one of its runs fails, PRAXIS stops,
shows what MadGraph said and says where its full output is. To look further,
reproduce one run by hand:

```
$ mg5_aMC
MG5_aMC> import model smeft
MG5_aMC> generate p p > mu+ mu- NP^2==1
MG5_aMC> output /tmp/praxis_debug
MG5_aMC> launch /tmp/praxis_debug
```

**`ERROR: mg5_aMC not found`** — set `MG5_BIN` to the full path of the
executable (see [Installation](#2-point-praxis-at-madgraph)).

**`ERROR: MadGraph did not create a process directory for '…'`** — MadGraph
could not set the process up; its own error message is printed underneath.
The usual causes are a model that is not installed as `smeft`, a misspelt
particle name, or a process that has no SM–EFT interference diagrams.

**`madgraph requires the six module`** (shown under the error above) —
MadGraph is running under a Python that lacks `six`. Run
`pip install -r requirements.txt` in the environment whose `python3` is first
on your `PATH`.

**`ERROR: the output path contains white space`** — MadGraph cuts a path at
its first space. Choose an `--output-base` whose full path has no spaces. For
a relative `--output-base`, or the default, that includes the directory you
run PRAXIS from.

**`ERROR: the MadGraph run for … failed`** — MadGraph hit an error in that
operator's run. Its message is printed underneath, together with the location
of its full output and of its debug file. The scan stops there and nothing is
recorded, because a failed run says nothing about whether the operator
contributes; running the same command again scans again. The usual cause is
MadGraph's compiled code failing to build or to run; see the `dyld` item
below for the most common form of that on macOS.

**`INTERRUPTED: the scan of '…' was stopped before it finished`** — the scan
received Ctrl-C (or a termination signal). Nothing is recorded; run the same
command to scan again.

**`WARNING: the scan in … is incomplete`** (with `--skip-runs`) — that
MadGraph output does not cover every operator in `operators.txt`: the scan
was interrupted or stopped at a failed run, or operators have been added to
the list since. Whatever is read from it is incomplete; scan the process
again.

**`[ERROR] No MadGraph results for '…' under …`** — there is nothing to
analyse in that `--output-base`. The process is in the dictionaries, so it
was scanned somewhere: pass that location. Existing summaries and plots are
left as they were.

**`ERROR: the scan of '…' produced nothing`** — every operator run reported
a zero result and the SM baseline gave no cross section either, so there is
nothing to normalise to. Nothing is recorded, and running the same command
again scans again. The usual cause is a process that has no Standard Model
contribution.

**`WARNING: no operator contributes to '…'`, or a dictionary entry that is an
empty list.** The SM baseline ran, but no operator gave an interference term.
That can be the right answer, and it is also what a wrong SMEFTsim variant
looks like (run the 60/60 check
[above](#3-installing-the-smeft-model)). `validate_scan.py` reports an empty
entry as an error so that it gets looked at. To scan the process again,
delete its entry from the dictionary.

**`ERROR: refusing to replace '…'`** — the output directory, or its `_sm`
sibling, exists and is neither empty nor MadGraph output. PRAXIS will not
delete it; choose another `--output-base`.

**`[ERROR] The MadGraph output under … is not for '…'`** — a different
process has been scanned into that `--output-base` since. See
[Three things worth knowing](#three-things-worth-knowing).

**`ValueError: could not convert string to float: 'dyld[...]'` in MadGraph's
output (macOS).** MadGraph's compiled Fortran helpers are failing to load
because the same path is listed twice in their `LC_RPATH`. This happens when
a conda-provided `gfortran` is combined with a conda environment that also
adds the path via `LDFLAGS`; recent macOS versions treat the duplicate as
fatal. Confirm with `otool -l <compiled executable> | grep -A2 LC_RPATH`. Fix
it by running `unset LDFLAGS` before starting the scan, or by compiling with
a system or Homebrew `gfortran`.

**`SyntaxError`, or `AttributeError: module 'smeft' has no attribute
'object_library'`, when MadGraph imports the model.** Some SMEFTsim releases
ship two generic helper files, `object_library.py` and `write_param_card.py`,
in Python 2 syntax. Replace them with the copies from another model in your
MadGraph installation that supports custom propagators (`models/2HDM/` or
`models/taudecay_UFO/`; `models/sm/` does not), and make sure the model's
`__init__.py` contains the line `import object_library`.

**`NOTE: no usable LaTeX installation found`** — the plots are still made,
with matplotlib's built-in text instead of LaTeX. For the LaTeX typography,
install a TeX distribution that provides `latex`, `dvipng`, the `amssymb`
package and the Times fonts (the `psnfss` bundle).

**"Process … already in both process dicts. Skipping MadGraph runs."** That
process has been scanned before; see
[Three things worth knowing](#three-things-worth-knowing).

**`[ERROR] Cannot read …/process_dict.py`** — a process dictionary beside
the PRAXIS scripts is not valid Python any more, usually after an edit by
hand. The Python error is printed underneath. Correct the file, or delete it.

## Repository layout

```
PRAXIS/
├── README.md
├── LICENSE
├── smeft_analysis.py                          # entry point: runs the scans, writes summaries and plots
├── smeft_test_wcs_auto_wpydict_wmassless.sh   # scan driver: one MadGraph run per operator
├── operators.txt                              # the operators that are scanned
├── validate_scan.py                           # selection-rule and completeness checks
├── test_validate_scan.py                      # tests for the validator
├── lhe2csv.py                                 # LHE → CSV converter
├── requirements.txt                           # Python dependencies
└── docs/                                      # example figures shown in this README
```

## Citing

PRAXIS is developed at <https://github.com/ML4HEP-Theory/PRAXIS>. If you use
it in published work, please cite it. *(A citation will be added here upon
publication.)*

Please also cite the tools it builds on:

- **MadGraph5_aMC@NLO** — J. Alwall *et al.*, JHEP 07 (2014) 079,
  [arXiv:1405.0301](https://arxiv.org/abs/1405.0301)
- **SMEFTsim** — I. Brivio, Y. Jiang and M. Trott, JHEP 12 (2017) 070,
  [arXiv:1709.06492](https://arxiv.org/abs/1709.06492); I. Brivio,
  JHEP 04 (2021) 073, [arXiv:2012.11343](https://arxiv.org/abs/2012.11343)
- **Warsaw basis** — B. Grzadkowski, M. Iskrzyński, M. Misiak and J. Rosiek,
  JHEP 10 (2010) 085, [arXiv:1008.4884](https://arxiv.org/abs/1008.4884)
