# MOPAC release test suite

A thorough comparison of a **candidate** build (a release branch, or `local-all` before a wave of
merges) with a **reference** build (upstream `main`, or the last release). It runs before each
release and before merging a large set of pull requests, on a workstation, ChemAI or an ARC
node — not in GitHub CI. Per-PR CI (`.github/workflows/CI.yaml`: thread invariance at 1 and 4
threads, checked build) and the weekly medium-size workflow (`tests/medium`, up to 4,684 atoms)
cover what is fast enough for GitHub runners; this suite covers what is too slow or too large for
them, and compares two builds rather than one build against stored references.

One driver, `run_release.py` (standard-library Python), with one subcommand per section. Every
step writes JSON into `<work>/results`, so sections can run on different machines or in
separate jobs; `report` assembles one markdown report.

| section | what | where | time (estimate) |
|---|---|---|---|
| 1. `threads` | standard ctest suite at 1, 4 and 16 threads, both builds; every `.out` compared across thread counts, and candidate against reference (whole files, and headline numbers whatever the layout) | any machine | ~2 min a build (Mac, 1+4 threads) |
| 2. `fd` | finite-difference gradient matrix of `tests/consistency/fdcheck.py` (126 cases), both builds; status changes flagged | ARC node or ChemAI (32 workers) | ~10 min on 32 cores |
| 3. `checked` | standard suite in a checked build (`-fcheck=all -finit-real=snan -ffpe-trap=…`) and an AddressSanitizer build, both builds; new failures flagged | Linux (ASan); checked also on the Mac | ~2 min a build (Mac) |
| 4. `large` | water spheres 2k–50k atoms (MOZYME and conventional), chymotrypsin boxes 25k/45k (50k/100k later), 3–5 geometry steps: heats, gradient norms, SCF iterations, time per step after the first, peak memory | ChemAI (spheres), TinkerCliffs `_base` AMD (boxes) | candidate ~3.5 h, reference ~6 h on 64 cores |
| 5. `heats` | one SCF on each of the 8,274 PARAM inputs in `data/normal`: heats, dipoles, IPs, candidate against reference and against the reference data | anywhere; 4 processes by default (`-j`), tens of MB each | about 4 min a build expected at `-j 4` (14 min measured with one process; median 0.02 s a molecule, 75 % of the time in the slowest 10 %, mostly open-shell transition-metal dimers) |

## Running it

```bash
R=tests/release/run_release.py
W=/scratch/release-2027.1           # work directory: sources, builds, logs, results

# the two sources: git refs exported with `git archive` (or --ref-src/--cand-src DIR)
python3 $R setup --work $W --repo ~/Work/MOPAC/mopac-all --ref origin/main --cand local-all \
    --python ~/SEAMM/venv/bin/python3 -j 16      # a Python with NumPy, for ctest and the comparisons

python3 $R build   --work $W                    # release, checked and asan variants of both
python3 $R threads --work $W --threads 1 4 16   # section 1
python3 $R fd      --work $W -j 32              # section 2
python3 $R checked --work $W                    # section 3 (OMP_NUM_THREADS=2, as in CI)
python3 $R report  --work $W                    # -> ~/Work/MOPAC/mopac-dev-notes/notes/RELEASE_SUITE_<date>_<commit>.md
```

`all` runs setup (if needed), build, threads, fd, checked and report in one go. Every section
accepts `-j`; `threads` and `checked` take `--subset REGEX` (ctest `-R`) for a quick dry run, and
`fd` takes `--methods`/`--systems`. Sections can be rerun; the latest result replaces the earlier one.

Section 1 calls `tests/thread_invariance.py` (from the CI safety-net PR) rather than repeating its
comparison; until that is merged, point `setup --thread-invariance` at a copy. Section 2 calls
`tests/consistency/fdcheck.py matrix` from the candidate (PR #355) for both binaries, so the
reference needs no copy of the harness.

### Builds

`build` configures `<work>/builds/{ref,cand}/{release,checked,asan}` with the same compiler and
`--cmake-arg`s (on ARC: `--cmake-arg=-DENABLE_MKL=OFF --cmake-arg=-DBLA_VENDOR=OpenBLAS
--cmake-arg=-DCMAKE_PREFIX_PATH=$EBROOTOPENBLAS` after `module load foss/2024a CMake/3.29.3-GCCcore-13.3.0`).

- **checked**: Debug, `-g -O0 -fcheck=all -finit-real=snan -ffpe-trap=invalid,zero,overflow -fbacktrace`.
  gfortran 14+ refuses `-finit-real=snan` for `forces/deritr.F90` and
  `corrections/Hydrogen_bond_corrections.F90`; the driver compiles those two files without that flag
  through a small compiler wrapper (`<work>/tools/fc_nosnan`) and leaves the sources untouched.
- **asan**: Debug, `-g -O1 -fsanitize=address -fno-omit-frame-pointer`, run with
  `ASAN_OPTIONS=detect_leaks=0`. Homebrew gfortran on macOS has no libasan: the driver probes for
  it and marks the ASan section SKIP there. Run it on Linux.
- On macOS gfortran's backtraces are bare addresses and a floating-point trap shows as SIGILL, so
  the report gives the signal but no source line there; Linux gives routine and line.

### Statuses

- **PASS**: nothing to look at.
- **REVIEW**: differences between the builds, or failures that the reference has too. Intended
  changes (a fix that moves a heat, a reworded line) land here: read each one.
- **FAIL**: the candidate is worse: a test fails that passes in the reference, a thread-count
  difference within the candidate, an FD case that got worse, a large run that did not end
  normally, a survey molecule with no heat. A number that differs between the two builds is
  REVIEW, never FAIL: fixes change numbers on purpose.
- **SKIP / NOT RUN**: cannot run on this machine, or not run yet.

### What is compared

1. **threads**: each build's ctest at each thread count (pass/fail against stored references, with
   the reason from `LastTest.log`); every `.out` against the build's first thread count
   (`thread_invariance.py`: strings exactly, heats and other numbers to 1e-4, eigenvector
   subspaces); candidate against reference at the first thread count.
2. **fd**: per case `pass / noise / xfail / fail / noisy / error / n/a` for both builds (see
   `tests/consistency/README.md`); a case that is worse in the candidate is a regression, one that
   is better an improvement. Per-case detail in `<work>/results/fd_report.md`.
3. **checked**: failing tests in each build with the trap or sanitizer message and source line;
   failures new in the candidate, fixed, and pre-existing.
4. **large** (below).
5. **heats**: candidate against reference: |ΔH| > 0.01 kcal/mol, |Δμ| > 0.01 D, |ΔIP| > 0.001 eV;
   molecules with no heat; MSE and MAE of both builds against the reference data on line 3 of each
   input (`H=`, `D=`, `I=`).

## Section 4: large systems

`large_systems.json` lists the cases. Paths are on the host named in each case, and `large run`
runs on that host:

```bash
python3 $R large plan                                   # estimates (table below)
python3 $R large prepare --work $W                      # write the inputs only
python3 $R large run --work $W --case 'ws.*-moz' --builds cand ref
python3 $R large slurm --work $W --case 'chymo.*'       # sbatch scripts for TinkerCliffs (written, not submitted)
python3 $R report --work $W --large-baseline <earlier work>/results/large
```

Each input is the manifest's keywords plus `CYCLES=n THREADS=n PL TIMES LET GEO-OK T=2D`. MOPAC
runs under `/usr/bin/time` (peak memory) with `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS=1`,
`OMP_PLACES=cores`, `OMP_PROC_BIND=close`. Watch long runs with
`~/Work/MOPAC/mopac-dev-notes/tools/mopac_watch.py --host <host> --out '<work>/large/<build>/<case>_t<n>/*.out'`.

From each output:

- per step, from the `CYCLE:` lines: time, gradient norm, heat (printed to 0.1 kcal/mol);
- per step, from the `PL` iteration lines: the number of SCFs and of SCF iterations;
- the energy of the first SCF (at the input geometry) to 1e-6 kcal/mol: **the** number that must
  agree between builds and between thread counts (tolerance 0.01 kcal/mol or 1e-8 relative);
- the step-1 gradient norm (relative 1e-3), the mean time per step after the first (flagged when
  the candidate is more than 10 % slower), the first-step time, peak memory.

Later steps follow each build's optimizer (the L-BFGS changes alter the path from step 2), so they
are reported, not compared.

Upstream `main` cannot run the chymotrypsin boxes (no `EWALD`; it crashes on them without #344)
and runs MOZYME serially, which makes the 20k+ spheres take hours. Those cases have
`"ref": false`; `report --large-baseline` compares them with the candidate results of an earlier
release-suite run (the first run of a release sets the baseline for the next).

Estimates, candidate on 64 AMD cores (from `MOZYME_performance_summary_2026-12.md` for the boxes,
ChemAI `~/eigbench/bench.log` dense eigensolver times for the conventional cases, MOZYME scaled
linearly in atoms; to be replaced by measured values after the first run):

| case | atoms | method | threads | first step | later steps | cycles | cand run | ref run | peak memory | host |
|---|---|---|---|---|---|---|---|---|---|---|
| ws2001-moz | 2,001 | PM6-ORG MOZYME | 16, 64 | 15 s | 3 s | 5 | 27 s | 6 min | 0.4 GB | ChemAI |
| ws5001-moz | 5,001 | PM6-ORG MOZYME | 16, 64 | 35 s | 7 s | 5 | 1 min | 15 min | 0.9 GB | ChemAI |
| ws9999-moz | 9,999 | PM6-ORG MOZYME | 64 | 80 s | 14 s | 5 | 2 min | 32 min | 1.7 GB | ChemAI |
| ws20001-moz | 20,001 | PM6-ORG MOZYME | 64 | 3 min | 28 s | 5 | 5 min | baseline | 3.3 GB | ChemAI |
| ws50001-moz | 50,001 | PM6-ORG MOZYME | 64 | 8 min | 70 s | 5 | 12 min | baseline | 8 GB | ChemAI (enable when SEAMM 6237 finishes) |
| ws2001-conv | 2,001 | PM7 | 64 | 90 s | 30 s | 3 | 2 min | 4 min | 1.2 GB | ChemAI |
| ws5001-conv | 5,001 | PM7 | 64 | 15 min | 5 min | 3 | 25 min | 38 min | 6.5 GB | ChemAI |
| ws9999-conv | 9,999 | PM7 | 64 | 90 min | 30 min | 3 | 2.5 h | 3.8 h | 26 GB | ChemAI |
| chymo25k-moz | 25,358 | PM6-ORG MOZYME EWALD | 64 | 3.5 min | 34 s | 5 | 6 min | baseline | 4 GB | TinkerCliffs |
| chymo45k-moz | 45,065 | PM6-ORG MOZYME EWALD | 64 | 8 min | 67 s | 5 | 12 min | baseline | 8 GB | TinkerCliffs |
| chymo50k-moz | 50,756 | PM6-ORG MOZYME EWALD | 64 | 9 min | 80 s | 5 | 14 min | baseline | 9 GB | TinkerCliffs (enable after relax_big2) |
| chymo100k-moz | ~100k | PM6-ORG MOZYME EWALD | 64 | 20 min | 3 min | 5 | 31 min | baseline | 18 GB | TinkerCliffs (enable after relax_big2) |

Enabled cases: about 3.5 h of candidate and 6 h of reference time on one 64-core node; the
conventional 10k sphere is most of it. The reference times assume upstream main is 14× slower
for MOZYME (serial: chymotrypsin protein, 5 cycles, 481 s on 1 thread against 35 s on 64) and
1.5× for conventional SCF; they are the least certain numbers here.

The inputs:
- water spheres: SEAMM job 6237 on ChemAI (Packmol, density 1.0, then LAMMPS OPLS-AA
  minimisation to open the 2.2 Å O…O contacts), `/D3/psaxe/SEAMM/Jobs/projects/psaxe/Job_006237/3/iter_<n>/ws_relaxed.xyz`;
  iter_1..6 = 999, 2,001, 5,001, 9,999, 20,001, 50,001 atoms;
- chymotrypsin boxes: `/projects/seamm/psaxe/mozyme_chymo/scaling/chymo_1xrfr.mop` (25k) and
  `chymo_1p8xrfr.mop` (45k), repaired and partly relaxed (12-16); the 50k/100k boxes from
  `relax_big2/runs/{2x,4x}/*_good.mop` once that relaxation has finished.

## Section 5: heat-of-formation survey

```bash
python3 $R heats prepare --work $W                       # 8,274 inputs from <cand>/data/normal
python3 $R heats run --work $W -j 32                     # both builds; resumable (default -j 4)
python3 $R heats run --work $W --every 20 --limit 100    # a sample
python3 $R heats prepare --work $W --method PM6-ORG      # the same molecules with another method
```

`data/normal` is read, never written: each input is copied with its keyword line rewritten to one
SCF at the stored geometry (`<method> <charge, spin, SCF options> 1SCF GEO-OK LET THREADS=1`;
optimisation, printing and symmetry keywords are dropped) and its reference line kept. A survey at
fixed geometry isolates the energy code from the optimizers; differences in the optimizers show
in section 4. `--shard i/n` splits the set over several processes or jobs; molecules that take
longer than `--timeout` (300 s) are recorded without a heat.

This is not the PARAM survey (`mopac-dev-notes/data/param_20261219`, Jimmy's PARAM optimizing
each geometry against the training data): that measures the method, this compares two builds of
the program on identical inputs.

## Memory

On the Mac, keep local jobs under ~8 GB in total: sections 1–3 at `-j 4` stay below ~2 GB
(compiles < 1 GB each, the largest standard test, crambin, ~0.2 GB; ASan roughly triples that).
The heat survey needs < 0.1 GB per run. Section 4 does not belong on a laptop above ~2k atoms
(conventional) or ~10k atoms (MOZYME).
