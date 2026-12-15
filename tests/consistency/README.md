# Physics consistency tests

The regression tests in `tests/` compare MOPAC's output with stored reference
outputs, so a wrong value stored as a reference stays wrong. The tests here check
physics instead: properties that must hold whatever the reference says.

Phase 1 is the **finite-difference (FD) gradient check**. MOPAC's analytic
gradient of the heat of formation (`1SCF GRADIENTS`) is compared, coordinate by
coordinate, with a central finite difference of the heat of formation:

- all nine Tv components, for periodic systems; Tv is displaced with the atoms
  fixed in Cartesian space, which is the derivative MOPAC reports;
- a fixed-seed random subset of atom coordinates (12 by default).

## Running

Standard library Python only. One case:

```bash
python3 fdcheck.py run --mopac build/mopac --system water_box --method PM7 [--mozyme] [--cosmo]
```

The full matrix, for one or more builds, run in parallel. Results are appended to a
JSON-lines file, so a rerun skips cases already done; the report is markdown:

```bash
python3 fdcheck.py matrix -j 8 --mopac main=build/mopac --mopac other=../other/build/mopac \
    --results results.jsonl --report report.md
```

From ctest:

```bash
ctest -L consistency-fast      # three quick cases; also part of the standard ctest run
cmake -DCONSISTENCY_TESTS=ON .. && ctest -L release -j 8    # full matrix, before a release
```

## Matrix

- Methods: PM7, PM6-ORG, PM6-D3H4, PM6-D3, PM6-DH+, PM6-DH2, PM6, AM1, RM1.
- Systems (`systems/*.geo`, 28–60 atoms; `make_systems.py` records how they were made):

  | system | kind | what it exercises |
  |---|---|---|
  | `water_cluster` | molecule | 16 H₂O, H-bond network |
  | `yne` | molecule | CC#Cc1ccc(cc1)C(=O)NCCO: C≡C (PM7 triple-bond term), amide and OH H-bonds |
  | `water_box` | periodic | 20 H₂O in a sheared triclinic cell; 22 H-bonds cross the cell faces |
  | `lif` | periodic | the 54-atom LiF cell of `test_crystal1` in `tests/mopac_api_test.F90` |
  | `hbface_box` | periodic | 8 formamide + 4 H₂O with every atom wrapped into the cell, so covalent bonds and H-bonds cross the faces |

- The periodic systems are rattled: each atom is displaced by uniform(−0.03, 0.03) Å
  with a fixed seed. On an ideal lattice, minimum-image terms (D3, H-bond, MM) have
  kinks where images are equidistant. There central FD averages the two sides while
  the analytic gradient takes one, which looks like a bug but is not. Symmetry also
  hides real errors there: on ideal LiF the PM6 Tv error is 0.23, on the rattled
  cell about 3.
- Variants: conventional and MOZYME for every system; with and without COSMO
  (`EPS=78.4`) for the molecules.
- Keywords: `<method> 1SCF [GRADIENTS] PRECISE GEO-OK NOSYM LET THREADS=1 AUX(PRECISION=9)`;
  energies and gradients are read from the AUX file at full precision.
- SCF criterion for MOZYME: MOPAC removes PRECISE when MOZYME is on
  (`run_mopac.F90`), which would leave MOZYME at its default criterion of 1e-2
  kcal/mol. An unconverged density makes a first-order error in the analytic
  gradient but only a second-order one in the energy, so that looks like a gradient
  bug. MOZYME cases therefore use `SCFCRT=1e-5` in place of PRECISE (`--scfcrt`
  changes it; 0 restores the old behaviour).
  - MOZYME's occupied–virtual test (PLS < 5·SCFCRT) often stalls near 1e-3 while
    the energy is converged to 1e-6. MOPAC then stops with "FAILED TO ACHIEVE
    SCF".
  - When that happens, the evaluation is retried with the criterion ×3, up to 1e-2.
  - The criterion used is recorded: `scf_grad` for the analytic gradient,
    `scf_max` per coordinate, and `scf_fd_max` per case.

## Step size and classification

Central differences with h = 0.005 Å. This was chosen by testing h = 0.01, 0.005,
0.002 and 0.001 Å (2026-12-15). For the organic molecule, the truncation error falls
as h², from 0.097 to 0.001. For the periodic cells, noise in E(Tv) grows as 1/h
below 0.005 Å.

A coordinate passes if |analytic − FD| ≤ 0.05 + 0.001·|analytic| kcal/mol/Å.
If it fails, the FD derivative is recomputed with h = 0.002 Å, and then:

- **noise**: the smaller step agrees with the analytic value (FD truncation or SCF noise);
- **fail**: the two FD values agree with each other, but not with the analytic value;
- **noisy**: neither, so the energy itself is not smooth there (unresolved).

A failing case whose failing coordinates all match one entry of `KNOWN_ISSUES` in
`fdcheck.py`, within that entry's bound, is reported as **xfail** and does not fail
the ctest. A known issue that grows past its bound is a failure. `run` exits 1 on
fail, noisy or a MOPAC error, and exits 77 (a ctest skip) when the method has no
parameters for an element (PM6-ORG and RM1 have none for Li).

`fdcheck.py report --results results.jsonl --report report.md` rebuilds the report,
applying the current `KNOWN_ISSUES` to stored results.

## Builds with run-time checks

Useful with this harness or with the whole ctest suite:

```bash
cmake -DCMAKE_BUILD_TYPE=Debug -DCMAKE_Fortran_FLAGS_DEBUG="-O0 -g -fcheck=all \
  -ffpe-trap=invalid,zero,overflow -finit-real=snan -fbacktrace" ..
```

gfortran 15.2 refuses `-finit-real=snan` for `src/forces/deritr.F90` and
`src/corrections/Hydrogen_bond_corrections.F90` ("automatic array ... cannot have an
initializer"); compile those two without it, for example with a compiler wrapper. On
Apple Silicon a floating-point trap is reported as SIGILL.
