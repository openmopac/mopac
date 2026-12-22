# MOPAC tests

The regression tests run each input in this directory (and in `keywords/` and `INDO-dev/`)
and compare its `.out` file with the reference `.out` file stored next to it
(`run_test.py`, `compare_output.py`). Strings must match, heats of formation must agree within
the test's `HOF_ERROR` (0.01 kcal/mol by default), and any other number that differs by more
than 1e-4 is reported as a warning. Run them from a build directory with `ctest`.

Three further checks guard against errors that these tests cannot see.

## Thread-count invariance (`thread_invariance.py`, CI job `thread-invariance`)

The same build must print the same numbers whatever the number of OpenMP threads. With one
thread MOPAC runs its serial code, so running the tests with 1 and with 4 threads compares the
OpenMP code with the serial code, and catches data races, unsafe reductions and other
thread-dependent results.

```
python tests/thread_invariance.py <build dir> --threads 1 4 -j <ctest jobs>
```

runs the CTest suite once per thread count (`OMP_NUM_THREADS`), keeps each run's files in
`<build dir>/thread-runs/t<threads>`, and compares every `.out` file with the first run, using
`compare_output.py`'s parser and thresholds. Unlike the regression tests, every difference is
an error: strings, heats beyond 1e-4 kcal/mol, any other number beyond 1e-4, and eigenvectors
(compared as degenerate subspaces). Options:

- `--last-digits N` (default 1): a number may also differ by N units in its last printed
  decimal. Threads add up sums in a different order, and a value on a rounding boundary can
  print either way (MOZYME gradients are printed to 0.001). Integers must agree exactly.
- `--rel-tolerance R` (default 0): also allow a relative difference R in numbers and heats.
- `--skip FILE ...`: outputs not compared; by default the three erratic tests, which only
  check that difficult optimisations do not crash (heat tolerance 1 kcal/mol). A different
  order of summation can send such an optimisation along a different path (erratic1 takes 267
  cycles on one thread and 292 on four). CTest still checks them in every run.
- `--ctest-args`: extra CTest arguments, e.g. `--ctest-args="-L medium"`.
- `--compare <run dir> <run dir> ...`: only compare runs already made.

A difference that is not a race is deterministic: rerunning with the same number of threads
gives the same output. That is the first thing to check when the job fails.

The CI job builds once (Release, OpenMP on) and runs the whole suite twice, at the default
tolerances. Locally the two runs take about a minute; the job adds a few minutes to CI.

## Checked build (CI job `checked-build`)

A gfortran Debug build with

```
-g -O0 -fcheck=all -finit-real=snan -ffpe-trap=invalid,zero,overflow -fbacktrace
```

runs the whole suite with 2 OpenMP threads. `-fcheck=all` checks array bounds, substrings and
more at run time; `-finit-real=snan` sets real variables to a signalling NaN, so that a read
before the first write traps; `-ffpe-trap` stops at an invalid operation, a division by zero or
an overflow. A test that stops in this build has a real error, even if its output was right
in the Release build (static memory happens to be zero there).

To reproduce it locally:

```
cmake -B build-checked -DCMAKE_BUILD_TYPE=Debug \
  -DCMAKE_PROJECT_INCLUDE=$PWD/cmake/CheckedBuild.cmake \
  -DCMAKE_Fortran_FLAGS_DEBUG="-g -O0 -fcheck=all -finit-real=snan -ffpe-trap=invalid,zero,overflow -fbacktrace"
cmake --build build-checked -j
cd build-checked && OMP_NUM_THREADS=2 ctest --output-on-failure -j
```

gfortran (13 and 15 at least) refuses `-finit-real=snan` for `forces/deritr.F90` and
`corrections/Hydrogen_bond_corrections.F90`: each declares an initialised local and an
automatic array in one statement. `cmake/CheckedBuild.cmake` adds `-fno-init-local-zero` to
those two files, which turns the initialisation off for them; the other checks still apply.

## Medium-size tests (`medium/`, workflow `medium-tests.yaml`)

The regular tests stop at about 650 atoms (crambin), so code whose behaviour depends on the
size of the system is not tested: MOZYME pair lists and cutoffs, periodic images, the COSMO
multipole method, conventional SCF with thousands of orbitals. The medium set has four inputs:

| test | input | atoms | what it covers |
|---|---|---|---|
| `medium-chymotrypsin` | `chymotrypsin_mozyme.mop` | 4,684 | MOZYME protein with crystal waters, PM6-ORG (D3H4 corrections), 1SCF GRADIENTS, CUTOFF=6 |
| `medium-water-box` | `water_box_mozyme.mop` | 1,620 | periodic MOZYME water box, PM7, 1SCF GRADIENTS, CUTOFF=6 |
| `medium-water-cluster-conv` | `water_cluster_conv.mop` | 999 | conventional SCF, neutral water cluster, PM7, 1SCF GRADIENTS (about 2,000 orbitals) |
| `medium-water-cluster-cosmo` | `water_cluster_cosmo.mop` | 3,000 | MOZYME water cluster in COSMO water (EPS=78.4), PM7, 1SCF GRADIENTS |

They take too long for every pull request: the workflow runs them weekly and when started by
hand (Actions, "Medium-size tests", "Run workflow"). It runs each test with 1 and with 4
threads through `thread_invariance.py`, so both runs are compared with the references and
with each other. The comparison between thread counts allows 3 units in the last printed
digit and a relative difference of 1e-7: MOZYME stops its SCF at a looser criterion, and with
thousands of atoms a different order of summation converges to a heat a few 1e-4 kcal/mol
away and to gradients a few 0.001 kcal/mol/A away. Locally:

```
cmake -B build -DMEDIUM_TESTS=ON && cmake --build build -j
cd build && ctest -L medium --output-on-failure
```

`medium/make_inputs.py` generates the three water inputs from a 20-molecule PM7 water cell
(replicated, then every atom moved by up to 0.03 A with a fixed seed, so that no symmetry
hides errors). The chymotrypsin input is J. J. P. Stewart's PM6-ORG geometry of PDB 5J4Q
(4,684 atoms, CHARGE=22). Every input has LARGE, which keeps the full output (all geometries
and gradients) should MOPAC ever reduce the output of large systems by default. The references
were made with upstream main on one thread; when a change alters them on purpose, rerun the
inputs and replace the `.out` files, as for the other tests.

Each test takes under 2 minutes on one thread on an Apple M3 Pro (about 9 minutes for the
whole set at 1 and at 4 threads), and needs less than 300 MB of memory.
