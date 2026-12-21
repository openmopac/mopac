# Thread-count invariance check for MOPAC's regression tests
#
# Runs the CTest suite of a configured and built MOPAC build directory once for each
# OMP_NUM_THREADS value given, keeps each run's output files, and then compares every
# ".out" file of each run against the first run with the parser of compare_output.py.
# Unlike the regression tests, where a numerical difference is only a warning, every
# difference here is an error: the same build must print the same heats, gradients and
# other numbers, within the thresholds of compare_output.py, whatever the number of threads.
# A number may also differ by one unit in its last printed decimal (--last-digits): threads
# add up sums in a different order, and a value that lies on a rounding boundary can then
# print either way (MOZYME gradients printed to 0.001, for instance). Integers must agree
# exactly. --rel-tolerance R also allows a relative difference of R in every number and heat:
# MOZYME stops its SCF at a looser criterion, and on thousands of atoms a different order of
# summation converges to a heat a few 1e-4 kcal/mol away (the medium-size tests use 1e-7).
#
# With one thread MOPAC runs its serial code, so comparing 1 thread against several
# threads checks the OpenMP code against the serial code, and catches data races.
#
# The erratic tests are not compared: they only check that difficult optimisations do not
# crash (their heat tolerance is 1 kcal/mol), and a different order of summation can send
# such an optimisation along a different path. CTest still checks them in every run.
#
# Usage:
#   python thread_invariance.py <build dir> [--threads 1 4] [-j <ctest jobs>] [--ctest-args="-E erratic"]
#   python thread_invariance.py --compare <run dir 1> <run dir 2> [<run dir 3> ...]
# Options: --last-digits N (default 1), --rel-tolerance R (default 0),
#          --skip FILE ... (default: the erratic tests).
#
# The runs are kept in <build dir>/thread-runs/t<threads>. The exit code is 0 only if every
# CTest run passed and every output agrees with the first run.

import argparse
import os
import shlex
import shutil
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from compare_output import (parse_mopac_out_file, NUMERIC_THRESHOLD, HEAT_THRESHOLD,
                            DEGENERACY_THRESHOLD, EIGVEC_THRESHOLD)

MAX_REPORTED = 10  # differences reported per file
SKIPPED = ["erratic1.out", "erratic2.out", "erratic3.out"]  # default for --skip

# files that CMake puts into the test directories; everything else was written by a test
CMAKE_FILES = {"CTestTestfile.cmake", "cmake_install.cmake", "Makefile", "build.ninja"}


def is_test_output(rel_path):
    parts = rel_path.split(os.sep)
    return "CMakeFiles" not in parts and parts[-1] not in CMAKE_FILES


def move_test_outputs(tests_dir, dest):
    '''Move every file the tests wrote out of tests_dir into dest, keeping relative paths.'''
    for root, dirs, files in os.walk(tests_dir):
        dirs[:] = [d for d in dirs if d != "CMakeFiles"]
        for name in files:
            src = os.path.join(root, name)
            rel = os.path.relpath(src, tests_dir)
            if is_test_output(rel):
                target = os.path.join(dest, rel)
                os.makedirs(os.path.dirname(target), exist_ok=True)
                shutil.move(src, target)


def run_ctest(build_dir, threads, jobs, extra_args):
    '''Run the CTest suite with OMP_NUM_THREADS=threads; returns the run directory and ctest's exit code.'''
    tests_dir = os.path.join(build_dir, "tests")
    run_dir = os.path.join(build_dir, "thread-runs", f"t{threads}")
    if os.path.exists(run_dir):
        shutil.rmtree(run_dir)
    # start from clean test directories, so that no run sees files left by another
    move_test_outputs(tests_dir, os.path.join(build_dir, "thread-runs", "stale"))
    shutil.rmtree(os.path.join(build_dir, "thread-runs", "stale"), ignore_errors=True)

    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    cmd = ["ctest", "--output-on-failure", "-j", str(jobs)] + extra_args
    print(f"=== OMP_NUM_THREADS={threads}: {' '.join(cmd)}", flush=True)
    result = subprocess.run(cmd, cwd=build_dir, env=env)
    move_test_outputs(tests_dir, run_dir)
    os.makedirs(run_dir, exist_ok=True)
    # ctest's own log of this run
    log = os.path.join(build_dir, "Testing", "Temporary", "LastTest.log")
    if os.path.exists(log):
        shutil.copy(log, os.path.join(run_dir, "LastTest.log"))
    return run_dir, result.returncode


def last_digit(word):
    '''One unit in the last printed decimal of a number, or 0.0 for an integer.'''
    mantissa, exponent = word.upper().replace("D", "E"), 0
    if "E" in mantissa:
        mantissa, exp = mantissa.split("E", 1)
        try:
            exponent = int(exp)
        except ValueError:
            return 0.0
    if "." not in mantissa:
        return 0.0
    return 10.0 ** (exponent - len(mantissa.split(".", 1)[1]))


def number_tolerances(path, parse_line, units=1):
    '''Tolerance for each parsed item of the file: NUMERIC_THRESHOLD, or `units` units in the
    last printed decimal of that number if that is larger. compare_output.py appends every word of a
    parsed line in order, so the k-th item of a line is its k-th word, split the same way.'''
    with open(path, "r") as f:
        lines = f.readlines()
    tolerances, previous, k = [], None, 0
    for line_num in parse_line:
        k = k + 1 if line_num == previous else 0
        previous = line_num
        words = (lines[line_num - 1].replace('-', ' -').replace('E -', 'E-').replace('D -', 'D-')
                 .replace('=', ' = ').replace(',', ' , ').split())
        unit = last_digit(words[k]) if k < len(words) else 0.0
        tolerances.append(max(NUMERIC_THRESHOLD, units * unit * (1.0 + 1e-6)))
    return tolerances


def compare_parsed(ref_line, ref_list, out_line, out_list, ref_tol=None, out_tol=None, rel_tol=0.0):
    '''Compare two parsed outputs strictly; returns a list of differences (empty if they agree).
    ref_tol and out_tol are the tolerances of each number (default NUMERIC_THRESHOLD); rel_tol is
    an additional relative tolerance for numbers and heats.'''
    diffs = []
    if ref_tol is None:
        ref_tol = [NUMERIC_THRESHOLD] * len(ref_list)
    if out_tol is None:
        out_tol = [NUMERIC_THRESHOLD] * len(out_list)

    def add(msg):
        diffs.append(msg)
        return len(diffs) >= MAX_REPORTED

    if len(ref_list) != len(out_list):
        # report where the two outputs start to differ, which is usually the useful part
        for i, (r, o) in enumerate(zip(ref_list, out_list)):
            if type(r) is not type(o) or (type(r) is str and r != o):
                diffs.append(f"outputs diverge at line {ref_line[i]} vs. {out_line[i]}: {r!r} vs. {o!r}")
                break
        diffs.append(f"different number of items: {len(ref_list)} vs. {len(out_list)}")
        return diffs

    for rl, ref, ol, out, rt, ot in zip(ref_line, ref_list, out_line, out_list, ref_tol, out_tol):
        where = f"line {rl}" if rl == ol else f"lines {rl} vs. {ol}"
        if type(ref) is not type(out):
            if add(f"{where}: type differs, {ref!r} vs. {out!r}"):
                break
        elif type(ref) is str:
            if ref != out and add(f"{where}: {ref!r} vs. {out!r}"):
                break
        elif type(ref) is float:
            if abs(ref - out) > max(rt, ot, rel_tol * abs(ref)) and add(f"{where}: {ref} vs. {out}"):
                break
        elif len(ref) == 2:  # heat of formation
            if abs(ref[1] - out[1]) > max(HEAT_THRESHOLD, rel_tol * abs(ref[1])) and add(f"{where}: heat of formation {ref[1]} vs. {out[1]}"):
                break
        elif len(ref) == 4:  # eigenvalues and eigenvectors
            ref_val, ref_vec, ref_begin, ref_end = ref
            out_val, out_vec = out[0], out[1]
            if ref_vec.shape != out_vec.shape:
                if add(f"{where}: eigenvector block shape {ref_vec.shape} vs. {out_vec.shape}"):
                    break
                continue
            bad = [(r, o) for r, o in zip(ref_val, out_val) if abs(r - o) > NUMERIC_THRESHOLD]
            if bad and add(f"{where}: eigenvalues differ, e.g. {bad[0][0]} vs. {bad[0][1]}"):
                break
            edges = [0] if ref_begin else []
            edges += [i + 1 for i in range(len(ref_val) - 1)
                      if abs(ref_val[i] - ref_val[i + 1]) > DEGENERACY_THRESHOLD]
            if ref_end:
                edges.append(len(ref_val))
            for a, b in zip(edges[:-1], edges[1:]):
                sval = np.linalg.svd(ref_vec[:, a:b].T @ out_vec[:, a:b], compute_uv=False)
                if sval[0] > 1.0 + EIGVEC_THRESHOLD or sval[-1] < 1.0 - EIGVEC_THRESHOLD:
                    add(f"{where}: eigenvectors {a + 1}-{b} differ, overlap in [{sval[-1]:.6f}, {sval[0]:.6f}]")
                    break
            if len(diffs) >= MAX_REPORTED:
                break
    return diffs


def compare_runs(run_dirs, skip=(), units=1, rel_tol=0.0):
    '''Compare every .out file of each run with the first run; returns the number of failing files.'''
    ref_dir = run_dirs[0]
    ref_outs = sorted(os.path.relpath(os.path.join(root, f), ref_dir)
                      for root, _, files in os.walk(ref_dir) for f in files if f.endswith(".out"))
    skipped = [rel for rel in ref_outs if os.path.basename(rel) in skip]
    ref_outs = [rel for rel in ref_outs if rel not in skipped]
    failures = 0
    for other in run_dirs[1:]:
        print(f"=== comparing {other} against {ref_dir}: {len(ref_outs)} output files")
        other_outs = {os.path.relpath(os.path.join(root, f), other)
                      for root, _, files in os.walk(other) for f in files if f.endswith(".out")}
        other_outs -= set(skipped)
        for rel in skipped:
            print(f"skip {rel}")
        for rel in sorted(other_outs - set(ref_outs)):
            print(f"FAIL {rel}: only in {other}")
            failures += 1
        for rel in ref_outs:
            if rel not in other_outs:
                print(f"FAIL {rel}: missing from {other}")
                failures += 1
                continue
            try:
                ref_line, ref_list = parse_mopac_out_file(os.path.join(ref_dir, rel))
                out_line, out_list = parse_mopac_out_file(os.path.join(other, rel))
                ref_tol = number_tolerances(os.path.join(ref_dir, rel), ref_line, units)
                out_tol = number_tolerances(os.path.join(other, rel), out_line, units)
            except Exception as err:  # an output the parser cannot read is a failure, not a crash
                print(f"FAIL {rel}: could not be parsed: {err!r}")
                failures += 1
                continue
            diffs = compare_parsed(ref_line, ref_list, out_line, out_list, ref_tol, out_tol, rel_tol)
            if diffs:
                failures += 1
                print(f"FAIL {rel}")
                for d in diffs:
                    print(f"     {d}")
            else:
                print(f"ok   {rel}")
    return failures


def main():
    parser = argparse.ArgumentParser(description="Run the MOPAC tests at several thread counts and compare their outputs")
    parser.add_argument("build_dir", nargs="?", help="configured and built MOPAC build directory")
    parser.add_argument("--threads", type=int, nargs="+", default=[1, 4],
                        help="OMP_NUM_THREADS values; the first is the reference (default: 1 4)")
    parser.add_argument("-j", "--jobs", type=int, default=os.cpu_count(), help="ctest -j (default: cores)")
    parser.add_argument("--last-digits", type=int, default=1, metavar="N",
                        help="a number may differ by N units in its last printed decimal (default: 1)")
    parser.add_argument("--rel-tolerance", type=float, default=0.0, metavar="R",
                        help="also allow a relative difference R in numbers and heats (default: 0)")
    parser.add_argument("--skip", nargs="*", default=SKIPPED, metavar="FILE",
                        help=f"output files not compared (default: {' '.join(SKIPPED)})")
    parser.add_argument("--compare", nargs="+", metavar="RUN_DIR",
                        help="only compare existing run directories, the first being the reference")
    parser.add_argument("--ctest-args", default="",
                        help='extra arguments for ctest, as one string, e.g. --ctest-args="-E erratic"')
    args = parser.parse_args()

    if args.compare:
        if len(args.compare) < 2:
            parser.error("--compare needs at least two run directories")
        sys.exit(1 if compare_runs(args.compare, args.skip, args.last_digits, args.rel_tolerance) else 0)

    if not args.build_dir:
        parser.error("give a build directory, or --compare")
    build_dir = os.path.abspath(args.build_dir)
    extra = shlex.split(args.ctest_args)

    run_dirs, ctest_failed = [], []
    for n in args.threads:
        run_dir, code = run_ctest(build_dir, n, args.jobs, extra)
        run_dirs.append(run_dir)
        if code != 0:
            ctest_failed.append(n)

    failures = compare_runs(run_dirs, args.skip, args.last_digits, args.rel_tolerance)
    print()
    if ctest_failed:
        print(f"CTest failed with OMP_NUM_THREADS = {', '.join(map(str, ctest_failed))} (see above)")
    print(f"{failures} output file(s) differ between thread counts {args.threads}")
    sys.exit(1 if failures or ctest_failed else 0)


if __name__ == "__main__":
    main()
