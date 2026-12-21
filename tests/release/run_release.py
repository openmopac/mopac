#!/usr/bin/env python3
# Molecular Orbital PACkage (MOPAC)
# Copyright 2021 Virginia Polytechnic Institute and State University
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#    http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
"""MOPAC release test suite: compare a candidate build with a reference build.

Run before each release and before merging a large wave of pull requests, on a workstation
or a cluster node rather than in GitHub CI. Standard-library Python; the comparisons of
whole output files call tests/thread_invariance.py, which needs NumPy (give --python).

Sections (see README.md):
  threads  standard ctest suite at several thread counts; outputs compared across thread
           counts (each build) and between the two builds
  fd       finite-difference gradient matrix (tests/consistency/fdcheck.py), both builds
  checked  standard suite in checked (-fcheck=all, snan, FP traps) and AddressSanitizer builds
  large    medium/large systems (tests/release/large_systems.json): heats, gradient norms,
           SCF iterations and time per geometry step after the first
  heats    heat-of-formation survey over data/normal: heats, dipoles, IPs at fixed geometry

Every step writes JSON into <work>/results; `report` turns them into one markdown file.

  run_release.py setup   --work W --ref origin/main --cand local-all [--repo DIR]
  run_release.py build   --work W [--variants release checked asan] [-j 8]
  run_release.py threads --work W [--threads 1 4 16]
  run_release.py fd      --work W [-j 8]
  run_release.py checked --work W
  run_release.py large   prepare|run|plan|slurm ...
  run_release.py heats   prepare|run ...
  run_release.py report  --work W [--out FILE]
  run_release.py all     --work W ...       (setup, build, threads, fd, checked, report)
"""
import argparse
import concurrent.futures
import datetime
import glob
import json
import os
import platform
import re
import shlex
import shutil
import subprocess
import sys
import threading
import time

HERE = os.path.dirname(os.path.abspath(__file__))
BUILDS = ('ref', 'cand')
VARIANTS = ('release', 'checked', 'asan')
CHECKED_FLAGS = '-g -O0 -fcheck=all -finit-real=snan -ffpe-trap=invalid,zero,overflow -fbacktrace'
ASAN_FLAGS = '-g -O1 -fsanitize=address -fno-omit-frame-pointer'
# gfortran 14+ refuses -finit-real=snan for these two files (an initialised local and an automatic
# array in one declaration); the checked build compiles them without that flag, via a wrapper.
NO_SNAN_FILES = ('forces/deritr.F90', 'corrections/Hydrogen_bond_corrections.F90')
DEFAULT_NOTES = os.path.expanduser('~/Work/MOPAC/mopac-dev-notes/notes')

# tolerances
HEAT_TOL = 0.01          # kcal/mol: heat survey and step-1 heats of the large set
DIPOLE_TOL = 0.01        # Debye
IP_TOL = 0.001           # eV
GNORM_REL_TOL = 1e-3     # step-1 gradient norm, relative
STEP_TIME_TOL = 0.10     # flag a candidate step time more than 10 % slower than the reference

FD_RANK = {'pass': 0, 'noise': 0, 'xfail': 1, 'noisy': 2, 'fail': 2, 'error': 3}


# ----------------------------------------------------------------------------- utilities

def now():
    return datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')


def log(msg):
    print(f'[{datetime.datetime.now().strftime("%H:%M:%S")}] {msg}', flush=True)


def run(cmd, logfile, cwd=None, env=None, timeout=None):
    """Run cmd with stdout and stderr appended to logfile; returns (exit code, seconds)."""
    os.makedirs(os.path.dirname(logfile), exist_ok=True)
    t0 = time.time()
    with open(logfile, 'a') as f:
        f.write(f'\n### {now()} {shlex.join(cmd)}  (cwd {cwd or os.getcwd()})\n')
        f.flush()
        try:
            p = subprocess.run(cmd, cwd=cwd, env=env, stdout=f, stderr=subprocess.STDOUT, timeout=timeout)
            code = p.returncode
        except subprocess.TimeoutExpired:
            f.write(f'\n### TIMEOUT after {timeout} s\n')
            code = -999
    return code, time.time() - t0


def load_json(path, default=None):
    if not os.path.exists(path):
        return default
    with open(path) as f:
        return json.load(f)


def save_json(path, data):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(data, f, indent=1, sort_keys=True)
    os.replace(tmp, path)


def read_jsonl(path):
    rows = []
    if os.path.exists(path):
        with open(path) as f:
            for line in f:
                line = line.strip()
                if line:
                    rows.append(json.loads(line))
    return rows


class Work:
    """The work directory: sources, builds, logs and results of one release-suite run."""

    def __init__(self, path):
        self.path = os.path.abspath(path)
        self.config_file = os.path.join(self.path, 'config.json')
        self.config = load_json(self.config_file, {})

    def save(self):
        save_json(self.config_file, self.config)

    def p(self, *parts):
        return os.path.join(self.path, *parts)

    def src(self, b):
        return self.config['builds'][b]['src']

    def build_dir(self, b, variant):
        return self.p('builds', b, variant)

    def mopac(self, b, variant='release'):
        return os.path.join(self.build_dir(b, variant), 'mopac')

    def result(self, name):
        return self.p('results', name)

    @property
    def python(self):
        return self.config.get('python', sys.executable)

    @property
    def jobs(self):
        return self.config.get('jobs', max(1, (os.cpu_count() or 2) // 2))


def add_work(p):
    p.add_argument('--work', required=True, help='work directory of this release-suite run')


# ----------------------------------------------------------------------------- setup

def git(repo, *args):
    return subprocess.run(['git', '-C', repo, *args], check=True, capture_output=True, text=True).stdout.strip()


def describe_src(src):
    """Commit, branch and state of a source tree: from git, or from the .release_source.json that
    `export` writes next to a plain copy (e.g. a tarball unpacked on a cluster)."""
    info = {'src': src}
    label = os.path.join(src, '.release_source.json')
    if os.path.exists(label):
        info.update(load_json(label))
        info['src'] = src
        return info
    try:
        info['commit'] = git(src, 'rev-parse', 'HEAD')
        info['branch'] = git(src, 'rev-parse', '--abbrev-ref', 'HEAD')
        info['dirty'] = bool(git(src, 'status', '--porcelain', '--untracked-files=no'))
    except (subprocess.CalledProcessError, FileNotFoundError):
        pass
    return info


def cmd_setup(args):
    """Record the two sources: an existing directory each, or a git ref exported with git archive."""
    w = Work(args.work)
    os.makedirs(w.path, exist_ok=True)
    builds = {}
    for b in BUILDS:
        src_dir = getattr(args, f'{b}_src')
        ref = getattr(args, b)
        if src_dir:
            info = describe_src(os.path.abspath(src_dir))
        elif ref:
            if not args.repo:
                sys.exit('--repo is needed to export a git ref')
            commit = git(args.repo, 'rev-parse', f'{ref}^{{commit}}')
            dest = w.p('src', b)
            if os.path.exists(dest):
                shutil.rmtree(dest)
            os.makedirs(dest)
            # a plain export: no worktree to clean up afterwards, and the commit is recorded here
            archive = subprocess.Popen(['git', '-C', args.repo, 'archive', commit], stdout=subprocess.PIPE)
            subprocess.run(['tar', '-x', '-C', dest], stdin=archive.stdout, check=True)
            archive.wait()
            info = {'src': dest, 'commit': commit, 'branch': ref, 'dirty': False, 'repo': os.path.abspath(args.repo),
                    'subject': git(args.repo, 'log', '-1', '--format=%s', commit)}
        else:
            sys.exit(f'give --{b} REF or --{b}-src DIR')
        builds[b] = info
        log(f"{b}: {info['src']} {info.get('branch', '')} {info.get('commit', '?')[:10]}"
            + (' (uncommitted changes)' if info.get('dirty') else ''))
    w.config.update(builds=builds, python=args.python or w.config.get('python', sys.executable),
                    jobs=args.jobs or w.config.get('jobs', max(1, (os.cpu_count() or 2) // 2)),
                    host=platform.node(), machine=f'{platform.system()} {platform.machine()}',
                    cpus=os.cpu_count(), created=w.config.get('created', now()))
    if args.thread_invariance:
        w.config['thread_invariance'] = os.path.abspath(args.thread_invariance)
    w.save()


def cmd_export(args):
    """A git ref as a tarball with its .release_source.json label, to unpack on another machine."""
    commit = git(args.repo, 'rev-parse', f'{args.ref}^{{commit}}')
    label = {'commit': commit, 'branch': args.ref, 'dirty': False, 'repo': os.path.abspath(args.repo),
             'subject': git(args.repo, 'log', '-1', '--format=%s', commit)}
    tmp = args.out + '.label'
    os.makedirs(tmp, exist_ok=True)
    with open(os.path.join(tmp, '.release_source.json'), 'w') as f:
        json.dump(label, f, indent=1)
    with open(args.out + '.tar', 'wb') as f:
        subprocess.run(['git', '-C', args.repo, 'archive', commit], stdout=f, check=True)
    subprocess.run(['tar', '-rf', args.out + '.tar', '-C', tmp, '.release_source.json'], check=True)
    shutil.rmtree(tmp)
    log(f'{args.out}.tar: {args.ref} {commit[:10]} {label["subject"]}')


# ----------------------------------------------------------------------------- build

def fortran_compiler(args):
    return args.fc or shutil.which('gfortran') or 'gfortran'


def write_nosnan_wrapper(w, fc):
    path = w.p('tools', 'fc_nosnan')
    os.makedirs(os.path.dirname(path), exist_ok=True)
    pattern = '|'.join(f'*{f}*' for f in NO_SNAN_FILES)
    with open(path, 'w') as f:
        f.write(f"""#!/bin/sh
# Compiler wrapper for the checked build (written by tests/release/run_release.py):
# gfortran 14+ refuses -finit-real=snan for {', '.join(NO_SNAN_FILES)},
# so those two files are compiled without it; everything else gets the flags unchanged.
case "$*" in
  {pattern})
    for a do
      shift
      [ "$a" = "-finit-real=snan" ] || set -- "$@" "$a"
    done ;;
esac
exec {shlex.quote(fc)} "$@"
""")
    os.chmod(path, 0o755)
    return path


def asan_available(w, fc):
    """gfortran on macOS (Homebrew) ships no libasan: probe with a two-line program."""
    d = w.p('tools', 'asan_probe')
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, 't.f90'), 'w') as f:
        f.write('program t\nprint *, 1\nend program t\n')
    p = subprocess.run([fc, '-fsanitize=address', 't.f90', '-o', 't'], cwd=d, capture_output=True, text=True)
    if p.returncode != 0:
        lines = p.stderr.strip().splitlines() or ['link failed']
        return False, next((x.strip() for x in lines if 'asan' in x.lower()), lines[-1])
    p = subprocess.run(['./t'], cwd=d, capture_output=True, text=True, env=dict(os.environ, ASAN_OPTIONS='detect_leaks=0'))
    return p.returncode == 0, (p.stderr.strip().splitlines() or [''])[-1]


def cmake_args_for(w, args, variant):
    fc = fortran_compiler(args)
    common = ['-DCMAKE_Fortran_COMPILER=' + fc, '-DPython3_EXECUTABLE=' + w.python] + (args.cmake_arg or [])
    if variant == 'release':
        return common + ['-DCMAKE_BUILD_TYPE=Release']
    if variant == 'checked':
        wrapper = write_nosnan_wrapper(w, fc)
        return [a for a in common if not a.startswith('-DCMAKE_Fortran_COMPILER=')] + [
            '-DCMAKE_Fortran_COMPILER=' + wrapper, '-DCMAKE_BUILD_TYPE=Debug',
            '-DCMAKE_Fortran_FLAGS_DEBUG=' + CHECKED_FLAGS]
    if variant == 'asan':
        return common + ['-DCMAKE_BUILD_TYPE=Debug', '-DCMAKE_Fortran_FLAGS_DEBUG=' + ASAN_FLAGS,
                         '-DCMAKE_C_FLAGS_DEBUG=' + ASAN_FLAGS,
                         '-DCMAKE_EXE_LINKER_FLAGS=-fsanitize=address',
                         '-DCMAKE_SHARED_LINKER_FLAGS=-fsanitize=address']
    raise ValueError(variant)


def cmd_build(args):
    w = Work(args.work)
    jobs = args.jobs or w.jobs
    results = load_json(w.result('build.json'), {})
    fc = fortran_compiler(args)
    try:
        results['compiler'] = subprocess.run([fc, '--version'], capture_output=True, text=True).stdout.splitlines()[0]
    except (OSError, IndexError):
        results['compiler'] = fc
    for variant in args.variants:
        skip = None
        if variant == 'asan':
            ok, why = asan_available(w, fc)
            if not ok:
                skip = f'no AddressSanitizer runtime for {fc}: {why}'
        for b in args.builds:
            key = f'{b}/{variant}'
            if skip:
                results[key] = {'status': 'skip', 'reason': skip}
                log(f'build {key}: skipped, {skip}')
                continue
            bdir = w.build_dir(b, variant)
            os.makedirs(bdir, exist_ok=True)
            logf = w.p('logs', f'build_{b}_{variant}.log')
            if not os.path.exists(os.path.join(bdir, 'CMakeCache.txt')):
                code, t1 = run(['cmake', '-S', w.src(b), '-B', bdir] + cmake_args_for(w, args, variant), logf)
                if code:
                    results[key] = {'status': 'fail', 'reason': f'cmake failed, see {logf}'}
                    log(f'build {key}: cmake FAILED (see {logf})')
                    save_json(w.result('build.json'), results)
                    continue
            log(f'build {key}: building with -j {jobs}')
            code, t2 = run(['cmake', '--build', bdir, '-j', str(jobs)], logf)
            results[key] = {'status': 'ok' if code == 0 and os.path.exists(w.mopac(b, variant)) else 'fail',
                            'seconds': round(t2, 1), 'dir': bdir, 'log': logf}
            log(f"build {key}: {results[key]['status']} in {t2:.0f} s")
            save_json(w.result('build.json'), results)
    save_json(w.result('build.json'), results)


def build_ok(w, b, variant):
    r = load_json(w.result('build.json'), {}).get(f'{b}/{variant}')
    return r and r.get('status') == 'ok', (r or {}).get('reason', 'not built')


# ----------------------------------------------------------------------------- ctest output parsing

CTEST_SUMMARY = re.compile(r'(\d+)% tests passed, (\d+) tests? failed out of (\d+)')
CTEST_FAILED = re.compile(r'^\s*\d+ - (\S+) \((.+)\)\s*$')


def parse_ctest(text):
    """Totals and failed tests from ctest's own summary."""
    m = None
    for m in CTEST_SUMMARY.finditer(text):
        pass
    out = {'passed': None, 'failed': None, 'total': None, 'failed_tests': {}}
    if m:
        total, failed = int(m.group(3)), int(m.group(2))
        out.update(total=total, failed=failed, passed=total - failed)
        tail = text[m.end():]
        if 'The following tests FAILED:' in tail:
            for line in tail.split('The following tests FAILED:', 1)[1].splitlines():
                f = CTEST_FAILED.match(line)
                if f:
                    out['failed_tests'][f.group(1)] = f.group(2)
    return out


REASONS = [
    (re.compile(r'ERROR: AddressSanitizer: (\S+)'), 'ASan {0}'),
    (re.compile(r'Fortran runtime error: (.+)'), '{0}'),
    (re.compile(r'Program received signal (\w+)'), 'signal {0}'),
    (re.compile(r'(ERROR: (?:output file size mismatch|numerical heat mismatch|string mismatch|type mismatch)[^\n]{0,80})'),
     '{0}'),
]
WHERE = [
    re.compile(r'At line (\d+) of file (\S+)'),
    # Linux gfortran backtrace: "#3  0x55... in __ef_MOD_formd" then "\tat /path/ef.F90:1413";
    # ASan: "#3 0x55... in formd /path/ef.F90:1413". On macOS gfortran prints bare addresses.
    re.compile(r'#\d+\s+0x[0-9a-f]+ in (\S+)\s+(?:at )?(\S+\.[fF]90:\d+)'),
]


def ctest_failure_reasons(build_dir):
    """Why each failed test failed, from Testing/Temporary/LastTest.log."""
    path = os.path.join(build_dir, 'Testing', 'Temporary', 'LastTest.log')
    reasons = {}
    if not os.path.exists(path):
        return reasons
    with open(path, errors='replace') as f:
        text = f.read()
    for m in re.finditer(r'^\d+/\d+ Testing: (\S+)\n(.*?)^"\1" end time', text, re.S | re.M):
        name, body = m.group(1), m.group(2)
        if 'Test Passed.' in body:
            continue
        why = ''
        for rx, fmt in REASONS:
            r = rx.search(body)
            if r:
                why = fmt.format(*r.groups())
                break
        for rx in WHERE:
            r = rx.search(body)
            if r:
                why += ' at ' + ' '.join(r.groups())
                break
        reasons[name] = why.strip() or 'see LastTest.log'
    return reasons


# ----------------------------------------------------------------------------- section 1: threads

def find_thread_invariance(w):
    for path in (w.config.get('thread_invariance'),
                 os.path.join(w.src('cand'), 'tests', 'thread_invariance.py'),
                 os.path.join(HERE, '..', 'thread_invariance.py')):
        if path and os.path.exists(path):
            return os.path.abspath(path)
    sys.exit('tests/thread_invariance.py not found (CI safety-net PR); give it with setup --thread-invariance')


def stage_thread_invariance(w, ti, b):
    """thread_invariance.py imports compare_output.py from its own directory. Each build must be
    parsed with its own compare_output.py (which knows that build's output, e.g. the skipped
    PARALLEL EFFICIENCY line), so the tool is copied next to that build's parser."""
    d = w.p('tools', f'ti_{b}')
    os.makedirs(d, exist_ok=True)
    shutil.copy(ti, os.path.join(d, 'thread_invariance.py'))
    shutil.copy(os.path.join(w.src(b), 'tests', 'compare_output.py'), os.path.join(d, 'compare_output.py'))
    return os.path.join(d, 'thread_invariance.py')


def parse_thread_invariance(text):
    """FAIL/ok lines of thread_invariance.py, grouped by the run being compared."""
    comparisons = []
    cur = None
    for line in text.splitlines():
        m = re.match(r'=== comparing (\S+) against (\S+): (\d+) output files', line)
        if m:
            cur = {'run': m.group(1), 'ref': m.group(2), 'files': int(m.group(3)), 'ok': 0, 'fail': {}}
            comparisons.append(cur)
            continue
        if cur is None:
            continue
        if line.startswith('ok   '):
            cur['ok'] += 1
        elif line.startswith('FAIL '):
            name = line[5:].strip()
            detail = ''
            if ': ' in name and (name.endswith(cur['run']) or 'could not be parsed' in name):
                name, detail = name.split(': ', 1)
            cur['fail'][name] = [detail] if detail else []
            cur['_last'] = name
        elif line.startswith('     ') and cur.get('_last'):
            cur['fail'][cur['_last']].append(line.strip())
    for c in comparisons:
        c.pop('_last', None)
    return comparisons


KEY_NUMBERS = [
    ('heat', re.compile(r'(?:FINAL|CURRENT VALUE OF) HEAT OF FORMATION\s*=\s*([-\d.]+)'), 1e-4),
    ('total energy', re.compile(r'TOTAL ENERGY\s*=\s*([-\d.]+)\s*EV'), 1e-4),
    ('gradient norm', re.compile(r'GRADIENT NORM\s*=\s*([-\d.]+)'), 1e-3),
    ('IP', re.compile(r'IONIZATION POTENTIAL\s*=\s*([-\d.]+)'), 1e-4),
    ('dipole', re.compile(r'^ SUM\s+[-\d.]+\s+[-\d.]+\s+[-\d.]+\s+([-\d.]+)'), 1e-3),
]


def key_numbers(path):
    """The headline numbers of an output, in order: robust to layout changes between builds."""
    out = {}
    with open(path, errors='replace') as f:
        for line in f:
            for name, rx, _ in KEY_NUMBERS:
                m = rx.search(line)
                if m:
                    try:
                        out.setdefault(name, []).append(float(m.group(1)))
                    except ValueError:
                        pass
    return out


def compare_key_numbers(ref_dir, cand_dir):
    """Headline numbers of every output present in both runs; returns the differences."""
    diffs, compared = [], 0
    for root, _, files in os.walk(ref_dir):
        for f in files:
            if not f.endswith('.out'):
                continue
            rel = os.path.relpath(os.path.join(root, f), ref_dir)
            other = os.path.join(cand_dir, rel)
            if not os.path.exists(other):
                continue
            compared += 1
            a, b = key_numbers(os.path.join(root, f)), key_numbers(other)
            for name, _, tol in KEY_NUMBERS:
                va, vb = a.get(name, []), b.get(name, [])
                if len(va) != len(vb):
                    # reduced output prints some numbers once instead of per step: compare the last
                    if va and vb and abs(va[-1] - vb[-1]) > tol:
                        diffs.append({'file': rel, 'what': f'last {name}', 'ref': va[-1], 'cand': vb[-1]})
                    elif bool(va) != bool(vb):
                        diffs.append({'file': rel, 'what': f'{name}: printed {len(va)} vs {len(vb)} times',
                                      'ref': None, 'cand': None})
                    continue
                for k, (x, y) in enumerate(zip(va, vb)):
                    if abs(x - y) > tol:
                        diffs.append({'file': rel, 'what': name + (f' #{k + 1}' if len(va) > 1 else ''),
                                      'ref': x, 'cand': y})
                        break
    return {'compared': compared, 'diffs': diffs}


def cmd_threads(args):
    w = Work(args.work)
    ti = find_thread_invariance(w)
    jobs = args.jobs or w.jobs
    ctest_args = '-LE release' + (f' -R {args.subset}' if args.subset else '') + (f' {args.ctest_args}' if args.ctest_args else '')
    res = {'threads': args.threads, 'ctest_args': ctest_args, 'tool': ti, 'builds': {}, 'started': now()}
    for b in BUILDS:
        ok, why = build_ok(w, b, 'release')
        if not ok:
            res['builds'][b] = {'status': 'not run', 'reason': why}
            continue
        bdir = w.build_dir(b, 'release')
        logf = w.p('logs', f'threads_{b}.log')
        if os.path.exists(logf):
            os.remove(logf)
        log(f'threads {b}: ctest at OMP_NUM_THREADS = {args.threads}, -j {jobs}')
        code, secs = run([w.python, stage_thread_invariance(w, ti, b), bdir, '--threads', *map(str, args.threads), '-j', str(jobs),
                          f'--ctest-args={ctest_args}'], logf)
        with open(logf, errors='replace') as f:
            text = f.read()
        per_threads = {}
        for seg in re.split(r'^=== OMP_NUM_THREADS=', text, flags=re.M)[1:]:
            n = seg.split(':', 1)[0]
            per_threads[n] = parse_ctest(seg.split('=== comparing', 1)[0])
        # failure reasons apply to the last ctest run only (LastTest.log is per run): keep them per run dir
        for n in per_threads:
            lt = os.path.join(bdir, 'thread-runs', f't{n}', 'LastTest.log')
            if os.path.exists(lt):
                tmp = w.p('tmp', b, f't{n}', 'Testing', 'Temporary')
                os.makedirs(tmp, exist_ok=True)
                shutil.copy(lt, os.path.join(tmp, 'LastTest.log'))
                reasons = ctest_failure_reasons(w.p('tmp', b, f't{n}'))
                for t in per_threads[n]['failed_tests']:
                    per_threads[n]['failed_tests'][t] += f"; {reasons.get(t, '')}".rstrip('; ')
        res['builds'][b] = {'exit': code, 'seconds': round(secs, 1), 'ctest': per_threads,
                            'thread_diffs': parse_thread_invariance(text), 'log': logf}
        log(f'threads {b}: exit {code} in {secs:.0f} s')
    # the two builds against each other, at the first thread count
    t0 = args.threads[0]
    dirs = [os.path.join(w.build_dir(b, 'release'), 'thread-runs', f't{t0}') for b in BUILDS]
    if all(os.path.isdir(d) for d in dirs):
        logf = w.p('logs', 'threads_cross.log')
        if os.path.exists(logf):
            os.remove(logf)
        code, _ = run([w.python, stage_thread_invariance(w, ti, 'cand'), '--compare', *dirs], logf)
        with open(logf, errors='replace') as f:
            res['cross'] = (parse_thread_invariance(f.read()) or [{}])[0]
        res['cross']['threads'] = t0
        res['cross']['log'] = logf
        res['cross_keys'] = compare_key_numbers(*dirs)
    res['finished'] = now()
    res['status'] = status_threads(res)
    save_json(w.result('threads.json'), res)
    log(f"threads: {res['status']}")


def status_threads(res):
    cand = res['builds'].get('cand', {})
    if 'ctest' not in cand:
        return 'NOT RUN'
    ref_failed = set()
    for r in res['builds'].get('ref', {}).get('ctest', {}).values():
        ref_failed |= set(r['failed_tests'])
    new_fail = any(set(r['failed_tests']) - ref_failed for r in cand['ctest'].values())
    thread_diff = any(c['fail'] for c in cand.get('thread_diffs', []))
    if new_fail or thread_diff or any(r['total'] is None for r in cand['ctest'].values()):
        return 'FAIL'
    if any(r['failed_tests'] for r in cand['ctest'].values()) or res.get('cross', {}).get('fail'):
        return 'REVIEW'
    return 'PASS'


# ----------------------------------------------------------------------------- section 2: FD matrix

def find_fdcheck(w):
    for b in ('cand', 'ref'):
        path = os.path.join(w.src(b), 'tests', 'consistency', 'fdcheck.py')
        if os.path.exists(path):
            return path
    sys.exit('tests/consistency/fdcheck.py (PR #355) is in neither source')


def cmd_fd(args):
    w = Work(args.work)
    fd = find_fdcheck(w)
    jobs = args.jobs or w.jobs
    results = w.result('fd.jsonl')
    cmd = [sys.executable, fd, 'matrix', '-j', str(jobs), '--results', results,
           '--report', w.result('fd_report.md')]
    labels = []
    for b in BUILDS:
        ok, why = build_ok(w, b, 'release')
        if ok:
            cmd += ['--mopac', f'{b}={w.mopac(b)}']
            labels.append(b)
    if args.methods:
        cmd += ['--methods', args.methods]
    if args.systems:
        cmd += ['--systems', args.systems]
    log(f'fd: {fd} for {labels}, -j {jobs}')
    code, secs = run(cmd, w.p('logs', 'fd.log'))
    summary = summarize_fd(read_jsonl(results), labels)
    summary.update(exit=code, seconds=round(secs, 1), tool=fd, methods=args.methods, systems=args.systems,
                   finished=now())
    save_json(w.result('fd.json'), summary)
    log(f"fd: {summary['status']} in {secs:.0f} s")


def summarize_fd(rows, labels):
    last = {}
    for r in rows:
        last[(r.get('build'), r['id'])] = r
    ids = sorted({i for (_, i) in last})
    counts = {b: {} for b in labels}
    for (b, i), r in last.items():
        if b in counts:
            counts[b][r['status']] = counts[b].get(r['status'], 0) + 1
    changes = []
    for i in ids:
        rr, rc = last.get(('ref', i)), last.get(('cand', i))
        if not (rr and rc) or 'n/a' in (rr['status'], rc['status']):
            continue
        a, c = FD_RANK.get(rr['status'], 3), FD_RANK.get(rc['status'], 3)
        if a != c:
            changes.append({'id': i, 'ref': rr['status'], 'cand': rc['status'],
                            'kind': 'regression' if c > a else 'improvement',
                            'ref_max': [rr.get('max_atom'), rr.get('max_Tv')],
                            'cand_max': [rc.get('max_atom'), rc.get('max_Tv')],
                            'cand_known': rc.get('known')})
    cand_bad = sorted(i for (b, i), r in last.items() if b == 'cand' and r['status'] in ('fail', 'noisy', 'error'))
    if 'cand' not in labels or not any(b == 'cand' for b, _ in last):
        status = 'NOT RUN'
    elif any(c['kind'] == 'regression' for c in changes):
        status = 'FAIL'
    elif cand_bad:
        status = 'REVIEW'
    else:
        status = 'PASS'
    return {'status': status, 'cases': len(ids), 'counts': counts, 'changes': changes, 'cand_bad': cand_bad}


# ----------------------------------------------------------------------------- section 3: checked builds

def cmd_checked(args):
    w = Work(args.work)
    jobs = args.jobs or w.jobs
    res = {'variants': {}, 'threads': args.threads, 'started': now()}
    for variant in ('checked', 'asan'):
        vres = {}
        for b in BUILDS:
            ok, why = build_ok(w, b, variant)
            if not ok:
                vres[b] = {'status': 'skip' if 'AddressSanitizer' in why else 'not run', 'reason': why}
                continue
            bdir = w.build_dir(b, variant)
            logf = w.p('logs', f'{variant}_{b}.log')
            if os.path.exists(logf):
                os.remove(logf)
            env = dict(os.environ, OMP_NUM_THREADS=str(args.threads),
                       ASAN_OPTIONS='detect_leaks=0:abort_on_error=0:print_summary=1')
            cmd = ['ctest', '--output-on-failure', '-j', str(jobs), '-LE', 'release', '--timeout', str(args.timeout)]
            if args.subset:
                cmd += ['-R', args.subset]
            log(f'{variant} {b}: ctest -j {jobs}, OMP_NUM_THREADS={args.threads}')
            code, secs = run(cmd, logf, cwd=bdir, env=env)
            with open(logf, errors='replace') as f:
                summary = parse_ctest(f.read())
            reasons = ctest_failure_reasons(bdir)
            for t in summary['failed_tests']:
                summary['failed_tests'][t] = f"{summary['failed_tests'][t]}: {reasons.get(t, '')}".rstrip(': ')
            vres[b] = dict(summary, exit=code, seconds=round(secs, 1), log=logf)
            log(f"{variant} {b}: {summary['passed']}/{summary['total']} passed in {secs:.0f} s")
        ref_f = set(vres.get('ref', {}).get('failed_tests', {}))
        cand_f = set(vres.get('cand', {}).get('failed_tests', {}))
        vres['new_failures'] = sorted(cand_f - ref_f) if 'failed_tests' in vres.get('ref', {}) else sorted(cand_f)
        vres['fixed'] = sorted(ref_f - cand_f)
        vres['pre_existing'] = sorted(ref_f & cand_f)
        res['variants'][variant] = vres
    checked_status(res)
    res['finished'] = now()
    save_json(w.result('checked.json'), res)
    log(f"checked: {res['status']}")


# A failure in the checked or ASan build is a defect only when the build itself reported one: a
# sanitizer report, a Fortran runtime error, a signal or a timeout.  A bare output mismatch (e.g. a
# PARAM run that takes another path at -O1) is REVIEW.
DEFECT = re.compile(r'ASan|AddressSanitizer|UndefinedBehavior|runtime error|Fortran runtime|signal|SIG[A-Z]+|'
                    r'Segmentation|Floating-point|Timeout|timed out|Illegal instruction|Abort', re.I)


def checked_status(res):
    """Status of each variant and of the section, from the stored results (so the report re-judges
    results written by an older driver)."""
    for vres in res.get('variants', {}).values():
        cand = vres.get('cand', {})
        failed = cand.get('failed_tests', {})
        defects = [t for t in vres.get('new_failures', []) if DEFECT.search(failed.get(t, ''))]
        vres['new_defects'] = defects
        if 'total' not in cand:
            vres['status'] = 'SKIP' if cand.get('status') == 'skip' else 'NOT RUN'
        elif defects or cand['total'] is None:
            vres['status'] = 'FAIL'
        elif failed:
            vres['status'] = 'REVIEW'
        else:
            vres['status'] = 'PASS'
    st = [v['status'] for v in res.get('variants', {}).values()]
    res['status'] = next((s for s in ('FAIL', 'REVIEW', 'PASS', 'SKIP') if s in st), 'NOT RUN')
    return res


# ----------------------------------------------------------------------------- section 4: large systems

def load_manifest(path):
    m = load_json(path)
    if m is None:
        sys.exit(f'no manifest {path}')
    d = m.get('defaults', {})
    cases = []
    for c in m['cases']:
        cases.append(dict(d, **c))
    return m, cases


def make_large_input(case, nt, dest):
    """The .mop file of one case: keywords from the manifest, geometry from an xyz or a mop file."""
    kw = f"{case['keywords']} CYCLES={case['cycles']} THREADS={nt} {case.get('extra', '')}".split()
    title = case.get('title', case['name'])
    path = os.path.expanduser(case['path'])
    with open(path) as f:
        lines = f.read().splitlines()
    if path.endswith('.xyz'):
        n = int(lines[0].split()[0])
        geo = []
        for line in lines[2:2 + n]:
            el, x, y, z = line.split()[:4]
            geo.append(f' {el:2s} {float(x):14.8f} 1 {float(y):14.8f} 1 {float(z):14.8f} 1')
        body = [' '.join(kw), title, f'from {path} ({n} atoms)'] + geo
    else:
        first = lines[0]
        if first.rstrip().endswith('+') or ' & ' in first + ' ' or first.rstrip().endswith('&'):
            raise SystemExit(f'{path}: continued keyword lines are not supported')
        body = [' '.join(kw)] + lines[1:]
    with open(dest, 'w') as f:
        f.write('\n'.join(body) + '\n')


ITER_LINE = re.compile(r'^ ITER(?:ATION|\.)\s*(\d+)\s+PLS=.*?ENERGY\s+(\S+)')


def parse_large_output(out, timefile=None):
    """Steps of a CYCLES run, with the SCFs of each step, final heat and peak memory.

    CYCLE: lines give the time, gradient norm and heat (to 0.1 kcal/mol only) of each step.
    With PL, every SCF iteration is printed with its energy to 1e-6; the iteration counter
    restarts at each SCF, which separates the SCFs. The energy of the last iteration of the
    first SCF (at the input geometry) is the precise number compared between builds.
    """
    r = {'steps': [], 'normal_end': False}
    scfs = []          # SCFs since the last CYCLE line: [iterations, last energy]
    if not os.path.exists(out):
        r['error'] = 'no output'
        return r
    with open(out, errors='replace') as f:
        for line in f:
            m = ITER_LINE.match(line)
            if m:
                n = int(m.group(1))
                if not scfs or n <= scfs[-1][0]:
                    scfs.append([0, None])
                scfs[-1][0] = n
                try:
                    scfs[-1][1] = float(m.group(2).replace('D', 'E'))
                except ValueError:
                    pass
                if 'first_scf_energy' not in r and len(scfs) == 1 and not r['steps']:
                    r['_first'] = scfs[0][1]
                continue
            if line.startswith(' CYCLE:'):
                m = re.search(r'TIME:\s*([\d.]+).*GRAD\.:\s*([-\d.]+)\s+HEAT:\s*([-\d.]+)', line)
                if m:
                    r['steps'].append({'time': float(m.group(1)), 'gnorm': float(m.group(2)),
                                       'heat': float(m.group(3)), 'scf_iter': sum(s[0] for s in scfs),
                                       'scfs': len(scfs)})
                    if len(r['steps']) == 1 and scfs:
                        r['first_scf_energy'] = scfs[0][1]
                scfs = []
            elif 'FINAL HEAT OF FORMATION' in line or 'CURRENT VALUE OF HEAT OF FORMATION' in line:
                m = re.search(r'=\s*([-\d.]+)', line)
                if m:
                    r['final_heat'] = float(m.group(1))
            elif 'GRADIENT NORM' in line and '=' in line:
                m = re.search(r'GRADIENT NORM\s*=\s*([-\d.]+)', line)
                if m:
                    r['final_gnorm'] = float(m.group(1))
            elif 'JOB ENDED NORMALLY' in line:
                r['normal_end'] = True
            elif 'TOTAL JOB TIME' in line:
                r['job_seconds'] = float(line.split()[3])
            elif re.search(r'UNABLE TO ACHIEVE|NOT ACHIEVED|FAILED TO ACHIEVE', line):
                r.setdefault('warnings', []).append(line.strip())
    if 'first_scf_energy' not in r and '_first' in r:
        r['first_scf_energy'] = r['_first']      # a 1SCF run, or no CYCLE line
    r.pop('_first', None)
    if scfs:
        r['scf_iter_after_last_step'] = sum(s[0] for s in scfs)
    later = [s['time'] for s in r['steps'][1:]]
    if later:
        r['step_time_after_first'] = sum(later) / len(later)
    if timefile and os.path.exists(timefile):
        with open(timefile, errors='replace') as f:
            t = f.read()
        m = re.search(r'Maximum resident set size \(kbytes\):\s*(\d+)', t)        # GNU time -v
        if m:
            r['peak_gb'] = int(m.group(1)) / 1024**2
        m = re.search(r'(\d+)\s+maximum resident set size', t)                   # BSD time -l (bytes)
        if m:
            r['peak_gb'] = int(m.group(1)) / 1024**3
    return r


def time_cmd():
    if platform.system() == 'Darwin':
        return ['/usr/bin/time', '-l']
    if os.path.exists('/usr/bin/time'):
        return ['/usr/bin/time', '-v']
    return []


def cmd_large(args):
    w = Work(args.work)
    manifest, cases = load_manifest(args.manifest)
    if args.case:
        cases = [c for c in cases if re.fullmatch(args.case, c['name'])]
    if args.action == 'plan':
        return large_plan(cases, args)
    if args.action == 'slurm':
        return large_slurm(w, cases, args)
    builds = args.builds or list(BUILDS)
    for c in cases:
        if not c.get('enabled', True) and not args.case:
            log(f"large {c['name']}: disabled ({c.get('note', '')})")
            continue
        for b in builds:
            if b == 'ref' and not c.get('ref', True):
                log(f"large {c['name']}: no reference run ({c.get('ref_note', 'reference build cannot run it')})")
                continue
            counts = args.threads or c['threads']
            if args.max_threads:
                counts = sorted({min(n, args.max_threads) for n in counts})
            for nt in counts:
                d = w.p('large', b, f"{c['name']}_t{nt}")
                os.makedirs(d, exist_ok=True)
                inp = os.path.join(d, f"{c['name']}.mop")
                make_large_input(c, nt, inp)
                if args.action == 'prepare':
                    log(f'large: wrote {inp}')
                    continue
                ok, why = build_ok(w, b, 'release')
                if not ok and not args.mopac:
                    log(f'large {b}: {why}')
                    continue
                mopac = (dict(x.split('=', 1) for x in args.mopac).get(b) if args.mopac else None) or w.mopac(b)
                env = dict(os.environ, OMP_NUM_THREADS=str(nt), OPENBLAS_NUM_THREADS='1')
                env.setdefault('OMP_PLACES', 'cores')
                env.setdefault('OMP_PROC_BIND', 'close')
                timef = os.path.join(d, 'time.txt')
                log(f"large {c['name']} {b} t{nt}: {mopac} (watch: mopac_watch.py --host <host> --out {d}/*.out)")
                with open(timef, 'w') as tf:
                    t0 = time.time()
                    p = subprocess.run(time_cmd() + [mopac, os.path.basename(inp)], cwd=d, stdout=tf,
                                       stderr=subprocess.STDOUT)
                    wall = time.time() - t0
                r = parse_large_output(inp[:-4] + '.out', timef)
                r.update(case=c['name'], build=b, threads=nt, exit=p.returncode, wall=round(wall, 1),
                         host=platform.node(), mopac=mopac, finished=now(),
                         commit=w.config['builds'][b].get('commit'))
                save_json(w.result(os.path.join('large', f"{b}__{c['name']}__t{nt}.json")), r)
                log(f"large {c['name']} {b} t{nt}: exit {p.returncode}, {len(r['steps'])} steps, "
                    f"{r.get('step_time_after_first', float('nan')):.1f} s/step after the first")


def ref_factor(c):
    """How much slower the reference build is assumed to be: upstream main runs MOZYME serially
    (chymotrypsin protein, 5 cycles: 481 s stock at 1 thread vs 35 s at 64 threads, i.e. ~14x);
    conventional SCF is mostly threaded BLAS/LAPACK in both."""
    return c.get('est', {}).get('ref_factor', 14 if 'MOZYME' in c['keywords'] else 1.5)


def large_plan(cases, args):
    print('| case | atoms | method | threads | first step | per later step | cycles | cand run | ref run | '
          'peak memory | host |')
    print('|---|---|---|---|---|---|---|---|---|---|---|')
    tot_c = tot_r = 0.0
    for c in cases:
        e = c.get('est', {})
        one = e.get('first_s', 0) + e.get('step_s', 0) * (c['cycles'] - 1)
        ref = one * ref_factor(c) if c.get('ref', True) else None
        if c.get('enabled', True):
            tot_c += one * len(c['threads']) / 3600
            tot_r += (ref or 0) * len(c['threads']) / 3600
        print(f"| {c['name']}{'' if c.get('enabled', True) else ' (disabled)'} | {c.get('atoms', '?'):,} | "
              f"{c['keywords'].split()[0]}{' MOZYME' if 'MOZYME' in c['keywords'] else ' conv.'} | "
              f"{','.join(map(str, c['threads']))} | {fmt_s(e.get('first_s'))} | {fmt_s(e.get('step_s'))} | "
              f"{c['cycles']} | {fmt_s(one)} | {fmt_s(ref) if ref else 'baseline'} | {e.get('mem_gb', '?')} GB | "
              f"{c.get('host', '?')} |")
    print(f'\nenabled cases, one node of 64 cores: candidate {tot_c:.1f} h, reference {tot_r:.1f} h '
          f'(reference = {", ".join(sorted({f"{ref_factor(c):g}x" for c in cases}))} the candidate time)')


def fmt_s(s):
    if s is None:
        return '?'
    if s < 120:
        return f'{s:.0f} s'
    if s < 7200:
        return f'{s / 60:.0f} min'
    return f'{s / 3600:.1f} h'


def large_slurm(w, cases, args):
    """sbatch scripts for ARC (TinkerCliffs AMD nodes): one per case, or one for all with --combine.
    Written, never submitted."""
    d = w.p('slurm')
    os.makedirs(d, exist_ok=True)
    me = os.path.abspath(__file__)
    cases = [c for c in cases if c.get('enabled', True)]
    groups = [cases] if args.combine else [[c] for c in cases]
    for group in groups:
        if not group:
            continue
        nt = max(max(c['threads']) for c in group)
        builds = [b for b in BUILDS if b == 'cand' or any(c.get('ref', True) for c in group)]
        secs = 0
        for c in group:
            e = c.get('est', {})
            one = e.get('first_s', 600) + e.get('step_s', 300) * c['cycles']
            secs += one * len(c['threads']) * (1 + (ref_factor(c) if c.get('ref', True) else 0))
        hours = max(1, int(2 * secs / 3600) + 1)
        mem = max(8, int(2 * max(c.get('est', {}).get('mem_gb', 4) for c in group)) + 4)
        name = group[0]['name'] if len(group) == 1 else args.name
        regex = '|'.join(re.escape(c['name']) for c in group)
        # double quotes, so that e.g. -DCMAKE_PREFIX_PATH=$EBROOTOPENBLAS expands inside the job
        extra_cmake = ' '.join('"--cmake-arg=' + a.replace('"', '\\"') + '"' for a in args.cmake_arg or [])
        path = os.path.join(d, f"large_{name}.slurm")
        with open(path, 'w') as f:
            f.write(f"""#!/bin/bash
#SBATCH -A {args.account}
#SBATCH -p {args.partition}
#SBATCH --nodes=1 --ntasks=1 --cpus-per-task={nt}
#SBATCH --constraint=amd
#SBATCH --mem={mem}G
#SBATCH -t {hours}:00:00
#SBATCH -J rel_{name}
#SBATCH -o {w.p('logs')}/%x-%j.log
# MOPAC release suite, section 4 (large systems): {', '.join(f"{c['name']} ({c.get('atoms', '?')} atoms)" for c in group)}.
# Written by run_release.py large slurm; submit only with Paul's OK.
set -u
module reset > /dev/null 2>&1; module load {args.modules}
echo "node $(hostname) start $(date)"; lscpu | grep -E "Model name|NUMA node\\(s\\)"
# build (or update) the release variants inside the job, never on a login node
python3 {me} build --work {w.path} --variants release --builds {' '.join(builds)} -j {nt} {extra_cmake}
python3 {me} large run --work {w.path} --manifest {os.path.abspath(args.manifest)} --case '{regex}' \\
    --builds {' '.join(builds)}
echo "ALLDONE $(date)"
""")
        log(f'wrote {path}  ({hours} h, {mem} GB, {nt} cores)')


def summarize_large(w, manifest_path, baseline_dir=None):
    rows = {}
    for path in glob.glob(w.result(os.path.join('large', '*.json'))):
        r = load_json(path)
        rows[(r['build'], r['case'], r['threads'])] = r
    base = {}
    if baseline_dir:
        for path in glob.glob(os.path.join(baseline_dir, '*.json')):
            r = load_json(path)
            if r.get('build') == 'cand':
                base[(r['case'], r['threads'])] = r
    if not rows:
        return {'status': 'NOT RUN', 'cases': []}
    out = []
    worst = 'PASS'
    for (b, case, nt), c in sorted(rows.items()):
        if b != 'cand':
            continue
        ref = rows.get(('ref', case, nt)) or base.get((case, nt))
        src = 'ref build' if ('ref', case, nt) in rows else ('baseline' if ref else None)
        e = {'case': case, 'threads': nt, 'cand': c, 'ref': ref, 'ref_source': src, 'flags': []}
        if c['exit'] or not c['normal_end'] or not c['steps']:
            e['flags'].append('candidate did not end normally')
        elif ref and ref.get('steps'):
            ec, er = c.get('first_scf_energy'), ref.get('first_scf_energy')
            if ec is not None and er is not None and abs(ec - er) > max(HEAT_TOL, 1e-8 * abs(er)):
                e['flags'].append(f'first SCF energy {ec - er:+.4f} kcal/mol')
            h1c, h1r = c['steps'][0]['heat'], ref['steps'][0]['heat']
            if abs(h1c - h1r) > max(0.15, 1e-8 * abs(h1r)):     # CYCLE: prints 0.1 kcal/mol
                e['flags'].append(f'step-1 heat {h1c - h1r:+.1f} kcal/mol')
            g1c, g1r = c['steps'][0]['gnorm'], ref['steps'][0]['gnorm']
            if abs(g1c - g1r) > GNORM_REL_TOL * max(abs(g1r), 1.0):
                e['flags'].append(f'step-1 gradient norm {g1c:.3f} vs {g1r:.3f}')
            tc, tr = c.get('step_time_after_first'), ref.get('step_time_after_first')
            if tc and tr and tc > tr * (1 + STEP_TIME_TOL):
                e['flags'].append(f'{100 * (tc / tr - 1):.0f} % slower per step')
        # thread invariance of the candidate at its other thread counts
        for (b2, case2, nt2), c2 in rows.items():
            if b2 == 'cand' and case2 == case and nt2 < nt and c2.get('first_scf_energy') is not None \
                    and c.get('first_scf_energy') is not None:
                d = c['first_scf_energy'] - c2['first_scf_energy']
                if abs(d) > max(HEAT_TOL, 1e-8 * abs(c2['first_scf_energy'])):
                    e['flags'].append(f'first SCF energy differs by {d:+.4f} between {nt2} and {nt} threads')
        if any('did not end' in f or 'between' in f for f in e['flags']):
            worst = 'FAIL'
        elif e['flags'] and worst == 'PASS':
            worst = 'REVIEW'
        out.append(e)
    return {'status': worst, 'cases': out}


# ----------------------------------------------------------------------------- section 5: heat survey

# keywords dropped from the data/normal inputs: the survey is one SCF at the stored geometry
DROP = re.compile(r'^(1SCF|GRAD(IENTS)?|GNORM=.*|EF|BFGS|LBFGS|TS|SIGMA|NLLSQ|OPT|DDMIN=.*|T=.*|DUMP=.*|DEBUG|LARGE|'
                  r'HTML(\(.*\))?|ALLVECS?|BONDS|PARAM|THREADS=.*|PRECISE|NOXYZ|XYZ|INT|SYM(M|METRY)?|LET|GEO-OK)$', re.I)
METHODS = {'PM7', 'PM6', 'PM6-ORG', 'PM6-D3H4', 'PM6-D3H4X', 'PM6-D3', 'PM6-DH+', 'PM6-DH2', 'AM1', 'RM1', 'PM3',
           'MNDO', 'PM7-TS'}


def survey_keywords(kw_line, method=None):
    words = []
    have_method = False
    for w_ in kw_line.split():
        if DROP.match(w_):
            continue
        if w_.upper() in METHODS:
            have_method = True
            if method:
                w_ = method
        words.append(w_)
    if not have_method:
        words.insert(0, method or 'PM7')
    return ' '.join(words + ['1SCF', 'GEO-OK', 'LET', 'THREADS=1'])


REF_VALUE = re.compile(r'(?<![A-Za-z<])(H|D|I)=\s*([-+]?\d+\.?\d*)')


def cmd_heats(args):
    w = Work(args.work)
    hdir = w.p('heats')
    index_file = os.path.join(hdir, 'index.json')
    if args.action == 'prepare':
        src = args.data or os.path.join(w.src('cand'), 'data', 'normal')
        files = sorted(f for f in os.listdir(src) if f.lower().endswith('.mop'))
        os.makedirs(os.path.join(hdir, 'inputs'), exist_ok=True)
        index, skipped = [], []
        for k, name in enumerate(files):
            with open(os.path.join(src, name), errors='replace') as f:
                lines = f.read().splitlines()
            i = 0
            while i < len(lines) and lines[i].startswith('*'):
                i += 1
            if i + 3 >= len(lines):
                skipped.append(name)
                continue
            refs = {m.group(1): float(m.group(2)) for m in REF_VALUE.finditer(lines[i + 2])}
            tag = f'm{k:05d}'
            with open(os.path.join(hdir, 'inputs', tag + '.mop'), 'w') as f:
                f.write('\n'.join([survey_keywords(lines[i], args.method)] + lines[i + 1:]) + '\n')
            atoms = [x.split()[0] for x in lines[i + 3:] if x.strip() and not x.startswith('*')]
            elements = sorted({re.sub(r'[^A-Za-z].*', '', a).capitalize() for a in atoms} - {''})
            index.append({'tag': tag, 'file': name, 'title': lines[i + 1].strip(), 'ref': refs,
                          'atoms': len(atoms), 'elements': elements})
        save_json(index_file, {'source': src, 'method': args.method, 'molecules': index, 'skipped': skipped})
        log(f'heats: {len(index)} inputs from {src} in {hdir}/inputs ({len(skipped)} skipped: {skipped[:3]})')
        return
    idx = load_json(index_file)
    if idx is None:
        sys.exit('run "heats prepare" first')
    mols = idx['molecules']
    if args.every > 1:
        mols = mols[::args.every]
    if args.limit:
        mols = mols[:args.limit]
    if args.shard:
        i, n = map(int, args.shard.split('/'))
        mols = mols[i::n]
    for b in args.builds or BUILDS:
        ok, why = build_ok(w, b, 'release')
        if not ok:
            log(f'heats {b}: {why}')
            continue
        out_dir = os.path.join(hdir, b)
        os.makedirs(out_dir, exist_ok=True)
        results = w.result(f'heats_{b}.jsonl')
        done = {r['tag'] for r in read_jsonl(results)}
        todo = [m for m in mols if m['tag'] not in done]
        log(f'heats {b}: {len(todo)} to run ({len(done)} done), -j {args.jobs}')
        lock = threading.Lock()
        mopac = w.mopac(b)
        t_start = time.time()

        def one(m):
            shutil.copy(os.path.join(hdir, 'inputs', m['tag'] + '.mop'), out_dir)
            t0 = time.time()
            try:
                p = subprocess.run([mopac, m['tag'] + '.mop'], cwd=out_dir, capture_output=True, timeout=args.timeout,
                                   env=dict(os.environ, OMP_NUM_THREADS='1'))
                code = p.returncode
            except subprocess.TimeoutExpired:
                code = 'timeout'
            r = parse_survey_output(os.path.join(out_dir, m['tag'] + '.out'))
            r.update(tag=m['tag'], exit=code, seconds=round(time.time() - t0, 3))
            for ext in ('.arc', '.aux', '.mop', '.end', '.log', '.res', '.den'):
                try:
                    os.remove(os.path.join(out_dir, m['tag'] + ext))
                except OSError:
                    pass
            with lock:
                with open(results, 'a') as f:
                    f.write(json.dumps(r) + '\n')
            return r

        with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as ex:
            for k, _ in enumerate(ex.map(one, todo), 1):
                if k % 500 == 0:
                    log(f'heats {b}: {k}/{len(todo)}')
        log(f'heats {b}: {len(todo)} molecules in {time.time() - t_start:.0f} s')


def parse_survey_output(path):
    r = {}
    if not os.path.exists(path):
        return {'error': 'no output'}
    dip_block = False
    with open(path, errors='replace') as f:
        for line in f:
            if 'FINAL HEAT OF FORMATION' in line:
                m = re.search(r'=\s*([-\d.]+)\s*KCAL', line)
                if m:
                    r['H'] = float(m.group(1))
            elif 'IONIZATION POTENTIAL' in line:
                m = re.search(r'=\s*([-\d.]+)', line)
                if m:
                    r['I'] = float(m.group(1))
            elif line.split()[:1] == ['DIPOLE'] and 'TOTAL' in line:
                dip_block = True
            elif dip_block and line.split()[:1] == ['SUM']:
                try:
                    r['D'] = float(line.split()[-1])
                except ValueError:
                    pass
                dip_block = False
            elif re.search(r'UNABLE TO ACHIEVE|FAILED TO ACHIEVE|NOT ACHIEVED', line):
                r['warning'] = line.strip()
            elif 'Error' in line and 'error' not in r and 'normal termination' not in line:
                r['error'] = line.strip()[:120]
    if 'H' not in r and 'error' not in r:
        r['error'] = 'no heat of formation'
    return r


ORGANIC = {'H', 'C', 'N', 'O', 'F', 'P', 'S', 'Cl', 'Br', 'I'}


def summarize_heats(w):
    idx = load_json(os.path.join(w.p('heats'), 'index.json'))
    res = {b: {r['tag']: r for r in read_jsonl(w.result(f'heats_{b}.jsonl'))} for b in BUILDS}
    if idx is None or not res['cand']:
        return {'status': 'NOT RUN'}
    meta = {m['tag']: m for m in idx['molecules']}
    tags = sorted(set(res['cand']) & set(res['ref']))
    diffs = {'H': [], 'D': [], 'I': []}
    tol = {'H': HEAT_TOL, 'D': DIPOLE_TOL, 'I': IP_TOL}
    failed = {b: sorted(t for t in tags if 'H' not in res[b][t]) for b in BUILDS}
    largest = {q: (0.0, None) for q in diffs}
    for t in tags:
        rr, rc = res['ref'][t], res['cand'][t]
        for q in diffs:
            if q in rr and q in rc:
                d = abs(rc[q] - rr[q])
                if d > largest[q][0]:
                    largest[q] = (d, meta[t]['file'])
                if d > tol[q]:
                    diffs[q].append((d, t, rr[q], rc[q]))
    stats = {}
    for b in BUILDS:
        for q in ('H', 'D', 'I'):
            for group in ('organic', 'other'):
                # H=0 marks the reference state of a relative energy (HR=REF, GS), not a heat
                errs = [res[b][t][q] - meta[t]['ref'][q] for t in tags      # molecules both builds ran
                        if q in res[b][t] and q in meta[t]['ref'] and not (q == 'H' and meta[t]['ref'][q] == 0.0)
                        and (set(meta[t].get('elements', ['X'])) <= ORGANIC) == (group == 'organic')]
                if errs:
                    stats[f'{b}:{q}:{group}'] = {'n': len(errs), 'mse': sum(errs) / len(errs),
                                                 'mae': sum(map(abs, errs)) / len(errs)}
    new_fail = sorted(set(failed['cand']) - set(failed['ref']))
    status = 'FAIL' if new_fail else ('REVIEW' if any(diffs.values()) else 'PASS')
    return {'status': status, 'compared': len(tags), 'source': idx['source'], 'method': idx.get('method'),
            'diffs': {q: sorted(v, reverse=True) for q, v in diffs.items()}, 'failed': failed, 'new_fail': new_fail,
            'stats': stats, 'meta': meta, 'largest': largest,
            'seconds': {b: sum(res[b][t].get('seconds', 0) for t in tags) for b in BUILDS}}


# ----------------------------------------------------------------------------- report

def cmd_report(args):
    w = Work(args.work)
    cfg = w.config
    builds = load_json(w.result('build.json'), {})
    threads = load_json(w.result('threads.json'))
    fd = load_json(w.result('fd.json'))
    checked = load_json(w.result('checked.json'))
    if checked:
        checked_status(checked)
    large = summarize_large(w, args.manifest, args.large_baseline)
    heats = summarize_heats(w)
    cand = cfg['builds']['cand']
    out = args.out or os.path.join(DEFAULT_NOTES, f"RELEASE_SUITE_{datetime.date.today():%Y%m%d}_"
                                                  f"{cand.get('commit', 'cand')[:8]}.md")
    L = []
    title = args.title or f"MOPAC release suite: {cand.get('branch', '')} {cand.get('commit', '')[:8]} " \
                          f"vs {cfg['builds']['ref'].get('branch', '')} {cfg['builds']['ref'].get('commit', '')[:8]}"
    L += [f'# {title}', '', f'Generated {now()} on {cfg.get("host")} ({cfg.get("machine")}, {cfg.get("cpus")} cores) by '
          f'`tests/release/run_release.py`; work directory `{w.path}`.', '']
    if args.note:
        L += [args.note, '']
    L += ['## Summary', '', '| section | status | what was compared |', '|---|---|---|']
    L.append(f"| 1. thread counts | {(threads or {}).get('status', 'NOT RUN')} | "
             f"{threads_line(threads)} |")
    L.append(f"| 2. FD gradient matrix | {(fd or {}).get('status', 'NOT RUN')} | {fd_line(fd)} |")
    for v in ('checked', 'asan'):
        vr = (checked or {}).get('variants', {}).get(v, {})
        L.append(f"| 3. {'checked' if v == 'checked' else 'AddressSanitizer'} build | {vr.get('status', 'NOT RUN')} | "
                 f"{checked_line(vr)} |")
    L.append(f"| 4. large systems | {large['status']} | {len(large['cases'])} candidate runs |")
    L.append(f"| 5. heat survey | {heats['status']} | {heats_line(heats)} |")
    L += ['', 'Status: **PASS** nothing to look at; **REVIEW** differences or failures that are not new in the '
          'candidate (or are intended changes): read them; **FAIL** the candidate is worse than the reference '
          '(new test failures, thread-count differences, FD regressions, failed runs, survey molecules without a heat); '
          '**SKIP** cannot run here. Differences between the two builds are REVIEW, never FAIL: fixes change numbers '
          'on purpose.', '']
    L += ['## Builds', '', '| build | source | branch | commit | variants |', '|---|---|---|---|---|']
    for b in BUILDS:
        i = cfg['builds'][b]
        vs = ', '.join(f"{v} {builds.get(f'{b}/{v}', {}).get('status', '-')}" for v in VARIANTS)
        L.append(f"| {b} | `{i['src']}` | {i.get('branch', '')} | {i.get('commit', '?')[:10]}"
                 f"{' + uncommitted' if i.get('dirty') else ''} | {vs} |")
    L += ['', f"Compiler: {builds.get('compiler', '?')}. Checked flags: `{CHECKED_FLAGS}` "
          f"(without snan for {', '.join(NO_SNAN_FILES)}); ASan flags: `{ASAN_FLAGS}`.", '']
    L += report_threads(threads) + report_fd(fd, w) + report_checked(checked) + report_large(large)
    if args.plan_manifest and os.path.exists(args.plan_manifest):
        import contextlib
        import io
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            large_plan(load_manifest(args.plan_manifest)[1], args)
        L += [f'### Plan for the cluster runs (`{os.path.basename(args.plan_manifest)}`)', '',
              'Estimates for 64 AMD cores; see tests/release/README.md for their sources.', '',
              buf.getvalue(), '']
    L += report_heats(heats)
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    with open(out, 'w') as f:
        f.write('\n'.join(L) + '\n')
    log(f'report: {out}')


def threads_line(t):
    if not t:
        return ''
    c = t['builds'].get('cand', {}).get('ctest', {})
    first = next(iter(c.values()), {})
    return f"{first.get('total', '?')} tests at {', '.join(map(str, t['threads']))} threads, both builds"


def fd_line(fd):
    if not fd:
        return ''
    return f"{fd['cases']} cases; cand {fmt_counts(fd['counts'].get('cand', {}))}; ref {fmt_counts(fd['counts'].get('ref', {}))}"


def fmt_counts(c):
    return ', '.join(f'{v} {k}' for k, v in sorted(c.items(), key=lambda kv: -kv[1]))


def checked_line(vr):
    c = vr.get('cand', {})
    if 'total' not in c:
        return c.get('reason', '')
    n, d = len(vr['new_failures']), len(vr.get('new_defects', []))
    return f"cand {c['passed']}/{c['total']} pass, ref {vr.get('ref', {}).get('passed', '?')}/{vr.get('ref', {}).get('total', '?')}; " \
           f"{n} new failure(s)" + (f", {d} with a sanitizer/runtime report" if n else '')


def heats_line(h):
    if h['status'] == 'NOT RUN':
        return ''
    return f"{h['compared']} molecules; differing by more than {HEAT_TOL} kcal/mol: {len(h['diffs']['H'])}, " \
           f"{DIPOLE_TOL} D: {len(h['diffs']['D'])}, {IP_TOL} eV (IP): {len(h['diffs']['I'])}"


def report_threads(t):
    L = ['## 1. Standard suite at several thread counts', '']
    if not t:
        return L + ['Not run.', '']
    L += [f"`thread_invariance.py` ({t['tool']}), ctest arguments `{t['ctest_args']}`, from {t['started']} "
          f"to {t['finished']}. Every `.out` file is compared with the run at {t['threads'][0]} thread(s): strings, "
          f"heats beyond 1e-4 kcal/mol, other numbers beyond 1e-4, eigenvector subspaces.", '',
          '| build | threads | ctest passed | failed (against stored references) | thread differences | time |',
          '|---|---|---|---|---|---|']
    for b in BUILDS:
        r = t['builds'].get(b, {})
        if 'ctest' not in r:
            L.append(f"| {b} | | {r.get('status', '')} {r.get('reason', '')} | | | |")
            continue
        diffs = {c['run'].rsplit('/', 1)[-1]: c for c in r['thread_diffs']}
        for n, c in sorted(r['ctest'].items(), key=lambda kv: int(kv[0])):
            d = diffs.get(f't{n}')
            dtxt = '(reference)' if d is None else (f"{len(d['fail'])} of {d['files']} files" if d['fail'] else
                                                     f"none ({d['files']} files)")
            L.append(f"| {b} | {n} | {c['passed']}/{c['total']} | "
                     f"{', '.join(f'`{k}`' for k in c['failed_tests']) or '-'} | {dtxt} | |")
        L[-1] = L[-1][:-3] + f"| {r['seconds']:.0f} s (all thread counts) |"
    for b in BUILDS:
        r = t['builds'].get(b, {})
        for n, c in r.get('ctest', {}).items():
            for name, why in c['failed_tests'].items():
                L.append(f"- {b}, {n} threads, `{name}`: {why}")
        for c in r.get('thread_diffs', []):
            for f, det in c['fail'].items():
                L.append(f"- **{b}: `{f}` differs between {c['ref'].rsplit('/', 1)[-1]} and "
                         f"{c['run'].rsplit('/', 1)[-1]}**: {'; '.join(det[:3])}")
    cross = t.get('cross')
    if cross:
        L += ['', f"Candidate against reference at {cross.get('threads')} thread(s): {cross.get('ok', 0)} of "
              f"{cross.get('files', 0)} reference outputs identical within the thresholds, "
              f"{len(cross.get('fail', {}))} differ or exist in one build only (intended changes are expected "
              f"here: review each).", '']
        only = {f: d for f, d in cross.get('fail', {}).items() if d and re.match(r'(only in|missing from) ', d[0])}
        for f, det in sorted(cross.get('fail', {}).items()):
            if f not in only:
                L.append(f"- `{f}`: {'; '.join(det[:2])}")
        keys = t.get('cross_keys')
        if keys:
            L += ['', f"Headline numbers (heats, total energies, gradient norms, IPs, dipoles) of the "
                  f"{keys['compared']} outputs in both builds, compared whatever the layout: "
                  f"{len(keys['diffs'])} differ.", '']
            if keys['diffs']:
                L += ['| output | quantity | ref | cand | Δ |', '|---|---|---|---|---|']
                for d in keys['diffs']:
                    delta = '' if d['ref'] is None else f"{d['cand'] - d['ref']:+.6g}"
                    L.append(f"| `{d['file']}` | {d['what']} | {d['ref'] if d['ref'] is not None else ''} | "
                             f"{d['cand'] if d['cand'] is not None else ''} | {delta} |")
            L.append('')
        new = sorted(f for f, d in only.items() if d[0].startswith('only in'))
        gone = sorted(f for f, d in only.items() if d[0].startswith('missing'))
        if new:
            L.append('- outputs only in the candidate (new tests): ' + ', '.join(f'`{f}`' for f in new))
        if gone:
            L.append('- **outputs missing from the candidate**: ' + ', '.join(f'`{f}`' for f in gone))
    return L + ['']


def report_fd(fd, w):
    L = ['## 2. Finite-difference gradient matrix', '']
    if not fd:
        return L + ['Not run.', '']
    L += [f"`{fd['tool']}` matrix" + (f", methods {fd['methods']}" if fd.get('methods') else '')
          + (f", systems {fd['systems']}" if fd.get('systems') else '')
          + f"; {fd['cases']} cases in {fd['seconds']:.0f} s. Per-case detail: `{w.result('fd_report.md')}`.", '',
          '| build | ' + ' | '.join(['pass', 'noise', 'xfail', 'fail', 'noisy', 'error', 'n/a']) + ' |',
          '|---|---|---|---|---|---|---|---|']
    for b, c in fd['counts'].items():
        L.append(f'| {b} | ' + ' | '.join(str(c.get(k, 0)) for k in ['pass', 'noise', 'xfail', 'fail', 'noisy', 'error', 'n/a'])
                 + ' |')
    if fd['changes']:
        L += ['', '| case | ref | cand | change | max error ref (atom / Tv) | max error cand |', '|---|---|---|---|---|---|']
        for c in fd['changes']:
            L.append(f"| `{c['id']}` | {c['ref']} | {c['cand']}{' (' + c['cand_known'] + ')' if c.get('cand_known') else ''} | "
                     f"**{c['kind']}** | {fmt_pair(c['ref_max'])} | {fmt_pair(c['cand_max'])} |")
    if fd['cand_bad']:
        L += ['', 'Candidate cases still failing (not known issues): ' + ', '.join(f'`{i}`' for i in fd['cand_bad'])]
    return L + ['']


def fmt_pair(p):
    return ' / '.join('-' if x is None else f'{x:.3f}' for x in p)


def report_checked(ch):
    L = ['## 3. Checked and AddressSanitizer builds', '']
    if not ch:
        return L + ['Not run.', '']
    L += [f"Standard suite (`-LE release`) with OMP_NUM_THREADS={ch['threads']}.", '']
    for v, vr in ch['variants'].items():
        L += [f"### {v}: {vr['status']}", '']
        for b in BUILDS:
            r = vr.get(b, {})
            if 'total' not in r:
                L.append(f"- {b}: {r.get('status', '')}: {r.get('reason', '')}")
                continue
            L.append(f"- {b}: {r['passed']}/{r['total']} passed in {r['seconds']:.0f} s")
        if vr.get('new_failures') or vr.get('fixed') or vr.get('pre_existing'):
            L += ['', '| test | ref | cand |', '|---|---|---|']
            for name in vr.get('new_failures', []) + vr.get('pre_existing', []) + vr.get('fixed', []):
                rr = vr.get('ref', {}).get('failed_tests', {}).get(name, 'passed')
                rc = vr.get('cand', {}).get('failed_tests', {}).get(name, 'passed')
                mark = '**new** ' if name in vr.get('new_failures', []) else ''
                L.append(f'| {mark}`{name}` | {rr} | {rc} |')
        L.append('')
    return L


def report_large(lg):
    L = ['## 4. Large systems', '']
    if not lg['cases']:
        return L + ['Not run (plan: `run_release.py large plan`).', '']
    L += ['Step 1 is at the input geometry, so its heat and gradient norm must agree; later steps follow each '
          "build's optimizer. Time per step is the mean of steps 2..n (Paul's metric).", '',
          '| case | threads | ref from | first SCF energy cand | Δ vs ref | step-1 grad cand / ref | SCF iter per step cand / ref | '
          's/step after first cand / ref | first step cand / ref | peak GB cand / ref | flags |',
          '|---|---|---|---|---|---|---|---|---|---|---|']
    for e in lg['cases']:
        c, r = e['cand'], e['ref'] or {}
        cs, rs = c.get('steps') or [{}], r.get('steps') or [{}]
        ec, er = c.get('first_scf_energy'), r.get('first_scf_energy')
        dh = None if ec is None or er is None else ec - er
        L.append(f"| {e['case']} | {e['threads']} | {e['ref_source'] or '-'} | {fmt_num(ec, 6)} | "
                 f"{'-' if dh is None else f'{dh:+.4f}'} | {cs[0].get('gnorm', '-')} / {rs[0].get('gnorm', '-')} | "
                 f"{'/'.join(str(s['scf_iter']) for s in c.get('steps', []))} / "
                 f"{'/'.join(str(s['scf_iter']) for s in r.get('steps', [])) or '-'} | "
                 f"{fmt_num(c.get('step_time_after_first'))} / {fmt_num(r.get('step_time_after_first'))} | "
                 f"{fmt_num(cs[0].get('time'))} / {fmt_num(rs[0].get('time'))} | "
                 f"{fmt_num(c.get('peak_gb'), 2)} / {fmt_num(r.get('peak_gb'), 2)} | {'; '.join(e['flags']) or '-'} |")
    return L + ['']


def fmt_num(x, nd=1):
    return '-' if x is None else f'{x:.{nd}f}'


def report_heats(h):
    L = ['## 5. Heat-of-formation survey', '']
    if h['status'] == 'NOT RUN':
        return L + ['Not run.', '']
    L += [f"One SCF at the stored geometry for each input of `{h['source']}`"
          + (f" with {h['method']}" if h.get('method') else ' with its own method') +
          f"; {h['compared']} molecules run by both builds (CPU time: ref {h['seconds']['ref']:.0f} s, "
          f"cand {h['seconds']['cand']:.0f} s).", '',
          'Against the reference data on line 3 of each input (organic = H, C, N, O, F, P, S, Cl, Br, I only; '
          'H=0 entries, the reference states of relative energies, are left out):', '',
          '| quantity | molecules | build | n | MSE | MAE |', '|---|---|---|---|---|---|']
    for k, st in sorted(h['stats'].items(), key=lambda kv: (kv[0].split(':')[1], kv[0].split(':')[2], kv[0])):
        b, q, g = k.split(':')
        L.append(f"| {dict(H='ΔHf (kcal/mol)', D='dipole (D)', I='IP (eV)')[q]} | {g} | {b} | {st['n']} | "
                 f"{st['mse']:+.3f} | {st['mae']:.3f} |")
    L += ['', 'Largest candidate − reference difference: ' + '; '.join(
        f"{name} {h['largest'][q][0]:.2g} {unit}" + (f" (`{h['largest'][q][1]}`)" if h['largest'][q][1] else '')
        for q, name, unit in (('H', 'heat', 'kcal/mol'), ('D', 'dipole', 'D'), ('I', 'IP', 'eV'))) + '.']
    L += ['', f"No heat: ref {len(h['failed']['ref'])}, cand {len(h['failed']['cand'])}; new in cand: "
          + (', '.join(f"`{h['meta'][t]['file']}`" for t in h['new_fail'][:20]) or 'none'), '']
    for q, name, unit in (('H', 'heat', 'kcal/mol'), ('D', 'dipole', 'D'), ('I', 'IP', 'eV')):
        d = h['diffs'][q]
        if not d:
            continue
        L += [f"Largest {name} differences ({len(d)} beyond tolerance):", '', f'| molecule | ref | cand | Δ ({unit}) |',
              '|---|---|---|---|']
        for _, t, a, b in d[:20]:
            L.append(f"| `{h['meta'][t]['file']}` | {a} | {b} | {b - a:+.4f} |")
        L.append('')
    return L


# ----------------------------------------------------------------------------- plan

def cmd_plan(args):
    print(PLAN_TEXT.format(cpus=os.cpu_count()))
    if os.path.exists(args.manifest):
        _, cases = load_manifest(args.manifest)
        large_plan(cases, args)


PLAN_TEXT = """Release-suite estimates (measured 2026-12-19 on an M3 Pro MacBook, 11 cores, unless noted;
see tests/release/README.md). This machine: {cpus} cores.
  build    one variant of one build: ~45 s at -j 4 (release), ~30 s (checked); < 1 GB per compile job.
           ASan needs Linux (no libasan in Homebrew gfortran).
  threads  ~65-75 s per build for 1 and 4 threads at ctest -j 4 (125-133 tests); add ~40 s per thread count.
  fd       126 cases x 2 builds, single-threaded: ~10 min on 32 AMD cores (ARC 9542677).
  checked  70 s (reference, stops early in 33 tests) to 110 s (candidate) per build at -j 4, 2 threads.
  heats    ~0.11 s per molecule (sample of 828): 8,274 molecules ~15 min per build in one process,
           < 0.1 GB; ~1 min per build at -j 32 on ChemAI.
  large    below (estimates for 64 AMD cores; reference = upstream main).
"""


# ----------------------------------------------------------------------------- all

def cmd_all(args):
    if not os.path.exists(os.path.join(args.work, 'config.json')):
        cmd_setup(args)
    cmd_build(args)
    cmd_threads(args)
    cmd_fd(args)
    cmd_checked(argparse.Namespace(**dict(vars(args), threads=args.checked_threads)))
    cmd_report(args)


# ----------------------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    manifest = os.path.join(HERE, 'large_systems.json')

    def setup_args(p):
        p.add_argument('--repo', help='git repository to export --ref/--cand from')
        p.add_argument('--ref', help='git ref of the reference, e.g. origin/main')
        p.add_argument('--cand', help='git ref of the candidate, e.g. local-all')
        p.add_argument('--ref-src', help='existing source tree of the reference (instead of --ref)')
        p.add_argument('--cand-src', help='existing source tree of the candidate (instead of --cand)')
        p.add_argument('--python', help='Python with NumPy, for ctest and thread_invariance.py')
        p.add_argument('--thread-invariance', help='path of thread_invariance.py, if neither source has it')

    def build_args(p):
        p.add_argument('--variants', nargs='+', default=list(VARIANTS), choices=VARIANTS)
        p.add_argument('--builds', nargs='+', default=list(BUILDS), choices=BUILDS)
        p.add_argument('--fc', help='Fortran compiler (default gfortran)')
        p.add_argument('--cmake-arg', action='append', help='extra CMake argument, repeatable')

    def thread_args(p):
        p.add_argument('--threads', type=int, nargs='+', default=[1, 4, 16])
        p.add_argument('--subset', help='ctest -R regex (a small dry run)')
        p.add_argument('--ctest-args', default='', help='more ctest arguments, one string')

    def fd_args(p):
        p.add_argument('--methods', help='comma-separated subset of the FD methods')
        p.add_argument('--systems', help='comma-separated subset of the FD systems')

    def checked_args(p, name='--threads'):
        p.add_argument(name, type=int, default=2, help='OMP_NUM_THREADS for the checked builds (CI uses 2)')
        p.add_argument('--timeout', type=int, default=3600, help='ctest --timeout per test, seconds')

    def report_args(p):
        p.add_argument('--out', help=f'markdown file (default {DEFAULT_NOTES}/RELEASE_SUITE_<date>_<commit>.md)')
        p.add_argument('--title')
        p.add_argument('--note', help='a paragraph placed under the title')
        p.add_argument('--manifest', default=manifest)
        p.add_argument('--large-baseline', help='results/large directory of an earlier run, for cases the reference build cannot run')
        p.add_argument('--plan-manifest', help='also print the estimates of this manifest in section 4')

    p = sub.add_parser('setup', help='record the reference and candidate sources')
    add_work(p)
    setup_args(p)
    p.add_argument('-j', '--jobs', type=int, help='default parallelism of this run')
    p.set_defaults(func=cmd_setup)

    p = sub.add_parser('export', help='a git ref as a labelled tarball, for setup --ref-src/--cand-src elsewhere')
    p.add_argument('--repo', required=True)
    p.add_argument('--ref', required=True)
    p.add_argument('--out', required=True, help='tarball path without .tar')
    p.set_defaults(func=cmd_export)

    p = sub.add_parser('build', help='configure and build the variants')
    add_work(p)
    build_args(p)
    p.add_argument('-j', '--jobs', type=int)
    p.set_defaults(func=cmd_build)

    p = sub.add_parser('threads', help='section 1')
    add_work(p)
    thread_args(p)
    p.add_argument('-j', '--jobs', type=int)
    p.set_defaults(func=cmd_threads)

    p = sub.add_parser('fd', help='section 2')
    add_work(p)
    fd_args(p)
    p.add_argument('-j', '--jobs', type=int)
    p.set_defaults(func=cmd_fd)

    p = sub.add_parser('checked', help='section 3')
    add_work(p)
    checked_args(p)
    p.add_argument('--subset', help='ctest -R regex')
    p.add_argument('-j', '--jobs', type=int)
    p.set_defaults(func=cmd_checked)

    p = sub.add_parser('large', help='section 4: prepare, run, plan or slurm')
    p.add_argument('action', choices=['prepare', 'run', 'plan', 'slurm'])
    p.add_argument('--work', default='.')
    p.add_argument('--manifest', default=manifest)
    p.add_argument('--case', help='regex of case names')
    p.add_argument('--builds', nargs='+', choices=BUILDS)
    p.add_argument('--threads', type=int, nargs='+', help='override the manifest thread counts')
    p.add_argument('--max-threads', type=int, help='cap the thread counts, e.g. to the CPUs a shared node can give')
    p.add_argument('--mopac', action='append', help='label=path of a MOPAC binary built elsewhere')
    p.add_argument('--account', default='seamm')
    p.add_argument('--partition', default='normal_q')
    p.add_argument('--modules', default='foss/2024a CMake/3.29.3-GCCcore-13.3.0')
    p.add_argument('--cmake-arg', action='append',
                   help='CMake arguments for the in-job build, e.g. --cmake-arg=-DBLA_VENDOR=OpenBLAS')
    p.add_argument('--combine', action='store_true', help='one job for all selected cases (one build, no races)')
    p.add_argument('--name', default='combined', help='job name with --combine')
    p.set_defaults(func=cmd_large)

    p = sub.add_parser('heats', help='section 5: prepare or run')
    p.add_argument('action', choices=['prepare', 'run'])
    add_work(p)
    p.add_argument('--data', help='directory of PARAM inputs (default <cand src>/data/normal; read only)')
    p.add_argument('--method', help='replace the method keyword, e.g. PM6-ORG (default: each file\'s own)')
    p.add_argument('--builds', nargs='+', choices=BUILDS)
    p.add_argument('-j', '--jobs', type=int, default=4, help='concurrent MOPAC runs, 1 thread each (default 4)')
    p.add_argument('--limit', type=int)
    p.add_argument('--every', type=int, default=1, help='take every n-th molecule')
    p.add_argument('--shard', help='i/n: this process runs molecules i, i+n, ...')
    p.add_argument('--timeout', type=int, default=300)
    p.set_defaults(func=cmd_heats)

    p = sub.add_parser('report', help='write the markdown report')
    add_work(p)
    report_args(p)
    p.set_defaults(func=cmd_report)

    p = sub.add_parser('plan', help='time and memory estimates')
    p.add_argument('--manifest', default=manifest)
    p.set_defaults(func=cmd_plan)

    p = sub.add_parser('all', help='setup (if needed), build, threads, fd, checked, report')
    add_work(p)
    setup_args(p)
    build_args(p)
    thread_args(p)
    fd_args(p)
    checked_args(p, '--checked-threads')
    report_args(p)
    p.add_argument('-j', '--jobs', type=int)
    p.set_defaults(func=cmd_all)

    args = ap.parse_args()
    args.func(args)


if __name__ == '__main__':
    main()
