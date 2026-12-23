#!/usr/bin/env python3
"""Finite-difference check of MOPAC's analytic gradients (atoms and Tv).

The analytic gradient of the heat of formation (1SCF GRADIENTS) is compared with
central finite differences of the heat of formation, for all nine Tv components
of periodic systems and a fixed-seed random subset of atom coordinates. Tv
components are displaced with the atoms held fixed in Cartesian space, which is
the derivative MOPAC reports for Tv.

Standard library only, so it runs wherever ctest runs.

One case (exit status 0 = pass or expected failure, 1 = unexpected failure or error):

    fdcheck.py run --mopac build/mopac --system water_box --method PM7 [--mozyme] [--cosmo]

A matrix over methods x systems x variants, for one or more builds, run in
parallel, with results appended to a JSON-lines file (rerunning skips finished
cases) and a markdown report:

    fdcheck.py matrix --mopac main=build/mopac --mopac all=../mopac-all/build/mopac \\
        -j 4 --results results.jsonl --report report.md

    fdcheck.py report --results results.jsonl --report report.md

Classification of each coordinate whose |analytic - FD| exceeds the tolerance:
the FD derivative is recomputed with a smaller step; if that agrees with the
analytic value it is "noise" (FD truncation or SCF noise), if the two FD values
agree with each other but not with the analytic value it is a real "fail",
otherwise it is "noisy" (unresolved). A failing case that matches an entry in
KNOWN_ISSUES is reported as "xfail" and does not fail the run.
"""
import argparse
import concurrent.futures
import json
import os
import random
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time

HERE = os.path.dirname(os.path.abspath(__file__))

METHODS = ['PM7', 'PM6-ORG', 'PM6-D3H4', 'PM6-D3', 'PM6-DH+', 'PM6-DH2', 'PM6', 'AM1', 'RM1']
MOLECULES = ['water_cluster', 'yne', 'oh_stretch']
PERIODIC = ['water_box', 'lif', 'hbface_box']
SYSTEMS = MOLECULES + PERIODIC

DEFAULT_STEP = 0.005        # Angstrom, central differences
SMALL_STEP_FACTOR = 0.4     # second step for coordinates that fail at the first
N_ATOM_COORDS = 12          # random atom coordinates per case
# Atoms whose x, y, z are always checked, besides the random subset: in oh_stretch the stretched
# H-bond O25-H27...O37, whose H is inside the H4 bond switch (#357).
FOCUS_ATOMS = {'oh_stretch': (25, 27, 37)}
SEED = 20261215
TOL_ABS = 0.05              # kcal/mol/Angstrom
TOL_REL = 0.001             # times |analytic|
# Before openmopac/mopac#348, MOPAC removed PRECISE when MOZYME was on (run_mopac.F90), which
# left MOZYME at its default SCF criterion of 1e-2 kcal/mol (MOZYME/scfcri.F90). An explicit
# SCFCRT= is honoured by every version, so MOZYME cases get this one; MOPAC warns below 1e-5.
# Conventional SCF keeps PRECISE. --scfcrt 0 gives MOZYME cases PRECISE instead (the default
# criterion where PRECISE is dropped).
# MOZYME's test on the occupied-virtual Fock block (PLS < 5*SCFCRT) can stall near 1e-3 while
# the energy is converged to 1e-6, and MOPAC then refuses to print results. A MOZYME evaluation
# whose SCF fails is therefore retried with the criterion loosened by SCF_LADDER_FACTOR, up to
# MOPAC's default; the criterion each evaluation used is recorded.
MOZYME_SCFCRT = 1e-5
SCF_LADDER_FACTOR = 3.0
MOZYME_DEFAULT_SCFCRT = 1e-2

# Known issues, as of 2026-12-15 (see CONSISTENCY_TESTS_20261215.md in the session notes). A
# failing case is an expected failure ("xfail") if every failing coordinate matches one entry:
# all given keys must match; 'kind' is 'Tv' or 'atom' (None: either); 'builds' restricts the
# entry to builds with those labels (as given to --mopac label=path). The error must also stay
# within the bound max_abs, or max_rel*|analytic|: a known issue that grows is a failure. A
# "noisy" coordinate (the two FD steps disagree, e.g. a step in the energy within the FD step)
# is bounded by max_abs_noisy instead, where an entry gives it.
KNOWN_ISSUES = [
    # The NDDO core's periodic gradient error (Tv about 3 on rattled LiF, 0.35-0.4 on the water box) is
    # fixed by #351 for the conventional SCF: Tv 0.016-0.26 and atoms below 0.1 for PM6, AM1 and RM1.
    dict(id='NDDO-periodic', methods=['PM6', 'AM1', 'RM1'], mozyme=False,
         systems=['water_box', 'lif'], kind=None, max_abs=0.3,
         note='what is left of the NDDO periodic gradient error after #351, conventional SCF: Tv 0.26 on '
              'rattled LiF with AM1, 0.02-0.05 otherwise'),
    dict(id='NDDO-periodic-MOZYME', methods=['PM6', 'AM1', 'RM1'], mozyme=True,
         systems=['water_box', 'lif'], kind=None, max_abs=2.0,
         note='the MOZYME periodic Tv error, which #351 does not fix: 1.8 on rattled LiF with AM1, 0.22 '
              'with PM6, 0.12-0.15 on the water box; atoms below 0.1'),
    dict(id='NDDO-periodic-dispersion', methods=['PM6-D3', 'PM6-D3H4', 'PM6-DH+', 'PM6-DH2'],
         systems=['water_box', 'lif'], kind=None, max_abs=4.5, max_rel=0.003,
         note='periodic errors of the dispersion and H-bond terms, fixed by #342 and #353: up to 4.0 on '
              'rattled LiF (PM6-D3H4, conventional; #351 removed an NDDO error that partly cancelled it). '
              'With #342, #351 and #353 (local-all) these are below 0.25 conventional and 0.9 MOZYME: '
              'tighten then'),
    # #342 (dispersion and H-bond gradients in solids) takes PM7 on LiF from 3.4 to 0.33, PM6-ORG on
    # the water box from 26 to 2.6 and PM6-D3H4 from 7.7 to 0.75; the bounds below fail without it.
    # With #353 the PM7 Tv gradient of the water box agrees with the small-step FD (conventional
    # 0.01-0.03, MOZYME up to 0.1; it was 5.3).  But PM7 drops an H-bond when X...Y passes 7 A, where
    # EH_plus's long-range damping (centred on 7 A) is still 0.5: the energy steps by up to about
    # 0.2 kcal/mol (water dimer: 0.175).  In this box O28...O43(-1,-1,1) is 7.0036 A, so the
    # default FD step of Tv1 x crosses it (+0.134 kcal/mol at -0.00485 A) and the FD of Tv1 x, Tv1 y,
    # Tv2 x, Tv3 x, Tv3 y is off by up to 13.4.  A property of PM7 in molecules too, not of the
    # gradient; to be fixed in its own PR (a smooth cutoff), then remove max_abs_noisy.
    dict(id='PM7-Tv', methods=['PM7'], systems=['water_box'], kind='Tv', max_abs=0.3, max_abs_noisy=14.0,
         note='PM7 Tv on the 32-water box: up to 0.1 (MOZYME) after #353; the FD crosses the step in the '
              'energy at PM7\'s 7 A H-bond cutoff (noisy, up to 13.4)'),
    dict(id='PM7-Tv-LiF', methods=['PM7'], systems=['lif'], kind='Tv', max_abs=1.0,
         note='PM7 periodic Tv error on rattled LiF: 0.33 with #342 (3.4 without)'),
    dict(id='Hbond-images', methods=['PM7', 'PM6-DH+', 'PM6-D3H4', 'PM6-ORG'], systems=['water_box'],
         kind=None, max_abs=6.0,
         note='EH_plus (PM7, PM6-DH+) / H_bonds4 (PM6-D3H4, PM6-ORG) H-bond angles computed without '
              'cell images for H-bonds across a cell face (fixed by #353): with #342 up to 5.3 '
              '(PM7, PM6-DH+ Tv); without #342 PM6-ORG reaches 26'),
    dict(id='NDDO-periodic-hbface', methods=['AM1'], systems=['hbface_box'], kind='Tv', max_abs=1.0,
         note='the NDDO periodic Tv error on hbface_box, about 0.3 for AM1 (fixed by #351, which takes it '
              'to 0.1; then remove this entry). Tv only and bounded at 1.0, so the H-N-C=O torsion error '
              'fixed by #350 (atoms 1.9, Tv 22) still fails'),
]


# ---------------------------------------------------------------- geometry

def read_geo(system):
    atoms, tv = [], []
    with open(os.path.join(HERE, 'systems', system + '.geo')) as f:
        for line in f:
            if line.startswith('#') or not line.strip():
                continue
            s = line.split()
            xyz = [float(v) for v in s[1:4]]
            (tv if s[0] == 'Tv' else atoms).append([s[0], xyz] if s[0] != 'Tv' else xyz)
    return atoms, tv


def pick_coordinates(system, natoms, periodic, n_atom_coords):
    """All Tv components plus a fixed-seed random subset of atom coordinates.
    Returns a list of (index into the gradient vector, label)."""
    rng = random.Random(f'{SEED}:{system}')
    allc = [(a, c) for a in range(natoms) for c in range(3)]
    sub = rng.sample(allc, min(n_atom_coords, len(allc)))
    sub = sorted(set(sub) | {(a - 1, c) for a in FOCUS_ATOMS.get(system, ()) for c in range(3)})
    coords = [(3*a + c, f'atom {a + 1} {"xyz"[c]}', 'atom') for a, c in sub]
    if periodic:
        coords += [(3*natoms + 3*k + c, f'Tv{k + 1} {"xyz"[c]}', 'Tv') for k in range(3) for c in range(3)]
    return coords


# ---------------------------------------------------------------- MOPAC

class MopacError(RuntimeError):
    pass


class ScfFailed(MopacError):
    pass


def scf_keyword(mozyme, scfcrt=None):
    """The SCF-criterion keyword a case runs with: SCFCRT=x for MOZYME (scfcrt=0: none, i.e.
    MOPAC's MOZYME default of 1e-2), PRECISE for conventional SCF."""
    if not mozyme:
        return 'PRECISE'
    scfcrt = MOZYME_SCFCRT if scfcrt is None else scfcrt
    return f'SCFCRT={scfcrt:.1E}'.replace('E', 'D') if scfcrt else 'PRECISE'


def keywords(method, mozyme, cosmo, grad, extra='', scfcrt=None):
    kw = [method, '1SCF', scf_keyword(mozyme, scfcrt), 'GEO-OK', 'NOSYM', 'LET', 'THREADS=1',
          'AUX(PRECISION=9)']
    if grad:
        kw.insert(2, 'GRADIENTS')
    if mozyme:
        kw.append('MOZYME')
    if cosmo:
        kw.append('EPS=78.4')
    if extra:
        kw.append(extra)
    return ' '.join(kw)


def run_mopac(mopac, workdir, name, kw, atoms, tv, timeout=1800):
    inp = os.path.join(workdir, name + '.mop')
    with open(inp, 'w') as f:
        f.write(kw + '\nfdcheck\n\n')
        for s, x in atoms:
            f.write(f' {s:2s} {x[0]:16.10f} 1 {x[1]:16.10f} 1 {x[2]:16.10f} 1\n')
        for v in tv:
            f.write(f' Tv {v[0]:16.10f} 1 {v[1]:16.10f} 1 {v[2]:16.10f} 1\n')
    for ext in ('.aux', '.out', '.arc'):
        if os.path.exists(os.path.join(workdir, name + ext)):
            os.remove(os.path.join(workdir, name + ext))
    env = dict(os.environ, OMP_NUM_THREADS='1')
    try:
        p = subprocess.run([mopac, name + '.mop'], cwd=workdir, env=env, capture_output=True, text=True,
                           timeout=timeout)
    except subprocess.TimeoutExpired:
        raise MopacError(f'timeout after {timeout} s')
    aux_path = os.path.join(workdir, name + '.aux')
    aux = open(aux_path).read() if os.path.exists(aux_path) else ''
    m = re.search(r'HEAT_OF_FORMATION:KCAL/MOL=(\S+)', aux)
    if p.returncode != 0 or not m:
        out_path = os.path.join(workdir, name + '.out')
        out = open(out_path, errors='replace').read() if os.path.exists(out_path) else ''
        if 'FAILED TO ACHIEVE SCF' in out:
            raise ScfFailed('SCF failed: ' + (re.findall(r'SCF CRITERION =\s*\S+', out) or [''])[-1])
        msg = [ln.strip() for ln in out.splitlines()
               if re.search(r'error|not available|cannot|unable|fault|stop', ln, re.I)][-4:]
        tail = (p.stderr or '').strip().splitlines()[-6:]
        raise MopacError(f'rc={p.returncode} ' + ' | '.join(msg + tail)[:600])
    heat = float(m.group(1).replace('D', 'E'))
    grad = None
    g = re.search(r'GRADIENTS:KCAL/MOL/ANGSTROM\[(\d+)\]=\s*(.*?)(?:\n\s*[A-Z_]+[:\[=]|\Z)', aux, re.S)
    if g:
        grad = [float(v.replace('D', 'E')) for v in g.group(2).split()]
        if len(grad) != int(g.group(1)):
            raise MopacError(f'gradient length {len(grad)} != {g.group(1)}')
    return heat, grad


# ---------------------------------------------------------------- one case

def case_id(system, method, mozyme, cosmo):
    return f"{system}:{method}:{'moz' if mozyme else 'conv'}{':cosmo' if cosmo else ''}"


def match_known(case, bad, build):
    """The known issue that explains every failing row in 'bad', or None."""
    for k in KNOWN_ISSUES:
        if 'methods' in k and case['method'] not in k['methods']:
            continue
        if 'systems' in k and case['system'] not in k['systems']:
            continue
        if 'mozyme' in k and k['mozyme'] != case['mozyme']:
            continue
        if 'builds' in k and build not in k['builds']:
            continue
        if k.get('kind') and any(r['kind'] != k['kind'] for r in bad):
            continue
        def bound(r):
            if r['status'] == 'noisy' and 'max_abs_noisy' in k:
                return k['max_abs_noisy']
            return max(k.get('max_abs', 0.0), k.get('max_rel', 0.0)*abs(r['analytic']))
        if any(abs(r['diff']) > bound(r) for r in bad):
            continue
        return k['id']
    return None


def classify(case):
    """Case status from its rows: pass, noise, fail, noisy, or xfail (fail/noisy explained by KNOWN_ISSUES)."""
    rows = case['rows']
    case.pop('known', None)
    bad = [r for r in rows if r['status'] in ('fail', 'noisy')]
    if not bad:
        case['status'] = 'noise' if any(r['status'] == 'noise' for r in rows) else 'pass'
        return case
    case['status'] = 'fail' if any(r['status'] == 'fail' for r in bad) else 'noisy'
    known = match_known(case, bad, case.get('build', ''))
    if known:
        case['status'] = 'xfail'
        case['known'] = known
    return case


def run_case(mopac, system, method, mozyme=False, cosmo=False, step=DEFAULT_STEP, n_atom_coords=N_ATOM_COORDS,
             build='', workdir=None, keep=False, extra='', log=None, scfcrt=None):
    periodic = system in PERIODIC
    atoms, tv = read_geo(system)
    case = dict(build=build, system=system, method=method, mozyme=mozyme, cosmo=cosmo, step=step,
                id=case_id(system, method, mozyme, cosmo), mopac=os.path.abspath(mopac),
                scf=scf_keyword(mozyme, scfcrt))
    t0 = time.time()
    scf_used = []          # criteria of every evaluation, for MOZYME
    state = dict(crit=(MOZYME_SCFCRT if scfcrt is None else scfcrt) if mozyme else None)

    def evaluate(name, grad, at, t):
        """Run MOPAC; for MOZYME, loosen SCFCRT on SCF failure. Returns (heat, grad, criterion)."""
        while True:
            crit = state['crit']
            try:
                h, g = run_mopac(mopac, workdir, name, keywords(method, mozyme, cosmo, grad, extra, crit), at, t)
                return h, g, crit
            except ScfFailed:
                if not crit or crit >= MOZYME_DEFAULT_SCFCRT:
                    raise
                state['crit'] = min(crit*SCF_LADDER_FACTOR, MOZYME_DEFAULT_SCFCRT)
                if log:
                    log(f'  SCF failed at SCFCRT={crit:.1e}; retrying at {state["crit"]:.1e}')

    own = workdir is None
    workdir = workdir or tempfile.mkdtemp(prefix='fdcheck_')
    os.makedirs(workdir, exist_ok=True)
    try:
        heat0, grad, crit = evaluate('grad', True, atoms, tv)
        case['scf_grad'] = crit
        # the criterion MOPAC actually used, where it prints one (MOZYME with SCFCRT=)
        out = os.path.join(workdir, 'grad.out')
        m = re.search(r'SCF CRITERION =\s*(\S+)', open(out, errors='replace').read()) if os.path.exists(out) else None
        if m:
            case['scf_criterion'] = float(m.group(1).replace('D', 'E'))
        nexp = 3*len(atoms) + (9 if periodic else 0)
        if grad is None or len(grad) != nexp:
            raise MopacError(f'expected {nexp} gradient components, got {None if grad is None else len(grad)}')

        def fd(index, h):
            e = []
            for sgn in (1, -1):
                at = [[s, x[:]] for s, x in atoms]
                t = [v[:] for v in tv]
                if index < 3*len(atoms):
                    at[index // 3][1][index % 3] += sgn*h
                else:
                    k = index - 3*len(atoms)
                    t[k // 3][k % 3] += sgn*h
                heat, _, crit = evaluate('fd', False, at, t)
                e.append(heat)
                scf_used.append(crit)
            return (e[0] - e[1])/(2*h)

        rows = []
        for index, label, kind in pick_coordinates(system, len(atoms), periodic, n_atom_coords):
            a = grad[index]
            f1 = fd(index, step)
            tol = TOL_ABS + TOL_REL*abs(a)
            row = dict(label=label, kind=kind, analytic=a, fd=f1, diff=a - f1, tol=tol, status='pass')
            if abs(a - f1) > tol:
                f2 = fd(index, step*SMALL_STEP_FACTOR)
                row['fd_small'] = f2
                if abs(a - f2) <= tol:
                    row['status'] = 'noise'
                elif abs(f1 - f2) < 0.25*abs(a - f1):
                    row['status'] = 'fail'
                else:
                    row['status'] = 'noisy'
            if mozyme:
                row['scf_max'] = state['crit']     # the loosest criterion used so far (it only grows)
            rows.append(row)
            if log:
                log(f"  {label:10s} analytic {a:12.5f}  FD {f1:12.5f}  diff {a - f1:10.5f}  {row['status']}"
                    + (f"  (FD small step {row['fd_small']:.5f})" if 'fd_small' in row else ''))
        case['heat'] = heat0
        case['rows'] = rows
        if mozyme:
            case['scf_fd_max'] = max(c for c in scf_used if c) if any(scf_used) else None
        for kind in ('atom', 'Tv'):
            d = [abs(r['diff']) for r in rows if r['kind'] == kind]
            case[f'max_{kind}'] = max(d) if d else None
        classify(case)
    except MopacError as e:
        unsupported = re.search(r'DATA ARE NOT AVAILABLE FOR ELEMENT|NO PARAMETERS', str(e))
        case['status'] = 'n/a' if unsupported else 'error'
        case['error'] = str(e)
    finally:
        if own and not keep:
            shutil.rmtree(workdir, ignore_errors=True)
    case['seconds'] = round(time.time() - t0, 1)
    return case


# ---------------------------------------------------------------- matrix and report

def all_cases(methods=METHODS, systems=SYSTEMS):
    for system in systems:
        variants = [(m, c) for m in (False, True) for c in (False, True)] if system in MOLECULES \
            else [(False, False), (True, False)]
        for mozyme, cosmo in variants:
            for method in methods:
                yield system, method, mozyme, cosmo


def load_results(path):
    res = {}
    if os.path.exists(path):
        with open(path) as f:
            for line in f:
                if line.strip():
                    r = json.loads(line)
                    if r['status'] == 'error' and re.search(r'DATA ARE NOT AVAILABLE FOR ELEMENT', r['error']):
                        r['status'] = 'n/a'
                    elif 'rows' in r:
                        classify(r)      # apply the current KNOWN_ISSUES
                    res[(r['build'], r['id'])] = r
    return res


def fmt(v):
    return '–' if v is None else (f'{v:.3f}' if v < 10 else f'{v:.1f}')


MARK = {'pass': '', 'noise': ' n', 'noisy': ' ?', 'fail': ' **F**', 'xfail': ' x', 'error': '', 'n/a': ''}
SKIP = 77     # exit status for a case the method cannot run (no parameters); ctest SKIP_RETURN_CODE


def write_report(results, path, builds=None):
    builds = builds or sorted({b for b, _ in results})
    lines = ['# FD gradient check: max |analytic - FD| (kcal/mol/Å)', '',
             'Cell: `atom / Tv`. Marks: **F** fail (FD stable at two steps, analytic disagrees), '
             'x expected failure (known issue), ? noisy (FD unstable), n noise (resolved at the smaller step), '
             'ERR = MOPAC error, n/a = no parameters for an element. Tolerance per coordinate: '
             f'{TOL_ABS} + {TOL_REL}·|analytic|.', '']
    for b in builds:
        rs = {i: r for (bb, i), r in results.items() if bb == b}
        if not rs:
            continue
        lines += [f'## Build `{b}`', '', '| case | ' + ' | '.join(METHODS) + ' |',
                  '|---|' + '---|'*len(METHODS)]
        seen = []
        for system, method, mozyme, cosmo in all_cases():
            row = case_id(system, 'M', mozyme, cosmo).replace(':M', '')
            if row in seen:
                continue
            seen.append(row)
            cells = []
            for m in METHODS:
                r = rs.get(case_id(system, m, mozyme, cosmo))
                if r is None:
                    cells.append('')
                elif r['status'] == 'error':
                    cells.append('ERR')
                elif r['status'] == 'n/a':
                    cells.append('n/a')
                else:
                    cells.append(f"{fmt(r.get('max_atom'))} / {fmt(r.get('max_Tv'))}{MARK[r['status']]}")
            if any(cells):
                lines.append(f'| {row} | ' + ' | '.join(cells) + ' |')
        lines.append('')
        moz = [r for r in rs.values() if r.get('mozyme') and r.get('rows')]
        if moz:
            g = sorted({r.get('scf_grad') for r in moz}, key=lambda c: c or 0)
            f = [r.get('scf_fd_max') for r in moz]
            lines += ['MOZYME SCF criterion (kcal/mol): analytic gradient '
                      + ', '.join(f'{c:.1e}' if c else 'default 1e-2 (no SCFCRT)' for c in g)
                      + (f"; FD evaluations up to {max(c for c in f if c):.1e}" if any(f) else '')
                      + '. Per case: `scf_grad`, `scf_fd_max` in the results.', '']
        bad = [r for r in rs.values() if r['status'] in ('fail', 'noisy', 'error', 'xfail')]
        if bad:
            lines += ['Failures and errors:', '']
            for r in sorted(bad, key=lambda r: r['id']):
                if r['status'] == 'error':
                    lines.append(f"- `{r['id']}` ERROR: {r['error']}")
                    continue
                worst = sorted((x for x in r['rows'] if x['status'] in ('fail', 'noisy')),
                               key=lambda x: -abs(x['diff']))[:4]
                det = '; '.join(f"{x['label']} a={x['analytic']:.3f} fd={x['fd']:.3f}"
                                + (f" fd'={x['fd_small']:.3f}" if 'fd_small' in x else '') for x in worst)
                scf = f" [SCFCRT grad {r['scf_grad']:.1e}]" if r.get('scf_grad') else ''
                lines.append(f"- `{r['id']}` {r['status']}{' (' + r['known'] + ')' if 'known' in r else ''}{scf}: {det}")
            lines.append('')
    with open(path, 'w') as f:
        f.write('\n'.join(lines))


def cmd_matrix(args):
    builds = []
    for spec in args.mopac:
        label, _, path = spec.rpartition('=')
        builds.append((label or os.path.basename(os.path.dirname(os.path.abspath(path))), path))
    methods = args.methods.split(',') if args.methods else METHODS
    systems = args.systems.split(',') if args.systems else SYSTEMS
    done = load_results(args.results)
    todo = [(b, p, *c) for c in all_cases(methods, systems) for b, p in builds
            if (b, case_id(*c)) not in done]
    if args.mozyme_only is not None:
        todo = [t for t in todo if t[4] == args.mozyme_only]
    print(f'{len(todo)} cases to run, {len(done)} already in {args.results}', flush=True)
    lock = threading.Lock()

    def one(t):
        b, p, system, method, mozyme, cosmo = t
        r = run_case(p, system, method, mozyme, cosmo, step=args.step, n_atom_coords=args.n_atom_coords, build=b,
                     scfcrt=args.scfcrt)
        with lock:
            with open(args.results, 'a') as f:
                f.write(json.dumps(r) + '\n')
            print(f"{b:6s} {r['id']:34s} {r['status']:6s} atom {fmt(r.get('max_atom')):>7s}  "
                  f"Tv {fmt(r.get('max_Tv')):>7s}  {r['seconds']:7.1f} s"
                  + (f"  {r['error'][:100]}" if 'error' in r else ''), flush=True)
        return r

    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as ex:
        list(ex.map(one, todo))
    if args.report:
        write_report(load_results(args.results), args.report, [b for b, _ in builds])


def cmd_run(args):
    print(f'{case_id(args.system, args.method, args.mozyme, args.cosmo)}  step {args.step}  mopac {args.mopac}',
          flush=True)
    r = run_case(args.mopac, args.system, args.method, args.mozyme, args.cosmo, step=args.step,
                 n_atom_coords=args.n_atom_coords, build=args.build, workdir=args.workdir, keep=args.keep,
                 extra=args.extra, log=lambda s: print(s, flush=True), scfcrt=args.scfcrt)
    if args.json:
        with open(args.json, 'a') as f:
            f.write(json.dumps(r) + '\n')
    if r['status'] in ('error', 'n/a'):
        print('ERROR:' if r['status'] == 'error' else 'NOT APPLICABLE:', r['error'])
    if r['status'] == 'n/a':
        return SKIP
    print(f"RESULT {r['id']}: {r['status']}" + (f" ({r['known']})" if 'known' in r else '')
          + f"  max|diff| atom {fmt(r.get('max_atom'))}  Tv {fmt(r.get('max_Tv'))}  {r['seconds']} s")
    return 0 if r['status'] in ('pass', 'noise', 'xfail') else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    r = sub.add_parser('run', help='one case')
    r.add_argument('--mopac', required=True)
    r.add_argument('--system', required=True, choices=SYSTEMS)
    r.add_argument('--method', required=True)
    r.add_argument('--mozyme', action='store_true')
    r.add_argument('--cosmo', action='store_true')
    r.add_argument('--build', default='')
    r.add_argument('--workdir')
    r.add_argument('--keep', action='store_true')
    r.add_argument('--json')
    r.add_argument('--extra', default='', help='extra MOPAC keywords')
    m = sub.add_parser('matrix', help='methods x systems x variants for one or more builds')
    m.add_argument('--mopac', action='append', required=True, help='label=path, repeatable')
    m.add_argument('--methods')
    m.add_argument('--systems')
    m.add_argument('--mozyme-only', type=lambda s: s.lower() in ('1', 'true', 'yes'), default=None)
    m.add_argument('-j', '--jobs', type=int, default=1)
    m.add_argument('--results', default='fdcheck_results.jsonl')
    m.add_argument('--report')
    for p in (r, m):
        p.add_argument('--step', type=float, default=DEFAULT_STEP)
        p.add_argument('--n-atom-coords', type=int, default=N_ATOM_COORDS)
        p.add_argument('--scfcrt', type=float, default=None,
                       help=f'SCF criterion for MOZYME cases, kcal/mol (default {MOZYME_SCFCRT}; '
                            '0 = PRECISE, which MOPAC before #348 dropped for MOZYME)')
    rep = sub.add_parser('report', help='markdown report from a results file')
    rep.add_argument('--results', required=True)
    rep.add_argument('--report', required=True)
    args = ap.parse_args(argv)
    if args.cmd == 'run':
        return cmd_run(args)
    if args.cmd == 'matrix':
        cmd_matrix(args)
        return 0
    write_report(load_results(args.results), args.report)
    return 0


if __name__ == '__main__':
    sys.exit(main())
