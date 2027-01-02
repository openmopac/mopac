# Checks of KPOINTS that need no reference output.  Argument: the mopac executable
#
# A calculation with an n1 x n2 x n3 mesh of k-points on a unit cell is the same calculation as one
# with a single k-point on the n1 x n2 x n3 supercell.  So, for a few small rattled crystals:
#  - the heats of formation (times the number of cells) and the gradients of the two agree;
#  - the energies of the bands at the points of the mesh are orbital energies of the supercell;
#  - the density of states integrates to the number of electrons all the bands can hold.
import os
import re
import subprocess
import sys
import tempfile
import numpy as np

exe = os.path.abspath(sys.argv[1])
rng = np.random.default_rng(7)
failed = 0


def run(name, keywords, atoms, cell):
    with open(name + '.mop', 'w') as f:
        f.write(keywords + ' GEO-OK NOMM LET NOSYM\n' + name + '\n\n')
        for e, x in atoms:
            f.write('%-2s %14.8f 1 %14.8f 1 %14.8f 1\n' % (e, *x))
        for v in cell:
            f.write('Tv %14.8f 1 %14.8f 1 %14.8f 1\n' % tuple(v))
    subprocess.run([exe, name + '.mop'], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=False)
    with open(name + '.out') as f:
        text = f.read()
    heat = re.search(r'FINAL HEAT OF FORMATION =\s+(\S+)', text)
    if not heat:
        sys.exit(name + ': no heat of formation\n' + text[-2000:])
    return float(heat.group(1)), text


def aux(name, label):
    '''the numbers of one block of the AUX file'''
    values = []
    with open(name + '.aux') as f:
        lines = iter(f)
        for line in lines:
            if line.strip().startswith(label):
                break
        for line in lines:
            try:
                values += [float(x) for x in line.split()]
            except ValueError:
                break
    return np.array(values)


def supercell(atoms, cell, n):
    shifts = [(i, j, k) for i in range(n[0]) for j in range(n[1]) for k in range(n[2])]
    return [(e, x + np.array(s) @ cell) for s in shifts for e, x in atoms], cell*np.array(n)[:, None]


def check(what, difference, limit):
    global failed
    ok = difference <= limit
    failed += not ok
    print('%-62s %12.6f  limit %8.5f  %s' % (what, difference, limit, 'ok' if ok else 'FAILED'), flush=True)


def rattled(elements, a, second):
    fcc = [(0, 0, 0), (0, .5, .5), (.5, 0, .5), (.5, .5, 0)]
    sites = [(elements[0], np.array(s)*a) for s in fcc] + [(elements[1], (np.array(s) + second)*a) for s in fcc]
    return [(e, x + rng.normal(0, .04, 3)) for e, x in sites], np.eye(3)*a + rng.normal(0, .04, (3, 3))


def water(a):
    mol = [('O', (0., 0., 0.)), ('H', (.96, 0., 0.)), ('H', (-.24, .93, 0.))]
    shifted = [(e, np.array(x) @ np.array([[0, 1, 0], [0, 0, 1], [1, 0, 0]]) + a/2) for e, x in mol]
    return [(e, np.array(x) + rng.normal(0, .02, 3)) for e, x in mol] + shifted, np.eye(3)*a + rng.normal(0, .02, (3, 3))


with tempfile.TemporaryDirectory() as directory:
    os.chdir(directory)
    lif = rattled(('Li', 'F'), 4.03, (.5, 0, 0))
    sic = rattled(('Si', 'C'), 4.36, (.25, .25, .25))
    ice = water(4.3)
    for name, method, (atoms, cell), n in (('lif', 'PM6 EWALD', lif, (2, 2, 2)), ('sic', 'PM7', sic, (2, 1, 2)),
                                           ('ice_pm7', 'PM7', ice, (2, 2, 2)), ('ice_org', 'PM6-ORG', ice, (2, 2, 2)),
                                           ('ice_d3h4', 'PM6-D3H4 EWALD', ice, (2, 2, 2))):
        key = method + ' 1SCF GRADIENTS PRECISE AUX SCFCRT=1.D-9 '
        nc = int(np.prod(n))
        h1, _ = run(name + '_k', key + 'KPOINTS=(%d,%d,%d)' % n, atoms, cell)
        h2, _ = run(name + '_s', key + 'KPOINTS=(1,1,1)', *supercell(atoms, cell, n))
        check('%s %dx%dx%d: heat of the supercell' % (name, *n), abs(h1*nc - h2), 1.e-3)
        g1 = aux(name + '_k', 'GRADIENTS:').reshape(-1, 3)
        g2 = aux(name + '_s', 'GRADIENTS:').reshape(-1, 3)
        check('%s: gradients of the atoms' % name, abs(g1[:len(atoms)] - g2[:len(atoms)]).max(), 0.1)
        check('%s: gradients of the cell' % name, abs(g1[-3:] - g2[-3:]*np.array(n)[:, None]/nc).max(), 0.15)

    a = 3.567
    diamond = ([('C', np.zeros(3)), ('C', np.ones(3)*a/4)], np.array([[0, .5, .5], [.5, 0, .5], [.5, .5, 0]])*a)
    run('dia_k', 'PM6 EWALD 1SCF SCFCRT=1.D-9 KPOINTS=(2,2,2) KBANDS=(0.5,0.5,0.5;0,0,0;0.5,0,0.5) KDOS', *diamond)
    _, text = run('dia_s', 'PM6 EWALD 1SCF SCFCRT=1.D-9 KPOINTS=(1,1,1) VECTORS ALLVEC', *supercell(*diamond, (2, 2, 2)))
    lines = text.split('\n')
    levels = []
    for i, line in enumerate(lines):
        if 'ROOT NO' in line.upper():
            for row in lines[i + 1:i + 6]:
                row = row.split()
                if row and all(re.match(r'^-?\d+\.\d+$', x) for x in row):
                    levels += [float(x) for x in row]
                    break
    levels = np.array(levels)
    if len(levels) != 64:
        sys.exit('dia_s: %d orbital energies, 64 expected' % len(levels))
    bands = np.loadtxt('dia_k.bands')
    for name, k in (('L', (.5, .5, .5)), ('Gamma', (0, 0, 0)), ('X', (.5, 0, .5))):
        row = bands[abs(bands[:, 1:4] - k).sum(axis=1) < 1.e-6][0][4:]
        check('diamond: bands at %s are levels of the supercell' % name, max(abs(levels - e).min() for e in row), 2.e-3)
    check('diamond: electrons in the density of states', abs(np.loadtxt('dia_k.dos')[-1, 2] - 16.), 1.e-3)
    os.chdir('/')
sys.exit(1 if failed else 0)
