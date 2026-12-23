#!/usr/bin/env python3
"""Regenerate the test geometries in systems/ (provenance; not run by ctest).

    python3 make_systems.py <mopac> [outdir]

Needs numpy, and RDKit for the organic molecule. The committed .geo files are the
reference: rerunning this script is only needed to change a system.

Systems (all 20-60 atoms):
  water_cluster  16 H2O cut from a relaxed 32-water box (molecule)
  yne            CC#Cc1ccc(cc1)C(=O)NCCO, 28 atoms, RDKit ETKDG + MMFF (molecule)
  oh_stretch     water_cluster with the H of one H-bond (O25-H27...O37) moved along O...O to
                 1.25 A from its donor, inside the 1.15 A-to-acceptor bond switch of the
                 PM6-D3H4/PM6-ORG H-bond correction (H4) (molecule; from the committed
                 water_cluster.geo, so --oh-stretch-only regenerates it)
  water_box      20 H2O in a sheared triclinic cell, molecules kept whole (periodic)
  lif            the 54-atom LiF cell of test_crystal1 in tests/mopac_api_test.F90 (periodic)
  hbface_box     8 formamide + 4 H2O, every atom wrapped into the cell, so covalent
                 bonds and H-bonds cross the cell faces (periodic)

The periodic boxes are made by random insertion (fixed seed) and a short PM6
relaxation of the atoms (MOPAC, CYCLES=150), then sheared, so the geometry is
physical but not at a minimum and every gradient component is non-zero.

Every periodic system is then rattled: each atom is displaced by uniform(-0.03, 0.03) A
per component (fixed seed). Minimum-image terms (D3, H-bond, MM corrections) have kinks
where two images are equidistant, as on the ideal LiF lattice; there central FD averages
the two sides while the analytic gradient takes one, which is not a bug in either.

    python3 make_systems.py --rattle-only     rattle the committed periodic .geo files in place
"""
import os
import re
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
WATER = [('O', (0.0, 0.0, 0.0)), ('H', (0.7572, 0.5865, 0.0)), ('H', (-0.7572, 0.5865, 0.0))]
FORMAMIDE = [('C', (0.000, 0.418, 0.000)), ('O', (1.210, 0.418, 0.000)), ('N', (-0.700, -0.740, 0.000)),
             ('H', (-0.530, 1.380, 0.000)), ('H', (-1.710, -0.720, 0.000)), ('H', (-0.230, -1.630, 0.000))]


def write_geo(path, title, atoms, tv=None):
    with open(path, 'w') as f:
        f.write(f"# {title}\n")
        for s, x in atoms:
            f.write(f"{s:2s} {x[0]:14.8f} {x[1]:14.8f} {x[2]:14.8f}\n")
        for v in tv or []:
            f.write(f"Tv {v[0]:14.8f} {v[1]:14.8f} {v[2]:14.8f}\n")


def random_rotation(rng):
    q = rng.normal(size=4)
    q /= np.linalg.norm(q)
    a, b, c, d = q
    return np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)],
                     [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)],
                     [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]])


def insert(mols, L, rng, dmin=1.8):
    """Random insertion of rigid molecules in a cubic box of side L (minimum image)."""
    atoms, heavy = [], []
    for mol in mols:
        xyz0 = np.array([x for _, x in mol])
        xyz0 -= xyz0.mean(axis=0)
        for _ in range(20000):
            xyz = xyz0 @ random_rotation(rng).T + rng.uniform(0, L, 3)
            ok = True
            for p in xyz:
                for q in heavy:
                    d = p - q
                    d -= L*np.round(d/L)
                    if np.dot(d, d) < dmin*dmin:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                break
        else:
            raise RuntimeError('insertion failed')
        heavy.extend(xyz)
        atoms.extend((s, x) for (s, _), x in zip(mol, xyz))
    return atoms


def relax(mopac, atoms, tv, name, workdir):
    """Short PM6 relaxation of the atoms (cell fixed)."""
    os.makedirs(workdir, exist_ok=True)
    with open(os.path.join(workdir, name + '.mop'), 'w') as f:
        f.write("PM6 GEO-OK CYCLES=150 NOSYM THREADS=1 AUX(PRECISION=9)\n" + name + "\n\n")
        for s, x in atoms:
            f.write(f" {s:2s} {x[0]:14.8f} 1 {x[1]:14.8f} 1 {x[2]:14.8f} 1\n")
        for v in tv:
            f.write(f" Tv {v[0]:14.8f} 0 {v[1]:14.8f} 0 {v[2]:14.8f} 0\n")
    subprocess.run([mopac, name + '.mop'], cwd=workdir, capture_output=True,
                   env=dict(os.environ, OMP_NUM_THREADS='1'))
    aux = open(os.path.join(workdir, name + '.aux')).read()
    blocks = re.findall(r'ATOM_X_(?:OPT|UPDATED):ANGSTROMS\[\d+\]=\s*(.*?)\n\s*[A-Z_]+[:\[=]', aux, re.S)
    xyz = np.array([float(v) for v in blocks[-1].replace('D', 'E').split()]).reshape(-1, 3)
    return [(s, x) for (s, _), x in zip(atoms, xyz[:len(atoms)])]


def shear(atoms, tv, S):
    """Affine deformation of atoms and cell: r -> S r."""
    return [(s, S @ np.asarray(x)) for s, x in atoms], [S @ np.asarray(v) for v in tv]


def water_box(mopac, workdir):
    rng = np.random.default_rng(20261215)
    L = 8.45
    tv = [np.array([L, 0, 0]), np.array([0, L, 0]), np.array([0, 0, L])]
    atoms = relax(mopac, insert([WATER]*20, L, rng), tv, 'water_box', workdir)
    S = np.array([[1.0, 0.05, 0.03], [0.0, 1.0, 0.04], [0.0, 0.0, 1.0]])
    return shear(atoms, tv, S)


def water_cluster(atoms, tv, n=16):
    """n whole waters nearest the box centre, taken with minimum image."""
    T = np.array(tv)
    Tinv = np.linalg.inv(T)
    xyz = np.array([x for _, x in atoms])
    centre = 0.5*T.sum(axis=0)
    mols = []
    for i in range(0, len(atoms), 3):
        o = xyz[i]
        f = (o - centre) @ Tinv
        o2 = centre + (f - np.round(f)) @ T
        shift = o2 - o
        mol = [(atoms[i + k][0], xyz[i + k] + shift) for k in range(3)]
        mols.append((np.linalg.norm(o2 - centre), mol))
    mols.sort(key=lambda m: m[0])
    return [a for _, mol in mols[:n] for a in mol]


def hbface_box(mopac, workdir):
    rng = np.random.default_rng(42)
    L = 8.6
    tv = [np.array([L, 0, 0]), np.array([0, L, 0]), np.array([0, 0, L])]
    atoms = relax(mopac, insert([FORMAMIDE]*8 + [WATER]*4, L, rng), tv, 'hbface_box', workdir)
    S = np.array([[1.0, -0.04, 0.0], [0.0, 1.0, 0.06], [0.0, 0.0, 1.0]])
    atoms, tv = shear(atoms, tv, S)
    T = np.array(tv)
    Tinv = np.linalg.inv(T)
    wrapped = []
    for s, x in atoms:                       # wrap every atom into [0,1) fractional
        f = x @ Tinv
        wrapped.append((s, (f - np.floor(f)) @ T))
    return wrapped, tv


RATTLE = 0.03
RATTLE_SEED = {'water_box': 101, 'lif': 102, 'hbface_box': 103}


def rattle(atoms, system):
    """Fixed-seed uniform displacement of every atom, to move off high-symmetry points."""
    rng = np.random.default_rng(RATTLE_SEED[system])
    return [(s, np.asarray(x, dtype=float) + rng.uniform(-RATTLE, RATTLE, 3)) for s, x in atoms]


def rattle_committed(out):
    for system in RATTLE_SEED:
        path = os.path.join(out, system + '.geo')
        lines = open(path).read().splitlines()
        if 'rattled' in lines[0]:
            print(f'{system}: already rattled')
            continue
        atoms, tv = [], []
        for line in lines[1:]:
            f = line.split()
            (tv if f[0] == 'Tv' else atoms).append((f[0], [float(v) for v in f[1:4]]))
        write_geo(path, lines[0][2:] + f'; rattled +-{RATTLE} A seed {RATTLE_SEED[system]}',
                  rattle(atoms, system), [v for _, v in tv])
        print(f'{system}: rattled')


def oh_stretch(out, donor=25, h=27, acceptor=37, r_dh=1.25):
    """water_cluster with hydrogen h moved along donor->acceptor to r_dh from the donor."""
    lines = open(os.path.join(out, 'water_cluster.geo')).read().splitlines()
    atoms = [(f[0], np.array([float(v) for v in f[1:4]])) for f in (ln.split() for ln in lines[1:])]
    xd, xa = atoms[donor - 1][1], atoms[acceptor - 1][1]
    u = (xa - xd)/np.linalg.norm(xa - xd)
    atoms[h - 1] = ('H', xd + r_dh*u)
    write_geo(os.path.join(out, 'oh_stretch.geo'),
              f'water_cluster with H{h} on the O{donor}...O{acceptor} line, {r_dh} A from O{donor} '
              f'({np.linalg.norm(xa - xd) - r_dh:.3f} A from O{acceptor})', atoms)


def lif():
    src = open(os.path.join(HERE, '..', 'mopac_api_test.F90')).read()
    body = src[src.index('subroutine test_crystal1'):src.index('end subroutine test_crystal1')]

    def arr(name):
        d = {int(i): v for i, v in re.findall(r'test_in%' + name + r'\((\d+)\)\s*=\s*(\S+)', body)}
        return [d[i] for i in sorted(d)]
    Z = [int(x) for x in arr('atom')]
    xyz = [float(x.replace('d', 'e')) for x in arr('coord')]
    lat = [float(x.replace('d', 'e')) for x in arr('lattice')]
    sym = {3: 'Li', 9: 'F'}
    return [(sym[z], xyz[3*i:3*i + 3]) for i, z in enumerate(Z)], [lat[3*k:3*k + 3] for k in range(3)]


def yne():
    from rdkit import Chem
    from rdkit.Chem import AllChem
    m = Chem.AddHs(Chem.MolFromSmiles('CC#Cc1ccc(cc1)C(=O)NCCO'))
    AllChem.EmbedMolecule(m, randomSeed=7)
    AllChem.MMFFOptimizeMolecule(m)
    c = m.GetConformer()
    return [(a.GetSymbol(), list(c.GetAtomPosition(a.GetIdx()))) for a in m.GetAtoms()]


def main():
    if sys.argv[1] == '--oh-stretch-only':
        oh_stretch(sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'systems'))
        return
    if sys.argv[1] == '--rattle-only':
        rattle_committed(sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'systems'))
        return
    mopac = sys.argv[1]
    out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'systems')
    work = os.path.join(out, '_work')
    os.makedirs(out, exist_ok=True)
    atoms, tv = water_box(mopac, work)
    write_geo(os.path.join(out, 'water_box.geo'), '20 H2O, sheared triclinic cell, PM6-relaxed atoms, seed 20261215', atoms, tv)
    write_geo(os.path.join(out, 'water_cluster.geo'), '16 H2O nearest the centre of water_box (before shear)',
              water_cluster(*shear(atoms, tv, np.linalg.inv(np.array([[1.0, 0.05, 0.03], [0.0, 1.0, 0.04], [0.0, 0.0, 1.0]])))))
    atoms, tv = hbface_box(mopac, work)
    write_geo(os.path.join(out, 'hbface_box.geo'), '8 formamide + 4 H2O, sheared, every atom wrapped into the cell, seed 42', atoms, tv)
    write_geo(os.path.join(out, 'lif.geo'), 'LiF 54 atoms, test_crystal1 in tests/mopac_api_test.F90', *lif())
    write_geo(os.path.join(out, 'yne.geo'), 'CC#Cc1ccc(cc1)C(=O)NCCO, RDKit ETKDG seed 7 + MMFF', yne())
    oh_stretch(out)
    rattle_committed(out)


if __name__ == '__main__':
    main()
