# Generates the water inputs of MOPAC's medium-size regression set (tests/medium)
#
#   python make_inputs.py [output directory]
#
# The source is a 20-molecule periodic water cell (8.45 A, slightly skewed) relaxed with
# PM7. It is replicated, and every atom is moved by a random amount, uniform in
# +-RATTLE A with a fixed seed, so that no symmetry of the supercell hides errors.
#   water_box_mozyme.mop:   3 x 3 x 3 supercell, 540 H2O = 1620 atoms, periodic MOZYME
#   water_cluster_conv.mop: the whole molecules within a sphere of a 5 x 5 x 5 supercell,
#                           closest to 333 H2O = 999 atoms, conventional SCF, neutral
#   water_cluster_cosmo.mop: the same for about 1000 H2O = 3000 atoms, MOZYME with COSMO
# Chymotrypsin (chymotrypsin_mozyme.mop) is not generated here: see README.md.
# LARGE keeps the full output (all geometries and gradients), should MOPAC ever reduce the
# output of large systems by default.

import os
import sys

import numpy as np

RATTLE = 0.03
SEED = 20261219

CELL = [
    ("O", 2.64019580, 2.97047309, 1.59893103),
    ("H", 2.77118325, 3.46866615, 0.79277793),
    ("H", 1.95679087, 2.25438178, 1.33340608),
    ("O", 4.84278884, 0.64400940, -0.43502089),
    ("H", 4.66552740, 1.31302204, 0.19508763),
    ("H", 5.54554263, 0.08521730, 0.01322262),
    ("O", 8.74583082, 2.09357745, 4.57334783),
    ("H", 7.85237611, 2.14784435, 4.96605919),
    ("H", 8.89164751, 2.95070083, 4.05066449),
    ("O", 6.62407439, 2.84777005, 2.16681564),
    ("H", 6.06708306, 3.08613553, 2.96476914),
    ("H", 6.67799030, 1.86188995, 2.14482178),
    ("O", 9.08032088, 4.12722447, 2.87828545),
    ("H", 8.38572225, 3.60926942, 2.25169995),
    ("H", 9.95754150, 3.85012097, 2.45020197),
    ("O", 3.21684405, 4.63589121, 7.59845741),
    ("H", 4.08351500, 5.01380513, 7.25475084),
    ("H", 2.95828621, 3.92890291, 6.93954030),
    ("O", 3.35233841, 8.54662251, 6.52622779),
    ("H", 2.65326309, 7.89844283, 6.76947430),
    ("H", 4.15797239, 8.46610178, 7.09667186),
    ("O", 0.35357960, 6.39587791, 1.67582772),
    ("H", 0.78772403, 6.32910440, 2.53089654),
    ("H", -0.12357499, 5.47956222, 1.53320402),
    ("O", 7.40370622, 4.38149317, 0.43823175),
    ("H", 7.85711103, 3.49845450, 0.50228929),
    ("H", 6.50939774, 4.23281328, 0.80630755),
    ("O", 4.08418888, 0.91932885, 4.12482729),
    ("H", 3.86889014, 1.77070850, 3.75331175),
    ("H", 3.41972228, 0.68130380, 4.80227804),
    ("O", 5.24889674, 5.33788612, 5.90443566),
    ("H", 6.16267741, 5.64970970, 6.25503185),
    ("H", 4.95070740, 6.03111224, 5.33985016),
    ("O", 5.34347986, 6.62118565, 3.78400440),
    ("H", 4.91130610, 7.43606611, 3.63313954),
    ("H", 6.30783574, 6.84459453, 3.81463730),
    ("O", 0.61512632, 2.45299528, 8.88205933),
    ("H", 0.05979285, 1.64681301, 8.87650182),
    ("H", 0.96057895, 2.50582110, 7.88551894),
    ("O", 7.68789539, 7.60723308, 4.78565237),
    ("H", 7.16590528, 8.12442734, 5.45607439),
    ("H", 8.25780185, 8.30883609, 4.41860348),
    ("O", 7.56264934, 8.25908938, 0.36831452),
    ("H", 7.67293530, 7.65676476, -0.40818830),
    ("H", 7.81284643, 7.67589042, 1.12570655),
    ("O", 1.64487133, 6.71134443, 7.52815427),
    ("H", 1.53920095, 6.83074922, 8.45949693),
    ("H", 2.13500282, 5.84557884, 7.38799944),
    ("O", 4.83859275, 3.47070051, 3.95266946),
    ("H", 4.36469633, 4.05213326, 3.43097556),
    ("H", 5.22464455, 4.07585886, 4.71296845),
    ("O", 7.59344106, 6.59580933, 7.00870117),
    ("H", 8.30863700, 6.65776777, 6.29286726),
    ("H", 7.97097636, 5.92066973, 7.56647086),
    ("O", 6.31676524, 1.34721837, 5.59632772),
    ("H", 6.04935847, 1.48643075, 6.50560978),
    ("H", 5.50853278, 1.39766056, 5.02898929),
    ("O", 1.96268181, 2.46794406, 6.64047271),
    ("H", 2.42099708, 1.59616329, 6.71005390),
    ("H", 1.33384958, 2.31893230, 5.82627334),
]
TV = np.array([[8.45, 0.0, 0.0], [0.4225, 8.45, 0.0], [0.2535, 0.338, 8.45]])


def supercell(n):
    '''n x n x n replica of the cell: element list, coordinates (molecules whole) and lattice vectors'''
    el0 = [a[0] for a in CELL]
    x0 = np.array([a[1:] for a in CELL])
    els, xs = [], []
    for i in range(n):
        for j in range(n):
            for k in range(n):
                els += el0
                xs.append(x0 + i * TV[0] + j * TV[1] + k * TV[2])
    return els, np.concatenate(xs), n * TV


def rattle(x, rng):
    return x + rng.uniform(-RATTLE, RATTLE, x.shape)


def write(path, keywords, title, els, x, tv=None):
    with open(path, "w") as f:
        f.write(f"{keywords}\n{title}\n\n")
        for e, p in zip(els, x):
            f.write(f" {e:2s} {p[0]:12.6f} 1 {p[1]:12.6f} 1 {p[2]:12.6f} 1\n")
        if tv is not None:
            for v in tv:
                f.write(f" Tv {v[0]:12.6f} 1 {v[1]:12.6f} 1 {v[2]:12.6f} 1\n")
    print(f"{path}: {len(els)} atoms")


def cluster(n_cells, n_water, rng):
    '''the n_water whole molecules closest to the centre of an n_cells supercell'''
    els, x, tv = supercell(n_cells)
    oxygens = x[0::3]
    centre = tv.sum(axis=0) / 2
    order = np.argsort(np.linalg.norm(oxygens - centre, axis=1))[:n_water]
    order.sort()
    idx = np.concatenate([[3 * m, 3 * m + 1, 3 * m + 2] for m in order])
    return [els[i] for i in idx], rattle(x[idx] - centre, rng)


def main():
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
    rng = np.random.default_rng(SEED)
    # the cell's atoms are listed O, H, H for each molecule
    assert [a[0] for a in CELL] == ["O", "H", "H"] * 20

    els, x, tv = supercell(3)
    write(os.path.join(out, "water_box_mozyme.mop"),
          "PM7 MOZYME 1SCF GRADIENTS CUTOFF=6 LET GEO-OK LARGE",
          f"Periodic water box: 3x3x3 PM7 water cell, 540 H2O, rattled +-{RATTLE} A (seed {SEED})",
          els, rattle(x, rng), tv)

    els, x = cluster(5, 333, rng)
    write(os.path.join(out, "water_cluster_conv.mop"),
          "PM7 1SCF GRADIENTS LET GEO-OK LARGE",
          f"Neutral water cluster, 333 H2O cut from the PM7 water cell, rattled +-{RATTLE} A (seed {SEED})",
          els, x)

    els, x = cluster(5, 1000, rng)
    write(os.path.join(out, "water_cluster_cosmo.mop"),
          "PM7 MOZYME EPS=78.4 1SCF GRADIENTS LET GEO-OK LARGE",
          f"Water cluster in COSMO water, 1000 H2O cut from the PM7 water cell, rattled +-{RATTLE} A (seed {SEED})",
          els, x)


if __name__ == "__main__":
    main()
