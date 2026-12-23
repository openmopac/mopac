# Medium-size regression tests (1,000-5,000 atoms), added with -DMEDIUM_TESTS=ON and run
# weekly by .github/workflows/medium-tests.yaml (ctest -L medium). They exercise the code
# whose behaviour depends on the size of the system: MOZYME pair lists and cutoffs, periodic
# images, COSMO, and conventional SCF with thousands of orbitals. See tests/README.md.

set(HOF_ERROR 0.01)

add_mopac_test(medium-chymotrypsin "chymotrypsin_mozyme.mop")
add_mopac_test(medium-water-box "water_box_mozyme.mop")
add_mopac_test(medium-water-cluster-conv "water_cluster_conv.mop")
add_mopac_test(medium-water-cluster-cosmo "water_cluster_cosmo.mop")

set_tests_properties(medium-chymotrypsin medium-water-box medium-water-cluster-conv medium-water-cluster-cosmo
                     PROPERTIES LABELS medium TIMEOUT 1800)
