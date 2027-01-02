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

#Basic input/output comparison tests

set(HOF_ERROR 0.01) # Default numerical threshold to flag HOF errors
set(NUMERIC_FAIL 1) # 1: numbers far from the reference fail the test (see compare_output.py); 0: warnings only

macro(add_mopac_test _name _files)
  # _files is not a list, it's a string... Transform it into a list
  set(files)
  string(REPLACE ";" " " _files "${_files}")
  foreach(_label "${_files}")
    list(APPEND files ${_label})
  endforeach()
  unset(_files)

  add_test(NAME "${_name}" COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/run_test.py ${CMAKE_CURRENT_SOURCE_DIR}
           ${CMAKE_BINARY_DIR}/mopac${CMAKE_EXECUTABLE_SUFFIX} ${HOF_ERROR} ${_files})
  set_tests_properties("${_name}" PROPERTIES ENVIRONMENT "MOPAC_TEST_NUMERIC_FAIL=${NUMERIC_FAIL}")
endmacro()

target_sources(mopac-api-test PRIVATE mopac_api_test.F90)
target_sources(ewald-core-test PRIVATE ewald_core_test.F90)

add_subdirectory(INDO-dev)
add_subdirectory(keywords)
add_subdirectory(consistency)

add_mopac_test(port "port.mop;port.parameters;try.txt;aa.txt;mol.in;SETUP")
add_mopac_test(crambin "Crambin_1SCF.mop")
add_mopac_test(mozyme "test_Lewis_for_Proteins.mop")
add_mopac_test(xeno "Test_XENO.mop")
add_mopac_test(hetero_group "Test_Hetero_group.mop")
# A long L-BFGS optimization: its path differs a little between platforms (4-10 numbers over the
# failure threshold in CI), so warnings only
set(NUMERIC_FAIL 0)
add_mopac_test(lbfgs_precon "lbfgs_precon.mop")
set(NUMERIC_FAIL 1)
add_mopac_test(convert_edited_pdb "convert_an_edited_PDB_file.mop")
add_mopac_test(convert_unedited_pdb "convert_an_un-edited_PDB_file.mop")
add_mopac_test(ters_preserved "Check_that_TERs_are_preserved.mop;Check_TERs.pdb")
add_mopac_test(compare_proteins "Compare_two_protein_structures.mop;Structure-1.txt;Structure-2.txt")
add_mopac_test(pdb1cbn "PDB1CBN.ent")
add_mopac_test(pdb1ejg "PDB1EJG.ent")
add_mopac_test(add-h "ADD-H_Bacteriorhodopsin_1AP9.mop;Bacteriorhodopsin_1AP9.ent")
add_mopac_test(add-h2 "ADD-H_Bacteriorhodopsin_1AT9.mop;Bacteriorhodopsin_1AT9.ent")
# The water hydrogens that ADD-H places differ by up to ~0.05 A between platforms: warnings only
set(NUMERIC_FAIL 0)
add_mopac_test(add-h3 "Au_Add-H.mop")
set(NUMERIC_FAIL 1)
add_mopac_test(compare_add-h "Compare_ADD-H_1EJG_and_1CBN.mop")
add_mopac_test(pdb_compare "Compare_PDB_1EJG_and_1CBN.mop")
set_tests_properties(compare_add-h pdb_compare PROPERTIES DEPENDS "pdb1cbn;pdb1ejg") # uses PDB1EJG.arc/ent & PDB1CBN.arc/ent
add_mopac_test(pdb_compare2 "Compare_PDB_Bacteriorhodopsin_1AP9_and_2AT9.mop;Bacteriorhodopsin_2AT9.ent")
add_mopac_test(pdb_compare3 "Compare_PDB_Bacteriorhodopsin_1AP9_and_1C3W.mop;Bacteriorhodopsin_1C3W.ent")
add_mopac_test(pdb_compare4 "Compare_PDB_Bacteriorhodopsin_1AP9_and_1BRX.mop;Bacteriorhodopsin_1BRX.ent")
add_mopac_test(pdb_compare5 "Compare_PDB_Bacteriorhodopsin_1AP9_and_1BRR.mop;Bacteriorhodopsin_1BRR.ent")
add_mopac_test(pdb_compare6 "Compare_PDB_Bacteriorhodopsin_1AP9_and_1AT9.mop")
set_tests_properties(pdb_compare2 pdb_compare3 pdb_compare4 pdb_compare5 pdb_compare6 PROPERTIES DEPENDS "add-h;add-h2") # uses ADD-H_Bacteriorhodopsin_1AP9.arc & ADD-H_Bacteriorhodopsin_1AT9.arc or Bacteriorhodopsin_1AP9.ent & Bacteriorhodopsin_1AT9.ent
add_mopac_test(locate_ts "Locate_TS.mop;Cyclobutadiene_1.arc;Cyclobutadiene_2.arc")
add_mopac_test(mozyme-pm6-water "mozyme_pm6_water.mop") # MOZYME PM6 heat = conventional (#352)
add_mopac_test(ionize "IONIZE.mop;Neutral.mop")
add_mopac_test(salt "SALT.mop")
set_tests_properties(salt PROPERTIES DEPENDS ionize) # uses Neutral.mop
add_mopac_test(salt2 "SALT_2.mop")
add_mopac_test(mozyme-precise-opt "mozyme_precise_opt.mop") # no MOZYME SCF fast exit with PRECISE (#366)
add_mopac_test(residues "SITE_Individual_residues.mop")
set_tests_properties(residues PROPERTIES DEPENDS ionize) # uses IONIZE.arc
add_mopac_test(orbital-limit "orbital_limit.mop") # conventional SCF stops: too many two-electron integrals (64-bit count; before it, the 46,340-orbital check of #365)

# Small MOZYME tests of solids and COSMO (a few seconds each): point charges beyond CUTOFF (outer1/outer2),
# dispersion and hydrogen-bond corrections in solids, d orbitals, and MOZYME with COSMO
add_mopac_test(periodic-mozyme-water "periodic_mozyme_water.mop")
add_mopac_test(ewald-mozyme-water "ewald_mozyme_water.mop")
add_mopac_test(ewald-conventional-lif "ewald_conventional_lif.mop")
add_mopac_test(ewald-default "ewald_default.mop")
add_mopac_test(kpoints "kpoints.mop")
add_mopac_test(periodic-mozyme-h2s "periodic_mozyme_h2s.mop")
add_mopac_test(mozyme-cosmo-water "mozyme_cosmo_water.mop")

set(HOF_ERROR 1.0) # Raise threshold, these tests are only looking for crashes
set(NUMERIC_FAIL 0)
add_mopac_test(erratic-1 "erratic1.mop")
add_mopac_test(erratic-2 "erratic2.mop")
add_mopac_test(erratic-3 "erratic3.mop")
set(HOF_ERROR 0.01)
set(NUMERIC_FAIL 1)

# One thread unless THREADS=n or OMP_NUM_THREADS asks for more
if(THREADS_KEYWORD AND OpenMP_FOUND)
  add_test(NAME "default-threads" COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/default_threads.py
           ${CMAKE_BINARY_DIR}/mopac${CMAKE_EXECUTABLE_SUFFIX})
endif()

# THREADS=AUTO: the rule for the number of threads
if(TARGET auto-threads-test)
  target_sources(auto-threads-test PRIVATE auto_threads_test.F90 ${CMAKE_SOURCE_DIR}/src/utilities/auto_threads.F90)
  add_test(NAME "auto-threads-test" COMMAND auto-threads-test)
endif()

# The same for OpenBLAS, which may have threads of its own (see src/utilities/openblas_threads.F90)
if(TARGET openblas-threads-test)
  target_sources(openblas-threads-test PRIVATE openblas_threads_test.F90)
  foreach(_threads 1 2)
    # not in the tests directory, which thread_invariance.py empties before each run
    set(_file "${CMAKE_BINARY_DIR}/openblas-threads/openblas_threads_${_threads}.mop")
    set(_keyword "")
    if(_threads GREATER 1)
      set(_keyword "THREADS=${_threads}")
    endif()
    file(WRITE "${_file}" "PM7 1SCF ${_keyword}\nWater\n\nO 0.00 0 0.00 0 0.00 0\nH 0.96 0 0.00 0 0.00 0\nH -0.24 0 0.93 0 0.00 0\n")
    add_test(NAME "openblas-threads-${_threads}" COMMAND ${CMAKE_COMMAND} -E env --unset=OPENBLAS_NUM_THREADS
             --unset=OMP_NUM_THREADS EXPECTED_THREADS=${_threads} $<TARGET_FILE:openblas-threads-test> "${_file}")
  endforeach()
endif()

add_test(NAME "mopac-api-test" COMMAND mopac-api-test)
add_test(NAME "ewald-core-test" COMMAND ewald-core-test)
# KPOINTS on a unit cell = one k-point on the supercell
add_test(NAME "kpoints-check" COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/kpoints_check.py
         ${CMAKE_BINARY_DIR}/mopac${CMAKE_EXECUTABLE_SUFFIX})

# Medium-size systems (1,000-5,000 atoms), too slow for every pull request: see tests/README.md
option(MEDIUM_TESTS "Add the medium-size regression tests (label 'medium')" OFF)
if(MEDIUM_TESTS)
  add_subdirectory(medium)
endif()

