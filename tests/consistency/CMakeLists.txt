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

# Physics consistency tests: analytic gradients (atoms and Tv) against central finite
# differences of the heat of formation. See README.md.
#
#   label consistency-fast : a few quick cases, always added, run by standard CI
#   label release          : the full matrix (methods x systems x MOZYME/COSMO), added only with
#                            -DCONSISTENCY_TESTS=ON; run before a release with  ctest -L release

set(_fdcheck ${CMAKE_CURRENT_SOURCE_DIR}/fdcheck.py)
set(_fd_mopac ${CMAKE_BINARY_DIR}/mopac${CMAKE_EXECUTABLE_SUFFIX})

macro(add_fd_test _name _labels _system _method)
  add_test(NAME "${_name}"
           COMMAND ${Python3_EXECUTABLE} ${_fdcheck} run --mopac ${_fd_mopac}
                   --system ${_system} --method ${_method} ${ARGN})
  set_tests_properties("${_name}" PROPERTIES LABELS "consistency;${_labels}" SKIP_RETURN_CODE 77)
endmacro()

# Fast subset (seconds each), chosen from cases that pass on main 7c28e118: molecular atom
# gradients (PM7 with its C#C term; PM6) and a periodic cell, whose Tv error is the known,
# bounded NDDO-Tv issue (an expected failure until fixed; a larger error fails).
add_fd_test(fd-fast-yne-PM7 consistency-fast yne PM7 --n-atom-coords 6)
add_fd_test(fd-fast-water_cluster-PM6 consistency-fast water_cluster PM6 --n-atom-coords 6)
add_fd_test(fd-fast-water_box-PM6 consistency-fast water_box PM6 --n-atom-coords 3)
# The dispersion and H-bond gradients in solids and the hbsimple units (openmopac/mopac#342): on the
# water box the PM6-D3 Tv error was 32 before the fix and 0.24 after it; on the water cluster (a
# molecule) the atom error was 0.23 and is 0.02. Both cases fail if the fix is lost.
add_fd_test(fd-fast-water_box-PM6-D3 consistency-fast water_box PM6-D3 --n-atom-coords 6)
add_fd_test(fd-fast-water_cluster-PM6-D3 consistency-fast water_cluster PM6-D3 --n-atom-coords 6)

option(CONSISTENCY_TESTS "Add the full finite-difference gradient matrix (ctest label 'release'; slow)" OFF)
if(CONSISTENCY_TESTS)
  set(_methods PM7 PM6-ORG PM6-D3H4 PM6-D3 PM6-DH+ PM6-DH2 PM6 AM1 RM1)
  foreach(_method ${_methods})
    string(REPLACE "+" "plus" _m "${_method}")
    foreach(_system water_cluster yne)
      add_fd_test(fd-${_system}-${_m}-conv release ${_system} ${_method})
      add_fd_test(fd-${_system}-${_m}-conv-cosmo release ${_system} ${_method} --cosmo)
      add_fd_test(fd-${_system}-${_m}-moz release ${_system} ${_method} --mozyme)
      add_fd_test(fd-${_system}-${_m}-moz-cosmo release ${_system} ${_method} --mozyme --cosmo)
    endforeach()
    foreach(_system water_box lif hbface_box)
      add_fd_test(fd-${_system}-${_m}-conv release ${_system} ${_method})
      add_fd_test(fd-${_system}-${_m}-moz release ${_system} ${_method} --mozyme)
    endforeach()
  endforeach()
endif()
