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
# MOZYME with PRECISE (--scfcrt 0 passes PRECISE, not SCFCRT=): #348 keeps PRECISE for MOZYME;
# before it, MOPAC dropped it and the PM7 gradient missed finite differences by 1.3 kcal/mol/A.
add_fd_test(fd-fast-yne-PM7-moz-precise consistency-fast yne PM7 --mozyme --scfcrt 0 --n-atom-coords 6)
add_fd_test(fd-fast-water_cluster-PM6 consistency-fast water_cluster PM6 --n-atom-coords 6)
add_fd_test(fd-fast-water_box-PM6 consistency-fast water_box PM6 --n-atom-coords 3)
# The molecular-mechanics corrections (openmopac/mopac#350): the PM6 nitrogen-sp2 correction
# (amide N of yne) and the H-N-C=O torsion correction across cell faces (hbface_box, with its
# cell vectors). Both failed before #350 (atom 0.6; atom 1.9, Tv 22 kcal/mol/A).
add_fd_test(fd-fast-yne-PM6 consistency-fast yne PM6 --n-atom-coords 12)
add_fd_test(fd-fast-hbface_box-AM1 consistency-fast hbface_box AM1 --n-atom-coords 12)
# The NDDO cell-vector gradient (openmopac/mopac#351): on rattled LiF the Tv error was about 3.0
# before the fix and is 0.02 after it, so this case fails if the fix is lost.
add_fd_test(fd-fast-lif-PM6 consistency-fast lif PM6 --n-atom-coords 6)
# The dispersion and H-bond gradients in solids and the hbsimple units (openmopac/mopac#342): on the
# water box the PM6-D3 Tv error was 32 before the fix and 0.24 after it; on the water cluster (a
# molecule) the atom error was 0.23 and is 0.02. Both cases fail if the fix is lost.
add_fd_test(fd-fast-water_box-PM6-D3 consistency-fast water_box PM6-D3 --n-atom-coords 6)
add_fd_test(fd-fast-water_cluster-PM6-D3 consistency-fast water_cluster PM6-D3 --n-atom-coords 6)
# EWALD (MOZYME): the Ewald gradients of atoms and translation vectors; the remaining errors are
# those of periodic MOZYME without EWALD (KNOWN_ISSUES in fdcheck.py).  EWALD is the default for
# PM7 and PM6-ORG in solids; PM6 and its variants need the keyword.
add_fd_test(fd-fast-water_box-PM6-ORG-moz-ewald consistency-fast water_box PM6-ORG --mozyme --n-atom-coords 3)
# EWALD in conventional solids
add_fd_test(fd-fast-lif-PM6-ewald consistency-fast lif PM6 --extra EWALD --n-atom-coords 6)
add_fd_test(fd-fast-water_box-PM6-ORG-ewald consistency-fast water_box PM6-ORG --n-atom-coords 6)
# PM7's dispersion and H-bond gradients in solids, taken from a neighbour grid and threaded
add_fd_test(fd-fast-water_box-PM7 consistency-fast water_box PM7 --n-atom-coords 6)
# The stretched H-bond O25-H27...O37 (H 1.25 A from its donor) is inside the H4 bond switch of #357;
# its atoms are always checked (FOCUS_ATOMS in fdcheck.py).
add_fd_test(fd-fast-oh_stretch-PM6-D3H4 consistency-fast oh_stretch PM6-D3H4 --n-atom-coords 3)
add_fd_test(fd-fast-oh_stretch-PM6-ORG-moz consistency-fast oh_stretch PM6-ORG --mozyme --n-atom-coords 3)

option(CONSISTENCY_TESTS "Add the full finite-difference gradient matrix (ctest label 'release'; slow)" OFF)
if(CONSISTENCY_TESTS)
  set(_methods PM7 PM6-ORG PM6-D3H4 PM6-D3 PM6-DH+ PM6-DH2 PM6 AM1 RM1)
  foreach(_method ${_methods})
    string(REPLACE "+" "plus" _m "${_method}")
    foreach(_system water_cluster yne oh_stretch)
      add_fd_test(fd-${_system}-${_m}-conv release ${_system} ${_method})
      add_fd_test(fd-${_system}-${_m}-conv-cosmo release ${_system} ${_method} --cosmo)
      add_fd_test(fd-${_system}-${_m}-moz release ${_system} ${_method} --mozyme)
      add_fd_test(fd-${_system}-${_m}-moz-cosmo release ${_system} ${_method} --mozyme --cosmo)
    endforeach()
    foreach(_system water_box lif hbface_box)
      add_fd_test(fd-${_system}-${_m}-conv release ${_system} ${_method})
      add_fd_test(fd-${_system}-${_m}-moz release ${_system} ${_method} --mozyme)
      if(_method MATCHES "^(PM7|PM6-ORG)$")   # EWALD is their default: also without it
        add_fd_test(fd-${_system}-${_m}-conv-noewald release ${_system} ${_method} --extra NOEWALD)
        add_fd_test(fd-${_system}-${_m}-moz-noewald release ${_system} ${_method} --mozyme --extra NOEWALD)
      elseif(_method MATCHES "^(PM6-D3H4|PM6)$")   # EWALD is optional for these
        add_fd_test(fd-${_system}-${_m}-conv-ewald release ${_system} ${_method} --extra EWALD)
        add_fd_test(fd-${_system}-${_m}-moz-ewald release ${_system} ${_method} --mozyme --extra EWALD)
      endif()
    endforeach()
  endforeach()
endif()
