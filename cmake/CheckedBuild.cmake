# Checked build (CI job checked-build; see tests/README.md), included with
#   -DCMAKE_PROJECT_INCLUDE=<source dir>/cmake/CheckedBuild.cmake
# next to -DCMAKE_BUILD_TYPE=Debug and the checking flags in CMAKE_Fortran_FLAGS_DEBUG.
# gfortran (13 and 15 at least) refuses -finit-real=snan for these two files: each declares
# an initialised local and an automatic array in the same statement ("Automatic array ...
# cannot have an initializer"). -fno-init-local-zero, which comes after the global flags,
# turns the initialisation off for them; -fcheck=all and the FPE traps still apply.
set_source_files_properties(
  ${CMAKE_SOURCE_DIR}/src/forces/deritr.F90
  ${CMAKE_SOURCE_DIR}/src/corrections/Hydrogen_bond_corrections.F90
  PROPERTIES COMPILE_OPTIONS "-fno-init-local-zero")
