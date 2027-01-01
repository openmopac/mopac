# Molecular Orbital PACkage (MOPAC)

[![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](https://opensource.org/licenses/Apache-2.0)
[![DOI](https://joss.theoj.org/papers/10.21105/joss.08025/status.svg)](https://doi.org/10.21105/joss.08025)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.6511958.svg)](https://doi.org/10.5281/zenodo.6511958)
[![Anaconda-Server Badge](https://anaconda.org/conda-forge/mopac/badges/version.svg)](https://anaconda.org/conda-forge/mopac)
![build](https://github.com/openmopac/mopac/actions/workflows/CI.yaml/badge.svg)
[![codecov](https://codecov.io/gh/openmopac/mopac/branch/main/graph/badge.svg?token=qM2KeRvw06)](https://codecov.io/gh/openmopac/mopac)

This is the official repository of the modern open-source version of MOPAC, 
which is a direct continuation of the commercial development and distribution of MOPAC that ended at MOPAC 2016.

[![mopac_at_molssi](.github/mopac_at_molssi.png)](https://molssi.org)

MOPAC is actively maintained and curated by the [Molecular Sciences Software Institute (MolSSI)](https://molssi.org).

For detailed information about MOPAC, see its [website](https://openmopac.github.io). A brief summary for developers is provided below.

## About

MOPAC is a popular semiempirical quantum chemistry package that was first released in 1983.
MOPAC can perform quantum mechanical calculations of molecules and materials, much like *ab initio* quantum chemistry packages such as [Gaussian](https://www.gaussian.com).
Semiempirical calculations are around 1000x faster than *ab initio* calculations, but they are usually less accurate and less predictive because they rely on
simplified models fit to experimental data rather than more complicated and comprehensive theories.
The speed and ease-of-use of MOPAC make it a good teaching tool, either to teach physical chemistry concepts to students or to prepare for the use
of more expensive quantum chemistry software. It can also be useful for high-throughput calculations in screening and informatics applications.

## Performance and system size

- **Threads:** MOPAC uses one thread by default, which is best for small molecules. For large systems, add the keyword
  [`THREADS=n`](https://openmopac.net/Manual/threads.html) to use `n` processor cores,
  or `THREADS=AUTO` to let MOPAC choose the number from the size and kind of the calculation. The environment variable `OMP_NUM_THREADS` also works.
- **Large systems:** beyond a few hundred atoms, use the linear-scaling solver by adding the keyword
  [`MOZYME`](https://openmopac.net/Manual/mozyme.html). It works for closed-shell systems, such as most proteins and solvated molecules.
- **How large:** with MOZYME, 10,000 atoms is practical on a laptop, and 100,000 or more on a large server.

For example, geometry optimizations with version 23.3.0, using PM6-ORG and `MOZYME`:

| System | Atoms | Computer | First step | Each later step | Memory |
|---|---|---|---|---|---|
| Water sphere | 9,999 | Laptop (Apple M3 Pro), `THREADS=5` | 61 s | 15 s | 1.6 GB |
| The same, with `CUTOFF=6` | 9,999 | Laptop (Apple M3 Pro), `THREADS=5` | 25 s | 8 s | 1.0 GB |
| Protein in water, periodic, with `CUTOFF=6` | 100,868 | Server (AMD EPYC 7702), `THREADS=64` | 19 min | 1.6 min | 17 GB |

[`CUTOFF=6`](https://openmopac.net/Manual/cutoff.html) is a faster, more approximate setting, meant for the early part of an optimization.

## Building

Pre-built versions of MOPAC on Linux, Mac, and Windows are available with every [GitHub Release](https://github.com/openmopac/mopac/releases)
and also available on the Conda package manager using the command:
```
conda install -c conda-forge mopac
```

MOPAC can be built using its CMake build system. This repository has a [GitHub Actions workflow](https://github.com/openmopac/mopac/blob/main/.github/workflows/CI.yaml)
to build MOPAC, and you can build it locally using the standard CMake out-of-source invocation:
```
mkdir build
cd build
cmake ..
make
```
MOPAC will build without any other CMake options if a Fortran compiler, BLAS/LAPACK, Python 3, and NumPy are found in the software environment.
To build with optional [MolSSI Driver Interface(MDI)](https://molssi-mdi.github.io/MDI_Library/) engine support, use the CMake command-line option `-DMDI=ON`.

## Usage

While MOPAC is often used through its integration with other software such as [WebMO](https://www.webmo.net), it is primarily a command-line program
that operates through input and output files. Recent versions of MOPAC also has an application programming interface (API) for a subset of functionality.

Examples of command-line and API usage are provided in the [`/examples` folder](https://github.com/openmopac/mopac/tree/main/examples) of this repository.

## Citation

The following paper should be cited by scientific publications that use an open-source version of the MOPAC software package:

J. E. Moussa and J. J. P. Stewart, MOPAC: An open-source semiempirical molecular orbital program, *J. Open Source Softw.* **2026**, *11*(119), 8025.
DOI:[10.21105/joss.08025](https://doi.org/10.21105/joss.08025)

Alternatively, the open-source MOPAC software package can be cited directly through a software citation to its archival copy on Zenodo at
DOI:[10.5281/zenodo.6511958](https://doi.org/10.5281/zenodo.6511958).
