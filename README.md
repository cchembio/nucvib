# NucVib

**NucVib** is a modular Fortran-based program suite for generating vibrational wavefunctions and densities of single quantum particles in user-defined potentials. It supports sampling, potential fitting, and solving the vibrational Schrödinger equation using efficient numerical methods.

---

## Features

- Fortran-based, with minimal dependencies
- Solves vibrational wavefunctions and densities for single quantum particles
- Supports user-defined potentials via:
  - Polynomial expansion (`POLY`)
  - Grid interpolation (`GRID`)
- Two solver methods:
  - `FBR`: Finite Basis Representation
  - `DVR`: Discrete Variable Representation (sinc-DVR)
- Structured input format with hierarchical block structure
- Scratch-based execution and reproducible output via wrapper
- Metadata logging and optional backup tagging
- Clean installation via `configure` and `make`

---

## Build and Installation

### Requirements

- Fortran compiler (e.g., `ifort`, `gfortran`, `nvfortran`)
- LAPACK/BLAS (e.g., Intel MKL, OpenBLAS, or system LAPACK)

### Quick Start

```bash
./configure
make
make install
```

This installs the binaries and wrapper to `./bin/` by default. You can change this with:

```bash
./configure --prefix=/path/to/install
make install
```

---

## Usage

After installation, the **NucVib** program suite is driven via the `nucvib` wrapper:

```bash
/path/to/install/bin/nucvib input.inp
```

The wrapper script automatically:
- Creates a scratch working directory (can be set via environment variables `TMPDIR` or `SCRATCH`)
- Runs the workflow (`nucinp.x` -> `nucfit.x` -> `nucinp.x` -> `nucvib.x`)
- Places results and output files directly in the current working directory (CWD)
- If output files already exist, they are archived into a folder `out_N/` before the new run proceeds

---

### Input File Format

NucVib uses a hierarchical, block-based input format with four levels:

- `*** BLOCK` - major stages: `TITEL`, `FIT`, `VIB`
- `** SECTION` - logical divisions within each block
- `* OPTION` - specific input keywords
- sub-options - deeper parameters for some options (e.g. `AUTOBASIS`, `AUTOGRID`)

Each header is followed by one or more lines containing the actual values. Input is case-insensitive, except for lines that define filenames those retain their original case and are passed as-is. The order in which blocks for a given level appear does not matter. Many variables that can be set have reasonable default values.

#### Input File Reference

##### `*** TITEL`
- Input: [string]
- Sets a title for the calculation.
- No required structure; a single descriptive line is typical

##### `*** FIT`
Controls the settings for `nucfit.x` to convert a potential on a grid into an analytic form via least-squares fitting.

Sections:
- `** POTENTIAL`
  - `* POTDATA` Input: [string]
     - external file with V(q) on a grid [string]
  - `* COUPLING` Input: [int]
     - set the highest order of the nD terms (max 3)
- `** SCALING` Input: [float] Format: [space separated]
  - scaling factors for each coordinate
  - nucfit works internally with coordinates in Bohr and SCALING has to be set accordingly when coordinates are provided with a different unit.
- `** REFERENCE` Input: [float] Format: [space separated] 
  - per default the expansion point of the potential is the zero coordinate vector
  - this can be modified with reference to expand the potential about an arbitrary point
  - shift is applied before scaling (therefore the same unit as the input data has to be used)
- `** CUTOFF` Input: [float] Unit: [cm-1]
  - energy cutoff for 1D potentials (if not set an automatic procedure will be employed)
- `** SYMMETRY` Input: [int] Format: [space separated] 
  - indicators for symmetry along the 1D potentials (0=asym, 1=symmetric)
- `** PRINT` Input: [int]
  - set the print level (usually 1 is enough)

##### `*** VIB`
Controls the settings for `nucvib.x` including the vibrational Hamiltonian, the solver and the density print out.

Sections:
- `** MASS` Input: [float] Unit: [amu]
  - mass of the quantum particle
- `** POTENTIAL`
  - `* POTTYPE` Input: [string]
    - set the type of potential to either `POLY` or `GRID`
  - `* FILE` Input: [string]
    - file name that holds the potential
    - in case nucfit has been run before, this is optional
- `** SOLVER` Input: [string]
  - set the solver for the vibrational problem to `FBR` or `DVR`
- `** VIBSTATE` Input: [int]
  - number of vibrational states to calculate
- `** DIAG` Input: [string]
  - set diagonalizer that is used (`DSYEV`, `DSYEVD`, `DSYEVR`, `DSYEVX`)
  - optional with a default to `DSYEVX`
- `** CONSTRAINT` Input: [float] Unit: [Bohr]
  - requests a constrained calculation
  - the algorithm forces the expectation value to coincide with the constraint
  - currently only supports the vibrational ground state
  - currently only implemented for `FBR` solver
- `** NOPATCH` Switch 
  - `NucVib` implements a patching algorithm for holes in a `POLY` based `FBR` calculation
  - patching is applied only for integration points outside a trust region based on the fitted data
- `** BASIS`
  - `* NFU` Input: [int] Format: [space separated]
    - highest harmonic oscillator quantum numbers for each dimension
  - `* MPU` Input: [int] Format: [space separated]
    - number of Gauss-Hermite integration points for each dimension
  - `* AUTOBASIS`
    - `TARGET` Input: [int]
      - target state to converge in 1D calculations (1=ground state, 2=fundamental, 3=1. overtone, etc.)
    - `CONV` Input: [int]
      - Sets a 10^-CONV cm-1 convergence threshold 
- `** DVRGRID`
  - `* GRID` Input: [float] Unit: [Bohr] Format: [one line per dimension, space separated]
    - min/max values of the 1D DVR grids 
  - `* STRIDE` Input: [int] Format: [space separated]
    - number of steps for each coordinate
  - `* AUTOGIRD`
    - `TARGET` Input: [int]
      - target state to converge in 1D calculations (1=ground state, 2=fundamental, 3=1. overtone, etc.)
    - `CONV` Input: [int]
      - Sets a 10^-CONV cm-1 convergence threshold 
- `** DENSITY`
  - `* STATES` Input: [int] Format: [space separated]
    - indexes of states for which to evaluate/analyze the density [in
  - `* GEOMETRY` Unit: [Bohr] Format: [xyz-formatting]
    - geometry of the molecule
    - no comment line 
  - `* GRID` Input: [float] Unit: [Bohr] Format: [space separated]
    - min/max values of the 1D grid (one line per dimension)
  - `* STRIDE` Input: [int] Format: [space separated] 
    - number of steps for each dimension 
- `** UNITS` Input: [string] 
  - energy unit for eigenvalue printing (HA: Hartree, CM: cm-1, KC: kcal/mol, KJ: kJ/mol, EV: eV)
- `** PRINT` Input: [int]
  - set the print level

Each block or section is optional unless required for the selected step (FIT or VIB). Unsupported or unrecognized headers are ignored silently.

For practical illustrations, see the `examples/` directory provided with the source distribution.

---

### Wrapper Script Options

The `nucvib` wrapper supports:

| Option               | Description |
|----------------------|-------------|
| `-h`, `--help`       | Print help message |
| `-t`, `--tmpdir DIR` | Use `DIR` as temporary working directory |
| `-x`, `--exec DIR`   | Use executables from custom path `DIR` |
| `-c`, `--concat FILE`| Concatenate outputs into `FILE` |
| `--only-fit`         | Only perform the fitting of the potential |
| `--copy-all`         | Copy back all files from scratch |
| `--no-backup         | o not delete temporary scratch directory after run |
| `--keep-scratch      | Do not delete temporary scratch directory after run |
| `--tag STRING`       | Add user-defined tag to backup metadata |
| `-v`, `--verbose`    | Print detailed execution info |

---

## Developer Info

To clean or uninstall:

```bash
make clean       # removes object and module files
make uninstall   # removes installed binaries and cleans build artifacts
```

To force a reconfiguration:

```bash
./configure --fresh
```

The configure script supports manual overrides:

```bash
FC=gfortran FCFLAGS="-O3" LIBS="-lopenblas" ./configure
```

---

## Contact

For questions, bug reports, or collaboration requests, open an issue or contact [bschroe4@gwdg.de].

