# NucVib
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

After installation, the NucVib program suite is driven via the `nucvib` wrapper:

```bash
/path/to/install/bin/nucvib input.inp
```

The wrapper script automatically:
- Creates a scratch working directory
- Runs the workflow (`nucinp.x`, `nucfit.x`, `nucvib.x`)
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
- Sets a title for the calculation
- No required structure; a single descriptive line is typical

##### `*** FIT`
Controls the settings for `nucfit.x` to convert a potential on a grid into an analytic form via least-squares fitting.

Sections:
- `** POTENTIAL`
  - `* POTDATA` - external file with V(q) on a grid
  - `* COUPLING` - set the highest order of the nD terms (max 3)
- `** SCALING` - scaling factors per mode
- `** REFERENCE` - new reference values for the coordinates
- `** CUTOFF` - energy cutoff for 1D (float)
- `** SYMMETRY` - indicators for symmetry along the 1D potentials (0=asym, 1=symmetric)
- `** PRINT` - set the print level (usually 1 is enough)

##### `*** VIB`
Controls the settings for `nucvib.x` including the vibrational Hamiltonian, the solver and the density print out.

Sections:
- `** MASS` - mass of the quantum particle
- `** POTENTIAL`
  - `* POTTYPE` - `POLY` or `GRID`
- `** SOLVER` - `FBR` or `DVR`
- `** VIBSTATE` - number of vibrational states to calculate (integer)
- `** DIAG` - diagonalizer (`DSYEV`, `DSYEVD`, `DSYEVR`, `DSYEVX`)
- `** BASIS`
  - `* NFU` - highest harmonic oscillator quantum numbers per each dimension
  - `* MPU` - number of Gauss-Hermite integration points per each dimension
  - `* AUTOBASIS`
    - `TARGET` - target state to converge in 1D calculations (1=ground state, 2=fundamental, 3=1. overtone, etc.)
    - `CONV` - Sets a 10^-CONV cm-1 convergence threshold 
- `** DVRGRID`
  - `* GRID` - min/max values of the 1D grid (one line per dimension)
  - `* STRIDE` - number of steps for each coordinate (integer)
  - `* AUTOGIRD`
    - `TARGET` - target state to converge in 1D calculations (1=ground state, 2=fundamental, 3=1. overtone, etc.)
    - `CONV` - Sets a 10^-CONV cm-1 convergence threshold 
- `** DENSITY`
  - `* STATES` - indexes of states for which to evaluate/analyze the density
  - `* GEOMETRY` - geometry of the molecule in xyz-formatting (no comment line)
  - `* GRID` - min/max values of the 1D grid (one line per dimension)
  - `* STRIDE` - number of steps for each coordinate (integer)
- `** UNITS` - energy unit (HA: Hartree, CM: cm-1, KC: kcal/mol, KJ: kJ/mol, EV: eV)
- `** PRINT` - set the print level (usually 1 is enough)

Each block or section is optional unless required for the selected step (FIT or VIB). Unsupported or unrecognized headers are ignored silently.

For practical illustrations, see the `examples/` directory provided with the source distribution.

---

### Wrapper Script Options

The `nucvib` wrapper supports:

| Option               | Description |
|----------------------|-------------|
| `-t`, `--tmpdir DIR` | Use `DIR` as temporary working directory |
| `-c`, `--concat FILE`| Concatenate outputs into `FILE` |
| `--copy-all`         | Copy back all files from scratch, not just output |
| `-x`, `--exec DIR`   | Use executables from custom path `DIR` |
| `-v`, `--verbose`    | Print detailed execution info |
| `--tag STRING`       | Add user-defined tag to backup metadata |
| `-h`, `--help`       | Print help message |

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

## License

© [Your Name or Institution], 20XX. All rights reserved.  
(Or insert actual license here: MIT, BSD-3, GPL, etc.)

---

## Contact

For questions, bug reports, or collaboration requests, open an issue or contact [your.email@example.com].

