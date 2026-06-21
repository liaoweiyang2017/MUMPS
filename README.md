# MUMPS.jl

Julia interface to [MUMPS (MUltifrontal Massively Parallel sparse direct Solver)](http://mumps-solver.org/), version 5.8.1.
This wrapper targets the **sequential, OpenMP-enabled** build with **64-bit Metis** ordering — no MPI required.

---

## License

Please read and accept the [MUMPS 5.8.1 license](MUMPS_5.8.1/LICENSE) before use.
The MUMPS source is released under the CeCILL-C license.
This Julia wrapper is provided under the MIT License.

---

## Benchmark Example

MUMPS is considerably faster than Julia's backslash for large sparse systems,
and a single factorization can be reused across many right-hand sides.

### Poisson system (real, double precision)

| Grid size | MUMPS (s) | Julia `\` (s) | Speedup |
|-----------|-----------|---------------|---------|
| 8³        | 0.0013    | 0.0030        | 2.24×   |
| 16³       | 0.0197    | 0.0214        | 1.08×   |
| 32³       | 0.4160    | 0.3997        | 0.96×   |
| 48³       | 2.3682    | 3.4196        | 1.44×   |
| 64³       | 10.923    | 16.120        | 1.48×   |

### Poisson system + imaginary identity (complex)

| Grid size | MUMPS (s) | Julia `\` (s) | Speedup |
|-----------|-----------|---------------|---------|
| 16³       | 0.047     | 0.087         | 1.87×   |
| 32³       | 1.312     | 2.502         | 1.91×   |
| 48³       | 11.09     | 24.06         | 2.17×   |
| 64³       | 58.47     | 157.3         | 2.69×   |

---

## Directory layout

```
MUMPS.jl/
├── MUMPS_5.8.1.tar.gz    MUMPS 5.8.1 source archive (extract before building)
├── metis-5.2.1.tar.gz    METIS 5.2.1 source archive (64-bit build)
├── GKlib.zip             GKlib source archive (required by METIS 5.2.x)
├── MUMPS_5.8.1/          ← created by extracting MUMPS_5.8.1.tar.gz
│   ├── Makefile.inc      ← must be created manually (see Step 1 below)
│   ├── src/              MUMPS Fortran/C sources
│   ├── include/          MUMPS headers (dmumps_struc.h, etc.)
│   ├── lib/              compiled MUMPS static libraries (after make)
│   ├── libseq/           sequential MPI stub (replaces real MPI)
│   └── PORD/             built-in ordering library (fallback)
├── src/
│   ├── Makefile          ← drives the full build
│   ├── mumps_p.f90       Fortran module — real solver wrappers
│   ├── mumps_cmplx_p.f90 Fortran module — complex solver wrappers
│   ├── call_mumps_p.f90  C-callable entry points (real)
│   └── call_mumps_cmplx_p.f90  C-callable entry points (complex)
├── lib/
│   └── MUMPS             ← shared library loaded by Julia (after make)
└── test/                 Julia test scripts
```

---

## Prerequisites

### macOS

Install [Homebrew](https://brew.sh/) then:

```bash
# GNU Compiler Collection (provides gfortran with OpenMP support)
brew install gcc cmake

# Verify gfortran is available — Homebrew may name it gfortran-14 (or similar)
gfortran --version   # or: gfortran-14 --version

# Optional: check which gfortran Homebrew installed
ls /opt/homebrew/bin/gfortran*   # Apple Silicon
ls /usr/local/bin/gfortran*      # Intel Mac
```

No extra BLAS/LAPACK install is needed on macOS — the build uses Apple's
**Accelerate framework**, which ships with every macOS installation.

> **If Homebrew named the binary `gfortran-14` (or another version number)**
> and plain `gfortran` does not resolve, either:
> - Create a symlink: `ln -s $(brew --prefix gcc)/bin/gfortran-14 /opt/homebrew/bin/gfortran`
> - Or edit `FC` and `FL` in `MUMPS_5.8.1/Makefile.inc` to `gfortran-14`.

### Linux (Debian / Ubuntu)

```bash
sudo apt update
sudo apt install gfortran gcc make cmake \
     libopenblas-dev liblapack-dev
```

---

## Compilation — step by step

> **Verified on:** macOS Apple Silicon, Homebrew gfortran, Accelerate BLAS/LAPACK,
> MUMPS 5.8.1 + 64-bit Metis 5.2.1 + GKlib.
> Real residual: `1.9e-15`. Complex residual: `1.6e-16`.

All commands are run from the **root of this repository** unless stated otherwise.

---

### Step 0 — Build 64-bit GKlib and Metis from source

> **Why not `brew install metis`?**
> Homebrew's Metis uses 32-bit integer indices (`idx_t = int32`).
> MUMPS is compiled with `-DINTSIZE64` (all integers 64-bit), and MUMPS 5.8.1
> explicitly rejects 32-bit Metis in 64-bit mode (error -52 at runtime for
> large matrices). You must build Metis from source with 64-bit indices.
>
> **Why GKlib separately?**
> Metis 5.2.x uses GKlib as an external utility library (not bundled).
> It must be built and installed before Metis.
>
> Both source archives are already included in this repository — no internet
> access required.

```bash
# All commands from the root of this repository.

# --- GKlib ---
unzip GKlib.zip
# Check the extracted directory name (may be GKlib or GKlib-master, etc.)
ls -d GK*/
cd GKlib           # adjust if the extracted name differs
make config prefix=$HOME/metis64
make -j$(sysctl -n hw.logicalcpu 2>/dev/null || nproc)
make install
cd ..

# --- METIS 5.2.1 ---
tar xzf metis-5.2.1.tar.gz
cd METIS-5.2.1

# Patch include/metis.h to use 64-bit idx_t and real_t
# (macOS sed requires '' after -i; Linux omit the '')
sed -i '' 's/define IDXTYPEWIDTH 32/define IDXTYPEWIDTH 64/' include/metis.h
sed -i '' 's/define REALTYPEWIDTH 32/define REALTYPEWIDTH 64/' include/metis.h

# Configure (gklib_path = where GKlib was installed above)
make config prefix=$HOME/metis64 gklib_path=$HOME/metis64

# IMPORTANT: make config generates build/xinclude/metis.h and OVERRIDES the
# sed patch above. Re-patch the generated header:
sed -i '' 's/define IDXTYPEWIDTH 32/define IDXTYPEWIDTH 64/' build/xinclude/metis.h
sed -i '' 's/define REALTYPEWIDTH 32/define REALTYPEWIDTH 64/' build/xinclude/metis.h

# Fix CMake policy version (required for CMake >= 3.27), then build
cd build
cmake .. -DCMAKE_POLICY_VERSION_MINIMUM=3.5
cd ..
make -j$(sysctl -n hw.logicalcpu 2>/dev/null || nproc)
make install
cd ..
```

Verify the install:

```bash
ls ~/metis64/lib/          # should show: libGKlib.a  libmetis.a
grep IDXTYPEWIDTH ~/metis64/include/metis.h   # must print: #define IDXTYPEWIDTH 64
```

---

### Step 1 — Extract MUMPS and create Makefile.inc

```bash
tar xzf MUMPS_5.8.1.tar.gz
# This creates MUMPS_5.8.1/
ls MUMPS_5.8.1/Makefile      # should exist
```

Now create `MUMPS_5.8.1/Makefile.inc` with the following content
(copy-paste exactly):

```makefile
#
# Makefile.inc for MUMPS 5.8.1
# Configuration: gfortran + OpenMP, sequential (no MPI), PORD + Metis 64-bit
#
# Design notes:
#   - No MPI: uses the dummy libseq stub shipped with MUMPS
#   - 64-bit Metis from source (~/metis64) — Homebrew metis does NOT work
#   - 64-bit Fortran integers (-fdefault-integer-8) required by MUMPS.jl
#   - -DINTSIZE64 / -DPORD_INTSIZE64 keeps the C side consistent
#   - OpenMP (-fopenmp) for multithreaded BLAS (Fortran only)
#   - -fopenmp NOT set in OPTC: macOS gcc is Apple Clang, rejects that flag
#   - gfortran >= 10 requires -fallow-argument-mismatch
#

OS := $(shell uname)

########################################################################
# Orderings — PORD (built-in) + Metis 5.2.1 (64-bit, built from source)
########################################################################

LPORDDIR    = $(topdir)/PORD/lib/
IPORD       = -I$(topdir)/PORD/include/
LPORD       = -L$(LPORDDIR) -lpord$(PLAT)
LMETISDIR   = $(HOME)/metis64/lib
IMETIS      = -I$(HOME)/metis64/include
LMETIS      = -L$(LMETISDIR) -lmetis -lGKlib

ORDERINGSF  = -Dpord -Dmetis
ORDERINGSC  = $(ORDERINGSF)

LORDERINGS  = $(LMETIS) $(LPORD)
IORDERINGSF =
IORDERINGSC = $(IMETIS) $(IPORD)

########################################################################
# Library / linker settings
########################################################################

PLAT    =
LIBEXT  = .a
OUTC    = -o
OUTF    = -o
RM      = /bin/rm -f

ifeq ($(OS),Darwin)
  LIBEXT_SHARED = .dylib
  SONAME        = -install_name
  SHARED_OPT    = -dynamiclib
  SHARED_FLAG   = -dynamiclib
else
  LIBEXT_SHARED = .so
  SONAME        = -soname
  SHARED_OPT    = -shared
  SHARED_FLAG   = -shared
endif

FPIC_OPT = -fPIC

########################################################################
# Compilers
# NOTE: AR must have a trailing space so MUMPS Makefile can append the
#       library filename directly: $(AR)$(lib) -> "ar vr libname.a"
########################################################################

CC     = gcc
FC     = gfortran
FL     = gfortran
AR     = ar vr 
RANLIB = ranlib

########################################################################
# BLAS / LAPACK
#
# macOS: Accelerate framework ships with the OS — nothing extra to install.
# Linux: install e.g.  apt install libopenblas-dev liblapack-dev
########################################################################

ifeq ($(OS),Darwin)
  LAPACK  = -framework Accelerate
  LIBBLAS =
else
  LAPACK  = -llapack
  LIBBLAS = -lblas
  # OpenBLAS alternative:
  # LAPACK  =
  # LIBBLAS = -lopenblas
endif

########################################################################
# Sequential MPI stub
########################################################################

INCSEQ = -I$(topdir)/libseq
LIBSEQ = $(LAPACK) -L$(topdir)/libseq -lmpiseq$(PLAT)

LIBOTHERS = -lpthread

########################################################################
# Fortran / C name-mangling convention
########################################################################

CDEFS = -DAdd_

########################################################################
# Compiler options
########################################################################

OPTF = -O3 -fPIC -fopenmp -fdefault-integer-8 -fallow-argument-mismatch
OPTC = -O3 -fPIC -DINTSIZE64 -DPORD_INTSIZE64
OPTL = -O3 -fopenmp -fdefault-integer-8

########################################################################
# Sequential build selector
########################################################################

INCS         = $(INCSEQ)
LIBS         = $(LIBSEQ)
LIBSEQNEEDED = libseqneeded
```

> If your gfortran binary is named `gfortran-14` (or similar), update `FC`, `FL`
> in the Compiler section accordingly.

---

### Step 2 — Build MUMPS static libraries

```bash
cd MUMPS_5.8.1
make d z
cd ..
```

`d` = double-precision real, `z` = double-precision complex.
These are the only two arithmetics used by MUMPS.jl.

Expected output (abbreviated):

```
cd libseq; make
ar vr ../lib/libmpiseq.a ...
cd src;  make d
ar vr ../lib/libmumps_common.a ...
ar vr ../lib/libdmumps.a ...
cd src;  make z
ar vr ../lib/libzmumps.a ...
```

After this step the following files should exist:

```
MUMPS_5.8.1/lib/libdmumps.a
MUMPS_5.8.1/lib/libzmumps.a
MUMPS_5.8.1/lib/libmumps_common.a
MUMPS_5.8.1/PORD/lib/libpord.a
MUMPS_5.8.1/libseq/libmpiseq.a
```

---

### Step 3 — Build the Julia shared wrapper

```bash
cd src
make
cd ..
```

This compiles the four Fortran wrapper files and links them together with the
MUMPS static libraries into a single shared library at `lib/MUMPS`.

Verify:

```bash
ls -lh lib/MUMPS
file lib/MUMPS      # should say: Mach-O dynamiclib (macOS) or ELF shared object (Linux)
otool -L lib/MUMPS | grep metis   # should show ~/metis64/lib/... (macOS)
```

---

### Step 4 — Test from Julia

```julia
using Pkg
Pkg.activate(".")   # activate MUMPS.jl as a local package from its root dir

using MUMPS, SparseArrays, LinearAlgebra

# Real test
n = 100
A = sprand(n, n, 0.1) + 10*I
b = rand(n)
x = solveMUMPS(A, b)
println("Real residual = ", norm(A*x - b) / norm(b))   # expect ~1e-15

# Complex test
Ac = sprand(ComplexF64, n, n, 0.2) + ComplexF64(0.1, 0.1)*I
bc = rand(ComplexF64, n)
xc = solveMUMPS(Ac, bc)
println("Complex residual = ", norm(Ac*xc - bc) / norm(bc))  # expect ~1e-15
```

---

## Customising Makefile.inc

Open `MUMPS_5.8.1/Makefile.inc` and read the comments. Common adjustments:

### Compiler name differs from `gfortran`

```makefile
FC = gfortran-14   # or gfortran-13, g95, etc.
FL = gfortran-14
CC = gcc-14
```

### Metis installed to a non-default location

The default `Makefile.inc` points to `$(HOME)/metis64` (built from source per
Step 0 above). If you installed Metis elsewhere, update:

```makefile
LMETISDIR   = /path/to/metis64/lib
IMETIS      = -I/path/to/metis64/include
LMETIS      = -L$(LMETISDIR) -lmetis -lGKlib
```

Also update `LIB` in `src/Makefile` to match.

### OpenBLAS on Linux (single library for BLAS + LAPACK)

```makefile
LAPACK  =
LIBBLAS = -lopenblas
```

Or with a custom install path:

```makefile
LAPACK  =
LIBBLAS = -L/opt/OpenBLAS/lib -lopenblas
```

Add `-Wl,-rpath,/opt/OpenBLAS/lib` to `OPTL` if the library is not on
the system linker search path.

### OpenBLAS on macOS via Homebrew

```makefile
# Intel Mac
LAPACK  =
LIBBLAS = -L/usr/local/opt/openblas/lib -lopenblas

# Apple Silicon Mac
LAPACK  =
LIBBLAS = -L/opt/homebrew/opt/openblas/lib -lopenblas
```

Comment out the `-framework Accelerate` line in the `ifeq ($(OS),Darwin)` block.

### Disable Metis (use AMD ordering only, no external library)

If you cannot build 64-bit Metis, remove Metis from the ordering section in
`Makefile.inc`:

```makefile
ORDERINGSF  = -Dpord
ORDERINGSC  = $(ORDERINGSF)
LORDERINGS  = $(LPORD)
IORDERINGSC = $(IPORD)
```

And in `src/Makefile`, remove `-lmetis -lGKlib` from `LIB`. MUMPS will then
use its internal AMD ordering (fast, no external dependency).

### Remove OpenMP (pure single-threaded build)

Remove `-fopenmp` from `OPTF` and `OPTL`.
Then also remove `-fopenmp` from the `$(FL) ... $(SHARED_FLAG)` line in
`src/Makefile`.

---

## How the build works (internals)

### Why 64-bit integers?

The Julia `ccall` declarations in `src/MUMPSfuncs.jl` use `Int64` for all
integer arguments. For Fortran `integer` to match `Int64`, gfortran must
compile with `-fdefault-integer-8` (promotes all default-integer to 8 bytes).
The C side is kept consistent by `-DINTSIZE64` and `-DPORD_INTSIZE64`.

### Why 64-bit Metis?

When MUMPS is compiled with `-DINTSIZE64`, it sets an internal flag (`KEEP(10)=1`)
indicating 64-bit integer mode. MUMPS 5.8.1 then checks at runtime that Metis
was also compiled with 64-bit `idx_t`. If Metis is 32-bit, MUMPS returns
error -52 and aborts. Homebrew's `metis` package uses 32-bit indices by default,
so it **cannot** be used here — Metis must be built from source with
`IDXTYPEWIDTH 64`.

### Why GKlib separately?

Metis 5.2.x (the current KarypisLab release) uses GKlib as a separate utility
library. The symbols `gk_malloc`, `gk_free`, `gk_CPUSeconds`, etc. live in
`libGKlib.a` and must be linked explicitly alongside `libmetis.a`. Earlier
METIS versions (5.0.x) bundled GKlib directly inside `libmetis.a`, so this
step was not needed.

### Why `-fcray-pointer`?

The wrapper files `call_mumps_p.f90` and `call_mumps_cmplx_p.f90` use
Cray-style integer–pointer aliasing:

```fortran
pointer ( pm, mumps_par )
pm = loc(pmumps_par)
```

This GFortran extension requires `-fcray-pointer` at compile time.

### Sequential build (no MPI)

MUMPS is designed for distributed-memory MPI runs, but ships a minimal
MPI stub in `libseq/` that defines all required MPI symbols as no-ops.
Setting `LIBSEQNEEDED = libseqneeded` in `Makefile.inc` triggers MUMPS to
build and link `libseq/libmpiseq.a` instead of a real MPI library.

### OpenMP and multithreaded BLAS

`-fopenmp` enables OpenMP directives in MUMPS (used mainly around BLAS calls
in the factorization kernels). When combined with a multithreaded BLAS
(OpenBLAS, MKL, Accelerate), this provides shared-memory parallelism within a
single process without any MPI overhead.

---

## Clean / rebuild

```bash
# remove compiled MUMPS libs and Julia wrapper (keeps source)
cd src && make clean

# rebuild
cd MUMPS_5.8.1 && make d z && cd ../src && make

# full clean from scratch (re-extract everything)
rm -rf MUMPS_5.8.1 ~/metis64
# then re-run from Step 0
```

---

## Troubleshooting

### `make: gfortran: No such file or directory`

Homebrew installs gfortran as a versioned binary. Find it and either create a
symlink or set `FC`/`FL` explicitly:

```bash
ls /opt/homebrew/bin/gfortran*   # Apple Silicon
ls /usr/local/bin/gfortran*      # Intel Mac
# then:
export FC=gfortran-14 FL=gfortran-14 CC=gcc-14
cd src && make
```

### `ld: framework not found Accelerate` (macOS)

This happens if you are using a very old Xcode command-line tools. Update:

```bash
softwareupdate --install -a
xcode-select --install
```

### `Error: Type mismatch in argument` (gfortran < 10)

Remove `-fallow-argument-mismatch` from `OPTF` in `Makefile.inc`.
This flag is only needed for gfortran 10 and later.

### `undefined symbol: dmumps_` at Julia runtime

The static MUMPS libraries were not linked into `lib/MUMPS`. Rebuild:

```bash
cd src && make clean && make
```

Then check that `lib/MUMPS` is a valid shared library (`file lib/MUMPS`).

### `MUMPS: error --> -52 <--` at runtime

MUMPS is compiled with 64-bit integers but is trying to use a 32-bit Metis.
This happens when Homebrew's `metis` (`brew install metis`) is used — it builds
with `IDXTYPEWIDTH 32` which is incompatible. Fix: follow Step 0 to build
64-bit GKlib + Metis from source, then rebuild MUMPS.

Alternatively, disable Metis entirely (see "Disable Metis" under
Customising Makefile.inc) — MUMPS will fall back to internal AMD ordering.

### `Undefined symbols: _gk_malloc, _gk_free, ...` at link time

GKlib was not added to the link line. In `src/Makefile`, add `-lGKlib` after
`-lmetis`:

```makefile
LIB = ... -L$(LMETISDIR) -lmetis -lGKlib ...
```

Also add `-lGKlib` to `LMETIS` in `MUMPS_5.8.1/Makefile.inc`.

### OpenMP warnings about thread binding on macOS

This is harmless. To suppress, add to your shell environment:

```bash
export OMP_NUM_THREADS=4          # or however many cores you want
export VECLIB_MAXIMUM_THREADS=4   # for Accelerate framework
```

### Out-of-memory during factorization (`MUMPS error -9`)

MUMPS automatically retries with more workspace (see `factor_matrix` in
`src/mumps_p.f90`). If it keeps failing, the system simply does not have
enough RAM for that problem size.

---

## Notes on MUMPS 5.8.1 vs 5.0.1

The API visible to this Julia wrapper (`DMUMPS_STRUC`, `ZMUMPS_STRUC`,
`DMUMPS`, `ZMUMPS` entry points) is backward-compatible. In particular:

- `%NZ` (standard integer) is retained for backward compatibility alongside
  the new `%NNZ` (64-bit integer) field — no wrapper changes needed.
- `%RHS_SPARSE`, `%IRHS_SPARSE`, `%IRHS_PTR`, `%NZ_RHS` are all present —
  sparse right-hand-side functionality works unchanged.
- The `-fallow-argument-mismatch` flag is now required because gfortran 10+
  enforces stricter argument-type checking against legacy MUMPS Fortran code.
- MUMPS 5.8.1 verifies at runtime that external ordering libraries match the
  integer width of the MUMPS build. A 32-bit Metis with a 64-bit MUMPS build
  triggers error -52 — this did not exist in 5.0.1.
