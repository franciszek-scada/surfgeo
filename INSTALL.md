# Installing `surfgeo`

> **For AI Agents & Coding Assistants (LLM `INSTALL.md` Standard):**
> Follow the deterministic, non-interactive steps below to build, verify, and install `surfgeo`. Execute commands sequentially from the repository root (`surfgeo/`). Do not prompt the user unless a required system prerequisite (`gfortran`/`ifx` or `fpm`) is missing and cannot be installed automatically.

---

## 1. Prerequisites

| Dependency | Minimum Version | Check Command | Purpose |
| :--- | :--- | :--- | :--- |
| **Fortran Compiler** (`gfortran` or `ifx`) | GCC 9+ / Intel oneAPI 2021+ | `gfortran --version` | Compiles Fortran 2008/2018 source with OpenMP |
| **Fortran Package Manager (`fpm`)** | `>= 0.9.0` | `fpm --version` | Builds library, CLI executable, and test suite |
| **Git** | `>= 2.20` | `git --version` | Clones repository |

---

## 2. Standard Installation (Recommended via `fpm`)

### Step 1: Clone the Repository
```bash
git clone https://github.com/OWNER/surfgeo.git
cd surfgeo
```

### Step 2: Build with OpenMP Enabled
```bash
fpm build --profile release --flag "-fopenmp"
```

### Step 3: Run Verification Tests
```bash
fpm test --profile release --flag "-fopenmp"
```
*Expected output:* `All tests passed successfully!` with exit status `0`.

### Step 4: Install Binary and Library Locally
```bash
fpm install --profile release --flag "-fopenmp" --prefix "$HOME/.local"
```
Ensure `$HOME/.local/bin` is in your `PATH`:
```bash
export PATH="$HOME/.local/bin:$PATH"
```

---

## 3. Alternative Build (Direct Compiler Invocation without `fpm`)

If `fpm` is unavailable in the target environment, compile the modules in dependency order directly:

```bash
mkdir -p build
gfortran -O3 -fopenmp -std=f2008 -Jbuild \
  src/kinds_mod.f90 \
  src/mesh_io_mod.f90 \
  src/ddg_ops_mod.f90 \
  src/levelset_ib_mod.f90 \
  app/main.f90 \
  -o build/surfgeo
```

---

## 4. Verification & Smoke Test

Run the following command to confirm the binary executes properly:

```bash
surfgeo --version
surfgeo gen-sphere /tmp/test_sphere.obj 1.0 3 && surfgeo info /tmp/test_sphere.obj
```

**Expected Verification Criteria:**
- Exit code: `0`
- `Topology     : V = 642, F = 1280, Euler Chi = 2`
- `Integral K dA:  1.25663706E+01 (Gauss-Bonnet 2*pi*Chi =  1.25663706E+01)`

---

## 5. Troubleshooting

- **`fpm: command not found`**: Install `fpm` via Conda (`conda install -c conda-forge fpm`), Homebrew (`brew install fpm`), or download the single binary from `https://github.com/fortran-lang/fpm/releases`.
- **OpenMP flag on Intel `ifx`**: Replace `--flag "-fopenmp"` with `--flag "-qopenmp"`.
- **Single-threaded build (no OpenMP)**: Omit `--flag "-fopenmp"`; all `!$omp` directives are standard Fortran comments and safely ignored when OpenMP is disabled.
