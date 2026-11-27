# surfgeo

[![CI](https://github.com/OWNER/surfgeo/actions/workflows/ci.yml/badge.svg)](https://github.com/OWNER/surfgeo/actions/workflows/ci.yml)
[![Fortran](https://img.shields.io/badge/Fortran-2008%2F2018-734f96.svg)](https://fortran-lang.org/)
[![fpm](https://img.shields.io/badge/fpm-compatible-blue.svg)](https://fpm.fortran-lang.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

`surfgeo` is a zero-dependency modern Fortran command-line utility and library for **discrete differential geometry (DDG)**, **triangulated surface/solid analysis**, **immersed boundary (IBM) grid classification**, and **exact signed distance field (level-set) generation**.

---

## Features

- **Mesh I/O & Primitives**: Read/write Wavefront `.obj` and ASCII `.stl` surface meshes; generate subdivided analytical icospheres; export surface scalar/vector fields and 3D Cartesian volumes to legacy VTK (`.vtk`) for ParaView and VisIt.
- **Discrete Differential Geometry**:
  - Surface area, signed volume (via the divergence theorem), and topological Euler characteristic ($\chi = V - E + F$).
  - Angle-weighted vertex normals and mixed Voronoi/barycentric dual vertex areas (Meyer et al., 2003).
  - Cotangent-weighted Laplace-Beltrami operator, discrete mean curvature ($H$), and discrete Gaussian curvature ($K$ via angle defect, satisfying discrete Gauss-Bonnet $\sum K_i A_i = 2\pi\chi$).
  - Volume-preserving Taubin ($\lambda \mid \mu$) surface smoothing.
- **Level Sets & Immersed Boundaries**:
  - Exact 3D point-to-triangle Euclidean distance computation (Ericson closest-point simplex partitioning).
  - $C^0$-consistent inside/outside sign classification via angle-weighted face, edge, and vertex pseudonormals (Bærentzen & Aanæs, 2005).
  - OpenMP-parallel Cartesian voxel classification into Exterior Fluid (`0`), Immersed Boundary cut/forcing band (`1`), and Interior Solid (`-1`).

---

## Installation

See [INSTALL.md](INSTALL.md) for human-readable and AI-agent-ready installation instructions using the **Fortran Package Manager (`fpm`)**.

Quick start with `fpm`:

```bash
git clone https://github.com/OWNER/surfgeo.git
cd surfgeo
fpm build --profile release --flag "-fopenmp"
fpm test
```

---

## CLI Usage

```bash
# 1. Generate a watertight unit icosphere (4 subdivisions = 5,120 triangles)
fpm run --profile release -- gen-sphere sphere.obj 1.0 4

# 2. Inspect topology, surface area, signed volume, and H/K curvature bounds
fpm run --profile release -- info sphere.obj

# 3. Export discrete Mean (H) and Gaussian (K) curvatures to VTK PolyData
fpm run --profile release -- curv sphere.obj sphere_curv.vtk

# 4. Apply 15 passes of volume-preserving Taubin smoothing
fpm run --profile release -- smooth noisy_mesh.obj smoothed_mesh.obj 15

# 5. Compute a 64^3 exact Signed Distance Field and Immersed Boundary cell mask
fpm run --profile release -- levelset-ib sphere.obj sphere_ib.vtk 64 1.5
```

### Using `surfgeo` as an `fpm` Dependency

Add `surfgeo` to your project's `fpm.toml`:

```toml
[dependencies]
surfgeo = { git = "https://github.com/OWNER/surfgeo.git" }
```

---

## Repository Structure

```text
surfgeo/
├── fpm.toml                  # Fortran Package Manager manifest
├── INSTALL.md                # Human & LLM-standard installation guide
├── README.md                 # Project documentation
├── LICENSE                   # MIT License
├── .gitignore                # Build artifact ignores
├── .github/workflows/ci.yml  # GitHub Actions CI pipeline
├── src/
│   ├── kinds_mod.f90         # Precision kinds, data types, icosphere generator
│   ├── mesh_io_mod.f90       # OBJ, ASCII STL, and VTK PolyData/StructuredPoints I/O
│   ├── ddg_ops_mod.f90       # Cotangent Laplacian, H/K curvature, Taubin smoothing
│   └── levelset_ib_mod.f90   # Exact SDF with pseudonormals & IB cell tagging
├── app/
│   └── main.f90              # Command-line interface driver
└── test/
    └── test_surfgeo.f90      # Automated numerical & topological verification suite
```

---

## License

Distributed under the MIT License. See [LICENSE](LICENSE) for details.
