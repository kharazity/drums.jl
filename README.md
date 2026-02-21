# Drums.jl 🥁

Julia package for simulating drum membrane acoustics using Finite Element Method (FEM) modal synthesis with an interactive GLMakie GUI.

## Mathematical Formulation

### The Wave Equation

We solve the **2D damped wave equation** on an arbitrary membrane domain Ω with fixed (Dirichlet) boundary:

```
ü(x,t) + 2α(f)·u̇(x,t) = c² ∇²u(x,t) + f(x,t)
```

where:
- **u(x,t)** is the transverse membrane displacement
- **c = √(T/ρₛ)** is the wave speed (tension T, surface density ρₛ)
- **α(f) = α₀ + α₁·f** is frequency-dependent damping
- **f(x,t)** is the external strike force

### FEM Modal Decomposition

The domain is triangulated using Constrained Delaunay Triangulation (CDT), and the PDE is discretized into a generalized eigenvalue problem:

```
K·φₙ = λₙ·M·φₙ
```

where K is the stiffness matrix, M is the mass matrix, and (λₙ, φₙ) are eigenvalue/eigenvector pairs representing the natural frequencies and mode shapes of the membrane.

The displacement is expanded as a sum over modes: **u(x,t) = Σ qₙ(t)·φₙ(x)**, which decouples into independent modal ODEs.

### Complex Phasor Synthesis

Each modal ODE is converted to a first-order complex phasor state:

```
Żₙ = λₙ·Zₙ + Γₙ·f(t),  where λₙ = -αₙ + iωₙ
```

This is integrated exactly using an exponential integrator (Zero-Order Hold):

```
Zₙ[k+1] = Eₙ·Zₙ[k] + Gₙ·f[k]
```

where **Eₙ = exp(λₙ·Δt)** is the exact per-sample phasor rotation, and **Gₙ = (Eₙ-1)/λₙ · Γₙ** is the ZOH input gain. The output is **y[k] = Σ 2·pₙ·Re(Zₙ)**, where pₙ is the mode amplitude at the pickup location.

The strike forcing f(t) is a smooth temporal bump function **exp(-1/(1-ξ²))** with duration inversely proportional to strike velocity.

## Installation

```bash
git clone https://github.com/kharazity/Drums.jl
cd Drums.jl
julia --project=.
```

Then in the Julia REPL:
```julia
using Pkg; Pkg.instantiate()
```

## Usage

### Scripting

```julia
using Drums

geom = SquareGeometry(0.3)
grid = build_grid(geom; nel_per_side=40)
fem = assemble_matrices(grid)
modes = solve_modes(fem.K, fem.M, fem.free_dofs_idx; n_modes=50)
params = SynthesisParams(T=200.0, rho_s=0.26, duration=2.0)
signal = synthesize(modes, fem, (0.1, 0.1), (0.05, 0.05), params)
write_wav(signal, "square_drum.wav")
```

### Interactive GUI

```julia
include("src/GUI.jl")
DrumsGUI.launch_gui()
```

## GUI Controls

| Control | Description |
|---|---|
| **Geometry** | Square, Rectangle, Triangle, Circle, Polygon, Ellipse, Custom (draw), Isospectral |
| **Size / a** | Primary dimension or semi-axis a (meters) |
| **Height / b** | Height (Rect) or semi-axis b (Ellipse) |
| **Mesh Density** | Elements per side for triangulation |
| **Modes** | Number of eigenmodes to compute |
| **Tension** | Membrane tension T (N/m) |
| **Damping (α₀)** | Frequency-independent damping rate |
| **Freq Damp (α₁)** | Frequency-proportional damping |
| **Strike Width (δ)** | Spatial extent of mallet contact |
| **Duration** | Audio synthesis duration (seconds) |
| **Custom Drawing** | Click vertices → Finish Draw → plays like any other shape |

## Geometries

- `SquareGeometry(L)` — square membrane
- `RectangleGeometry(w, h)` — rectangular membrane
- `CircleGeometry(R)` — circular membrane (Gmsh)
- `EllipseGeometry(a, b)` — elliptical membrane (Gmsh)
- `RegularNGonGeometry(n, L)` — regular polygon (Gmsh)
- `IsospectralGeometry(density)` — GWW isospectral drum pair
- `PolygonGeometry(points)` — arbitrary polygon boundary
- `CustomGeometry(path)` — load `.msh` file

## Architecture

- **`Geometry.jl`** — Geometry type definitions
- **`Meshing.jl`** — Grid generation using Ferrite + Gmsh
- **`FEM.jl`** — Stiffness (K) and mass (M) matrix assembly
- **`Eigensolver.jl`** — Eigenvalue solver (Arpack)
- **`Synthesis.jl`** — ZOH modal synthesis with multi-threading
- **`GUI.jl`** — GLMakie interactive application
- **`Export.jl`** — WAV file export

See `examples/` for Jupyter notebooks.

## License

MIT
