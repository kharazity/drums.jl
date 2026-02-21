"""
    Drums

Julia package for simulating drum membrane acoustics via FEM modal synthesis.

# Workflow
```julia
using Drums

# 1. Define geometry
geom = SquareGeometry(0.3)          # 30 cm × 30 cm drum

# 2. Build mesh
grid = build_grid(geom; nel_per_side=30)

# 3. Assemble FEM matrices
fem = assemble_matrices(grid)

# 4. Solve for eigenmodes
modes = solve_modes(fem.K, fem.M, fem.free_dofs_idx; n_modes=80)

# 5. Synthesize audio
params = SynthesisParams(T=200.0, rho_s=0.26, duration=2.0)
signal = synthesize(modes, fem.dh, (0.1, 0.05), (0.0, 0.0), params)

# 6. Export
write_wav(signal, "drum.wav"; sample_rate=params.sample_rate)
```
"""
module Drums

include("Geometry.jl")
include("Meshing.jl")
include("FEM.jl")
include("Eigensolver.jl")
include("Synthesis.jl")
include("Export.jl")
include("Visualization.jl")

using .Geometry
using .Meshing
using .FEM
using .Eigensolver
using .Synthesis
using .Export
using .Visualization

export
    # Geometry
    AbstractGeometry, SquareGeometry, RectangleGeometry, CircleGeometry,
    CustomGeometry, RegularNGonGeometry, EllipseGeometry, IsospectralGeometry,
    PolygonGeometry,
    # Meshing
    build_grid,
    # FEM
    MembraneFEMProblem, assemble_matrices,
    # Eigensolver
    ModeData, solve_modes,
    # Synthesis
    SynthesisParams, synthesize,
    # Export
    write_wav,
    # Visualization
    mesh_nodes, mesh_triangles, mesh_polygons

end # module Drums
