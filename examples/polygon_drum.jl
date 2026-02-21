# Example: Regular N-Gon Drum (Hexagon)
#
# Generates and simulates a regular hexagonal drum membrane.

using Drums
using Ferrite

# 1. Define Geometry
# Hexagon (n=6) with apothem L=0.3m (distance from center to edge midpoint)
# This means circumradius R = L / cos(pi/6) = 0.3 / (sqrt(3)/2) approx 0.346m
geom = RegularNGonGeometry(6, 0.3)

println("Building mesh for Hexagon...")
grid = build_grid(geom; nel_per_side=20)

# 2. Assemble FEM
println("Assembling FEM matrices...")
fem = assemble_matrices(grid)

println("  Total DOFs: ", Ferrite.ndofs(fem.dh))

# 3. Solve Modes
n_modes = 50
println("Solving for $n_modes eigenmodes...")
modes = solve_modes(fem.K, fem.M, fem.free_dofs_idx; n_modes=n_modes)

println("  Lowest 5 eigenvalues: ", round.(modes.eigenvalues[1:5]; digits=3))

# 4. Synthesize
params = SynthesisParams(
    T = 200.0,
    rho_s = 0.26,
    duration = 2.0
)

println("Synthesizing...")
# Strike slightly off-center
signal = synthesize(modes, fem, (0.1, 0.05), (0.2, 0.0), params)

outfile = "polygon_drum.wav"
write_wav(signal, outfile)
println("Saved $outfile")
