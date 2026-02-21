"""
Square drum example — Stage 1.

Simulates a 30 cm × 30 cm square membrane, struck near the center, and
writes the audio to "square_drum.wav" in the current directory.
"""

using Drums
using Ferrite

# ─── 1. Geometry ────────────────────────────────────────────────────────────
geom = SquareGeometry(0.30)   # 30 cm side length

# ─── 2. Mesh ────────────────────────────────────────────────────────────────
println("Building mesh...")
grid = build_grid(geom; nel_per_side=30)

# ─── 3. FEM assembly ────────────────────────────────────────────────────────
println("Assembling FEM matrices...")
fem = assemble_matrices(grid; order=1)
println("  Total DOFs:  $(Ferrite.ndofs(fem.dh))")
println("  Free DOFs:   $(length(fem.free_dofs_idx))")

# ─── 4. Eigenmodes ──────────────────────────────────────────────────────────
n_modes = 100
println("Solving for $n_modes eigenmodes...")
modes = solve_modes(fem.K, fem.M, fem.free_dofs_idx; n_modes=n_modes)
println("  Lowest 5 eigenvalues: ", round.(modes.eigenvalues[1:5]; digits=3))

# ─── 5. Modal synthesis ─────────────────────────────────────────────────────
x_strike = (0.05, 0.03)    # slightly off-center
x_pickup = (0.0, 0.0)      # center

params = SynthesisParams(
    T        = 200.0,   # N/m  — drumhead tension
    rho_s    = 0.10,    # kg/m² — drumhead surface density
    v0       = 1.0,     # m/s  — strike velocity
    alpha0   = 6.0,     # 1/s  — constant damping
    alpha1   = 0.0,
    sample_rate = 44100,
    duration    = 2.0,
    max_freq    = 15000.0,
)

println("Synthesizing audio...")
signal = synthesize(modes, fem, x_strike, x_pickup, params)

# ─── 6. Export ──────────────────────────────────────────────────────────────
outfile = "square_drum.wav"
write_wav(signal, outfile; sample_rate=params.sample_rate)
println("Wrote $(length(signal)) samples to $outfile ✓")
