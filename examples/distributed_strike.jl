# Example: Distributed Velocity Strike (Rigorous Initial Condition)
#
# This demonstrates setting a physically rigorous initial velocity field v(x,0)
# and projecting it onto the eigenmodes using the consistent Mass Matrix.
#
# This corresponds to an "instantaneous distributed strike" (e.g. valid impact).

using Drums
using Ferrite
using LinearAlgebra

# 1. Setup the drum
println("Building drum...")
geom = SquareGeometry(0.3)
grid = build_grid(geom; nel_per_side=20)
fem  = assemble_matrices(grid)

# Solve modes
println("Solving modes...")
modes = solve_modes(fem.K, fem.M, fem.free_dofs_idx, n_modes=50)

# 2. Define Initial Velocity Field v(x,0)
# A Gaussian velocity distribution centered at (0.1, 0.1)
function velocity_field_func(x)
    center = [0.1, 0.1]
    width  = 0.04
    r2 = sum((x .- center).^2)
    return 1.0 * exp(-r2 / (2*width^2))
end

# Evaluate field at all nodes
nodes = Ferrite.get_node_coordinate.(Ferrite.getnodes(fem.dh.grid))
v0_vec = [velocity_field_func(x) for x in nodes]

# 3. Parameters
params = SynthesisParams(
    duration = 2.0,
    # v0_field requires Mass Matrix projection (handled inside synthesize)
    v0_field = v0_vec,
    # Set standard v0=0 to disable the default point-source impulse
    # (or leave it generic, but to be pure we disable point source)
    v0 = 0.0,
    time_profile = t -> 0.0 # impulse flag (but v0=0 disables point part)
)

# 4. Synthesize
# We pass 'fem' so synthesize can access fem.M for projection
println("Synthesizing with rigorous Mass Matrix projection...")
x_dummy = (0.0, 0.0) # Ignored because v0=0
x_pickup = (0.0, 0.0)

try
    signal = synthesize(modes, fem, x_dummy, x_pickup, params)
    
    outfile = "distributed_strike.wav"
    write_wav(signal, outfile)
    println("Saved $outfile")
    println("This sound is generated from a pure initial velocity field v(x,0).")
catch e
    println("Error during synthesis: ", e)
    for (exc, bt) in Base.catch_stack()
        showerror(stdout, exc, bt)
        println()
    end
end
