# Example: Finite-Time "Mallet" Strike vs. Ideal Impulse
#
# This demonstrates the new finite-time synthesis engine which supports:
# 1. Temporal force profiles (e.g. Gaussian hit over 2ms)
# 2. Spatial force profiles (e.g. Gaussian mallet width) (Optional)

using Drums
using Ferrite
using LinearAlgebra

# 1. Setup the drum (Square)
println("Building drum...")
geom = SquareGeometry(0.3)
grid = build_grid(geom; nel_per_side=20)
fem  = assemble_matrices(grid)

# Solve modes
println("Solving modes...")
modes = solve_modes(fem.K, fem.M, fem.free_dofs_idx, n_modes=50)

# 2. Define Parameters

# A. Standard Ideal Impulse (Hardware Stick)
# Default params uses t -> 0 which triggers optimization for impulse
params_impulse = SynthesisParams(
    duration = 1.0,
    v0 = 1.0
)

# B. Soft Mallet Strike (Finite Time & Space)
# Gaussian temporal profile: peak at 1ms, width ~0.5ms
function mallet_force(t)
    t0 = 0.001       # peak time (1ms)
    σt = 0.0002      # width
    return exp(-(t - t0)^2 / (2*σt^2))
end

# Gaussian spatial profile (Mallet head size)
function mallet_shape(x)
    center = [0.0, 0.0]
    width  = 0.03    # 3cm mallet head
    r2 = sum((x .- center).^2)
    return exp(-r2 / (2*width^2))
end

params_mallet = SynthesisParams(
    duration = 1.0,
    v0 = 1.0,
    time_profile = mallet_force,
    spatial_mask = mallet_shape
)

# 3. Synthesize

# Strike location
x_strike = (0.0, 0.0)  # center
x_pickup = (0.1, 0.1)

println("Synthesizing Impulse Strike...")
audio_impulse = synthesize(modes, fem, x_strike, x_pickup, params_impulse)

println("Synthesizing Mallet Strike (Finite Time & Space)...")
audio_mallet = synthesize(modes, fem, x_strike, x_pickup, params_mallet)

# 4. Save Audio
println("Saving 'impulse.wav' and 'mallet.wav'...")
write_wav(audio_impulse, "impulse.wav")
write_wav(audio_mallet,  "mallet.wav")

println("Done! Compare the sounds:")
println("  - impulse.wav: Rich high frequencies (sharp click)")
println("  - mallet.wav:  Muffled high frequencies (dull thud)")
