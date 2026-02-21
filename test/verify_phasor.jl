using Test
using Drums
using Drums.Geometry
using Drums.Meshing
using Drums.FEM
using Drums.Eigensolver
using Drums.Synthesis
using Ferrite
using LinearAlgebra

# Naive implementation for verification
function synthesize_reference(modes, dh, x_strike, x_pickup, params)
    c = sqrt(params.T / params.rho_s)
    # Re-implement key parts of Synthesis.jl logic
    # We can't easily access private `_evaluate_modes_at_point`, so we skip strict numerical comparison
    # against internals, but we can compare against a known 1-mode solution.
    return nothing
end

@testset "Phasor vs Analytical" begin
    # 1. Setup a dummy single-mode system manually
    # We can construct ModeData manually if we are careful.
    # But `synthesize` calls `_evaluate_modes_at_point` which needs `dh`.
    # Easier: Use a real small system.
    
    geom = SquareGeometry(0.5)
    grid = build_grid(geom; nel_per_side=4) # minimal mesh
    fem  = assemble_matrices(grid)
    # Solve 1 mode
    modes = solve_modes(fem.K, fem.M, fem.free_dofs_idx; n_modes=1)
    
    # 2. Synthesize with optimized code
    params = SynthesisParams(
        duration = 0.1, 
        sample_rate = 10000, 
        alpha0 = 5.0, 
        alpha1 = 0.0
    )
    # Strike in center to excite mode 1
    signal_opt = synthesize(modes, fem.dh, (0.0, 0.0), (0.0, 0.0), params)
    
    # 3. Analytical check
    # Mode 1 of square 0.5x0.5 is sin(pi*x/L)*sin(pi*y/L).
    # Eigenvalue λ = 2*(pi/0.5)^2 = 2*(2pi)^2 = 8pi^2 ≈ 78.95
    # Frequency f = c * sqrt(λ) / 2pi.
    
    # Instead of full analytical prediction (gain is hard), check if signal fits
    # S(t) = A * sin(2pi*f*t) * exp(-alpha*t)
    
    lambda = modes.eigenvalues[1]
    c = sqrt(params.T / params.rho_s)
    f = c * sqrt(lambda) / 2π
    alpha = params.alpha0 + params.alpha1 * f
    omega = 2π * f
    
    # Verify signal follows sin(omega*t)*exp(-alpha*t) shape
    # Normalize exact shape and optimized signal to peak 1
    t = range(0, stop=params.duration, length=length(signal_opt))
    # Correct time points: t[i] = (i-1)*dt
    dt = 1.0/params.sample_rate
    t_exact = (0:(length(signal_opt)-1)) .* dt
    
    # Build reference shape (ignoring global gain sign/magnitude)
    ref_shape = sin.(omega .* t_exact) .* exp.(-alpha .* t_exact)
    
    # Optimize scale factor 'A' to minimize least squares: sum((S - A*R)^2)
    # derivative wrt A: -2 sum((S - A*R)*R) = 0 => sum(S*R) = A*sum(R^2)
    # A = dot(S, R) / dot(R, R)
    
    A = dot(signal_opt, ref_shape) / dot(ref_shape, ref_shape)
    
    fit = A .* ref_shape
    error = norm(signal_opt - fit) / norm(signal_opt)
    
    # Check correlation or error
    @test error < 0.05 # Allow 5% deviation (discretization etc)
    println("Phasor vs Analytical Error: $(round(error*100, digits=2))%")
end
