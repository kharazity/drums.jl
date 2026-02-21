using Drums
using Ferrite
using Printf

function run_circle_drum()
    println("=== Circular Drum Simulation ===")

    # 1. Geometry & Mesh
    R = 0.3
    geom = CircleGeometry(R)
    println("Generating mesh (R=$R)...")
    grid = build_grid(geom; nel_per_side=40)
    println("  Cells: ", Ferrite.getncells(grid))
    println("  Nodes: ", Ferrite.getnnodes(grid))

    # 2. FEM
    println("Assembling matrices...")
    fem = assemble_matrices(grid)
    println("  DOFs: ", Ferrite.ndofs(fem.dh))
    println("  Free DOFs: ", length(fem.free_dofs_idx))

    # 3. Eigensolve
    n_modes = 20
    println("Solving for $n_modes modes...")
    modes = solve_modes(fem.K, fem.M, fem.free_dofs_idx; n_modes=n_modes)
    
    # 4. Verification Check (Bessel Zeros)
    # Analytical eigenvalues: λ = (z_{m,n} / R)^2
    # Lowest mode (0,1) -> z ≈ 2.4048
    # Next (1,1) -> z ≈ 3.8317 (degenerate pair)
    # Next (2,1) -> z ≈ 5.1356 (degenerate pair)
    # Next (0,2) -> z ≈ 5.5201
    
    lambda_sim = modes.eigenvalues
    # Compute 'z' from lambda: z = R * sqrt(lambda)
    z_sim = R .* sqrt.(lambda_sim)
    
    println("\nTop 5 simulated normalized frequencies (z = kR):")
    for i in 1:6
        @printf("  Mode %d: %.4f\n", i, z_sim[i])
    end
    
    expected = [2.4048, 3.8317, 3.8317, 5.1356, 5.1356, 5.5201]
    println("\nExpected Bessel zeros (approx):")
    println("  ", expected)
    
    # 5. Synthesize
    params = SynthesisParams(
        T = 200.0, rho_s = 0.26, duration = 2.0
    )
    # Strike off-center to excite asymmetric modes
    x_strike = (R*0.5, 0.0) 
    x_pickup = (R*0.2, R*0.2)
    
    signal = synthesize(modes, fem, x_strike, x_pickup, params)
    
    outfile = "circle_drum.wav"
    write_wav(signal, outfile, sample_rate=44100) # Assuming a default sample rate
    println("Wrote $outfile")
end

run_circle_drum()
