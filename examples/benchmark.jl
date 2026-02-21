using Drums
using Ferrite
using BenchmarkTools
using Printf

function run_benchmark()
    println("=== Drum Simulation Benchmark (Square) ===")

    # Parameters
    L = 0.3
    nel = 40
    n_modes = 100
    params = SynthesisParams(
        duration = 5.0,        # Longer duration to stress synthesis
        sample_rate = 44100,
        max_freq = 20000.0,
        n_modes = n_modes
    )

    println("\n[1] Meshing ($nel x $nel elements)")
    geom = SquareGeometry(L)
    @btime grid = build_grid($geom; nel_per_side=$nel)

    grid = build_grid(geom; nel_per_side=nel)

    println("\n[2] FEM Assembly")
    @btime fem = assemble_matrices($grid; order=1)

    fem = assemble_matrices(grid; order=1)
    
    println("\n[3] Eigensolver ($n_modes modes)")
    @btime modes = solve_modes($fem.K, $fem.M, $fem.free_dofs_idx; n_modes=$n_modes)

    modes = solve_modes(fem.K, fem.M, fem.free_dofs_idx; n_modes=n_modes)

    println("\n[4] Synthesis (5.0s, 44.1kHz)")
    x_strike = (0.05, 0.03)
    x_pickup = (0.0, 0.0)
    @btime signal = synthesize($modes, $fem.dh, $x_strike, $x_pickup, $params)
    
    println("\nDone.")
end

run_benchmark()
