using Test
using Drums
using Ferrite
using SparseArrays
using LinearAlgebra

@testset "Drums Stage 1" begin

    # ── Geometry ──────────────────────────────────────────────────────────
    @testset "Geometry" begin
        @test_throws ArgumentError SquareGeometry(-1.0)
        @test_throws ArgumentError SquareGeometry(0.0)

        g = SquareGeometry(0.3)
        @test g.side_length ≈ 0.3
        @test g isa Drums.Geometry.AbstractGeometry
    end

    # ── Meshing ───────────────────────────────────────────────────────────
    @testset "Meshing" begin
        geom = SquareGeometry(0.3)
        grid = build_grid(geom; nel_per_side=10)
        @test Ferrite.getnnodes(grid) > 0
        @test Ferrite.getncells(grid) > 0

        @test_throws ArgumentError build_grid(geom; nel_per_side=1)
    end

    # ── FEM assembly ──────────────────────────────────────────────────────
    @testset "FEM matrices" begin
        geom = SquareGeometry(0.3)
        grid = build_grid(geom; nel_per_side=10)
        fem  = assemble_matrices(grid; order=1)

        n = Ferrite.ndofs(fem.dh)
        @test size(fem.K) == (n, n)
        @test size(fem.M) == (n, n)

        # Stiffness matrix should be symmetric (up to floating point)
        @test norm(fem.K - fem.K', Inf) < 1e-12
        # Mass matrix should be symmetric
        @test norm(fem.M - fem.M', Inf) < 1e-12

        # Both should be positive semi-definite (all diag >= 0)
        @test all(diag(fem.K) .>= -1e-14)
        @test all(diag(fem.M) .>= -1e-14)

        # Free DOFs should be a subset of 1:n
        @test all(1 .<= fem.free_dofs_idx .<= n)
        # Boundary reduces DOF count
        @test length(fem.free_dofs_idx) < n
    end

    # ── Eigensolver ───────────────────────────────────────────────────────
    @testset "Eigensolver" begin
        geom  = SquareGeometry(0.3)
        grid  = build_grid(geom; nel_per_side=10)
        fem   = assemble_matrices(grid; order=1)
        modes = solve_modes(fem.K, fem.M, fem.free_dofs_idx; n_modes=10)

        # All eigenvalues must be positive (Dirichlet Laplacian)
        @test all(modes.eigenvalues .> 0)

        # For a square [0,L]², the lowest eigenvalue is 2π²/L²
        L = 0.3
        λ1_exact = 2 * π^2 / L^2
        @test modes.eigenvalues[1] ≈ λ1_exact  rtol=0.05   # 5% FEM tolerance

        # Eigenvectors should have correct dimensions
        n_free = length(fem.free_dofs_idx)
        @test size(modes.eigenvectors) == (n_free, 10)

        # Sorted ascending
        @test issorted(modes.eigenvalues)

        # Error on too few free DOFs
        @test_throws ArgumentError solve_modes(fem.K, fem.M, fem.free_dofs_idx; n_modes=10_000)
    end

    # ── Synthesis ─────────────────────────────────────────────────────────
    @testset "Synthesis" begin
        geom   = SquareGeometry(0.3)
        grid   = build_grid(geom; nel_per_side=10)
        fem    = assemble_matrices(grid; order=1)
        modes  = solve_modes(fem.K, fem.M, fem.free_dofs_idx; n_modes=20)

        params = SynthesisParams(
            duration    = 0.1,
            sample_rate = 44100,
            max_freq    = 15000.0,
        )

        signal = synthesize(modes, fem.dh, (0.05, 0.03), (0.0, 0.0), params)

        n_expected = round(Int, params.sample_rate * params.duration)
        @test length(signal) == n_expected
        @test all(isfinite, signal)
        @test maximum(abs, signal) <= 1.0 + 1e-10   # normalized
    end

    # ── WAV export ────────────────────────────────────────────────────────
    @testset "WAV export" begin
        signal  = sin.(2π * 440 .* (0:999) ./ 44100)
        tmpfile = tempname() * ".wav"
        write_wav(signal, tmpfile)
        @test isfile(tmpfile)
        @test filesize(tmpfile) > 0
        rm(tmpfile)

        @test_throws ArgumentError write_wav(Float64[], "dummy.wav")
    end

    # ── Verify Optimization ───────────────────────────────────────────────
    include("verify_phasor.jl")

end

@testset "Drums Stage 2 — CircleGeometry" begin
    using Gmsh

    # ── Geometry ──────────────────────────────────────────────────────────
    @testset "CircleGeometry Validation" begin
        @test_throws ArgumentError CircleGeometry(-1.0)
        @test_throws ArgumentError CircleGeometry(0.0)

        g = CircleGeometry(0.15)
        @test g.radius ≈ 0.15
        @test g isa Drums.Geometry.AbstractGeometry
    end

    # ── Meshing ───────────────────────────────────────────────────────────
    @testset "Circle Meshing" begin
        geom = CircleGeometry(0.3)
        grid = build_grid(geom; nel_per_side=10)
        @test Ferrite.getnnodes(grid) > 0
        @test Ferrite.getncells(grid) > 0

        @test_throws ArgumentError build_grid(geom; nel_per_side=1)
    end

    # ── FEM + Eigensolve ─────────────────────────────────────────────────
    @testset "Circle Eigenvalues (Bessel Zeros)" begin
        R = 0.3
        geom = CircleGeometry(R)
        grid = build_grid(geom; nel_per_side=30)
        fem  = assemble_matrices(grid)
        modes = solve_modes(fem.K, fem.M, fem.free_dofs_idx; n_modes=6)

        @test all(modes.eigenvalues .> 0)
        @test issorted(modes.eigenvalues)

        # Normalized frequencies z = R * sqrt(λ) should match Bessel zeros
        z_sim = R .* sqrt.(modes.eigenvalues)

        # j_{0,1} ≈ 2.4048
        @test z_sim[1] ≈ 2.4048 rtol=0.02
        # j_{1,1} ≈ 3.8317 (degenerate pair)
        @test z_sim[2] ≈ 3.8317 rtol=0.02
        @test z_sim[3] ≈ 3.8317 rtol=0.02
    end

    # ── Synthesis ─────────────────────────────────────────────────────────
    @testset "Circle Synthesis" begin
        R = 0.3
        geom = CircleGeometry(R)
        grid = build_grid(geom; nel_per_side=10)
        fem  = assemble_matrices(grid)
        modes = solve_modes(fem.K, fem.M, fem.free_dofs_idx; n_modes=10)

        params = SynthesisParams(duration=0.05, sample_rate=22050)
        signal = synthesize(modes, fem.dh, (R*0.3, 0.0), (0.0, 0.0), params)

        n_expected = round(Int, params.sample_rate * params.duration)
        @test length(signal) == n_expected
        @test all(isfinite, signal)
        @test maximum(abs, signal) <= 1.0 + 1e-10
    end
end

@testset "Drums Stage 2 — CustomGeometry" begin
    using Gmsh

    # ── Geometry Validation ──────────────────────────────────────────────
    @testset "CustomGeometry Validation" begin
        @test_throws ArgumentError CustomGeometry("nonexistent_file.msh")
    end

    # ── Full Pipeline (Triangular Mesh) ──────────────────────────────────
    @testset "Custom Triangle Pipeline" begin
        msh_file = tempname() * ".msh"

        # Generate a simple right-triangle mesh
        Gmsh.initialize()
        Gmsh.gmsh.option.setNumber("General.Verbosity", 0)
        Gmsh.gmsh.model.add("test_triangle")

        lc = 0.08
        p1 = Gmsh.gmsh.model.geo.addPoint(0, 0, 0, lc)
        p2 = Gmsh.gmsh.model.geo.addPoint(1, 0, 0, lc)
        p3 = Gmsh.gmsh.model.geo.addPoint(0, 1, 0, lc)

        l1 = Gmsh.gmsh.model.geo.addLine(p1, p2)
        l2 = Gmsh.gmsh.model.geo.addLine(p2, p3)
        l3 = Gmsh.gmsh.model.geo.addLine(p3, p1)

        cl = Gmsh.gmsh.model.geo.addCurveLoop([l1, l2, l3])
        s  = Gmsh.gmsh.model.geo.addPlaneSurface([cl])

        Gmsh.gmsh.model.geo.synchronize()
        Gmsh.gmsh.model.addPhysicalGroup(1, [l1, l2, l3], -1, "boundary")
        Gmsh.gmsh.model.addPhysicalGroup(2, [s], -1, "domain")
        Gmsh.gmsh.model.mesh.generate(2)
        Gmsh.gmsh.write(msh_file)
        Gmsh.finalize()

        try
            geom = CustomGeometry(msh_file)
            grid = build_grid(geom)

            @test Ferrite.getncells(grid) > 0
            @test Ferrite.getnnodes(grid) > 0
            @test haskey(grid.facetsets, "boundary")

            fem = assemble_matrices(grid)
            modes = solve_modes(fem.K, fem.M, fem.free_dofs_idx; n_modes=5)

            @test all(modes.eigenvalues .> 0)
            @test issorted(modes.eigenvalues)

            # Right isosceles triangle lowest eigenvalue ≈ 5π² ≈ 49.35
            @test modes.eigenvalues[1] ≈ 49.348 rtol=0.05

            # Synthesis
            params = SynthesisParams(duration=0.05, sample_rate=22050)
            signal = synthesize(modes, fem.dh, (0.2, 0.2), (0.1, 0.1), params)
            @test all(isfinite, signal)
            @test length(signal) == round(Int, params.sample_rate * params.duration)
        finally
            rm(msh_file; force=true)
        end
    end
end
