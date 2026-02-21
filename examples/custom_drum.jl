using Drums
using Ferrite
using Gmsh
using Printf

function run_custom_drum()
    println("=== Custom Mesh Integration ===")
    
    msh_file = "triangle_test.msh"
    
    # 1. Generate a temporary .msh file representing a right triangle
    #    (0,0) -> (1,0) -> (0,1)
    Gmsh.initialize()
    Gmsh.gmsh.option.setNumber("General.Verbosity", 2)
    Gmsh.gmsh.model.add("triangle")
    
    lc = 0.1
    p1 = Gmsh.gmsh.model.geo.addPoint(0, 0, 0, lc)
    p2 = Gmsh.gmsh.model.geo.addPoint(1, 0, 0, lc)
    p3 = Gmsh.gmsh.model.geo.addPoint(0, 1, 0, lc)
    
    l1 = Gmsh.gmsh.model.geo.addLine(p1, p2)
    l2 = Gmsh.gmsh.model.geo.addLine(p2, p3)
    l3 = Gmsh.gmsh.model.geo.addLine(p3, p1)
    
    cl = Gmsh.gmsh.model.geo.addCurveLoop([l1, l2, l3])
    s = Gmsh.gmsh.model.geo.addPlaneSurface([cl])
    
    Gmsh.gmsh.model.geo.synchronize()
    
    # IMPORTANT: Physical Groups required for BCs
    Gmsh.gmsh.model.addPhysicalGroup(1, [l1, l2, l3], -1, "boundary")
    Gmsh.gmsh.model.addPhysicalGroup(2, [s], -1, "domain")
    
    Gmsh.gmsh.model.mesh.generate(2)
    Gmsh.gmsh.write(msh_file)
    Gmsh.finalize()
    
    println("Created $msh_file")
    
    # 2. Use CustomGeometry to load it
    try
        geom = CustomGeometry(msh_file)
        grid = build_grid(geom)
        
        println("Loaded Grid:")
        println("  Cells: ", Ferrite.getncells(grid))
        println("  Nodes: ", Ferrite.getnnodes(grid))
        
        # Verify boundary set exists
        if haskey(grid.facetsets, "boundary")
            println("  Boundary set found ✓")
        else
            error("Boundary set MISSING!")
        end
        
        # 3. Simulate
        fem = assemble_matrices(grid)
        n_modes = 5
        modes = solve_modes(fem.K, fem.M, fem.free_dofs_idx; n_modes=n_modes)
        
        println("\nLowest Eigenvalues (Triangle):")
        println(modes.eigenvalues)
        
        # Fundamental mode for right isosceles triangle (side 1):
        # λ = pi^2 * (m^2 + n^2)? No.
        # For triangles, typically λ = pi^2 * (m^2 + n^2) / L^2? 
        # For right isosceles (0,0)-(L,0)-(0,L): 
        # Eigenfunctions are sin(pi*m*x)*sin(pi*n*y) - sin(pi*n*x)*sin(pi*m*y)?
        # Lowest: m=2, n=1?
        # λ ≈ 5 * pi^2 ≈ 49.34.
        # Let's see what we get.
        
    finally
        rm(msh_file; force=true)
    end
end

run_custom_drum()
