"""
    Meshing

Generates Ferrite grids for drum membrane geometries using Ferrite's built-in grid generators
(Stage 1: square) and Gmsh (Stage 2+: circles, ellipses, polygons).
"""
module Meshing

using Ferrite
using Gmsh
using FerriteGmsh
using ..Geometry: AbstractGeometry, SquareGeometry, RectangleGeometry, CircleGeometry,
                  CustomGeometry, RegularNGonGeometry, EllipseGeometry, IsospectralGeometry,
                  PolygonGeometry

export build_grid

"""
    build_grid(geom::RegularNGonGeometry; nel_per_side=20) -> Grid

Create a triangular Ferrite `Grid` for a regular n-gon membrane using Gmsh.
The mesh density is controlled by `nel_per_side` (mapped to element size).

The polygon has `n` edges and apothem `L`.
Vertices are at distance R = L / cos(π/n) from center.
"""
function build_grid(geom::RegularNGonGeometry; nel_per_side::Int=20)
    nel_per_side >= 2 || throw(ArgumentError("nel_per_side must be >= 2, got $nel_per_side"))
    
    n = geom.n
    L = geom.L
    
    # Circumradius R
    # L is apothem (farthest point on edge is closest to center?) 
    # Apothem is shortest distance from center to edge.
    # R = L / cos(pi/n)
    R = L / cos(π / n)
    
    # Vertex angles: start at -pi/2 - pi/n so bottom edge is horizontal? 
    # Or just start at 0. Let's start at 0.
    # To have flat bottom for square, we usually do -45 deg.
    # For general n-gon, let's just use standard: theta_k = 2pi * k / n.
    # If n=4, theta = 0, pi/2, pi, 3pi/2. (Diamond).
    # Square usually aligned with axes.
    # But user asked for N-Gon. Orientation matters less than shape.
    # Let's align first vertex at angle 0.
    
    lc = 2 * R / nel_per_side
    
    Gmsh.initialize()
    Gmsh.gmsh.option.setNumber("General.Verbosity", 2)
    
    try
        Gmsh.gmsh.model.add("polygon")
        
        # Add center point? Not strictly needed for polygon loop, but might help meshing?
        # Just boundary points are enough for Plane Surface.
        
        points = []
        for k in 1:n
            theta = 2π * (k-1) / n
            x = R * cos(theta)
            y = R * sin(theta)
            p = Gmsh.gmsh.model.geo.addPoint(x, y, 0, lc)
            push!(points, p)
        end
        
        lines = []
        for k in 1:n
            p_start = points[k]
            p_end   = points[mod1(k+1, n)]
            l = Gmsh.gmsh.model.geo.addLine(p_start, p_end)
            push!(lines, l)
        end
        
        loop = Gmsh.gmsh.model.geo.addCurveLoop(lines)
        surf = Gmsh.gmsh.model.geo.addPlaneSurface([loop])
        
        Gmsh.gmsh.model.geo.synchronize()
        
        # Physical groups
        Gmsh.gmsh.model.addPhysicalGroup(1, lines, -1, "boundary")
        Gmsh.gmsh.model.addPhysicalGroup(2, [surf], -1, "domain")
        
        Gmsh.gmsh.model.mesh.generate(2)
        
        tmp_msh = tempname() * ".msh"
        Gmsh.gmsh.write(tmp_msh)
        
        grid = FerriteGmsh.togrid(tmp_msh)
        rm(tmp_msh; force=true)
        
        return grid
    finally
        Gmsh.finalize()
    end
end

"""
    build_grid(geom::SquareGeometry; nel_per_side=20) -> Grid

Create a triangular Ferrite `Grid` for a square membrane of side `L`.

The grid is a uniform triangulated mesh of the square [-L/2, L/2]².

# Arguments
- `geom::SquareGeometry`: geometry descriptor
- `nel_per_side::Int`: number of elements per side (default 20)
"""
function build_grid(geom::SquareGeometry; nel_per_side::Int=20)
    nel_per_side >= 2 || throw(ArgumentError("nel_per_side must be >= 2, got $nel_per_side"))
    L = geom.side_length
    half = L / 2.0
    # generate_grid creates a quad grid for Quadrilateral; we want triangles.
    # Ferrite supports Triangle native generation via generate_grid(Triangle, (nx, ny), ...)
    grid = generate_grid(Triangle, (nel_per_side, nel_per_side),
                         Vec((-half, -half)), Vec((half, half)))
    # Explicitly add boundary facet set using geometric check
    # (Ferrite's generate_grid for Triangle doesn't add "boundary" automatically)
    addfacetset!(grid, "boundary", x -> begin
        isapprox(abs(x[1]), half; atol=1e-5) || isapprox(abs(x[2]), half; atol=1e-5)
    end)
    
    return grid
end

"""
    build_grid(geom::RectangleGeometry; nel_per_side=20)

Meshes a rectangle of width `w` and height `h`.
Uses `nel_per_side` for the width, and scales nel for height to maintain aspect ratio (approx).
"""
function build_grid(geom::RectangleGeometry; nel_per_side::Int=20)
    nel_per_side >= 2 || throw(ArgumentError("nel_per_side must be >= 2, got $nel_per_side"))
    w = geom.width
    h = geom.height
    
    # Calculate aspect ratio to determine nel_y
    aspect = h / w
    nel_x = nel_per_side
    nel_y = round(Int, nel_x * aspect)
    nel_y = max(2, nel_y)

    grid = generate_grid(Triangle, (nel_x, nel_y),
                         Vec(-w/2, -h/2), Vec(w/2, h/2))
    
    addfacetset!(grid, "boundary", x -> begin
        isapprox(abs(x[1]), w/2; atol=1e-5) || isapprox(abs(x[2]), h/2; atol=1e-5)
    end)

    return grid
end

"""
    build_grid(geom::CircleGeometry; nel_per_side=20) -> Grid

Create a triangular Ferrite `Grid` for a circular membrane using Gmsh.
The mesh density is controlled by `nel_per_side` (mapped to element size `2R/nel`).

**Note**: Requires `Gmsh.jl` and `FerriteGmsh.jl`.
"""
function build_grid(geom::CircleGeometry; nel_per_side::Int=20)
    nel_per_side >= 2 || throw(ArgumentError("nel_per_side must be >= 2, got $nel_per_side"))
    
    R = geom.radius
    lc = 2 * R / nel_per_side  # Characteristic length

    # Initialize Gmsh
    Gmsh.initialize()
    Gmsh.gmsh.option.setNumber("General.Verbosity", 2) # Reduce spam
    
    try
        Gmsh.gmsh.model.add("circle")

        # Points: Center + 4 on circumference (to make arcs)
        p0 = Gmsh.gmsh.model.geo.addPoint(0, 0, 0, lc)
        p1 = Gmsh.gmsh.model.geo.addPoint(R, 0, 0, lc)
        p2 = Gmsh.gmsh.model.geo.addPoint(0, R, 0, lc)
        p3 = Gmsh.gmsh.model.geo.addPoint(-R, 0, 0, lc)
        p4 = Gmsh.gmsh.model.geo.addPoint(0, -R, 0, lc)

        # Arcs
        c1 = Gmsh.gmsh.model.geo.addCircleArc(p1, p0, p2)
        c2 = Gmsh.gmsh.model.geo.addCircleArc(p2, p0, p3)
        c3 = Gmsh.gmsh.model.geo.addCircleArc(p3, p0, p4)
        c4 = Gmsh.gmsh.model.geo.addCircleArc(p4, p0, p1)

        # Loop and Surface
        loop = Gmsh.gmsh.model.geo.addCurveLoop([c1, c2, c3, c4])
        surf = Gmsh.gmsh.model.geo.addPlaneSurface([loop])

        # Synchronize
        Gmsh.gmsh.model.geo.synchronize()

        # Physical groups -> Boundary
        # Important: Add curves to a physical group named "boundary"
        # FerriteGmsh uses this name to create facet sets.
        boundary_tag = Gmsh.gmsh.model.addPhysicalGroup(1, [c1, c2, c3, c4], -1, "boundary")
        domain_tag   = Gmsh.gmsh.model.addPhysicalGroup(2, [surf], -1, "domain")

        # Generate mesh
        Gmsh.gmsh.model.mesh.generate(2) # 2D mesh

        # Write to temp file ? Or import?
        # FerriteGmsh.togrid(filename) is standard.
        # But can we import from memory? No, usually via file.
        tmp_msh = tempname() * ".msh"
        Gmsh.gmsh.write(tmp_msh)
        
        # Convert to Ferrite Grid
        grid = FerriteGmsh.togrid(tmp_msh)
        
        # Cleanup
        rm(tmp_msh; force=true)
        
        return grid
    finally
        Gmsh.finalize()
    end
end

"""
    build_grid(geom::CustomGeometry; nel_per_side=nothing) -> Grid

Load a mesh from an external Gmsh `.msh` file.
The `nel_per_side` argument is ignored as the mesh is already generated.

**Note**: The `.msh` file must have physical groups "boundary" (dim 1) 
and "domain" (dim 2) for boundary conditions to work correctly.
"""
function build_grid(geom::CustomGeometry; nel_per_side::Union{Int,Nothing}=nothing)
    if nel_per_side !== nothing
        @warn "nel_per_side is ignored for CustomGeometry (using pre-generated mesh)."
    end
    
    # Grid imported from file
    grid = FerriteGmsh.togrid(geom.mesh_path)
    
    # Check for boundary set
    # FerriteGmsh imports physical line groups as facet sets
    if !haskey(grid.facetsets, "boundary")
        @warn "Loaded mesh from $(geom.mesh_path) does not have a 'boundary' facet set. Dirichlet BCs may fail."
    end
    
    return grid
end

"""
    build_grid(geom::EllipseGeometry; nel_per_side=20) -> Grid

Create a triangular Ferrite `Grid` for an elliptical membrane using Gmsh.
"""
function build_grid(geom::EllipseGeometry; nel_per_side::Int=20)
    nel_per_side >= 2 || throw(ArgumentError("nel_per_side must be >= 2, got $nel_per_side"))
    
    a, b = geom.a, geom.b
    lc = 2 * max(a, b) / nel_per_side
    
    Gmsh.initialize()
    Gmsh.gmsh.option.setNumber("General.Verbosity", 2)
    
    try
        Gmsh.gmsh.model.add("ellipse")
        
        # Points: center + 4 on the ellipse boundary
        p0 = Gmsh.gmsh.model.geo.addPoint(0, 0, 0, lc)
        p1 = Gmsh.gmsh.model.geo.addPoint(a, 0, 0, lc)
        p2 = Gmsh.gmsh.model.geo.addPoint(0, b, 0, lc)
        p3 = Gmsh.gmsh.model.geo.addPoint(-a, 0, 0, lc)
        p4 = Gmsh.gmsh.model.geo.addPoint(0, -b, 0, lc)
        
        # Ellipse arcs (start, center, major_axis_point, end)
        c1 = Gmsh.gmsh.model.geo.addEllipseArc(p1, p0, p1, p2)
        c2 = Gmsh.gmsh.model.geo.addEllipseArc(p2, p0, p1, p3)
        c3 = Gmsh.gmsh.model.geo.addEllipseArc(p3, p0, p1, p4)
        c4 = Gmsh.gmsh.model.geo.addEllipseArc(p4, p0, p1, p1)
        
        loop = Gmsh.gmsh.model.geo.addCurveLoop([c1, c2, c3, c4])
        surf = Gmsh.gmsh.model.geo.addPlaneSurface([loop])
        
        Gmsh.gmsh.model.geo.synchronize()
        
        Gmsh.gmsh.model.addPhysicalGroup(1, [c1, c2, c3, c4], -1, "boundary")
        Gmsh.gmsh.model.addPhysicalGroup(2, [surf], -1, "domain")
        
        Gmsh.gmsh.model.mesh.generate(2)
        
        tmp_msh = tempname() * ".msh"
        Gmsh.gmsh.write(tmp_msh)
        
        grid = FerriteGmsh.togrid(tmp_msh)
        rm(tmp_msh; force=true)
        
        return grid
    finally
        Gmsh.finalize()
    end
end

"""
    build_grid(geom::IsospectralGeometry; nel_per_side=nothing) -> (Grid, Grid)

Create two Ferrite `Grid`s for the GWW isospectral drum pair.
Returns a tuple of two grids with different shapes but identical eigenvalue spectra.
"""
function build_grid(geom::IsospectralGeometry; nel_per_side::Union{Int,Nothing}=nothing)
    density = geom.density
    
    # GWW isospectral drum shapes (unit scale)
    # Shape 1: L-shaped polygon assembled from 7 right triangles
    boundary1 = [
        (0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.0),
        (1.0, 2.0), (0.0, 2.0)
    ]
    # Shape 2: Different L-shaped polygon, also from 7 right triangles
    boundary2 = [
        (0.0, 0.0), (3.0, 0.0), (3.0, 1.0), (1.0, 1.0),
        (1.0, 2.0), (0.0, 2.0)
    ]
    
    # Scale factor
    s = 0.15  # ~30cm across
    
    function make_grid(boundary, offset_x)
        pts = [(p[1] * s + offset_x, p[2] * s) for p in boundary]
        n = length(pts)
        lc = s * 3.0 / density
        
        Gmsh.initialize()
        Gmsh.gmsh.option.setNumber("General.Verbosity", 2)
        
        try
            Gmsh.gmsh.model.add("iso")
            
            gpoints = [Gmsh.gmsh.model.geo.addPoint(p[1], p[2], 0, lc) for p in pts]
            lines = [Gmsh.gmsh.model.geo.addLine(gpoints[k], gpoints[mod1(k+1, n)]) for k in 1:n]
            
            loop = Gmsh.gmsh.model.geo.addCurveLoop(lines)
            surf = Gmsh.gmsh.model.geo.addPlaneSurface([loop])
            
            Gmsh.gmsh.model.geo.synchronize()
            
            Gmsh.gmsh.model.addPhysicalGroup(1, lines, -1, "boundary")
            Gmsh.gmsh.model.addPhysicalGroup(2, [surf], -1, "domain")
            
            Gmsh.gmsh.model.mesh.generate(2)
            
            tmp_msh = tempname() * ".msh"
            Gmsh.gmsh.write(tmp_msh)
            
            grid = FerriteGmsh.togrid(tmp_msh)
            rm(tmp_msh; force=true)
            
            return grid
        finally
            Gmsh.finalize()
        end
    end
    
    grid1 = make_grid(boundary1, -0.3)
    grid2 = make_grid(boundary2,  0.3)
    
    return (grid1, grid2)
end

"""
    build_grid(geom::PolygonGeometry; nel_per_side=20) -> Grid

Create a triangular Ferrite `Grid` for a user-drawn polygon using Gmsh.
"""
function build_grid(geom::PolygonGeometry; nel_per_side::Int=20)
    pts = geom.points
    n = length(pts)
    
    # Estimate characteristic length from bounding box
    xs = [p[1] for p in pts]
    ys = [p[2] for p in pts]
    span = max(maximum(xs) - minimum(xs), maximum(ys) - minimum(ys))
    lc = span / nel_per_side
    
    Gmsh.initialize()
    Gmsh.gmsh.option.setNumber("General.Verbosity", 2)
    
    try
        Gmsh.gmsh.model.add("custom_polygon")
        
        gpoints = [Gmsh.gmsh.model.geo.addPoint(p[1], p[2], 0, lc) for p in pts]
        lines = [Gmsh.gmsh.model.geo.addLine(gpoints[k], gpoints[mod1(k+1, n)]) for k in 1:n]
        
        loop = Gmsh.gmsh.model.geo.addCurveLoop(lines)
        surf = Gmsh.gmsh.model.geo.addPlaneSurface([loop])
        
        Gmsh.gmsh.model.geo.synchronize()
        
        Gmsh.gmsh.model.addPhysicalGroup(1, lines, -1, "boundary")
        Gmsh.gmsh.model.addPhysicalGroup(2, [surf], -1, "domain")
        
        Gmsh.gmsh.model.mesh.generate(2)
        
        tmp_msh = tempname() * ".msh"
        Gmsh.gmsh.write(tmp_msh)
        
        grid = FerriteGmsh.togrid(tmp_msh)
        rm(tmp_msh; force=true)
        
        return grid
    finally
        Gmsh.finalize()
    end
end

end # module
