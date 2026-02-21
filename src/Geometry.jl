"""
    Geometry

Defines drum membrane geometry descriptors.

Supported geometries (Stage 1): Square
"""
module Geometry

export AbstractGeometry, SquareGeometry, RectangleGeometry, CircleGeometry,
       CustomGeometry, RegularNGonGeometry, EllipseGeometry, IsospectralGeometry,
       PolygonGeometry

"""Abstract base for all drum membrane geometries."""
abstract type AbstractGeometry end

"""
    SquareGeometry(side_length)

A square membrane of given `side_length`, centered at the origin.
The domain is [-L/2, L/2]².

# Arguments
- `side_length::Float64`: Length of one side in meters. Must be > 0.
"""
struct SquareGeometry <: AbstractGeometry
    side_length::Float64

    function SquareGeometry(side_length::Real)
        side_length > 0 || throw(ArgumentError("side_length must be positive, got $side_length"))
        new(Float64(side_length))
    end
end

"""
    CircleGeometry(radius)

A circular membrane of given `radius`, centered at the origin.
The domain is x² + y² ≤ R².

# Arguments
- `radius::Float64`: Radius in meters. Must be > 0.
"""
struct CircleGeometry <: AbstractGeometry
    radius::Float64

    function CircleGeometry(radius::Real)
        radius > 0 || throw(ArgumentError("radius must be positive, got $radius"))
        new(Float64(radius))
    end
end

struct RectangleGeometry <: AbstractGeometry
    width::Float64
    height::Float64

    function RectangleGeometry(width::Real, height::Real)
        width > 0 && height > 0 || throw(ArgumentError("width and height must be positive"))
        new(Float64(width), Float64(height))
    end
end

"""
    CustomGeometry(mesh_path)

A geometry defined by an external Gmsh `.msh` file.
The file must contain physical groups "boundary" (Line) and "domain" (Surface) for correct loading.

# Arguments
- `mesh_path::String`: Path to the `.msh` file.
"""
struct CustomGeometry <: AbstractGeometry
    mesh_path::String
    
    function CustomGeometry(mesh_path::AbstractString)
        isfile(mesh_path) || throw(ArgumentError("Mesh file not found: $mesh_path"))
        new(String(mesh_path))
    end
end

"""
    RegularNGonGeometry(n, L)

A regular n-gon membrane.
The center is at the origin.
`n` is the number of edges.
`L` is the apothem (distance from center to the midpoint of any edge).

# Arguments
- `n::Int`: Number of edges (≥ 3).
- `L::Float64`: Apothem length (dist to edge) in meters.
"""
struct RegularNGonGeometry <: AbstractGeometry
    n::Int
    L::Float64
    
    function RegularNGonGeometry(n::Int, L::Real)
        n >= 3 || throw(ArgumentError("n must be >= 3, got $n"))
        L > 0  || throw(ArgumentError("L must be > 0, got $L"))
        new(n, Float64(L))
    end
end

"""
    EllipseGeometry(a, b)

An elliptical membrane with semi-axes `a` (x) and `b` (y), centered at the origin.

# Arguments
- `a::Float64`: Semi-axis along x in meters. Must be > 0.
- `b::Float64`: Semi-axis along y in meters. Must be > 0.
"""
struct EllipseGeometry <: AbstractGeometry
    a::Float64
    b::Float64
    
    function EllipseGeometry(a::Real, b::Real)
        a > 0 && b > 0 || throw(ArgumentError("semi-axes must be positive, got a=$a, b=$b"))
        new(Float64(a), Float64(b))
    end
end

"""
    IsospectralGeometry(density)

Two GWW isospectral drum membranes — different shapes, same eigenvalue spectrum.

# Arguments
- `density::Int`: Mesh density parameter (default 15).
"""
struct IsospectralGeometry <: AbstractGeometry
    density::Int
    
    function IsospectralGeometry(density::Int=15)
        density >= 3 || throw(ArgumentError("density must be >= 3, got $density"))
        new(density)
    end
end

"""
    PolygonGeometry(points)

A membrane defined by an arbitrary polygon boundary (user-drawn).

# Arguments
- `points::Vector{Tuple{Float64,Float64}}`: Ordered boundary vertices.
"""
struct PolygonGeometry <: AbstractGeometry
    points::Vector{Tuple{Float64,Float64}}
    
    function PolygonGeometry(points::Vector{Tuple{Float64,Float64}})
        length(points) >= 3 || throw(ArgumentError("Need at least 3 points, got $(length(points))"))
        new(points)
    end
end

end # module
