"""
    Visualization

Utility functions to extract plottable mesh data from a Ferrite `Grid`.
"""
module Visualization

using Ferrite

export mesh_nodes, mesh_triangles, mesh_polygons

"""
    mesh_nodes(grid) -> Matrix{Float64}

Return an N×2 matrix of node (x, y) coordinates from the grid.
"""
function mesh_nodes(grid::Grid)
    nodes = Ferrite.getnodes(grid)
    coords = Matrix{Float64}(undef, length(nodes), 2)
    for (i, node) in enumerate(nodes)
        x = Ferrite.get_node_coordinate(node)
        coords[i, 1] = x[1]
        coords[i, 2] = x[2]
    end
    return coords
end

"""
    mesh_triangles(grid) -> Matrix{Int}

Return an M×3 matrix of triangle vertex indices (1-indexed) from the grid.
Assumes all cells are triangles. Only takes the first 3 vertex nodes
(safe for both linear and quadratic triangle elements).
"""
function mesh_triangles(grid::Grid)
    cells = Ferrite.getcells(grid)
    tris = Matrix{Int}(undef, length(cells), 3)
    for (i, cell) in enumerate(cells)
        ns = Ferrite.get_node_ids(cell)
        tris[i, 1] = ns[1]
        tris[i, 2] = ns[2]
        tris[i, 3] = ns[3]
    end
    return tris
end

"""
    mesh_polygons(grid) -> Vector{Vector{Point2f}}

Extract triangle polygons directly from the grid, bypassing index mapping.
This is robust for any mesh source (Ferrite built-in or FerriteGmsh).
"""
function mesh_polygons(grid::Grid)
    nodes = Ferrite.getnodes(grid)
    cells = Ferrite.getcells(grid)
    polys = Vector{Vector{NTuple{2,Float32}}}(undef, length(cells))
    for (i, cell) in enumerate(cells)
        ns = Ferrite.get_node_ids(cell)
        # Take only vertex nodes (first 3 for triangles, first 4 for quads)
        nv = min(length(ns), 3)
        tri = Vector{NTuple{2,Float32}}(undef, nv)
        for j in 1:nv
            c = Ferrite.get_node_coordinate(nodes[ns[j]])
            tri[j] = (Float32(c[1]), Float32(c[2]))
        end
        polys[i] = tri
    end
    return polys
end

end # module
