"""
    FEM

Assembles the FEM stiffness matrix K and mass matrix M for the Dirichlet Laplacian
on a Ferrite triangular grid.

The weak form is: find u ∈ H₀¹(D) such that
    ∫ ∇u · ∇v dΩ = λ ∫ u v dΩ   ∀v ∈ H₀¹(D)

which gives K φ = λ M φ with Dirichlet BCs on all boundary facets.
"""
module FEM

using Ferrite
using SparseArrays

export MembraneFEMProblem, assemble_matrices

"""Holds the assembled FEM matrices and the DOF handler."""
struct MembraneFEMProblem
    K::SparseMatrixCSC{Float64, Int}
    M::SparseMatrixCSC{Float64, Int}
    dh::DofHandler
    ch::ConstraintHandler
    free_dofs_idx::Vector{Int}
end

"""
    assemble_matrices(grid; order=1) -> MembraneFEMProblem

Assemble the stiffness matrix K and the mass matrix M for the Laplacian
eigenproblem on `grid` with homogeneous Dirichlet BCs on all boundary facets.

# Arguments
- `grid::Grid`: a Ferrite triangular grid
- `order::Int`: Lagrange polynomial order (default 1)

# Returns
A `MembraneFEMProblem` with K, M, and supporting data for the eigensolver.
"""
function assemble_matrices(grid::Grid; order::Int=1)
    order >= 1 || throw(ArgumentError("FEM order must be >= 1"))

    # --- DOF handler ---
    ip = Lagrange{RefTriangle, order}()
    dh = DofHandler(grid)
    add!(dh, :u, ip)
    close!(dh)

    # --- Constraint handler (Dirichlet BCs on all boundary facets) ---
    ch = ConstraintHandler(dh)
    boundary_facets = getfacetset(grid, "boundary")
    add!(ch, Dirichlet(:u, boundary_facets, (x, t) -> 0.0))
    close!(ch)
    update!(ch, 0.0)

    # --- Quadrature & cell values ---
    qr = QuadratureRule{RefTriangle}(2 * order + 1)
    cellvalues = CellValues(qr, ip)

    # --- Allocate sparse matrices ---
    n_dofs = ndofs(dh)
    sp = SparsityPattern(n_dofs, n_dofs)
    add_sparsity_entries!(sp, dh)
    K = allocate_matrix(SparseMatrixCSC{Float64, Int}, sp)
    M = allocate_matrix(SparseMatrixCSC{Float64, Int}, sp)

    # --- Assemble element contributions ---
    n_basefuncs = getnbasefunctions(cellvalues)
    Ke = zeros(n_basefuncs, n_basefuncs)
    Me = zeros(n_basefuncs, n_basefuncs)
    cell_dofs = zeros(Int, ndofs_per_cell(dh, 1))

    assembler_K = start_assemble(K)
    assembler_M = start_assemble(M)

    for cell in CellIterator(dh)
        reinit!(cellvalues, cell)
        fill!(Ke, 0.0)
        fill!(Me, 0.0)

        for q_point in 1:getnquadpoints(cellvalues)
            dΩ = getdetJdV(cellvalues, q_point)
            for i in 1:n_basefuncs
                ∇Nᵢ = shape_gradient(cellvalues, q_point, i)
                Nᵢ  = shape_value(cellvalues, q_point, i)
                # Diagonal
                Ke[i, i] += (∇Nᵢ ⋅ ∇Nᵢ) * dΩ
                Me[i, i] += (Nᵢ  *  Nᵢ) * dΩ
                # Upper triangle (j > i), then mirror
                for j in (i+1):n_basefuncs
                    ∇Nⱼ = shape_gradient(cellvalues, q_point, j)
                    Nⱼ  = shape_value(cellvalues, q_point, j)
                    ke_ij = (∇Nᵢ ⋅ ∇Nⱼ) * dΩ
                    me_ij = (Nᵢ  *  Nⱼ) * dΩ
                    Ke[i, j] += ke_ij
                    Ke[j, i] += ke_ij
                    Me[i, j] += me_ij
                    Me[j, i] += me_ij
                end
            end
        end

        celldofs!(cell_dofs, dh, cellid(cell))
        assemble!(assembler_K, cell_dofs, Ke)
        assemble!(assembler_M, cell_dofs, Me)
    end

    # --- Index of free (interior) DOFs ---
    free_idx = free_dofs(ch)

    return MembraneFEMProblem(K, M, dh, ch, free_idx)
end

end # module
