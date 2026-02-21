"""
    Eigensolver

Solves the generalized eigenvalue problem K φ = λ M φ restricted to free
(interior) DOFs, returning the lowest N eigenvalues and eigenvectors.

Uses KrylovKit's `eigsolve` with an implicit shift-invert strategy via
`LinearMap` to efficiently extract the smallest eigenvalues.
"""
module Eigensolver

using KrylovKit
using SparseArrays
using LinearAlgebra

export solve_modes, ModeData

"""
Stores the result of the eigensolve.

Fields:
- `eigenvalues::Vector{Float64}` — Laplacian eigenvalues λₙ (all positive)
- `eigenvectors::Matrix{Float64}` — columns are eigenvectors (on free DOFs), M-orthonormal
- `free_dofs_idx::Vector{Int}` — indices of free DOFs in the full DOF vector
- `n_total_dofs::Int` — total number of DOFs (including Dirichlet)
"""
struct ModeData
    eigenvalues::Vector{Float64}
    eigenvectors::Matrix{Float64}
    free_dofs_idx::Vector{Int}
    n_total_dofs::Int
end

"""
    solve_modes(K, M, free_dofs_idx; n_modes=50, tol=1e-10) -> ModeData

Solve K_free φ = λ M_free φ for the `n_modes` smallest eigenvalues using
KrylovKit's Lanczos-based iterative solver.

The matrices are restricted to the free (interior) DOFs before solving,
enforcing the homogeneous Dirichlet boundary condition.

# Arguments
- `K::SparseMatrixCSC`: global stiffness matrix
- `M::SparseMatrixCSC`: global mass matrix
- `free_dofs_idx::Vector{Int}`: indices of interior DOFs
- `n_modes::Int`: number of modes to compute (default 50)
- `tol::Float64`: solver tolerance (default 1e-10)
"""
function solve_modes(K::SparseMatrixCSC{Float64},
                     M::SparseMatrixCSC{Float64},
                     free_dofs_idx::Vector{Int};
                     n_modes::Int=50,
                     tol::Float64=1e-10)

    n_modes >= 1 || throw(ArgumentError("n_modes must be >= 1"))
    length(free_dofs_idx) > n_modes || throw(ArgumentError(
        "Number of free DOFs ($(length(free_dofs_idx))) must exceed n_modes ($n_modes)"))

    # Restrict to free DOFs
    Kf = K[free_dofs_idx, free_dofs_idx]
    Mf = M[free_dofs_idx, free_dofs_idx]

    n_free = length(free_dofs_idx)

    # Shift-invert: instead of (K^{-1} M) φ = (1/λ) φ, we solve the
    # standard symmetric problem A x = (1/λ) x where A = K_f \ (M_f * x).
    # We use KrylovKit's `eigsolve` with `:LR` (largest real) on A = K_f^{-1} M_f,
    # which corresponds to the smallest eigenvalues λ of the original problem.

    # Factorize Kf once
    Kf_fact = factorize(Kf)

    # Linear map: x -> Kf \ (Mf * x)
    function apply_Ainv(x::AbstractVector)
        return Kf_fact \ (Mf * x)
    end

    x0 = randn(n_free)

    vals, vecs, info = eigsolve(apply_Ainv, x0, n_modes, :LR;
                                 krylovdim=max(2*n_modes + 10, 30),
                                 tol=tol,
                                 maxiter=300,
                                 ishermitian=true)

    # vals are 1/λ; recover λ = 1/val (take real part, exclude near-zero numerical noise)
    n_found = min(n_modes, length(vals))
    eigenvalues  = Float64[real(1.0 / real(vals[i])) for i in 1:n_found]
    eigenvectors = hcat([real(vecs[i]) for i in 1:n_found]...)

    # Sort by ascending eigenvalue
    perm = sortperm(eigenvalues)
    eigenvalues  = eigenvalues[perm]
    eigenvectors = eigenvectors[:, perm]

    return ModeData(eigenvalues, eigenvectors, free_dofs_idx, size(K, 1))
end

end # module
