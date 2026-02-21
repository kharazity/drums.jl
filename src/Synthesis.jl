"""
    Synthesis

Modal synthesis: computes audio waveform y(t) from membrane eigenmodes.

Supports finite-time strikes with arbitrary temporal and spatial profiles using
discrete-time Zero-Order Hold (ZOH) integration of the modal ODEs.
"""
module Synthesis

using Ferrite
using ..Eigensolver: ModeData

export synthesize, SynthesisParams

"""
    SynthesisParams

Physical and synthesis parameters for the membrane.

# Fields
- `T::Float64`: Tension (N/m), default 200.0
- `rho_s::Float64`: Surface density (kg/m²), default 0.26
- `v0::Float64`: Strike velocity amplitude (m/s), default 1.0
- `alpha0::Float64`: Frequency-independent damping (1/s), default 5.0
- `alpha1::Float64`: Frequency-proportional damping (s), default 0.0
- `sample_rate::Int`: Audio sample rate (Hz), default 44100
- `duration::Float64`: Waveform duration (s), default 2.0
- `n_modes::Int`: Max modes to use (0 = all below max_freq)
- `max_freq::Float64`: High-frequency cutoff (Hz), default 15000.0
- `n_threads::Int`: Number of threads to use for synthesis, default `Threads.nthreads()`

# Advanced Fields (Finite-Time Strike)
- `time_profile::Function`: Normalized force over time `f(t)`. Default: `t -> 0` (impulse).
- `spatial_mask::Union{Function, Nothing}`: Spatial force distribution `S(x)`.
  If `nothing`, treats strike as a point source at `x_strike`.
- `q0::Union{Vector{Float64}, Nothing}`: Initial displacement field (all nodes).
- `v0_field::Union{Vector{Float64}, Nothing}`: Initial velocity field (all nodes).
"""
Base.@kwdef struct SynthesisParams
    T::Float64          = 200.0
    rho_s::Float64      = 0.26
    v0::Float64         = 1.0
    alpha0::Float64     = 5.0
    alpha1::Float64     = 0.0
    sample_rate::Int    = 44100
    duration::Float64   = 2.0
    n_modes::Int        = 0
    max_freq::Float64   = 15000.0
    n_threads::Int      = Threads.nthreads() # Default to all available threads
    
    # Advanced
    time_profile::Function               = t -> 0.0  # Default to impulse (handled specially)
    spatial_mask::Union{Function, Nothing} = nothing
    q0::Union{Vector{Float64}, Nothing}  = nothing
    v0_field::Union{Vector{Float64}, Nothing} = nothing
end

"""
    synthesize(modes, problem, x_strike, x_pickup, params) -> Vector{Float64}

Produce a time-domain audio signal using modal synthesis.
Requires `problem::MembraneFEMProblem` to access the Mass Matrix for proper projection
of initial conditions and spatial masks.

# Arguments
- `modes::ModeData`: solved eigenmodes
- `problem::MembraneFEMProblem`: FEM problem struct (contains M, dh, free_dofs_idx)
- `x_strike::NTuple{2,Float64}`: strike location (x, y)
- `x_pickup::NTuple{2,Float64}`: pickup (mic) location (x, y)
- `params::SynthesisParams`: physical and synthesis parameters
"""
function synthesize(modes::ModeData,
                    problem, # MembraneFEMProblem (avoiding circular dependency by not typing it strictly if needed)
                    x_strike::NTuple{2,Float64},
                    x_pickup::NTuple{2,Float64},
                    params::SynthesisParams)

    dh = problem.dh
    M  = problem.M
    
    c = sqrt(params.T / params.rho_s)

    eigenvalues  = modes.eigenvalues
    eigenvectors = modes.eigenvectors
    free_idx     = modes.free_dofs_idx
    n_total      = modes.n_total_dofs

    # --- 1. Filter modes by frequency ---
    n_avail = size(eigenvectors, 2)
    freqs_all = [c * sqrt(max(eigenvalues[n], 0.0)) / (2π) for n in 1:n_avail]
    
    active = findall(f -> f <= params.max_freq, freqs_all)
    if params.n_modes > 0
        active = active[1:min(params.n_modes, length(active))]
    end

    n_modes_used = length(active)
    n_modes_used > 0 || error("No modes within frequency cutoff $(params.max_freq) Hz")

    freqs   = freqs_all[active]
    lambdas = eigenvalues[active]
    
    # --- 2. Compute Modal Parameters ---
    dampings = Vector{Float64}(undef, n_modes_used)
    for n in 1:n_modes_used
        dampings[n] = params.alpha0 + params.alpha1 * freqs[n]
    end

    # --- 3. Compute Modal Forcing Weights (Gamma_n) ---
    Gamma = Vector{Float64}(undef, n_modes_used)
    
    if isnothing(params.spatial_mask)
        # Point source at x_strike
        Gamma .= _evaluate_modes_at_point(eigenvectors[:, active], free_idx, n_total, dh, x_strike)
        Gamma .*= params.v0
    else
        # Distributed source S(x)
        Gamma .= _project_spatial_mask(eigenvectors[:, active], free_idx, dh, params.spatial_mask)
        Gamma .*= params.v0
    end

    # --- 4. Compute Modal Initial Conditions (z_n[0]) ---
    q_n0 = zeros(Float64, n_modes_used)
    v_n0 = zeros(Float64, n_modes_used)
    
    if !isnothing(params.q0)
         q_n0 .= _project_field(eigenvectors[:, active], free_idx, M, params.q0)
    end
    if !isnothing(params.v0_field)
         v_n0 .= _project_field(eigenvectors[:, active], free_idx, M, params.v0_field)
    end
    
    # Impulse strike adds to velocity
    is_impulse = (params.time_profile(1.0) == 0.0 && params.time_profile(0.0) == 0.0) 
    
    if is_impulse && isnothing(params.spatial_mask)
        v_n0 .+= Gamma
        Gamma .= 0.0 
    end

    Z0 = Vector{ComplexF64}(undef, n_modes_used)
    for n in 1:n_modes_used
        λ = complex(-dampings[n], 2π * freqs[n])
        if abs(imag(λ)) > 1e-10
            Z0[n] = (v_n0[n] - q_n0[n] * conj(λ)) / (λ - conj(λ))
        else
            Z0[n] = complex(q_n0[n]/2, 0.0)
        end
    end
    
    # --- 5. Evaluate Pickup Weights ---
    phi_pickup = _evaluate_modes_at_point(eigenvectors[:, active], free_idx, n_total, dh, x_pickup)

    # --- 6. ZOH Time Integration Loop ---
    # --- 6. ZOH Time Integration Loop ---
    n_samples = round(Int, params.sample_rate * params.duration)
    dt        = 1.0 / params.sample_rate
    signal    = zeros(Float64, n_samples)
    
    # Pre-calculate force profile (if not impulse)
    force_seq = Float64[]
    if !is_impulse
        times = (0:n_samples-1) .* dt
        # Optimization: broadcast computed directly to avoid function call in loop if possible?
        # params.time_profile.(times) is fine.
        force_seq = params.time_profile.(times)
    end
    
    # Pre-calculate phasors and input gains for all modes
    phasors     = Vector{ComplexF64}(undef, n_modes_used)
    input_gains = Vector{ComplexF64}(undef, n_modes_used)
    
    for n in 1:n_modes_used
        λ = complex(-dampings[n], 2π * freqs[n])
        E = exp(λ * dt)
        phasors[n] = E
        normalization = 1.0 / (λ - conj(λ))
        input_gains[n] = (E - 1.0) / λ * normalization * Gamma[n]
    end
    
    states = copy(Z0)

    # Determine threading strategy
    # Use user-specified n_threads, clipped to available system threads
    n_t = max(1, min(params.n_threads, Threads.nthreads()))
    
    if n_t == 1 || n_modes_used < n_t
        # Single-threaded path (low overhead)
        _synthesis_kernel!(signal, 1:n_modes_used, n_samples, 
                           states, phasors, input_gains, phi_pickup, force_seq, is_impulse)
    else
        # Multi-threaded path
        # Partition modes into chunks
        chunks = Iterators.partition(1:n_modes_used, ceil(Int, n_modes_used / n_t))
        tasks = map(chunks) do chunk
            Threads.@spawn begin
                local_sig = zeros(Float64, n_samples)
                # Copy initial states for this thread (since states are mutated)
                local_states = states[chunk] 
                # Note: We need to index into global arrays with 'n' but local_states starts at 1
                # To avoid confusion, let's keep 'states' global but we must not mutate it concurrently?
                # Actually, states[n] is only touched by the thread owning 'n'. 
                # So we can mutate global 'states' array safely if indices are disjoint!
                # HOWEVER, false sharing might be an issue? 
                # Safer: copy initial states to local buffer.
                
                _synthesis_kernel!(local_sig, chunk, n_samples, 
                                   copy(states), phasors, input_gains, phi_pickup, force_seq, is_impulse)
                return local_sig
            end
        end
        
        # Sum results
        for t in tasks
            partial_sig = fetch(t)
            signal .+= partial_sig
        end
    end

    # Normalize to [-1, 1]
    peak = maximum(abs, signal)
    if peak > 0.0
        signal ./= peak
    end

    return signal
end

# ---------------------------------------------------------------------------
# Internal helpers
# ---------------------------------------------------------------------------

function _evaluate_modes_at_point(eigvecs_sub::Matrix{Float64},
                                  free_idx::Vector{Int},
                                  n_total::Int,
                                  dh::DofHandler,
                                  xpt::NTuple{2,Float64})
    n_modes = size(eigvecs_sub, 2)
    result  = Vector{Float64}(undef, n_modes)
    full_u = zeros(Float64, n_total)
    peh    = PointEvalHandler(dh.grid, [Vec(xpt)]; warn=false)

    # Optimization: One PEH for all modes
    if peh.cells[1] === nothing
        fill!(result, 0.0)
        return result
    end

    for n in 1:n_modes
        fill!(full_u, 0.0)
        full_u[free_idx] = eigvecs_sub[:, n]
        vals = evaluate_at_points(peh, dh, full_u)
        result[n] = isempty(vals) || ismissing(vals[1]) ? 0.0 : Float64(vals[1])
    end
    return result
end

"""
Compute Γₙ = ∫ S(x) φₙ(x) dx via quadrature integration.
"""
function _project_spatial_mask(eigvecs_sub, free_idx, dh, mask_func)
    n_modes = size(eigvecs_sub, 2)
    f = zeros(Float64, ndofs(dh))
    
    # Assemble load vector f_i = ∫ N_i S(x) dx
    # Use degree 2 quadrature (sufficient for linear/quadratic elements)
    qr = QuadratureRule{RefTriangle}(2)
    # Use the interpolation from the first field (u)
    ip = Ferrite.getfieldinterpolation(dh.subdofhandlers[1], 1)
    cv = CellValues(qr, ip) 
    
    for cell in CellIterator(dh)
        reinit!(cv, cell)
        dofs = celldofs(cell)
        coords = getcoordinates(cell)
        
        for q_point in 1:getnquadpoints(cv)
            dΩ = getdetJdV(cv, q_point)
            x = spatial_coordinate(cv, q_point, coords)
            val = mask_func(x)
            
            for i in 1:getnbasefunctions(cv)
                Shape = shape_value(cv, q_point, i)
                f[dofs[i]] += Shape * val * dΩ
            end
        end
    end
    
    # Project: Γ = Φᵀ f_{free}
    f_free = f[free_idx]
    return vec(transpose(eigvecs_sub) * f_free)
end

"""
Project a nodal field vector onto modes using the mass matrix: qₙ = Φᵀ M q_field.
This is the physically correct projection for non-uniform meshes.
"""
function _project_field(eigvecs_sub, free_idx, M, field_vec)
    # qₙ = φₙᵀ M q_{field}
    # Note: field_vec is on all DOFs. M is on all DOFs (usually).
    # But eigvecs_sub is only on free DOFs.
    # We should restrict M and field_vec to free DOFs.
    
    q_free = field_vec[free_idx]
    M_free = M[free_idx, free_idx]
    
    # Mq = M_free * q_free
    # proj = eigvecs_sub' * Mq
    return vec(transpose(eigvecs_sub) * (M_free * q_free)) 
end

"""
    _synthesis_kernel!(signal, mode_indices, n_samples, states, phasors, input_gains, phi_pickup, force_seq, is_impulse)

Inner kernel for synthesis.
Iterates over `mode_indices` (a subset of modes) and accumulates their contribution into `signal`.
Optimized loop order: For each mode, run the full time loop.
This allows keeping the state variables in registers/L1 cache.
"""
function _synthesis_kernel!(signal::Vector{Float64},
                            mode_indices,
                            n_samples::Int,
                            states::Vector{ComplexF64},
                            phasors::Vector{ComplexF64},
                            input_gains::Vector{ComplexF64},
                            phi_pickup::Vector{Float64},
                            force_seq::Vector{Float64},
                            is_impulse::Bool)
    
    # To accumulate into signal[k] efficiently without race conditions or memory bandwidth bottleneck,
    # we can do:
    #   for n in subset
    #       zt = states[n]
    #       for k in 1:n_samples
    #           signal[k] += ...
    #           zt = ...
    #       end
    #   end
    #
    # However, signal[k] is large. Repeatedly traversing 'signal' array for each mode 
    # might trash cache if signal doesn't fit in LLC. (88k float64 = 700KB. OK for LLC).
    
    # Let's verify 'states' indexing.
    # If mode_indices is a UnitRange or vector of global indices.
    # states should be the full global array?
    # Or local array?
    # In the caller, we passed 'copy(states)'.
    # If 'copy(states)' is the full array, we index with 'n'.
    # If it is partial, we index with local index.
    # The caller passed 'copy(states)' which suggests FULL copy.
    # That's simpler.
    
    for n in mode_indices
        # Load constants for mode n
        z = states[n]
        ph = phasors[n]
        gain = input_gains[n]
        pickup = phi_pickup[n]
        
        # Unroll time loop for this mode
        if is_impulse
            # Force is zero (impulse handled in initial conditions)
            @simd for k in 1:n_samples
                # Output
                signal[k] += pickup * 2 * real(z)
                # Update
                z *= ph
            end
        else
            @simd for k in 1:n_samples
                f = force_seq[k]
                signal[k] += pickup * 2 * real(z)
                z = z * ph + gain * f
            end
        end
    end
end
end # module
