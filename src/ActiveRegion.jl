"""
    padded_sample_basis(model, samples; padding)
    padded_sample_basis(model, S_samples, M_samples; padding)

Pad the extrema of the sampled `(S,M)` values by `padding` on all sides and
intersect the resulting rectangle with the physical Dicke triangle.
"""
function padded_sample_basis(
    model::DickeModel,
    S_samples,
    M_samples;
    padding::Integer,
)
    _require_even_N(model, PopulationRepresentation())
    length(S_samples) == length(M_samples) ||
        throw(DimensionMismatch("S_samples and M_samples must have equal length"))
    isempty(S_samples) && throw(ArgumentError("at least one sample is required"))
    padding >= 0 || throw(ArgumentError("padding must be nonnegative"))

    sampled_S = round.(Int, S_samples)
    sampled_M = round.(Int, M_samples)
    Jmax = model.N ÷ 2
    all(eachindex(sampled_S)) do index
        S, M = sampled_S[index], sampled_M[index]
        0 <= S <= Jmax && abs(M) <= S
    end || throw(ArgumentError("samples must lie inside the Dicke triangle"))

    Smin = clamp(minimum(sampled_S) - padding, 0, Jmax)
    Smax = clamp(maximum(sampled_S) + padding, 0, Jmax)
    Mmin = minimum(sampled_M) - padding
    Mmax = maximum(sampled_M) + padding

    return [
        (S, M)
        for S in Smin:Smax
        for M in max(-S, Mmin):min(S, Mmax)
    ]
end

padded_sample_basis(model::DickeModel, samples::ErgodicDickeSamples; padding::Integer) =
    padded_sample_basis(model, samples.S, samples.M; padding)

"""
    active_population_generator(model, basis; close_boundary=true)

Build `dp/dt = G*p` on a supplied subset of the Dicke triangle. Columns are
source states and rows are destination states. `leakage[j]` is the total rate
from source `j` to states omitted from `basis`.

With `close_boundary=true`, omitted transitions are removed from both the
off-diagonal and diagonal entries, so the restricted generator conserves
probability. With `false`, the diagonal retains the omitted rates and the
restricted dynamics loses probability at the measured leakage rate.
"""
function active_population_generator(
    model::DickeModel,
    active_basis;
    close_boundary::Bool = true,
)
    _require_even_N(model, PopulationRepresentation())
    basis = Tuple{Int,Int}[(Int(S), Int(M)) for (S, M) in active_basis]
    isempty(basis) && throw(ArgumentError("active basis must not be empty"))
    length(unique(basis)) == length(basis) ||
        throw(ArgumentError("active basis contains duplicate states"))

    Jmax = model.N ÷ 2
    all(state -> 0 <= state[1] <= Jmax && abs(state[2]) <= state[1], basis) ||
        throw(ArgumentError("active basis contains a state outside the Dicke triangle"))

    indices = Dict(state => index for (index, state) in enumerate(basis))
    generator, leakage = _population_generator(model, basis, indices, close_boundary)
    return (; basis, indices, generator, leakage, close_boundary)
end

"""Create a normalized population histogram on an active basis from samples."""
function population_from_samples(basis, indices::AbstractDict, S_samples, M_samples)
    length(S_samples) == length(M_samples) ||
        throw(DimensionMismatch("S_samples and M_samples must have equal length"))
    population = zeros(Float64, length(basis))

    for (S, M) in zip(S_samples, M_samples)
        state = (round(Int, S), round(Int, M))
        haskey(indices, state) && (population[indices[state]] += 1)
    end

    normalization = sum(population)
    normalization > 0 || throw(ArgumentError("no samples lie inside the active basis"))
    population ./= normalization
    return population
end

population_from_samples(basis, indices::AbstractDict, samples::ErgodicDickeSamples) =
    population_from_samples(basis, indices, samples.S, samples.M)

"""
    steady_by_implicit_euler(generator, initial; dt=1e4, nsteps=5, ...)

Approach the stationary population by repeated pseudo-time steps
`p <- (I - dt*G) \\ p`. The factorization is reused for every step. This is the
steady-state iteration used by the active-space notebooks.
"""
function steady_by_implicit_euler(
    generator::AbstractMatrix,
    initial::AbstractVector;
    dt::Real = 1e4,
    nsteps::Integer = 5,
    renormalize::Bool = true,
    clip_negative::Bool = true,
)
    size(generator, 1) == size(generator, 2) == length(initial) ||
        throw(DimensionMismatch("generator and initial population sizes do not match"))
    dt > 0 || throw(ArgumentError("dt must be positive"))
    nsteps > 0 || throw(ArgumentError("nsteps must be positive"))

    n = length(initial)
    identity_matrix = spdiagm(0 => ones(Float64, n))
    factorization = factorize(identity_matrix - Float64(dt) * generator)
    population = collect(Float64, initial)

    for _ in 1:nsteps
        population = factorization \ population
        clip_negative && (population[population .< 0] .= 0)
        if renormalize
            normalization = sum(population)
            normalization > 0 || error("implicit Euler iteration lost all population")
            population ./= normalization
        end
    end
    return population
end

"""Return conservation, stationarity, and active-boundary leakage diagnostics."""
function stationary_diagnostics(generator, population; leakage = nothing)
    diagnostics = (
        normalization = sum(population),
        minimum = minimum(population),
        maximum = maximum(population),
        residual_l1 = norm(generator * population, 1),
        residual_linf = norm(generator * population, Inf),
        column_sum_linf = norm(vec(sum(generator; dims = 1)), Inf),
    )
    leakage === nothing && return diagnostics
    return merge(diagnostics, (;
        mean_leakage = dot(leakage, population),
        maximum_leakage = maximum(leakage),
    ))
end

"""
    active_region_steady_state(model, samples; padding, dt=1e3, nsteps=5)

Estimate the stationary populations on the padded sample rectangle with a closed
boundary. The implicit-Euler iteration starts from the sample histogram.
"""
function active_region_steady_state(
    model::DickeModel,
    samples::ErgodicDickeSamples;
    padding::Integer,
    dt::Real = 1e3,
    nsteps::Integer = 5,
    renormalize::Bool = true,
    clip_negative::Bool = true,
)
    basis = padded_sample_basis(model, samples; padding)
    restricted = active_population_generator(model, basis; close_boundary = true)
    initial = population_from_samples(restricted.basis, restricted.indices, samples)
    steady = steady_by_implicit_euler(
        restricted.generator,
        initial;
        dt,
        nsteps,
        renormalize,
        clip_negative,
    )
    diagnostics = stationary_diagnostics(
        restricted.generator,
        steady;
        leakage = restricted.leakage,
    )
    return merge(restricted, (; initial, steady, diagnostics, samples))
end

"""
    seed_susceptibility(model, region; close_boundary=region.close_boundary)

Static per-atom slope of Im⟨S⁻⟩ for a real seed Ω(S⁺+S⁻). Pass the result
of `active_region_steady_state`. Extend its stationary populations by zero
and retain each physical first coherence touching an occupied basis label.
Closing the boundary removes only omitted coherence transfer from the loss.
Increase the population padding to check convergence.
"""
function seed_susceptibility(model::DickeModel, region; close_boundary::Bool = region.close_boundary)
    # [S⁻,ρ] touches both neighbours of every retained population.
    states = Tuple{Int,Int}[]
    for (S, M) in region.basis
        M > -S && push!(states, (S, M))
        M < S && !haskey(region.indices, (S, M+1)) && push!(states, (S, M+1))
    end
    isempty(states) && return 0.0
    _, _, generator = _coherence_generator(model, states, Float64, close_boundary)
    function population(S, M)
        i = get(region.indices, (S, M), 0)
        return iszero(i) ? 0.0 : region.steady[i]
    end
    readout = [A_JM_minus(S, M) for (S, M) in states]
    source = [r * (population(S, M) - population(S, M-1)) for (r, (S, M)) in zip(readout, states)]
    return -dot(readout, generator \ source) / model.N
end
