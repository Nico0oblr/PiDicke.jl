"""
    population_generator(model)

Construct the sparse Markov generator for diagonal Dicke populations. It uses
the same tested event builder as the Gillespie trajectories.
"""
function population_generator(model::DickeModel)
    _require_even_N(model, PopulationRepresentation())
    states = dicke_triangle(model)
    indices = Dict(state => i for (i, state) in enumerate(states))
    generator, _ = _population_generator(model, states, indices, false)
    return states, indices, generator
end

function _population_generator(model, states, indices, close_boundary)
    rows, columns, values = Int[], Int[], Float64[]
    leakage = zeros(length(states))
    buffer = PopulationEventBuffer()
    for (j, (S, M)) in enumerate(states)
        _build_population_events!(buffer, model, PopulationState(S, M, 0.0))
        loss = 0.0
        for k in 1:buffer.n
            rate = buffer.rates[k]
            i = get(indices, (S + buffer.dS[k], M + buffer.dM[k]), 0)
            if iszero(i)
                leakage[j] += rate
                close_boundary && continue
            else
                push!(rows, i); push!(columns, j); push!(values, rate)
            end
            loss += rate
        end
        if loss > 0
            push!(rows, j); push!(columns, j); push!(values, -loss)
        end
    end
    generator = sparse(rows, columns, values, length(states), length(states))
    return generator, leakage
end

function population_initial_state(indices::AbstractDict, state::Tuple)
    haskey(indices, state) || throw(ArgumentError("state $state is not in the basis"))
    initial = zeros(Float64, length(indices))
    initial[indices[state]] = 1.0
    return initial
end

function population_initial_state(model::DickeModel, state::Tuple = (model.N ÷ 2, model.N ÷ 2))
    _, indices, _ = population_generator(model)
    return population_initial_state(indices, state)
end

"""Solve `G*p=0` with unit normalization."""
function population_steady_state(generator::AbstractMatrix)
    matrix = Matrix(generator)
    matrix[end, :] .= 1
    rhs = zeros(eltype(matrix), size(matrix, 1))
    rhs[end] = 1
    return matrix \ rhs
end

# Represent normalization by sums over short blocks. A single dense constraint
# row creates substantial fill-in in sparse LU, even for a sparse generator.
function population_steady_state(generator::SparseMatrixCSC{T}) where {T<:Union{Float64,ComplexF64}}
    n = LinearAlgebra.checksquare(generator)
    block = 32
    groups = cld(n, block)
    sums = sparse(cld.(1:n, block), 1:n, ones(T, n), groups, n)
    system = [generator[1:end-1, :] spzeros(T, n-1, groups);
              sums -sparse(T(1)*I, groups, groups);
              spzeros(T, 1, n) sparse(ones(T, 1, groups))]
    rhs = zeros(T, n + groups)
    rhs[end] = 1
    return (system \ rhs)[1:n]
end

population_steady_state(model::DickeModel) = population_steady_state(last(population_generator(model)))

function solve_populations(
    model::DickeModel,
    initial::AbstractVector,
    times;
    solver = Tsit5(),
    kwargs...,
)
    states, indices, generator = population_generator(model)
    length(initial) == length(states) || throw(DimensionMismatch("initial population has the wrong length"))
    rhs! = (du, u, _, _) -> mul!(du, generator, u)
    problem = ODEProblem(rhs!, collect(initial), (first(times), last(times)))
    solution = solve(problem, solver; saveat = times, kwargs...)
    return (; states, indices, generator, solution)
end
