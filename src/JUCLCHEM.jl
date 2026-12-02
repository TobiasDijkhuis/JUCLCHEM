module JUCLCHEM
using Catalyst
using OrdinaryDiffEq
using OrdinaryDiffEqBDF
using SymbolicUtils
using DifferentialEquations
using DiffEqCallbacks

include("constants.jl")
include("grain_reactions.jl")
include("gasphase_reactions.jl")
include("reaction.jl")
include("species.jl")
include("network.jl")
include("chemistry.jl")
include("io.jl")

const DEFAULT_ELEMENTAL_ABUNDANCES = Dict{String, Float64}(
    "H" => 1.0,
    "HE" => 0.1,
    "C" => 1.77e-4,
    "O" => 3.34e-4,
    "N" => 6.18e-5,
    "S" => 3.51e-6,
    "MG" => 2.256e-6,
    "SI" => 1.78e-6,
    "CL" => 3.39e-8,
    "P" => 7.78e-8,
)

function create_initial_conditions(species_symbols)
    @debug "Creating initial conditions for $(length(species_symbols)) species"

    by_name = Dict(String(Symbolics.getname(s)) => s for s in species_symbols)
    initial_conditions = Dict{Any, Float64}(
        spec => MIN_ABUNDANCE
        for spec in species_symbols
    )

    for (element, abundance) in pairs(DEFAULT_ELEMENTAL_ABUNDANCES)
        if !haskey(by_name, element)
            @debug "Skipping setting $element's initial abundance (not in network)."
            continue
        end
        initial_conditions[by_name[element]] = abundance
    end

    if haskey(by_name, "E-")
        initial_conditions[by_name["E-"]] = sum(
            initial_conditions[symbol]
            for (name, symbol) in pairs(by_name)
            if is_positive_ion(name);init = 0.0
        )
    end
    return initial_conditions
end

@kwdef struct PhysicsState
    T_gas
    T_dust
    A_V
    n_H
    radfield
    ζ
end

function get_pmap(
    system::ReactionSystem;
    species_list::Union{AbstractVector{SpeciesInfo}, Missing} = missing,
    reactions_list::Union{AbstractVector{ReactionInfo}, Missing} = missing,
    ps::Union{PhysicsState, Missing} = missing,
    initial_conditions = missing,
)
    @warn "THIS FUNCTION IS NOT TESTED. PROBABLY WRONG IF SPECIES OR REACTIONS ARE REMOVED FROM `system`, BECAUSE IT CREATES ARRAYS OF THE FULL LENGTH OF `species_list` OR `reactions_list`."
    pm = []
    if !ismissing(reactions_list)
        append!(
            pm,
            [
                :α => [r.α for r in reactions_list],
                :β => [r.β for r in reactions_list],
                :γ => [r.γ for r in reactions_list],
            ],
        )
    end
    if !ismissing(species_list)
        append!(
            pm,
            [
                :E_bind => [s.E_bind for s in species_list],
                :E_diff => [s.E_diff for s in species_list],
            ],
        )
    end
    if !ismissing(ps)
        append!(pm, [Symbol(name) => getfield(ps, name) for name in fieldnames(typeof(ps))])
    end

    pmap = Dict(getproperty(system, k) => v for (k, v) in pm)
    if !ismissing(initial_conditions)
        merge!(pmap, initial_conditions)
    end
    return pmap
end

function create_odeproblem(
    system::ReactionSystem;
    pmap = [],
    tspan = (0, 1.0e6 * SECONDS_PER_YEAR),
    kwargs...,
)::ODEProblem
    @debug "Creating ODEFunction from ReactionSystem"
    ode_sys = complete(ode_model(system))

    @debug "Creating ODEProblem"
    return ODEProblem(ode_sys, pmap, tspan; kwargs...)
end

const DEFAULT_SAVE_T_COUNT = 100

const DEFAULT_SAVE_T = [
    0.0
    collect(logrange(
        1.0e-7 * SECONDS_PER_YEAR,
        1.0e6 * SECONDS_PER_YEAR,
        DEFAULT_SAVE_T_COUNT - 1,
    ))
]

function simulate(
    oprob::ODEProblem;
    solver = QNDF(),
    save_timepoints::Vector{Float64} = DEFAULT_SAVE_T,
)::ODESolution
    sol = solve(oprob, solver;
        saveat = save_timepoints,
        abstol = 1.0e-20,
        reltol = 1.0e-10,
        # callback = PositiveDomain(),
    )
    return sol
end
end # module JUCLCHEM
