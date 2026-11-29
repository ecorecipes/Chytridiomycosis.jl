# NEW MODEL (not from a published paper): one nested host–pathogen–microbiome model in which
# each piece of biology is a switch, so that models of different complexity can be compared
# like for like.
#
# It is anchored on Schmidt et al. (2017): with only `latent` on it is their S–L–I model, and
# with everything off it is an S–I model with the same rates. The switches:
#   latent            infected hosts pass through a latent class (rate e) before shedding
#   environment       a share of transmission goes through a pool of zoospores that outlasts
#                     the hosts that shed them (total transmission is unchanged)
#   load              infections start light (shed little, no disease death) and progress to
#                     heavy (shed fully, die of disease)
#   recovery          infected hosts can clear the infection (from the light class if `load`)
#   larvae            an aquatic larval stage between birth and adulthood
#   larval_infection  larvae are infected by adults, without disease, and carry the infection
#                     through metamorphosis with probability `carry_over`
#   fadeout_density   below this density (per ha) of infected animals the pathogen is removed,
#                     and below it of animals in total the host population is removed; the
#                     deterministic equations otherwise let both fall to densities that mean
#                     far less than one animal and then grow back
# and a treated class as in microbiome_treatment.jl (efficacy, tolerance, shedding reduction,
# loss, spread within a stage, waning with bacterial abundance, retention at metamorphosis).
#
# State: for stage s (1 larva, 2 adult), treatment τ (1 untreated, 2 treated) and class k
# (1 susceptible, 2 latent, 3 light, 4 heavy), x[s, τ, k]; then the pool Z. Larvae use classes
# 1 and 4 only (4 = infected, no disease). Time in years, densities per ha.
# Apart from Schmidt's parameters and the carry-over, every value is ILLUSTRATIVE.

"""
    ChytridBiology(; latent = false, environment = false, load = false, recovery = false,
        larvae = false, larval_infection = false, carry_over = 0, ...)
    ChytridBiology(:wang2021; kwargs...)

Which pieces of biology are switched on in [`NestedChytridProblem`](@ref), and the values they
take when on: `environmental_fraction` (share of transmission through the pool) and
`pool_half_life` (yr); `light_shedding` (shedding of a light infection relative to a heavy
one) and `progression` (light to heavy, yr⁻¹); `recovery_rate` (yr⁻¹); `larval_period` (yr),
`larval_death` (yr⁻¹), `adult_to_larva` (ha yr⁻¹) and `carry_over`. The keyed constructor takes
`carry_over` from the compendium.

`fadeout_density` (per ha; 0 switches it off) is a fade-out rule. Once the pathogen has been
introduced, if infected animals plus the pool's equivalent in shedding animals fall below it,
they are set to zero; if all animals (adults and larvae) fall below it, the host population is
set to zero.
"""
Base.@kwdef struct ChytridBiology
    latent::Bool = false
    environment::Bool = false
    load::Bool = false
    recovery::Bool = false
    larvae::Bool = false
    larval_infection::Bool = false
    environmental_fraction::Float64 = 0.5
    pool_half_life::Float64 = 30 / 365
    light_shedding::Float64 = 0.1
    progression::Float64 = 26.0
    recovery_rate::Float64 = 26.0
    larval_period::Float64 = 0.33
    larval_death::Float64 = 1.0
    adult_to_larva::Float64 = 5.2
    carry_over::Float64 = 0.0
    fadeout_density::Float64 = 0.0
    function ChytridBiology(latent, environment, load, recovery, larvae, larval_infection,
            environmental_fraction, pool_half_life, light_shedding, progression, recovery_rate,
            larval_period, larval_death, adult_to_larva, carry_over, fadeout_density)
        (0 <= environmental_fraction <= 1 && pool_half_life > 0 && 0 <= light_shedding <= 1 &&
         progression > 0 && recovery_rate >= 0 && larval_period > 0 && larval_death >= 0 &&
         adult_to_larva >= 0 && 0 <= carry_over <= 1 && fadeout_density >= 0) ||
            throw(ArgumentError("ChytridBiology: a value is out of range"))
        larval_infection && !larvae &&
            throw(ArgumentError("larval_infection needs larvae = true"))
        return new(latent, environment, load, recovery, larvae, larval_infection,
            environmental_fraction, pool_half_life, light_shedding, progression, recovery_rate,
            larval_period, larval_death, adult_to_larva, carry_over, fadeout_density)
    end
end
function ChytridBiology(key::Symbol; kwargs...)
    v = parameter_set(key)
    return ChytridBiology(; carry_over = v.carried_over / v.n_larvae, kwargs...)
end

nested_index(s, τ, k) = (s - 1) * 8 + (τ - 1) * 4 + k
const NESTED_Z = 17

# Every transition of the model, listed once. `emit(from, to, flow)` is called for each, with
# `flow` in animals per ha per year; `from = 0` is a birth and `to = 0` a death. The ODE sums
# the flows (nested_rhs!) and the stochastic model draws events from them
# (StochasticNestedProblem), so the two cannot disagree. Returns dZ/dt for the pool.
function nested_flows(emit::F, u, q, t) where {F}
    p, bio, tr, retention, clock = q
    ix = nested_index
    x(s, τ, k) = max(u[ix(s, τ, k)], 0.0)
    Z = max(u[NESTED_Z], 0.0)
    g = protection(tr, t - clock[])
    eff, tol, sred = g * tr.efficacy, g * tr.tolerance, g * tr.shedding_reduction
    ω = reversion_rate(tr)
    light = bio.load ? bio.light_shedding : 0.0
    shed(s, τ) = (light * x(s, τ, 3) + x(s, τ, 4)) * (τ == 2 ? 1 - sred : 1.0)
    HA = shed(2, 1) + shed(2, 2)
    φ = bio.environment ? bio.environmental_fraction : 0.0
    μZ = log(2) / bio.pool_half_life
    source = (1 - φ) * HA + φ * μZ * Z                 # infectious pressure from adults
    λA = p.β * source
    λW = bio.larval_infection ? bio.adult_to_larva * source : 0.0
    NA = sum(x(2, τ, k) for τ in 1:2, k in 1:4)
    dd = p.d + density_dependence(p) * NA
    m = 1 / bio.larval_period
    σ = bio.recovery ? bio.recovery_rate : 0.0
    entry = bio.latent ? 2 : (bio.load ? 3 : 4)        # class a new adult infection enters

    # adults
    for τ in 1:2
        emit(ix(2, τ, 1), ix(2, τ, entry), (τ == 2 ? 1 - eff : 1.0) * λA * x(2, τ, 1))
        bio.latent && emit(ix(2, τ, 2), ix(2, τ, bio.load ? 3 : 4), p.e * x(2, τ, 2))
        if bio.load
            emit(ix(2, τ, 3), ix(2, τ, 4), bio.progression * x(2, τ, 3))
            emit(ix(2, τ, 3), ix(2, τ, 1), σ * x(2, τ, 3))
        else
            emit(ix(2, τ, 4), ix(2, τ, 1), σ * x(2, τ, 4))
        end
        emit(ix(2, τ, 4), 0, p.d_I * (τ == 2 ? 1 - tol : 1.0) * x(2, τ, 4))
        for k in 1:4
            emit(ix(2, τ, k), 0, dd * x(2, τ, k))
        end
    end
    # births: susceptible adults, light infections, and treated infected adults in proportion
    # to their tolerance (as in ProbioticSLIProblem)
    scale = bio.larvae ? p.b * (m + bio.larval_death) / m : p.b
    births = scale * (x(2, 1, 1) + x(2, 2, 1) + x(2, 1, 3) + x(2, 2, 3) +
                      tol * (x(2, 2, 2) + x(2, 2, 4)))
    emit(0, ix(bio.larvae ? 1 : 2, 1, 1), births)
    # larvae: infection, death and metamorphosis
    if bio.larvae
        for τ in 1:2
            emit(ix(1, τ, 1), ix(1, τ, 4), (τ == 2 ? 1 - eff : 1.0) * λW * x(1, τ, 1))
            keep = τ == 2 ? retention : 1.0            # share that keeps its treatment label
            for (k, carried) in ((1, 0.0), (4, bio.carry_over))
                n = x(1, τ, k)
                emit(ix(1, τ, k), 0, bio.larval_death * n)
                for (τa, share) in ((τ, keep), (1, 1 - keep))
                    share > 0 || continue
                    emit(ix(1, τ, k), ix(2, τa, entry), carried * share * m * n)
                    emit(ix(1, τ, k), ix(2, τa, 1), (1 - carried) * share * m * n)
                end
            end
        end
    end
    # the microbiome: spread within a stage, and loss
    for s in 1:2
        total = sum(x(s, τ, k) for τ in 1:2, k in 1:4)
        frac = total > 0 ? min(sum(x(s, 2, k) for k in 1:4) / total, 1.0) : 0.0
        for k in 1:4
            emit(ix(s, 1, k), ix(s, 2, k), tr.direct * frac * x(s, 1, k))
            emit(ix(s, 2, k), ix(s, 1, k), ω * x(s, 2, k))
        end
    end
    return bio.environment ? HA - μZ * Z : 0.0
end

function nested_rhs!(du, u, q, t)
    fill!(du, 0.0)
    du[NESTED_Z] = nested_flows(u, q, t) do from, to, f
        from > 0 && (du[from] -= f)
        to > 0 && (du[to] += f)
        return nothing
    end
    return nothing
end

function nested_disease_free(p::SchmidtParameters, bio::ChytridBiology)
    u = zeros(NESTED_Z)
    u[nested_index(2, 1, 1)] = p.K
    bio.larvae && (u[nested_index(1, 1, 1)] = p.b * p.K * bio.larval_period)
    return u
end

"""
    invasion_growth_rate(p::SchmidtParameters, biology::ChytridBiology)

Initial growth rate (yr⁻¹) of the pathogen in an untreated host population at its disease-free
state: the largest real part of the eigenvalues of the infected classes' Jacobian, found by
finite differences. Positive means the pathogen invades.
"""
function invasion_growth_rate(p::SchmidtParameters, bio::ChytridBiology)
    u0 = nested_disease_free(p, bio)
    q = (p, bio, MicrobiomeTreatment(), 0.0, Ref(0.0))
    infected = [nested_index(s, 1, k) for s in 1:2 for k in 2:4]
    push!(infected, NESTED_Z)
    f0, f1 = zeros(NESTED_Z), zeros(NESTED_Z)
    nested_rhs!(f0, u0, q, 0.0)
    h = 1e-6
    J = zeros(length(infected), length(infected))
    for (j, c) in enumerate(infected)
        u = copy(u0); u[c] += h
        nested_rhs!(f1, u, q, 0.0)
        J[:, j] = (f1[infected] .- f0[infected]) ./ h
    end
    return maximum(real, eigvals(J))
end

"""
    NestedChytridProblem(p::SchmidtParameters, biology::ChytridBiology,
        treatment = MicrobiomeTreatment(); treat = :adults, coverage = 0, treat_times = [0.0],
        retention = 0, t_intro = 0.0, I0 = 0.01, tspan = (0.0, 10.0))

One host–pathogen–microbiome model with each piece of biology switched on or off by
`biology`. The population starts at its disease-free state; at each of `treat_times` a
fraction `coverage` of the untreated animals in `treat` (`:adults`, `:larvae`, `:both`) is
treated; `I0` infectious adults per ha arrive at `t_intro`. Time in years. Treated animals
pass the bacteria on within their stage through `treatment.direct`; there is no environmental
reservoir of bacteria, so `treatment.environmental` must be 0.

`solve` returns series `t`, `adults`, `infected` (adults in any infected class) and
`min_adults`, `mean_adults`, `final_adults` (fractions of `K`, after `t_intro`),
`final_prevalence` and `final_treated`; and, for the fade-out rule, `pathogen_fadeout` and
`host_extinction` (the times they happened, or `NaN`).
"""
struct NestedChytridProblem{P<:SchmidtParameters}
    p::P
    biology::ChytridBiology
    treatment::MicrobiomeTreatment
    treat::Symbol
    coverage::Float64
    treat_times::Vector{Float64}
    retention::Float64
    t_intro::Float64
    I0::Float64
    tspan::Tuple{Float64,Float64}
end
function NestedChytridProblem(p::SchmidtParameters, biology::ChytridBiology,
        treatment::MicrobiomeTreatment = MicrobiomeTreatment(); treat::Symbol = :adults,
        coverage = 0.0, treat_times = [0.0], retention = 0.0, t_intro = 0.0, I0 = 0.01,
        tspan = (0.0, 10.0))
    treat in (:adults, :larvae, :both) ||
        throw(ArgumentError("treat must be :adults, :larvae or :both"))
    (treat === :adults || biology.larvae) ||
        throw(ArgumentError("treating larvae needs biology.larvae = true"))
    (0 <= coverage <= 1 && 0 <= retention <= 1) ||
        throw(ArgumentError("coverage and retention must be in [0, 1]"))
    treatment.environmental == 0 ||
        throw(ArgumentError("the nested model has no environmental reservoir of bacteria; " *
                            "set environmental = 0 (spread is through `direct` only)"))
    return NestedChytridProblem(p, biology, treatment, treat, float(coverage),
        collect(float.(treat_times)), float(retention), float(t_intro), float(I0),
        (float(tspan[1]), float(tspan[2])))
end

function CommonSolve.solve(prob::NestedChytridProblem, alg = Tsit5(); dt = 0.01,
        abstol = 1e-10, reltol = 1e-8, kwargs...)
    p, (t0, t1) = prob.p, prob.tspan
    clock = Ref(t0)
    q = (p, prob.biology, prob.treatment, prob.retention, clock)
    events = Tuple{Float64,Symbol}[(t, :treat) for t in prob.treat_times if t0 <= t < t1]
    t0 <= prob.t_intro < t1 && push!(events, (prob.t_intro, :introduce))
    push!(events, (t1, :stop))
    sort!(events; by = e -> (e[1], e[2] === :introduce))
    u = nested_disease_free(p, prob.biology)
    stages = prob.treat === :adults ? (2,) : prob.treat === :larvae ? (1,) : (1, 2)
    ts, us = Float64[], Vector{Float64}[]
    t = t0
    # fade-out rule
    limit = prob.biology.fadeout_density
    infected_idx = [nested_index(s, τ, k) for s in 1:2 for τ in 1:2 for k in 2:4]
    host_idx = 1:16
    μZ = log(2) / prob.biology.pool_half_life
    pathogen_gone, host_gone = Ref(NaN), Ref(NaN)
    pathogen_left(v) = sum(max(v[i], 0.0) for i in infected_idx) + μZ * max(v[NESTED_Z], 0.0)
    hosts_left(v) = sum(max(v[i], 0.0) for i in host_idx)
    low_pathogen(v, t) = t > prob.t_intro && isnan(pathogen_gone[]) && 0 < pathogen_left(v) < limit
    low_hosts(v) = isnan(host_gone[]) && hosts_left(v) < limit
    function fade!(integ)
        if low_hosts(integ.u)
            integ.u .= 0.0
            host_gone[] = integ.t
            isnan(pathogen_gone[]) && (pathogen_gone[] = integ.t)
        elseif low_pathogen(integ.u, integ.t)
            integ.u[infected_idx] .= 0.0
            integ.u[NESTED_Z] = 0.0
            pathogen_gone[] = integ.t
        end
        return nothing
    end
    extra = limit > 0 ? (callback = DiscreteCallback((v, t, integ) -> low_hosts(v) || low_pathogen(v, t),
        fade!; save_positions = (false, false)),) : (;)
    for (te, kind) in events
        t = probiotic_advance!(u, t, te, nested_rhs!, q, alg, ts, us; dt, abstol, reltol, extra...,
            kwargs...)
        if kind === :treat
            clock[] = te
            for s in stages, k in 1:4
                i, j = nested_index(s, 1, k), nested_index(s, 2, k)
                moved = prob.coverage * u[i]
                u[i] -= moved
                u[j] += moved
            end
        elseif kind === :introduce
            isnan(host_gone[]) && (u[nested_index(2, 1, 4)] += prob.I0)
        end
    end
    A(v, τs, ks) = sum(v[nested_index(2, τ, k)] for τ in τs, k in ks)
    adults = [A(v, 1:2, 1:4) for v in us]
    infected = [A(v, 1:2, 2:4) for v in us]
    after = findall(>=(prob.t_intro), ts)
    rel = adults[after] ./ p.K
    return (t = ts, adults = adults, infected = infected, min_adults = minimum(rel),
        mean_adults = sum(rel) / length(rel), final_adults = rel[end],
        final_prevalence = adults[end] > 0 ? max(infected[end], 0.0) / adults[end] : 0.0,
        final_treated = adults[end] > 0 ? A(us[end], 2:2, 1:4) / adults[end] : 0.0,
        pathogen_fadeout = pathogen_gone[], host_extinction = host_gone[])
end

# ---------------------------------------------------------------------------------------------
# Declarative Catlab pullback stratification specification, extension stubs, and provenance
# ledger (Catlab-free core layer; ADR 0009 compliant).
# Loading `CategoricalPopulationDynamics` activates the genuine Catlab pullback methods in
# `ext/ChytridiomycosisCategoricalPopulationDynamicsExt.jl`.

"""
    NestedStratificationSpec

Lightweight, Catlab-free description of the declarative factor decomposition of a
[`ChytridBiology`](@ref) (plus optional extra ecological strata):

- `disease_classes::Vector{Symbol}`: active host disease classes (`:S`, optional `:L`,
  optional `:I_light`, and `:I_heavy`).
- `has_environment::Bool`: whether a shared environmental zoospore pool `:Z` (of type `:env`,
  never duplicated by stage, treatment, species, or season) is active.
- `stages::Vector{Symbol}`: active host life stages (`[:adult]` or `[:larva, :adult]`).
- `treatments::Vector{Symbol}`: host microbiome treatment strata (`[:untreated, :treated]`).
- `species::Vector{Symbol}`: host species strata (default `[:host]`).
- `seasons::Vector{Symbol}`: optional cyclic season strata (default `Symbol[]`).
- `patches::Vector{Symbol}`: optional spatial patch strata (default `Symbol[]`).
- `active_processes::Vector{Symbol}`: exact typed transitions active in the composed model.

Build one with [`chytrid_stratification_spec`](@ref). Load `CategoricalPopulationDynamics`
and call [`chytrid_pullback_model`](@ref) to materialize the Catlab pullback ACSet.
"""
struct NestedStratificationSpec
    disease_classes::Vector{Symbol}
    has_environment::Bool
    stages::Vector{Symbol}
    treatments::Vector{Symbol}
    species::Vector{Symbol}
    seasons::Vector{Symbol}
    patches::Vector{Symbol}
    active_processes::Vector{Symbol}
end

function Base.:(==)(a::NestedStratificationSpec, b::NestedStratificationSpec)
    return a.disease_classes == b.disease_classes &&
           a.has_environment == b.has_environment &&
           a.stages == b.stages &&
           a.treatments == b.treatments &&
           a.species == b.species &&
           a.seasons == b.seasons &&
           a.patches == b.patches &&
           a.active_processes == b.active_processes
end

function Base.show(io::IO, s::NestedStratificationSpec)
    n_host = length(s.disease_classes) * length(s.stages) * length(s.treatments) *
             length(s.species) * max(length(s.patches), 1) * max(length(s.seasons), 1)
    n_env = s.has_environment ? max(length(s.patches), 1) : 0
    print(io, "NestedStratificationSpec(", n_host, " host, ", n_env, " env; ",
          "disease=", s.disease_classes, ", stages=", s.stages,
          ", treatments=", s.treatments)
    s.species == [:host] || print(io, ", species=", s.species)
    isempty(s.patches) || print(io, ", patches=", s.patches)
    isempty(s.seasons) || print(io, ", seasons=", s.seasons)
    print(io, ")")
    return nothing
end

"""
    chytrid_stratification_spec(bio::ChytridBiology; species = [:host],
                                seasons = Symbol[], patches = Symbol[]) -> NestedStratificationSpec
    chytrid_stratification_spec(prob::NestedChytridProblem; kwargs...) -> NestedStratificationSpec

Compute the declarative [`NestedStratificationSpec`](@ref) for `bio` without requiring
Catlab or `CategoricalPopulationDynamics`. Summarizes the active disease classes, whether the
shared environmental zoospore pool `:Z` is present, active stages, treatment strata, any extra
species/seasonal/spatial strata, and the exact typed transitions active in the model.
"""
function chytrid_stratification_spec(bio::ChytridBiology;
                                     species::AbstractVector{Symbol} = Symbol[:host],
                                     seasons::AbstractVector{Symbol} = Symbol[],
                                     patches::AbstractVector{Symbol} = Symbol[])
    isempty(species) && throw(ArgumentError("at least one species is required"))
    allunique(species) || throw(ArgumentError("species names must be distinct, got $species"))
    allunique(seasons) || throw(ArgumentError("season names must be distinct, got $seasons"))
    allunique(patches) || throw(ArgumentError("patch names must be distinct, got $patches"))

    disease_classes = Symbol[:S]
    bio.latent && push!(disease_classes, :L)
    bio.load && push!(disease_classes, :I_light)
    push!(disease_classes, :I_heavy)

    stages = bio.larvae ? Symbol[:larva, :adult] : Symbol[:adult]
    treatments = Symbol[:untreated, :treated]

    active_processes = Symbol[:adult_infection]
    bio.larval_infection && push!(active_processes, :larval_infection)
    bio.latent && push!(active_processes, :latency)
    bio.load && push!(active_processes, :load_progression)
    bio.recovery && push!(active_processes, :recovery)
    if bio.larvae
        push!(active_processes, :metamorphosis_clear)
        bio.carry_over > 0 && push!(active_processes, :metamorphosis_carry)
    end
    push!(active_processes, :microbiome_spread, :microbiome_loss,
          :disease_mortality, :adult_mortality)
    bio.larvae && push!(active_processes, :larval_mortality)
    if bio.environment
        push!(active_processes, :shedding, :pool_decay)
    end
    if !isempty(patches)
        push!(active_processes, :dispersal)
        bio.environment && push!(active_processes, :env_flow)
    end

    return NestedStratificationSpec(
        disease_classes,
        bio.environment,
        stages,
        treatments,
        collect(Symbol, species),
        collect(Symbol, seasons),
        collect(Symbol, patches),
        active_processes,
    )
end

chytrid_stratification_spec(prob::NestedChytridProblem; kwargs...) =
    chytrid_stratification_spec(prob.biology; kwargs...)

const ChytridStateCoord = NamedTuple{
    (:name, :state_type, :disease, :stage, :treatment, :species, :patch, :season),
    Tuple{Symbol, Symbol, Symbol, Symbol, Symbol,
          Union{Nothing,Symbol}, Union{Nothing,Symbol}, Union{Nothing,Symbol}},
}

"""
    ChytridPullbackModel

Composed Catlab pullback representation of a [`NestedChytridProblem`](@ref) (or a
multi-species, spatial, or seasonal extension of it), built by [`chytrid_pullback_model`](@ref)
when `CategoricalPopulationDynamics` is loaded.

Fields include the ecological parameters (`p`, `biology`, `treatment`, `retention`, `clock`),
the declarative [`NestedStratificationSpec`](@ref) (`spec`), the shared 2-type base net
(`type_net`), every named typed factor (`factors`), every intermediate and final Catlab
`StratificationResult` (`steps`, `stratification`), the state coordinate table recovered
purely from the pullback's natural projection legs (`state_coords`), and the precomputed flat
transition table (`t_src`, `t_tgt`, `t_kind`, `t_weight`) used by
[`chytrid_pullback_rhs!`](@ref).
"""
struct ChytridPullbackModel{P<:SchmidtParameters, SR, TN, F}
    p::P
    biology::ChytridBiology
    treatment::MicrobiomeTreatment
    retention::Float64
    clock::Base.RefValue{Float64}
    spec::NestedStratificationSpec
    type_net::TN
    factors::Vector{Pair{Symbol,F}}
    steps::Vector{SR}
    stratification::SR
    state_coords::Vector{ChytridStateCoord}
    t_src::Vector{Int}
    t_tgt::Vector{Int}
    t_kind::Vector{Symbol}
    t_weight::Vector{Float64}
    species_shedding::Dict{Symbol,Float64}
    nested_indices::Union{Nothing,Vector{Int}}
end

function Base.show(io::IO, m::ChytridPullbackModel)
    n_host = count(c -> c.state_type === :host, m.state_coords)
    n_env = count(c -> c.state_type === :env, m.state_coords)
    fnames = join([string(first(f)) for f in m.factors], " ×_B ")
    print(io, "ChytridPullbackModel(", fnames, ": ",
          n_host, " host, ", n_env, " env, ", length(m.t_kind), " transitions)")
    return nothing
end

# Canonical embedding / restriction between a base (single-species, non-spatial, non-seasonal)
# ChytridPullbackModel and NestedChytridProblem's 17-element state vector.
function chytrid_embed_state(m::ChytridPullbackModel, u::AbstractVector)
    idx = m.nested_indices
    idx === nothing && throw(ArgumentError(
        "canonical 17-state embedding is only defined for single-species, non-spatial, non-seasonal models"))
    length(u) == length(idx) || throw(DimensionMismatch(
        "pullback state length $(length(u)) != $(length(idx))"))
    out = zeros(promote_type(eltype(u), Float64), NESTED_Z)
    @inbounds for i in eachindex(idx)
        out[idx[i]] = u[i]
    end
    return out
end

function chytrid_restrict_state(m::ChytridPullbackModel, u17::AbstractVector)
    idx = m.nested_indices
    idx === nothing && throw(ArgumentError(
        "canonical 17-state restriction is only defined for single-species, non-spatial, non-seasonal models"))
    length(u17) == NESTED_Z || throw(DimensionMismatch(
        "nested state length $(length(u17)) != $NESTED_Z"))
    return [u17[i] for i in idx]
end

function chytrid_disease_free_state(m::ChytridPullbackModel)
    u0 = zeros(Float64, length(m.state_coords))
    p, bio = m.p, m.biology
    for (i, c) in enumerate(m.state_coords)
        if c.state_type === :host && c.disease === :S && c.treatment === :untreated
            if c.stage === :adult
                u0[i] = float(p.K)
            elseif c.stage === :larva
                u0[i] = float(p.b * p.K * bio.larval_period)
            end
        end
    end
    return u0
end

to_ode_problem(m::ChytridPullbackModel;
               u0::AbstractVector = chytrid_disease_free_state(m),
               tspan = (0.0, 10.0)) =
    ODEProblem(chytrid_pullback_rhs!, collect(float.(u0)), (float(tspan[1]), float(tspan[2])), m)

CommonSolve.solve(m::ChytridPullbackModel, alg = Tsit5();
                  u0::AbstractVector = chytrid_disease_free_state(m),
                  tspan = (0.0, 10.0), kwargs...) =
    solve(to_ode_problem(m; u0 = u0, tspan = tspan), alg; kwargs...)

# ---------------------------------------------------------------------------------------------
# Extension stub functions (methods activated by `using CategoricalPopulationDynamics`)

"""
    chytrid_type_net(; environment::Bool = true, dispersal::Bool = false)

Build the shared 2-type Catlab base net (`LabelledProjectionNet`) for declarative pullback
stratification of [`NestedChytridProblem`](@ref) and its ecological extensions.

- State types: `[:host, :env]` when `environment = true`, or `[:host]` when `environment = false`.
- Transition types: `:adult_infection`, `:larval_infection`, `:latency`, `:load_progression`,
  `:recovery`, `:metamorphosis_clear`, `:metamorphosis_carry`, `:microbiome_spread`,
  `:microbiome_loss`, `:disease_mortality`, `:adult_mortality`, `:larval_mortality`; plus
  `:shedding` (`:host => :env`) and `:pool_decay` (`:env => :env`) when `environment = true`;
  and `:dispersal` (`:host => :host`) and `:env_flow` (`:env => :env`) when `dispersal = true`.

Requires `using CategoricalPopulationDynamics` (activates the weak extension
`ChytridiomycosisCategoricalPopulationDynamicsExt`).
"""
function chytrid_type_net end

"""
    chytrid_disease_factor(bio::ChytridBiology, type_net = chytrid_type_net(; environment = bio.environment))

Build the disease-class `TypedProjectionNet` factor for `bio` over `type_net`. Includes only
the host disease classes active under `bio` (`:S`, optional `:L`, optional `:I_light`,
`:I_heavy`, all typed `:host`) plus the shared environmental pool `:Z` (typed `:env`) when
`bio.environment = true`.

Requires `using CategoricalPopulationDynamics`.
"""
function chytrid_disease_factor end

"""
    chytrid_stage_factor(bio::ChytridBiology, type_net = chytrid_type_net(; environment = bio.environment);
                         dispersing_stages = nothing)

Build the life-stage `TypedProjectionNet` factor for `bio` over `type_net`: `[:adult]` when
`!bio.larvae` or `[:larva, :adult]` when `bio.larvae` (all typed `:host`), plus `:pool`
(typed `:env`) when `:env` is present in `type_net`. Restricts adult infection, latency,
load progression, recovery, disease mortality, and shedding strictly to `:adult`, and gates
larval infection, larval mortality, and metamorphosis (`:larva => :adult`) via the pullback.

Requires `using CategoricalPopulationDynamics`.
"""
function chytrid_stage_factor end

"""
    chytrid_treatment_factor(tr::MicrobiomeTreatment, type_net = chytrid_type_net();
                             retention::Real = 0.0)

Build the microbiome-treatment `TypedProjectionNet` factor (`[:untreated, :treated]` typed
`:host`, plus `:pool` typed `:env` when present in `type_net`), wiring `:microbiome_spread`
(`:untreated => :treated`), `:microbiome_loss` (`:treated => :untreated`), and metamorphic
treatment retention (`retention` for `:treated => :treated`, `1 - retention` for
`:treated => :untreated`).

Requires `using CategoricalPopulationDynamics`.
"""
function chytrid_treatment_factor end

"""
    chytrid_species_factor(species_names::AbstractVector{Symbol}, type_net;
                           susceptibility = nothing, shedding = nothing)

Build a multi-species `TypedProjectionNet` factor over `type_net` that replicates `:host`
compartments across `species_names` while keeping a single shared `:pool` of type `:env`
(shared environmental zoospore pool across species). Optional `susceptibility` and `shedding`
(vectors, dicts, or named tuples) weight infection and shedding per species.

Requires `using CategoricalPopulationDynamics`.
"""
function chytrid_species_factor end

"""
    chytrid_season_factor(seasons::AbstractVector{Symbol}, type_net;
                          thermal_multipliers = nothing, temperatures = nothing,
                          active = Dict{Symbol,Any}(), modulated_transitions = nothing,
                          normalize::Bool = true)

Build a cyclic seasonal `TypedProjectionNet` factor over `type_net` via
`CategoricalPopulationDynamics.season_cycle`, keeping `:pool` (`:env`) shared across seasons.
`thermal_multipliers` may be `nothing`, a per-season vector, a `Dict` keyed by season or
transition type, or a [`ThermalPerformanceCurve`](@ref) evaluated at `temperatures` (a
per-season °C vector, `Dict`, or [`SeasonalTemperature`](@ref)).

Requires `using CategoricalPopulationDynamics`.
"""
function chytrid_season_factor end

"""
    chytrid_patch_factor(patches::AbstractVector{Symbol}, type_net;
                         host_dispersal = nothing, env_flow = nothing)

Build a spatial metapopulation `TypedProjectionNet` factor over `type_net` that replicates
both `:host` (`p`) and `:env` (`Symbol(p, :_pool)`) across `patches`, keeps local shedding
strictly within each patch, and wires inter-patch host movement via `host_dispersal`
(`:dispersal`) and hydrological zoospore transport via `env_flow` (`:env_flow`).

Requires `using CategoricalPopulationDynamics`.
"""
function chytrid_patch_factor end

"""
    chytrid_pullback_model(p::SchmidtParameters, bio::ChytridBiology,
                           tr::MicrobiomeTreatment = MicrobiomeTreatment();
                           retention = 0.0, clock = Ref(0.0),
                           species = [:host], seasons = Symbol[], patches = Symbol[],
                           susceptibility = nothing, shedding = nothing,
                           thermal_multipliers = nothing, temperatures = nothing,
                           season_active = Dict{Symbol,Any}(),
                           host_dispersal = nothing, env_flow = nothing) -> ChytridPullbackModel
    chytrid_pullback_model(prob::NestedChytridProblem; kwargs...) -> ChytridPullbackModel

Construct a [`ChytridPullbackModel`](@ref) by chaining genuine Catlab pullbacks
(`CategoricalPopulationDynamics.pullback_stratify`):
`Disease ×_B Stage ×_B Treatment` (and optionally `×_B Species`, `×_B Patch`, `×_B Season`).

For all 48 valid switch combinations of [`ChytridBiology`](@ref), the resulting pullback RHS
([`chytrid_pullback_rhs!`](@ref)) matches `NestedChytridProblem`'s ODE identically on every
active compartment, and `ResilienceCore.derivation_ledger(model)` records every pullback cone
and parameter provenance event.

Requires `using CategoricalPopulationDynamics`.
"""
function chytrid_pullback_model end

"""
    chytrid_pullback_rhs!(du, u, model::ChytridPullbackModel, t; clock = model.clock)

In-place ODE right-hand side driven directly by the typed transitions and pullback weights of
`model.stratification.typed` (plus demographic births). Matches `nested_rhs!` on all active
compartments across all 48 valid [`ChytridBiology`](@ref) configurations and extends
seamlessly to multi-species, spatial, and seasonal pullback models.

Requires `using CategoricalPopulationDynamics`.
"""
function chytrid_pullback_rhs! end

"""
    chytrid_pullback_invasion_growth_rate(model::ChytridPullbackModel; h = 1e-6) -> Float64
    chytrid_pullback_invasion_growth_rate(p::SchmidtParameters, bio::ChytridBiology;
                                          kwargs...) -> Float64

Initial pathogen invasion growth rate (yr⁻¹) at the untreated disease-free state of `model`,
computed by finite differences of [`chytrid_pullback_rhs!`](@ref) over the active infected
compartments (including `:env` pools). Matches [`invasion_growth_rate`](@ref) across all 48
valid [`ChytridBiology`](@ref) configurations.

Requires `using CategoricalPopulationDynamics`.
"""
function chytrid_pullback_invasion_growth_rate end

# ---------------------------------------------------------------------------------------------
# Provenance ledger (ResilienceCore hard dep — works without Catlab)

function _chytrid_active_switches(bio::ChytridBiology)
    sw = Symbol[]
    bio.latent && push!(sw, :latent)
    bio.environment && push!(sw, :environment)
    bio.load && push!(sw, :load)
    bio.recovery && push!(sw, :recovery)
    bio.larvae && push!(sw, :larvae)
    bio.larval_infection && push!(sw, :larval_infection)
    return sw
end

function _schmidt_parameter_events(p::SchmidtParameters)
    evs = ResilienceCore.DerivationEvent[]
    ref = SchmidtParameters(:schmidt2017)
    if p == ref
        append!(evs, ResilienceCore.derivation_events(parameter_records(:schmidt2017)))
    else
        witness = Dict{Symbol,Any}(
            :b => float(p.b), :d => float(p.d), :d_I => float(p.d_I),
            :e => float(p.e), :β => float(p.β), :K => float(p.K),
            :D => float(p.D), :μ => float(p.μ),
        )
        push!(evs, ResilienceCore.DerivationEvent(:parameterize, :schmidt_parameters;
            inputs = Symbol[:schmidt2017],
            witness = witness,
            verification = :checked_runtime,
            note = "SchmidtParameters (b=$(p.b), d=$(p.d), d_I=$(p.d_I), e=$(p.e), β=$(p.β), K=$(p.K))"))
    end
    return evs
end

function _treatment_event(tr::MicrobiomeTreatment, retention::Float64;
                          target::Symbol = :microbiome_treatment,
                          extra_witness::Dict{Symbol,Any} = Dict{Symbol,Any}())
    witness = Dict{Symbol,Any}(
        :efficacy => tr.efficacy,
        :tolerance => tr.tolerance,
        :shedding_reduction => tr.shedding_reduction,
        :half_life => tr.half_life,
        :direct => tr.direct,
        :abundance_half_life => tr.abundance_half_life,
        :protective_fold => tr.protective_fold,
        :retention => retention,
    )
    merge!(witness, extra_witness)
    return ResilienceCore.DerivationEvent(:intervene, target;
        inputs = Symbol[:treatment],
        witness = witness,
        verification = :checked_runtime,
        note = "MicrobiomeTreatment (efficacy=$(tr.efficacy), tolerance=$(tr.tolerance), shedding_reduction=$(tr.shedding_reduction), retention=$(retention))")
end

function ResilienceCore.derivation_events(bio::ChytridBiology; name::Symbol = :chytrid_biology)
    switches = _chytrid_active_switches(bio)
    spec = chytrid_stratification_spec(bio)
    witness = Dict{Symbol,Any}(
        :switches => switches,
        :disease_classes => spec.disease_classes,
        :has_environment => spec.has_environment,
        :stages => spec.stages,
        :treatments => spec.treatments,
        :active_processes => spec.active_processes,
        :environmental_fraction => bio.environmental_fraction,
        :pool_half_life => bio.pool_half_life,
        :light_shedding => bio.light_shedding,
        :progression => bio.progression,
        :recovery_rate => bio.recovery_rate,
        :larval_period => bio.larval_period,
        :larval_death => bio.larval_death,
        :adult_to_larva => bio.adult_to_larva,
        :carry_over => bio.carry_over,
        :fadeout_density => bio.fadeout_density,
    )
    sw_desc = isempty(switches) ? "none (minimal S-I)" : join(string.(switches), ", ")
    ev = ResilienceCore.DerivationEvent(:specify, name;
        inputs = switches,
        witness = witness,
        verification = :checked_runtime,
        note = "ChytridBiology switches=[$(sw_desc)]; $(length(spec.disease_classes)) disease class(es), $(length(spec.stages)) stage(s), env=$(spec.has_environment)")
    return ResilienceCore.DerivationEvent[ev]
end

function ResilienceCore.derivation_ledger(bio::ChytridBiology;
                                          model_name::Symbol = :chytrid_biology)
    spec = chytrid_stratification_spec(bio)
    switches = _chytrid_active_switches(bio)
    meta = Dict{Symbol,Any}(
        :type => :ChytridBiology,
        :switches => switches,
        :disease_classes => spec.disease_classes,
        :stages => spec.stages,
        :has_environment => spec.has_environment,
        :active_processes => spec.active_processes,
    )
    return ResilienceCore.ModelLedger(model_name,
        ResilienceCore.derivation_events(bio; name = model_name), meta)
end

function ResilienceCore.derivation_events(prob::NestedChytridProblem;
                                          name::Symbol = :nested_chytrid_problem)
    evs = _schmidt_parameter_events(prob.p)
    append!(evs, ResilienceCore.derivation_events(prob.biology))
    extra = Dict{Symbol,Any}(
        :treat => prob.treat,
        :coverage => prob.coverage,
        :treat_times => copy(prob.treat_times),
        :t_intro => prob.t_intro,
        :I0 => prob.I0,
        :tspan => prob.tspan,
    )
    push!(evs, _treatment_event(prob.treatment, prob.retention;
        target = name, extra_witness = extra))
    return evs
end

function ResilienceCore.derivation_ledger(prob::NestedChytridProblem;
                                          model_name::Symbol = :nested_chytrid_problem)
    spec = chytrid_stratification_spec(prob.biology)
    meta = Dict{Symbol,Any}(
        :type => :NestedChytridProblem,
        :switches => _chytrid_active_switches(prob.biology),
        :disease_classes => spec.disease_classes,
        :stages => spec.stages,
        :has_environment => spec.has_environment,
        :active_processes => spec.active_processes,
        :treat => prob.treat,
        :coverage => prob.coverage,
        :retention => prob.retention,
    )
    return ResilienceCore.ModelLedger(model_name,
        ResilienceCore.derivation_events(prob; name = model_name), meta)
end

# ---------------------------------------------------------------------------------------------
# Bridge 3: Surrogate & model-coarsening fidelity bounds (`ResilienceCore.CoarseningBound`)

# Piecewise-linear interpolation of a trajectory (ts, ys) at time t.
function _interp_series(ts::AbstractVector{Float64}, ys::AbstractVector{Float64}, t::Float64)
    n = length(ts)
    t <= ts[1] && return ys[1]
    t >= ts[n] && return ys[n]
    idx = searchsortedlast(ts, t)
    idx >= n && return ys[n]
    t0, t1 = ts[idx], ts[idx + 1]
    t1 == t0 && return ys[idx]
    w = (t - t0) / (t1 - t0)
    return (1.0 - w) * ys[idx] + w * ys[idx + 1]
end

# Three-class normalised adult outcome distribution [uninfected, infected, lost] relative to K.
function _nested_state_dist(adults::Float64, infected::Float64, K::Float64)
    a = max(adults, 0.0)
    inf = clamp(infected, 0.0, a)
    uninf = max(a - inf, 0.0)
    denom = max(K, a)
    denom > 0 || return (0.0, 0.0, 1.0)
    lost = max(denom - a, 0.0)
    return (uninf / denom, inf / denom, lost / denom)
end

"""
    model_coarsening_bound(fine_prob::NestedChytridProblem, coarse_prob::NestedChytridProblem;
                           metric = :tv, fine_model = :nested_fine, coarse_model = :nested_coarse,
                           dt = 0.05, kwargs...) -> ResilienceCore.CoarseningBound
    model_coarsening_bound(p::SchmidtParameters, fine_bio::ChytridBiology,
                           coarse_bio::ChytridBiology; kwargs...) -> ResilienceCore.CoarseningBound

Compute a `ResilienceCore.CoarseningBound` quantifying the worst-case discrepancy
between a detailed biological model `fine_prob` (for example with `latent = true, load = true,
environment = true`) and a reduced surrogate `coarse_prob` (for example the minimal S–I
`ChytridBiology()`).

Supported metrics:

- `:tv` (default): worst-case total-variation distance over the common trajectory grid between
  the two models' normalised three-class adult state distributions
  `(uninfected / K, infected / K, lost / K)` in `[0, 1]`, directly consumable by
  `CategoricalDecisionAnalysis.with_error` and `fidelity_bound`.
- `:l1`: worst-case ℓ¹ distance (`2 × TV`) over the same trajectory distributions in `[0, 2]`.
- `:spectral`: absolute difference `|λ_fine − λ_coarse|` between the two models' disease-free
  [`invasion_growth_rate`](@ref)s.

The returned `CoarseningBound` records both models' active biology switches and summary
diagnostics in `witness`, and composes associatively via `ResilienceCore.compose_bounds`.
"""
function model_coarsening_bound(fine_prob::NestedChytridProblem,
                                coarse_prob::NestedChytridProblem;
                                metric::Symbol = :tv,
                                fine_model::Symbol = :nested_fine,
                                coarse_model::Symbol = :nested_coarse,
                                dt::Real = 0.05,
                                kwargs...)
    metric in (:tv, :l1, :spectral) ||
        throw(ArgumentError("metric must be :tv, :l1, or :spectral; got :$metric"))
    fine_sw = _chytrid_active_switches(fine_prob.biology)
    coarse_sw = _chytrid_active_switches(coarse_prob.biology)

    if metric === :spectral
        λ_fine = invasion_growth_rate(fine_prob.p, fine_prob.biology)
        λ_coarse = invasion_growth_rate(coarse_prob.p, coarse_prob.biology)
        err = abs(λ_fine - λ_coarse)
        witness = Dict{Symbol,Any}(
            :fine_invasion_rate => λ_fine,
            :coarse_invasion_rate => λ_coarse,
            :fine_switches => fine_sw,
            :coarse_switches => coarse_sw,
        )
        note = "nested chytrid spectral invasion-rate coarsening bound " *
               "(λ_fine=$(round(λ_fine; sigdigits = 4)), λ_coarse=$(round(λ_coarse; sigdigits = 4)))"
        return ResilienceCore.coarsening_bound(fine_model, coarse_model, err;
                                               metric = :spectral, method = :surrogate,
                                               witness = witness, note = note)
    end

    fine_prob.tspan == coarse_prob.tspan ||
        throw(ArgumentError("fine_prob.tspan ($(fine_prob.tspan)) != coarse_prob.tspan ($(coarse_prob.tspan))"))

    sol_f = solve(fine_prob; dt = dt, kwargs...)
    sol_c = solve(coarse_prob; dt = dt, kwargs...)

    Kf = float(fine_prob.p.K)
    Kc = float(coarse_prob.p.K)

    same_grid = length(sol_f.t) == length(sol_c.t) && sol_f.t == sol_c.t
    grid = same_grid ? sol_f.t : sort!(unique(vcat(sol_f.t, sol_c.t)))

    max_l1 = 0.0
    final_l1 = 0.0
    max_adult_diff = 0.0
    for (idx, t) in enumerate(grid)
        af = same_grid ? sol_f.adults[idx] : _interp_series(sol_f.t, sol_f.adults, t)
        inf_f = same_grid ? sol_f.infected[idx] : _interp_series(sol_f.t, sol_f.infected, t)
        ac = same_grid ? sol_c.adults[idx] : _interp_series(sol_c.t, sol_c.adults, t)
        inf_c = same_grid ? sol_c.infected[idx] : _interp_series(sol_c.t, sol_c.infected, t)
        pf = _nested_state_dist(af, inf_f, Kf)
        pc = _nested_state_dist(ac, inf_c, Kc)
        l1 = abs(pf[1] - pc[1]) + abs(pf[2] - pc[2]) + abs(pf[3] - pc[3])
        if l1 > max_l1
            max_l1 = l1
        end
        if idx == length(grid)
            final_l1 = l1
        end
        ad = abs(af / Kf - ac / Kc)
        ad > max_adult_diff && (max_adult_diff = ad)
    end

    err = metric === :tv ? 0.5 * max_l1 : max_l1
    witness = Dict{Symbol,Any}(
        :max_tv => 0.5 * max_l1,
        :max_l1 => max_l1,
        :final_tv => 0.5 * final_l1,
        :max_adult_fraction_diff => max_adult_diff,
        :n_timepoints => length(grid),
        :tspan => fine_prob.tspan,
        :fine_switches => fine_sw,
        :coarse_switches => coarse_sw,
    )
    note = "nested chytrid trajectory coarsening bound over t=$(fine_prob.tspan) " *
           "(fine=$(fine_sw), coarse=$(coarse_sw), metric=:$metric)"
    return ResilienceCore.coarsening_bound(fine_model, coarse_model, err;
                                           metric = metric, method = :surrogate,
                                           witness = witness, note = note)
end

function model_coarsening_bound(p::SchmidtParameters,
                                fine_bio::ChytridBiology,
                                coarse_bio::ChytridBiology;
                                treatment::MicrobiomeTreatment = MicrobiomeTreatment(),
                                tspan = (0.0, 10.0),
                                kwargs...)
    fine_prob = NestedChytridProblem(p, fine_bio, treatment; tspan = tspan)
    coarse_prob = NestedChytridProblem(p, coarse_bio, treatment; tspan = tspan)
    return model_coarsening_bound(fine_prob, coarse_prob; kwargs...)
end
