module ChytridiomycosisCategoricalPopulationDynamicsExt

using Chytridiomycosis: Chytridiomycosis, ChytridBiology, ChytridPullbackModel,
    ChytridStateCoord, MicrobiomeTreatment, NestedChytridProblem,
    NestedStratificationSpec, SchmidtParameters, SeasonalTemperature,
    ThermalPerformanceCurve, chytrid_disease_factor,
    chytrid_patch_factor, chytrid_pullback_invasion_growth_rate,
    chytrid_pullback_model, chytrid_pullback_rhs!,
    chytrid_season_factor, chytrid_species_factor,
    chytrid_stage_factor, chytrid_stratification_spec,
    chytrid_treatment_factor, chytrid_type_net, protection,
    reversion_rate
using CategoricalPopulationDynamics: CategoricalPopulationDynamics, LabelledProjectionNet,
    StratificationResult, TypedProjectionNet, n_states,
    n_transitions, pullback_stratify, season_cycle, sname,
    sources, stratum_network, targets, tname,
    typed_projection_net
using LinearAlgebra: Diagonal, I, eigvals
using ResilienceCore: ResilienceCore

const CPD = CategoricalPopulationDynamics

# ---------------------------------------------------------------------------------------------
# Shared helper: build a Float64-weighted TypedProjectionNet from state and transition lists

function _build_typed_factor(
        state_specs::AbstractVector{Pair{Symbol, Symbol}},
        trans_specs::AbstractVector{Tuple{Symbol, Symbol, Symbol, Float64}},
        type_net::LabelledProjectionNet
    )
    state_names = Symbol[first(s) for s in state_specs]
    state_types = Symbol[last(s) for s in state_specs]

    trans_pairs = Pair{Symbol, Pair{Symbol, Symbol}}[]
    weights = Float64[]
    pnames = Symbol[]
    ttypes = Symbol[]

    for (tn, sf, st, w) in trans_specs
        iszero(w) && continue
        push!(trans_pairs, tn => (sf => st))
        push!(weights, Float64(w))
        push!(pnames, tn)
        push!(ttypes, tn)
    end

    pn = LabelledProjectionNet(state_names, trans_pairs...)
    return typed_projection_net(
        pn, type_net;
        state_types = state_types,
        transition_types = ttypes,
        weights = weights,
        process_names = pnames
    )
end

function _to_float64_typed(tpn::TypedProjectionNet{Float64})
    return tpn
end

function _to_float64_typed(tpn::TypedProjectionNet)
    return TypedProjectionNet{Float64}(
        tpn.net, tpn.type_net, tpn.type_map, Float64.(tpn.weights), copy(tpn.process_names)
    )
end

# ---------------------------------------------------------------------------------------------
# Shared 2-type base net: [:host, :env] (or [:host] without environment)

function Chytridiomycosis.chytrid_type_net(; environment::Bool = true, dispersal::Bool = false)
    states = environment ? Symbol[:host, :env] : Symbol[:host]
    transitions = Pair{Symbol, Pair{Symbol, Symbol}}[
        :adult_infection => (:host => :host),
        :larval_infection => (:host => :host),
        :latency => (:host => :host),
        :load_progression => (:host => :host),
        :recovery => (:host => :host),
        :metamorphosis_clear => (:host => :host),
        :metamorphosis_carry => (:host => :host),
        :microbiome_spread => (:host => :host),
        :microbiome_loss => (:host => :host),
        :disease_mortality => (:host => :host),
        :adult_mortality => (:host => :host),
        :larval_mortality => (:host => :host),
    ]
    if environment
        push!(transitions, :shedding => (:host => :env))
        push!(transitions, :pool_decay => (:env => :env))
    end
    if dispersal
        push!(transitions, :dispersal => (:host => :host))
        environment && push!(transitions, :env_flow => (:env => :env))
    end
    return LabelledProjectionNet(states, transitions...)
end

# ---------------------------------------------------------------------------------------------
# Factor 1: Disease biology (active host disease classes + optional shared :Z pool)

function Chytridiomycosis.chytrid_disease_factor(
        bio::ChytridBiology,
        type_net::LabelledProjectionNet = chytrid_type_net(; environment = bio.environment)
    )
    has_env_type = :env in sname(type_net)
    if bio.environment && !has_env_type
        throw(
            ArgumentError(
                "bio.environment = true requires :env state type in type_net (got $(sname(type_net)))"
            )
        )
    end

    classes = Symbol[:S]
    bio.latent && push!(classes, :L)
    bio.load && push!(classes, :I_light)
    push!(classes, :I_heavy)
    entry = bio.latent ? :L : (bio.load ? :I_light : :I_heavy)

    state_specs = Pair{Symbol, Symbol}[c => :host for c in classes]
    bio.environment && push!(state_specs, :Z => :env)

    tnames_set = Set(tname(type_net))
    trans_specs = Tuple{Symbol, Symbol, Symbol, Float64}[]

    # Adult and larval infection separate cleanly via distinct transition types
    push!(trans_specs, (:adult_infection, :S, entry, 1.0))
    bio.larval_infection && push!(trans_specs, (:larval_infection, :S, :I_heavy, 1.0))

    # Within-host progression and clearance
    bio.latent && push!(trans_specs, (:latency, :L, bio.load ? :I_light : :I_heavy, 1.0))
    bio.load && push!(trans_specs, (:load_progression, :I_light, :I_heavy, 1.0))
    bio.recovery && push!(trans_specs, (:recovery, bio.load ? :I_light : :I_heavy, :S, 1.0))

    # Metamorphosis clearing vs carry-over (gated by Stage factor in the pullback)
    push!(trans_specs, (:metamorphosis_clear, :S, :S, 1.0))
    bio.carry_over < 1.0 && push!(trans_specs, (:metamorphosis_clear, :I_heavy, :S, 1.0 - bio.carry_over))
    bio.carry_over > 0.0 && push!(trans_specs, (:metamorphosis_carry, :I_heavy, entry, bio.carry_over))

    # Microbiome & background adult mortality preserve disease class
    for c in classes
        push!(trans_specs, (:microbiome_spread, c, c, 1.0))
        push!(trans_specs, (:microbiome_loss, c, c, 1.0))
        push!(trans_specs, (:adult_mortality, c, c, 1.0))
    end

    # Larval mortality applies strictly to the two larval classes (:S and :I_heavy)
    push!(trans_specs, (:larval_mortality, :S, :S, 1.0))
    push!(trans_specs, (:larval_mortality, :I_heavy, :I_heavy, 1.0))

    # Disease mortality acts strictly on heavy infections
    push!(trans_specs, (:disease_mortality, :I_heavy, :I_heavy, 1.0))

    # Environmental zoospore pool transitions
    if bio.environment
        push!(trans_specs, (:shedding, :I_heavy, :Z, 1.0))
        if bio.load && bio.light_shedding > 0.0
            push!(trans_specs, (:shedding, :I_light, :Z, bio.light_shedding))
        end
        push!(trans_specs, (:pool_decay, :Z, :Z, 1.0))
        :env_flow in tnames_set && push!(trans_specs, (:env_flow, :Z, :Z, 1.0))
    end

    # Spatial dispersal preserves disease class
    if :dispersal in tnames_set
        for c in classes
            push!(trans_specs, (:dispersal, c, c, 1.0))
        end
    end

    return _build_typed_factor(state_specs, trans_specs, type_net)
end

# ---------------------------------------------------------------------------------------------
# Factor 2: Host life stages ([:adult] or [:larva, :adult] + shared :pool if :env present)

function Chytridiomycosis.chytrid_stage_factor(
        bio::ChytridBiology,
        type_net::LabelledProjectionNet = chytrid_type_net(; environment = bio.environment);
        dispersing_stages = nothing
    )
    has_env_type = :env in sname(type_net)
    stages = bio.larvae ? Symbol[:larva, :adult] : Symbol[:adult]

    state_specs = Pair{Symbol, Symbol}[s => :host for s in stages]
    has_env_type && push!(state_specs, :pool => :env)

    tnames_set = Set(tname(type_net))
    trans_specs = Tuple{Symbol, Symbol, Symbol, Float64}[]

    # Strictly adult transitions (larvae never experience latency, load progression, recovery, or disease death)
    for tn in (
            :adult_infection, :latency, :load_progression, :recovery,
            :disease_mortality, :adult_mortality,
        )
        tn in tnames_set && push!(trans_specs, (tn, :adult, :adult, 1.0))
    end

    # Strictly larval / metamorphic transitions (only active when bio.larvae = true)
    if bio.larvae
        bio.larval_infection && (:larval_infection in tnames_set) &&
            push!(trans_specs, (:larval_infection, :larva, :larva, 1.0))
        :metamorphosis_clear in tnames_set &&
            push!(trans_specs, (:metamorphosis_clear, :larva, :adult, 1.0))
        :metamorphosis_carry in tnames_set &&
            push!(trans_specs, (:metamorphosis_carry, :larva, :adult, 1.0))
        :larval_mortality in tnames_set &&
            push!(trans_specs, (:larval_mortality, :larva, :larva, 1.0))
    end

    # Within-stage microbiome spread and loss
    for s in stages
        :microbiome_spread in tnames_set && push!(trans_specs, (:microbiome_spread, s, s, 1.0))
        :microbiome_loss in tnames_set && push!(trans_specs, (:microbiome_loss, s, s, 1.0))
    end

    # Environmental shedding (strictly from adults) and pool persistence/flow
    if has_env_type
        :shedding in tnames_set && push!(trans_specs, (:shedding, :adult, :pool, 1.0))
        :pool_decay in tnames_set && push!(trans_specs, (:pool_decay, :pool, :pool, 1.0))
        :env_flow in tnames_set && push!(trans_specs, (:env_flow, :pool, :pool, 1.0))
    end

    # Spatial dispersal across patches
    if :dispersal in tnames_set
        disp = dispersing_stages === nothing ? stages : collect(Symbol, dispersing_stages)
        for s in disp
            s in stages || throw(
                ArgumentError(
                    "Unknown dispersing stage :$s (active stages: $stages)"
                )
            )
            push!(trans_specs, (:dispersal, s, s, 1.0))
        end
    end

    return _build_typed_factor(state_specs, trans_specs, type_net)
end

# ---------------------------------------------------------------------------------------------
# Factor 3: Microbiome treatment ([:untreated, :treated] + shared :pool if :env present)

function Chytridiomycosis.chytrid_treatment_factor(
        tr::MicrobiomeTreatment = MicrobiomeTreatment(),
        type_net::LabelledProjectionNet = chytrid_type_net();
        retention::Real = 0.0
    )
    0 <= retention <= 1 || throw(ArgumentError("retention must be in [0, 1], got $retention"))
    ret = Float64(retention)
    has_env_type = :env in sname(type_net)
    tnames_set = Set(tname(type_net))

    state_specs = Pair{Symbol, Symbol}[:untreated => :host, :treated => :host]
    has_env_type && push!(state_specs, :pool => :env)

    trans_specs = Tuple{Symbol, Symbol, Symbol, Float64}[]

    # Treatment-preserving host transitions
    for tn in (
            :adult_infection, :larval_infection, :latency, :load_progression, :recovery,
            :disease_mortality, :adult_mortality, :larval_mortality, :dispersal,
        )
        tn in tnames_set || continue
        push!(trans_specs, (tn, :untreated, :untreated, 1.0))
        push!(trans_specs, (tn, :treated, :treated, 1.0))
    end

    # Metamorphic retention of the microbiome label
    for tn in (:metamorphosis_clear, :metamorphosis_carry)
        tn in tnames_set || continue
        push!(trans_specs, (tn, :untreated, :untreated, 1.0))
        ret > 0.0 && push!(trans_specs, (tn, :treated, :treated, ret))
        ret < 1.0 && push!(trans_specs, (tn, :treated, :untreated, 1.0 - ret))
    end

    # Microbiome transmission and reversion
    :microbiome_spread in tnames_set &&
        push!(trans_specs, (:microbiome_spread, :untreated, :treated, 1.0))
    :microbiome_loss in tnames_set &&
        push!(trans_specs, (:microbiome_loss, :treated, :untreated, 1.0))

    # Shared environmental pool
    if has_env_type
        if :shedding in tnames_set
            push!(trans_specs, (:shedding, :untreated, :pool, 1.0))
            push!(trans_specs, (:shedding, :treated, :pool, 1.0))
        end
        :pool_decay in tnames_set && push!(trans_specs, (:pool_decay, :pool, :pool, 1.0))
        :env_flow in tnames_set && push!(trans_specs, (:env_flow, :pool, :pool, 1.0))
    end

    return _build_typed_factor(state_specs, trans_specs, type_net)
end

# ---------------------------------------------------------------------------------------------
# Composable Factor 4: Multi-species (replicates :host, shares a single :pool of type :env)

function _resolve_species_weights(spec, species_vec::Vector{Symbol}, label::AbstractString)
    n = length(species_vec)
    if spec === nothing
        return ones(Float64, n)
    elseif spec isa AbstractVector{<:Real}
        length(spec) == n || throw(
            DimensionMismatch(
                "$label length ($(length(spec))) must match number of species ($n)"
            )
        )
        vals = Float64.(spec)
        all(>=(0.0), vals) || throw(ArgumentError("$label weights must be nonnegative"))
        return vals
    elseif spec isa AbstractDict
        sp_set = Set(species_vec)
        for k in keys(spec)
            Symbol(k) in sp_set || throw(
                ArgumentError(
                    "Unknown species :$k in $label (available: $species_vec)"
                )
            )
        end
        vals = Float64[Float64(get(spec, sp, 1.0)) for sp in species_vec]
        all(>=(0.0), vals) || throw(ArgumentError("$label weights must be nonnegative"))
        return vals
    elseif spec isa NamedTuple
        sp_set = Set(species_vec)
        for k in keys(spec)
            k in sp_set || throw(
                ArgumentError(
                    "Unknown species :$k in $label (available: $species_vec)"
                )
            )
        end
        vals = Float64[Float64(haskey(spec, sp) ? getfield(spec, sp) : 1.0) for sp in species_vec]
        all(>=(0.0), vals) || throw(ArgumentError("$label weights must be nonnegative"))
        return vals
    else
        throw(ArgumentError("Unsupported $label specification of type $(typeof(spec))"))
    end
end

function Chytridiomycosis.chytrid_species_factor(
        species_names::AbstractVector{Symbol},
        type_net::LabelledProjectionNet = chytrid_type_net();
        susceptibility = nothing,
        shedding = nothing
    )
    isempty(species_names) && throw(ArgumentError("at least one species is required"))
    allunique(species_names) || throw(ArgumentError("species names must be distinct, got $species_names"))

    species_vec = collect(Symbol, species_names)
    has_env_type = :env in sname(type_net)
    has_env_type && (:pool in species_vec) &&
        throw(ArgumentError("species name :pool collides with the shared environmental pool"))

    strata = copy(species_vec)
    st_types = fill(:host, length(species_vec))
    if has_env_type
        push!(strata, :pool)
        push!(st_types, :env)
    end

    tnames_set = Set(tname(type_net))
    coupling = Dict{Symbol, Any}()

    if susceptibility !== nothing
        s_vec = _resolve_species_weights(susceptibility, species_vec, "susceptibility")
        S_mat = Matrix{Float64}(Diagonal(s_vec))
        :adult_infection in tnames_set && (coupling[:adult_infection] = S_mat)
        :larval_infection in tnames_set && (coupling[:larval_infection] = S_mat)
    end

    if shedding !== nothing && has_env_type && (:shedding in tnames_set)
        sh_vec = _resolve_species_weights(shedding, species_vec, "shedding")
        coupling[:shedding] = sh_vec
    end

    return _to_float64_typed(
        stratum_network(
            strata, type_net;
            coupling = coupling, state_types = st_types
        )
    )
end

# ---------------------------------------------------------------------------------------------
# Composable Factor 5: Cyclic seasonal factor (compatible with ThermalPerformanceCurve)

function _resolve_season_temperatures(temperatures, seasons_vec::Vector{Symbol})
    n = length(seasons_vec)
    if temperatures isa AbstractVector{<:Real}
        length(temperatures) == n || throw(
            DimensionMismatch(
                "temperatures length ($(length(temperatures))) must match number of seasons ($n)"
            )
        )
        return Float64.(temperatures)
    elseif temperatures isa AbstractDict
        return Float64[Float64(temperatures[s]) for s in seasons_vec]
    elseif temperatures isa SeasonalTemperature
        return Float64[Float64(temperatures(((i - 0.5) / n) * temperatures.period)) for i in 1:n]
    else
        throw(
            ArgumentError(
                "temperatures must be a Vector{<:Real}, Dict{Symbol,<:Real}, or SeasonalTemperature; " *
                    "got $(typeof(temperatures))"
            )
        )
    end
end

function Chytridiomycosis.chytrid_season_factor(
        seasons::AbstractVector{Symbol},
        type_net::LabelledProjectionNet = chytrid_type_net();
        thermal_multipliers = nothing,
        temperatures = nothing,
        active::AbstractDict = Dict{Symbol, Any}(),
        modulated_transitions = nothing,
        normalize::Bool = true
    )
    isempty(seasons) && throw(ArgumentError("at least one season is required"))
    allunique(seasons) || throw(ArgumentError("season names must be distinct, got $seasons"))

    seasons_vec = collect(Symbol, seasons)
    has_env_type = :env in sname(type_net)
    has_env_type && (:pool in seasons_vec) &&
        throw(ArgumentError("season name :pool collides with the shared environmental pool"))
    extra_states = has_env_type ? Pair{Symbol, Symbol}[:pool => :env] : Pair{Symbol, Symbol}[]

    tnames_set = Set(tname(type_net))
    mod_ts = if modulated_transitions === nothing
        Symbol[
            t for t in (
                    :adult_infection, :larval_infection, :latency,
                    :load_progression, :shedding,
                ) if t in tnames_set
        ]
    else
        Symbol[Symbol(t) for t in modulated_transitions]
    end

    weights_dict = Dict{Symbol, Any}()
    if thermal_multipliers === nothing
        # default unit weights
    elseif thermal_multipliers isa ThermalPerformanceCurve
        temperatures === nothing && throw(
            ArgumentError(
                "pass `temperatures` (per-season °C vector, Dict, or SeasonalTemperature) " *
                    "when `thermal_multipliers` is a ThermalPerformanceCurve"
            )
        )
        temps = _resolve_season_temperatures(temperatures, seasons_vec)
        raw = Float64[Float64(thermal_multipliers(T)) for T in temps]
        peak = maximum(raw)
        mults = (normalize && peak > 0.0) ? (raw ./ peak) : raw
        for tn in mod_ts
            weights_dict[tn] = mults
        end
    elseif thermal_multipliers isa AbstractVector{<:Real}
        length(thermal_multipliers) == length(seasons_vec) || throw(
            DimensionMismatch(
                "thermal_multipliers length ($(length(thermal_multipliers))) must match " *
                    "number of seasons ($(length(seasons_vec)))"
            )
        )
        mults = Float64.(thermal_multipliers)
        all(>=(0.0), mults) || throw(ArgumentError("thermal_multipliers must be nonnegative"))
        for tn in mod_ts
            weights_dict[tn] = mults
        end
    elseif thermal_multipliers isa AbstractDict
        ks = collect(keys(thermal_multipliers))
        season_set = Set(seasons_vec)
        if !isempty(ks) && all(k -> Symbol(k) in tnames_set, ks)
            for (k, v) in thermal_multipliers
                weights_dict[Symbol(k)] = v
            end
        elseif !isempty(ks) && all(k -> Symbol(k) in season_set, ks)
            mults = Float64[Float64(get(thermal_multipliers, s, 1.0)) for s in seasons_vec]
            all(>=(0.0), mults) || throw(ArgumentError("thermal_multipliers must be nonnegative"))
            for tn in mod_ts
                weights_dict[tn] = mults
            end
        elseif !isempty(ks)
            throw(
                ArgumentError(
                    "thermal_multipliers Dict keys must be transition types in $(tname(type_net)) " *
                        "or season names in $seasons_vec; got $ks"
                )
            )
        end
    else
        throw(
            ArgumentError(
                "Unsupported thermal_multipliers of type $(typeof(thermal_multipliers))"
            )
        )
    end

    return _to_float64_typed(
        season_cycle(
            seasons_vec, type_net;
            active = active,
            weights = weights_dict,
            state_type = :host,
            extra_states = extra_states
        )
    )
end

# ---------------------------------------------------------------------------------------------
# Composable Factor 6: Spatial patch factor (replicates BOTH :host and :env per patch)

function Chytridiomycosis.chytrid_patch_factor(
        patches::AbstractVector{Symbol},
        type_net::LabelledProjectionNet = chytrid_type_net(; environment = true, dispersal = true);
        host_dispersal = nothing,
        env_flow = nothing
    )
    isempty(patches) && throw(ArgumentError("at least one patch is required"))
    allunique(patches) || throw(ArgumentError("patch names must be distinct, got $patches"))

    patches_vec = collect(Symbol, patches)
    n = length(patches_vec)
    has_env_type = :env in sname(type_net)
    tnames_set = Set(tname(type_net))

    strata = copy(patches_vec)
    st_types = fill(:host, n)
    if has_env_type
        env_names = Symbol[Symbol(p, :_pool) for p in patches_vec]
        patch_set = Set(patches_vec)
        for en in env_names
            en in patch_set && throw(
                ArgumentError(
                    "patch environmental pool name :$en collides with a patch name"
                )
            )
        end
        append!(strata, env_names)
        append!(st_types, fill(:env, n))
    end

    coupling = Dict{Symbol, Any}()

    # Hosts in patch i shed strictly into patch i's environmental pool
    if has_env_type && (:shedding in tnames_set)
        coupling[:shedding] = Matrix{Float64}(I, n, n)
    end

    # Host dispersal matrix (default: zero inter-patch movement)
    if :dispersal in tnames_set
        coupling[:dispersal] = host_dispersal === nothing ? zeros(Float64, n, n) : host_dispersal
    elseif host_dispersal !== nothing
        throw(
            ArgumentError(
                "host_dispersal provided, but type_net has no :dispersal transition " *
                    "(build with chytrid_type_net(; dispersal = true))"
            )
        )
    end

    # Hydrological zoospore transport matrix (default: zero inter-patch flow)
    if has_env_type && (:env_flow in tnames_set)
        coupling[:env_flow] = env_flow === nothing ? zeros(Float64, n, n) : env_flow
    elseif env_flow !== nothing
        throw(
            ArgumentError(
                "env_flow provided, but type_net has no :env_flow transition " *
                    "(build with chytrid_type_net(; environment = true, dispersal = true))"
            )
        )
    end

    return _to_float64_typed(
        stratum_network(
            strata, type_net;
            coupling = coupling, state_types = st_types
        )
    )
end

# ---------------------------------------------------------------------------------------------
# Composed Pullback Model: iterated Catlab pullbacks + coordinate recovery from projection legs

function Chytridiomycosis.chytrid_pullback_model(
        p::SchmidtParameters,
        bio::ChytridBiology,
        tr::MicrobiomeTreatment = MicrobiomeTreatment();
        retention::Real = 0.0,
        clock::Base.RefValue{Float64} = Ref(0.0),
        species::AbstractVector{Symbol} = Symbol[:host],
        seasons::AbstractVector{Symbol} = Symbol[],
        patches::AbstractVector{Symbol} = Symbol[],
        susceptibility = nothing,
        shedding = nothing,
        thermal_multipliers = nothing,
        temperatures = nothing,
        season_active::AbstractDict = Dict{Symbol, Any}(),
        host_dispersal = nothing,
        env_flow = nothing,
        dispersing_stages = nothing
    )
    0 <= retention <= 1 || throw(ArgumentError("retention must be in [0, 1], got $retention"))
    tr.environmental == 0 || throw(
        ArgumentError(
            "the nested model has no environmental reservoir of bacteria; set environmental = 0"
        )
    )

    ret = Float64(retention)
    spec = chytrid_stratification_spec(bio; species = species, seasons = seasons, patches = patches)
    dispersal_on = !isempty(spec.patches)
    type_net = chytrid_type_net(; environment = bio.environment, dispersal = dispersal_on)

    # Core 3-factor Catlab pullback: Disease ×_B Stage ×_B Treatment
    f_disease = chytrid_disease_factor(bio, type_net)
    f_stage = chytrid_stage_factor(bio, type_net; dispersing_stages = dispersing_stages)
    f_treat = chytrid_treatment_factor(tr, type_net; retention = ret)

    step1 = pullback_stratify(f_disease, f_stage; name_a = :disease, name_b = :stage)
    step2 = pullback_stratify(step1, f_treat; name_a = :disease_stage, name_b = :treatment)

    factors = Pair{Symbol, TypedProjectionNet{Float64}}[
        :disease => f_disease,
        :stage => f_stage,
        :treatment => f_treat,
    ]
    steps = StratificationResult{Float64}[step1, step2]
    cur = step2
    cur_name = :disease_stage_treatment

    # Optional multi-species pullback
    use_species = (length(spec.species) > 1) || (spec.species != [:host]) ||
        susceptibility !== nothing || shedding !== nothing
    sp_shed_map = Dict{Symbol, Float64}()
    if use_species
        f_sp = chytrid_species_factor(
            spec.species, type_net;
            susceptibility = susceptibility, shedding = shedding
        )
        step_sp = pullback_stratify(cur, f_sp; name_a = cur_name, name_b = :species)
        push!(factors, :species => f_sp)
        push!(steps, step_sp)
        cur = step_sp
        cur_name = Symbol(cur_name, :_species)
        sh_vec = _resolve_species_weights(shedding, spec.species, "shedding")
        for (sp, w) in zip(spec.species, sh_vec)
            sp_shed_map[sp] = w
        end
    else
        sp_shed_map[only(spec.species)] = 1.0
    end

    # Optional spatial patch pullback
    if !isempty(spec.patches)
        f_patch = chytrid_patch_factor(
            spec.patches, type_net;
            host_dispersal = host_dispersal, env_flow = env_flow
        )
        step_patch = pullback_stratify(cur, f_patch; name_a = cur_name, name_b = :patch)
        push!(factors, :patch => f_patch)
        push!(steps, step_patch)
        cur = step_patch
        cur_name = Symbol(cur_name, :_patch)
    end

    # Optional cyclic seasonal pullback
    if !isempty(spec.seasons)
        f_season = chytrid_season_factor(
            spec.seasons, type_net;
            thermal_multipliers = thermal_multipliers,
            temperatures = temperatures,
            active = season_active
        )
        step_season = pullback_stratify(cur, f_season; name_a = cur_name, name_b = :season)
        push!(factors, :season => f_season)
        push!(steps, step_season)
        cur = step_season
    end

    # Recover exact state coordinates purely via the Catlab pullback projection legs
    net = cur.typed.net
    tmap = cur.typed.type_map
    nS = n_states(net)
    n_steps = length(steps)
    env_to_patch = Dict{Symbol, Symbol}(Symbol(pa, :_pool) => pa for pa in spec.patches)

    state_coords = Vector{ChytridStateCoord}(undef, nS)
    for s in 1:nS
        vals = Dict{Symbol, Symbol}()
        idx = s
        for k in n_steps:-1:1
            st = steps[k]
            fname, fnet = factors[k + 1]
            vals[fname] = sname(fnet.net, st.proj2[:S](idx))
            idx = st.proj1[:S](idx)
        end
        vals[factors[1].first] = sname(factors[1].second.net, idx)

        st_type = sname(type_net, tmap[:S](s))
        sp_val = if st_type === :env
            nothing
        elseif haskey(vals, :species)
            vals[:species]
        else
            only(spec.species)
        end
        pa_val = if haskey(vals, :patch)
            st_type === :env ? env_to_patch[vals[:patch]] : vals[:patch]
        else
            nothing
        end
        se_val = (st_type === :env || !haskey(vals, :season)) ? nothing : vals[:season]

        state_coords[s] = (
            name = sname(net, s),
            state_type = st_type,
            disease = vals[:disease],
            stage = vals[:stage],
            treatment = vals[:treatment],
            species = sp_val,
            patch = pa_val,
            season = se_val,
        )
    end

    # Precompute flat transition arrays directly from the pullback ACSet & typing morphism
    nT = n_transitions(net)
    t_src = Vector{Int}(undef, nT)
    t_tgt = Vector{Int}(undef, nT)
    t_kind = Vector{Symbol}(undef, nT)
    t_weight = Vector{Float64}(undef, nT)
    for t_idx in 1:nT
        t_src[t_idx] = only(sources(net, t_idx))
        t_tgt[t_idx] = only(targets(net, t_idx))
        t_kind[t_idx] = tname(type_net, tmap[:T](t_idx))
        t_weight[t_idx] = Float64(cur.typed.weights[t_idx])
    end

    # Canonical 17-state embedding for the base 48-model family
    nested_indices = if !use_species && isempty(spec.patches) && isempty(spec.seasons)
        idx_vec = Int[
            c.state_type === :env ? Chytridiomycosis.NESTED_Z :
                Chytridiomycosis.nested_index(
                    c.stage === :larva ? 1 : 2,
                    c.treatment === :untreated ? 1 : 2,
                    c.disease === :S ? 1 :
                    c.disease === :L ? 2 :
                    c.disease === :I_light ? 3 : 4
                )
                for c in state_coords
        ]
        allunique(idx_vec) || error("Internal error: duplicate canonical nested indices")
        idx_vec
    else
        nothing
    end

    return ChytridPullbackModel(
        p, bio, tr, ret, clock, spec, type_net, factors, steps, cur,
        state_coords, t_src, t_tgt, t_kind, t_weight, sp_shed_map, nested_indices
    )
end

function Chytridiomycosis.chytrid_pullback_model(prob::NestedChytridProblem; kwargs...)
    return chytrid_pullback_model(
        prob.p, prob.biology, prob.treatment;
        retention = prob.retention, kwargs...
    )
end

# ---------------------------------------------------------------------------------------------
# Pullback-driven ODE right-hand side (iterates directly over the pullback ACSet transitions)

function Chytridiomycosis.chytrid_pullback_rhs!(
        du, u, model::ChytridPullbackModel, t;
        clock = model.clock
    )
    T = eltype(du)
    z = zero(T)
    fill!(du, z)

    p = model.p
    bio = model.biology
    tr = model.treatment
    coords = model.state_coords
    nS = length(coords)
    length(u) == nS || throw(DimensionMismatch("state length $(length(u)) != model state count $nS"))
    length(du) == nS || throw(DimensionMismatch("du length $(length(du)) != model state count $nS"))

    x = Vector{T}(undef, nS)
    @inbounds for i in 1:nS
        ui = u[i]
        x[i] = ui > z ? T(ui) : z
    end

    g = protection(tr, t - clock[])
    eff = g * tr.efficacy
    tol = g * tr.tolerance
    sred = g * tr.shedding_reduction
    ω = reversion_rate(tr)
    φ = bio.environment ? bio.environmental_fraction : 0.0
    μZ = log(2) / bio.pool_half_life
    m = 1.0 / bio.larval_period
    σ = bio.recovery ? bio.recovery_rate : 0.0
    γ_dd = Chytridiomycosis.density_dependence(p)
    birth_stage = bio.larvae ? :larva : :adult
    birth_scale = bio.larvae ? p.b * (m + bio.larval_death) / m : p.b

    GKey = Tuple{Union{Nothing, Symbol}, Union{Nothing, Symbol}, Union{Nothing, Symbol}}
    SKey = Tuple{Symbol, Union{Nothing, Symbol}, Union{Nothing, Symbol}, Union{Nothing, Symbol}}
    CKey = Tuple{Union{Nothing, Symbol}, Union{Nothing, Symbol}}

    NA_group = Dict{GKey, T}()
    stage_total = Dict{SKey, T}()
    stage_treated = Dict{SKey, T}()
    birth_target = Dict{GKey, Int}()
    birth_sum = Dict{GKey, T}()
    pool_by_patch = Dict{Union{Nothing, Symbol}, Int}()
    HA_context = Dict{CKey, T}()

    @inbounds for i in 1:nS
        c = coords[i]
        xi = x[i]
        if c.state_type === :env
            pool_by_patch[c.patch] = i
        else
            gkey = (c.species, c.patch, c.season)
            skey = (c.stage, c.species, c.patch, c.season)
            stage_total[skey] = get(stage_total, skey, z) + xi
            if c.treatment === :treated
                stage_treated[skey] = get(stage_treated, skey, z) + xi
            end
            if c.stage === :adult
                NA_group[gkey] = get(NA_group, gkey, z) + xi
                bf = if c.disease === :S || c.disease === :I_light
                    1.0
                elseif c.treatment === :treated
                    tol
                else
                    0.0
                end
                if bf > 0.0
                    birth_sum[gkey] = get(birth_sum, gkey, z) + bf * xi
                end
            end
            if c.disease === :S && c.stage === birth_stage && c.treatment === :untreated
                birth_target[gkey] = i
            end
            # When environment = false there are no :shedding transitions in type_net;
            # compute direct shedding pressure HA directly from active adult states.
            if !bio.environment && c.stage === :adult
                w_dis = c.disease === :I_heavy ? 1.0 :
                    (c.disease === :I_light && bio.load ? bio.light_shedding : 0.0)
                if w_dis > 0.0
                    w_sp = get(model.species_shedding, c.species, 1.0)
                    w_tr = c.treatment === :treated ? (1.0 - sred) : 1.0
                    ckey = (c.patch, c.season)
                    HA_context[ckey] = get(HA_context, ckey, z) + (w_dis * w_sp * w_tr) * xi
                end
            end
        end
    end

    t_src = model.t_src
    t_tgt = model.t_tgt
    t_kind = model.t_kind
    t_weight = model.t_weight
    nT = length(t_kind)

    # Pass 1: evaluate :shedding transitions from the pullback ACSet (adds to :Z only; does
    # NOT remove host animals!) and populate HA_context for direct transmission.
    if bio.environment
        @inbounds for t_idx in 1:nT
            t_kind[t_idx] === :shedding || continue
            s = t_src[t_idx]
            tgt = t_tgt[t_idx]
            cs = coords[s]
            w_tr = cs.treatment === :treated ? (1.0 - sred) : 1.0
            flux = (t_weight[t_idx] * w_tr) * x[s]
            du[tgt] += flux
            ckey = (cs.patch, cs.season)
            HA_context[ckey] = get(HA_context, ckey, z) + flux
        end
    end

    # Pass 2: evaluate every remaining typed transition in the pullback ACSet
    @inbounds for t_idx in 1:nT
        kind = t_kind[t_idx]
        kind === :shedding && continue
        s = t_src[t_idx]
        tgt = t_tgt[t_idx]
        w = t_weight[t_idx]
        xs = x[s]
        cs = coords[s]

        if kind === :adult_infection
            ckey = (cs.patch, cs.season)
            HA = get(HA_context, ckey, z)
            Z = bio.environment && haskey(pool_by_patch, cs.patch) ? x[pool_by_patch[cs.patch]] : z
            src_press = (1.0 - φ) * HA + (φ * μZ) * Z
            w_tr = cs.treatment === :treated ? (1.0 - eff) : 1.0
            flow = (w * w_tr * p.β) * src_press * xs
            du[s] -= flow
            du[tgt] += flow
        elseif kind === :larval_infection
            ckey = (cs.patch, cs.season)
            HA = get(HA_context, ckey, z)
            Z = bio.environment && haskey(pool_by_patch, cs.patch) ? x[pool_by_patch[cs.patch]] : z
            src_press = (1.0 - φ) * HA + (φ * μZ) * Z
            w_tr = cs.treatment === :treated ? (1.0 - eff) : 1.0
            flow = (w * w_tr * bio.adult_to_larva) * src_press * xs
            du[s] -= flow
            du[tgt] += flow
        elseif kind === :latency
            flow = (w * p.e) * xs
            du[s] -= flow
            du[tgt] += flow
        elseif kind === :load_progression
            flow = (w * bio.progression) * xs
            du[s] -= flow
            du[tgt] += flow
        elseif kind === :recovery
            flow = (w * σ) * xs
            du[s] -= flow
            du[tgt] += flow
        elseif kind === :metamorphosis_clear || kind === :metamorphosis_carry
            flow = (w * m) * xs
            du[s] -= flow
            du[tgt] += flow
        elseif kind === :microbiome_spread
            skey = (cs.stage, cs.species, cs.patch, cs.season)
            tot = get(stage_total, skey, z)
            frac = tot > z ? min(get(stage_treated, skey, z) / tot, one(T)) : z
            flow = (w * tr.direct) * frac * xs
            du[s] -= flow
            du[tgt] += flow
        elseif kind === :microbiome_loss
            flow = (w * ω) * xs
            du[s] -= flow
            du[tgt] += flow
        elseif kind === :disease_mortality
            w_tr = cs.treatment === :treated ? (1.0 - tol) : 1.0
            du[s] -= (w * p.d_I * w_tr) * xs
        elseif kind === :adult_mortality
            gkey = (cs.species, cs.patch, cs.season)
            dd = p.d + γ_dd * get(NA_group, gkey, z)
            du[s] -= (w * dd) * xs
        elseif kind === :larval_mortality
            du[s] -= (w * bio.larval_death) * xs
        elseif kind === :pool_decay
            du[s] -= (w * μZ) * xs
        elseif kind === :dispersal || kind === :env_flow
            flow = w * xs
            du[s] -= flow
            du[tgt] += flow
        end
    end

    # Demographic births (0-source inflow into untreated susceptible birth stage)
    for (gkey, btarget) in birth_target
        bsum = get(birth_sum, gkey, z)
        bsum > z && (du[btarget] += birth_scale * bsum)
    end

    return nothing
end

# ---------------------------------------------------------------------------------------------
# Pullback-driven invasion growth rate

function Chytridiomycosis.chytrid_pullback_invasion_growth_rate(
        model::ChytridPullbackModel;
        h::Float64 = 1.0e-6
    )
    h > 0 || throw(ArgumentError("finite-difference step h must be positive, got $h"))
    u0 = Chytridiomycosis.chytrid_disease_free_state(model)
    coords = model.state_coords
    nS = length(coords)

    infected = Int[]
    for (i, c) in enumerate(coords)
        if c.state_type === :env
            push!(infected, i)
        elseif c.treatment === :untreated && c.disease !== :S
            # Larvae only ever occupy :S and :I_heavy; exclude decoupled :L/:I_light larval coords
            if c.stage === :adult || c.disease === :I_heavy
                push!(infected, i)
            end
        end
    end
    isempty(infected) && return -Inf

    f0 = zeros(Float64, nS)
    f1 = zeros(Float64, nS)
    chytrid_pullback_rhs!(f0, u0, model, 0.0)
    J = zeros(Float64, length(infected), length(infected))
    u = copy(u0)
    for (j, c) in enumerate(infected)
        u[c] = u0[c] + h
        chytrid_pullback_rhs!(f1, u, model, 0.0)
        for (row, r_idx) in enumerate(infected)
            J[row, j] = (f1[r_idx] - f0[r_idx]) / h
        end
        u[c] = u0[c]
    end
    return maximum(real, eigvals(J))
end

function Chytridiomycosis.chytrid_pullback_invasion_growth_rate(
        p::SchmidtParameters, bio::ChytridBiology; h::Float64 = 1.0e-6, kwargs...
    )
    model = chytrid_pullback_model(p, bio, MicrobiomeTreatment(); kwargs...)
    return chytrid_pullback_invasion_growth_rate(model; h = h)
end

# ---------------------------------------------------------------------------------------------
# Unified provenance ledger chaining ParameterRecords + biology + typed factors + pullback steps

function ResilienceCore.derivation_events(
        model::ChytridPullbackModel;
        name::Symbol = :chytrid_pullback_model
    )
    evs = Chytridiomycosis._schmidt_parameter_events(model.p)
    append!(evs, ResilienceCore.derivation_events(model.biology))
    for (fname, fnet) in model.factors
        append!(evs, CPD.derivation_events(fnet; name = fname))
    end
    for step in model.steps
        append!(evs, CPD.derivation_events(step))
    end
    extra = Dict{Symbol, Any}(
        :species => copy(model.spec.species),
        :patches => copy(model.spec.patches),
        :seasons => copy(model.spec.seasons),
        :n_states => length(model.state_coords),
        :n_transitions => length(model.t_kind),
    )
    push!(
        evs, Chytridiomycosis._treatment_event(
            model.treatment, model.retention;
            target = name, extra_witness = extra
        )
    )
    return evs
end

function ResilienceCore.derivation_ledger(
        model::ChytridPullbackModel;
        model_name::Symbol = :chytrid_pullback_model
    )
    n_host = count(c -> c.state_type === :host, model.state_coords)
    n_env = count(c -> c.state_type === :env, model.state_coords)
    meta = Dict{Symbol, Any}(
        :type => :ChytridPullbackModel,
        :factors => Symbol[first(f) for f in model.factors],
        :n_pullback_steps => length(model.steps),
        :n_states => length(model.state_coords),
        :n_host_states => n_host,
        :n_env_states => n_env,
        :n_transitions => length(model.t_kind),
        :switches => Chytridiomycosis._chytrid_active_switches(model.biology),
        :species => copy(model.spec.species),
        :patches => copy(model.spec.patches),
        :seasons => copy(model.spec.seasons),
    )
    return ResilienceCore.ModelLedger(
        model_name,
        ResilienceCore.derivation_events(model; name = model_name), meta
    )
end

end # module ChytridiomycosisCategoricalPopulationDynamicsExt
