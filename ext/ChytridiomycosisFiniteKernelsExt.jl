module ChytridiomycosisFiniteKernelsExt

# Bridge 4: Epidemiological observation functors -> FiniteKernels.FiniteKernel.
#
# Compiles Chytridiomycosis's discrete occupancy, HMM (including Wilber 2022 outbreak states),
# multistate/multi-event capture-recapture, and swab-count detection models into typed,
# column-stochastic `FiniteKernels.FiniteKernel` observation channels, preserving exact
# `Rational` arithmetic whenever exact parameters are supplied.

using Chytridiomycosis: Chytridiomycosis, CategoricalEmission, EcologicalMonitoring,
                        Mosher2018Parameters, Mosher2018Problem, MultiEventFit,
                        OutbreakHMMProblem, SwabLoadDistribution, TWO_SPECIES_STATES,
                        Wilber2022Data, detection_matrix, detection_probability,
                        hmm_observation_kernel, multievent_emission,
                        multistate_observation_kernel, observation_kernel,
                        occupancy_observation_kernel
using FiniteKernels: FiniteKernels, DEFAULT_ATOL, FiniteAxis, FiniteKernel, FiniteSpace

_is_exact_type(::Type{<:Union{Integer,Rational}}) = true
_is_exact_type(::Type) = false
_kernel_atol(::Type{T}) where {T} = _is_exact_type(T) ? 0 : DEFAULT_ATOL

function _check_prob(x::Real, name::AbstractString)
    (isfinite(x) && 0 <= x <= 1) ||
        throw(ArgumentError("$name must lie in [0, 1], got $x"))
    return x
end

# Exact integral ∫_a^b C(n, k) p^k (1 - p)^(n - k) dp = (I_b(k+1, n-k+1) - I_a(k+1, n-k+1)) / (n+1)
# evaluated via the exact polynomial identity I_x(k+1, n-k+1) = Σ_{j=k+1}^{n+1} C(n+1, j) x^j (1-x)^(n+1-j).
# Preserves exact Rational arithmetic with zero quadrature error and exact column sum 1.
function _reg_beta_poly(k::Int, n::Int, x::T) where {T<:Real}
    iszero(x) && return zero(T)
    isone(x) && return one(T)
    m = n + 1
    y = one(T) - x
    s = zero(T)
    for j in (k + 1):m
        s += binomial(m, j) * (x^j) * (y^(m - j))
    end
    return s
end

function _uniform_binomial_prob(k::Int, n::Int, a::T, b::T) where {T<:Real}
    num = _reg_beta_poly(k, n, b) - _reg_beta_poly(k, n, a)
    den = (b - a) * (n + 1)
    return _is_exact_type(T) ? num // den : num / den
end

# ---------------------------------------------------------------------------------------------
# Occupancy observation kernels (MacKenzie 2002, Adams 2010, Mosher 2018),
# delegating binomial and Poisson-binomial channels to `EcologicalMonitoring.occupancy_channel`.

function Chytridiomycosis.occupancy_observation_kernel(p_detect::Real, n_visits::Integer;
                                                       fp_rate::Real=0,
                                                       states::AbstractVector{Symbol}=Symbol[:unoccupied,
                                                                                             :occupied],
                                                       observations::Union{Nothing,
                                                                           AbstractVector{Symbol}}=nothing,
                                                       state_name::Symbol=:occupancy,
                                                       obs_name::Symbol=:detections)
    n_visits >= 1 || throw(ArgumentError("n_visits must be at least 1, got $n_visits"))
    _check_prob(p_detect, "p_detect")
    _check_prob(fp_rate, "fp_rate")
    length(states) == 2 ||
        throw(ArgumentError("occupancy_observation_kernel requires 2 state labels, got $(length(states))"))
    obs = observations === nothing ? Symbol[Symbol(:d, k) for k in 0:n_visits] :
          collect(Symbol, observations)
    length(obs) == n_visits + 1 ||
        throw(ArgumentError("expected $(n_visits + 1) observation labels, got $(length(obs))"))

    ch = EcologicalMonitoring.occupancy_channel(p_detect, n_visits; fp_rate,
                                                states=collect(Symbol, states),
                                                observations=obs, state_name, obs_name)
    return FiniteKernel(ch; atol=_kernel_atol(eltype(ch.likelihood)))
end

function Chytridiomycosis.occupancy_observation_kernel(p_detect::AbstractVector{<:Real};
                                                       fp_rate::Union{Real,
                                                                      AbstractVector{<:Real}}=0,
                                                       states::AbstractVector{Symbol}=Symbol[:unoccupied,
                                                                                             :occupied],
                                                       observations::Union{Nothing,
                                                                           AbstractVector{Symbol}}=nothing,
                                                       state_name::Symbol=:occupancy,
                                                       obs_name::Symbol=:detections)
    n_visits = length(p_detect)
    n_visits >= 1 || throw(ArgumentError("p_detect must have at least one visit"))
    foreach(p -> _check_prob(p, "p_detect"), p_detect)
    fps = fp_rate isa Real ? fill(fp_rate, n_visits) : collect(fp_rate)
    length(fps) == n_visits ||
        throw(DimensionMismatch("fp_rate length $(length(fps)) != n_visits ($n_visits)"))
    foreach(f -> _check_prob(f, "fp_rate"), fps)
    length(states) == 2 ||
        throw(ArgumentError("occupancy_observation_kernel requires 2 state labels, got $(length(states))"))
    obs = observations === nothing ? Symbol[Symbol(:d, k) for k in 0:n_visits] :
          collect(Symbol, observations)
    length(obs) == n_visits + 1 ||
        throw(ArgumentError("expected $(n_visits + 1) observation labels, got $(length(obs))"))

    ch = EcologicalMonitoring.occupancy_channel(p_detect; fp_rate=fps,
                                                states=collect(Symbol, states),
                                                observations=obs, state_name, obs_name)
    return FiniteKernel(ch; atol=_kernel_atol(eltype(ch.likelihood)))
end

function Chytridiomycosis.occupancy_observation_kernel(p::Mosher2018Parameters;
                                                       states::AbstractVector{Symbol}=collect(Symbol,
                                                                                              TWO_SPECIES_STATES),
                                                       observations::AbstractVector{Symbol}=collect(Symbol,
                                                                                                    TWO_SPECIES_STATES),
                                                       state_name::Symbol=:occupancy,
                                                       obs_name::Symbol=:observation)
    length(states) == 4 && length(observations) == 4 ||
        throw(ArgumentError("Mosher 2018 two-species occupancy requires 4 states and 4 observations"))
    D = detection_matrix(p)[:, 1:4]
    K = permutedims(D)
    dom = FiniteSpace(FiniteAxis(state_name, collect(Symbol, states)))
    codom = FiniteSpace(FiniteAxis(obs_name, collect(Symbol, observations)))
    return FiniteKernel(dom, codom, K; atol=_kernel_atol(eltype(K)))
end

function Chytridiomycosis.occupancy_observation_kernel(prob::Mosher2018Problem; kwargs...)
    return occupancy_observation_kernel(prob.p; kwargs...)
end

# ---------------------------------------------------------------------------------------------
# HMM observation kernels (generic CategoricalEmission and Wilber 2022 outbreak-state HMM)

function Chytridiomycosis.hmm_observation_kernel(emission_matrix::AbstractMatrix{<:Real};
                                                 states::Union{Nothing,
                                                               AbstractVector{Symbol}}=nothing,
                                                 observations::Union{Nothing,
                                                                     AbstractVector{Symbol}}=nothing,
                                                 state_name::Symbol=:state,
                                                 obs_name::Symbol=:observation,
                                                 orientation::Symbol=:rows)
    orientation in (:rows, :columns) ||
        throw(ArgumentError("orientation must be :rows or :columns, got :$orientation"))
    K = orientation === :rows ? permutedims(emission_matrix) : Matrix(emission_matrix)
    n_obs, n_states = size(K)
    st = states === nothing ? Symbol[Symbol(:s, i) for i in 1:n_states] :
         collect(Symbol, states)
    ob = observations === nothing ? Symbol[Symbol(:o, j) for j in 1:n_obs] :
         collect(Symbol, observations)
    length(st) == n_states ||
        throw(DimensionMismatch("got $(length(st)) state labels for $n_states states"))
    length(ob) == n_obs ||
        throw(DimensionMismatch("got $(length(ob)) observation labels for $n_obs observations"))
    dom = FiniteSpace(FiniteAxis(state_name, st))
    codom = FiniteSpace(FiniteAxis(obs_name, ob))
    return FiniteKernel(dom, codom, K; atol=_kernel_atol(eltype(K)))
end

function Chytridiomycosis.hmm_observation_kernel(e::CategoricalEmission; kwargs...)
    return hmm_observation_kernel(e.B; orientation=:rows, kwargs...)
end

function _wilber2022_observation_matrix(n_swabs::Integer, cutoff::Real, cutoff_rule::Symbol)
    n_swabs >= 1 || throw(ArgumentError("n_swabs must be at least 1, got $n_swabs"))
    (0 < cutoff < 1) || throw(ArgumentError("cutoff must lie in (0, 1), got $cutoff"))
    cutoff_rule in (:exact, :code) ||
        throw(ArgumentError("cutoff_rule must be :exact or :code, got :$cutoff_rule"))

    n = Int(n_swabs)
    m = cutoff_rule === :code ? n ÷ floor(Int, 1 / float(cutoff)) : floor(Int, n * cutoff)
    m = clamp(m, 0, n)

    T = _is_exact_type(typeof(cutoff)) ?
        promote_type(typeof(cutoff), Rational{BigInt}) : Float64
    ρ = convert(T, cutoff)
    z = zero(T)
    o = one(T)

    # Column-stochastic K[obs, state] for states & observations (:U, :LP, :HP, :E).
    K = zeros(T, 4, 4)
    # State 1 (:U): p = 0 -> always observed :U
    K[1, 1] = o
    # State 2 (:LP): p ~ Uniform(0, ρ)
    K[1, 2] = _uniform_binomial_prob(0, n, z, ρ)
    K[2, 2] = sum((_uniform_binomial_prob(k, n, z, ρ) for k in 1:m); init=z)
    K[3, 2] = sum((_uniform_binomial_prob(k, n, z, ρ) for k in (m + 1):n); init=z)
    # State 3 (:HP): p ~ Uniform(ρ, 1)
    K[1, 3] = _uniform_binomial_prob(0, n, ρ, o)
    K[2, 3] = sum((_uniform_binomial_prob(k, n, ρ, o) for k in 1:m); init=z)
    K[3, 3] = sum((_uniform_binomial_prob(k, n, ρ, o) for k in (m + 1):n); init=z)
    # State 4 (:E): extirpated -> always observed :E
    K[4, 4] = o

    # Narrow Rational{BigInt} back to Rational{Int} if entries fit cleanly.
    if T === Rational{BigInt} &&
       all(x -> typemin(Int) <= numerator(x) <= typemax(Int) &&
                typemin(Int) <= denominator(x) <= typemax(Int), K)
        return Rational{Int}.(K)
    end
    return K
end

const _WILBER2022_STATES = Symbol[:U, :LP, :HP, :E]

function Chytridiomycosis.hmm_observation_kernel(model::Symbol;
                                                 n_swabs::Integer=10,
                                                 cutoff::Real=1 // 4,
                                                 cutoff_rule::Symbol=:exact,
                                                 states::AbstractVector{Symbol}=copy(_WILBER2022_STATES),
                                                 observations::AbstractVector{Symbol}=copy(_WILBER2022_STATES),
                                                 state_name::Symbol=:outbreak_state,
                                                 obs_name::Symbol=:observed_state)
    model === :wilber2022 ||
        throw(ArgumentError("unknown HMM model symbol :$model; supported: :wilber2022"))
    K = _wilber2022_observation_matrix(n_swabs, cutoff, cutoff_rule)
    return hmm_observation_kernel(K; states, observations, state_name, obs_name,
                                  orientation=:columns)
end

function Chytridiomycosis.hmm_observation_kernel(data::Wilber2022Data;
                                                 n_swabs::Integer=10,
                                                 cutoff_rule::Symbol=data.cutoff_rule,
                                                 kwargs...)
    return hmm_observation_kernel(:wilber2022; n_swabs, cutoff=data.cutoff,
                                  cutoff_rule, kwargs...)
end

function Chytridiomycosis.hmm_observation_kernel(prob::OutbreakHMMProblem;
                                                 n_swabs::Integer=10,
                                                 cutoff_rule::Symbol=prob.data.cutoff_rule,
                                                 kwargs...)
    return hmm_observation_kernel(prob.data; n_swabs, cutoff_rule, kwargs...)
end

# ---------------------------------------------------------------------------------------------
# Multistate / multi-event capture-recapture observation kernels (Brannelly, Hollanders, Palomar)

function Chytridiomycosis.multistate_observation_kernel(detect_probs::AbstractVector{<:Real},
                                                        classify_matrix::AbstractMatrix{<:Real};
                                                        states::Union{Nothing,
                                                                      AbstractVector{Symbol}}=nothing,
                                                        observations::Union{Nothing,
                                                                            AbstractVector{Symbol}}=nothing,
                                                        include_dead::Bool=false,
                                                        state_name::Symbol=:state,
                                                        obs_name::Symbol=:event)
    K_alive, E = size(classify_matrix)
    length(detect_probs) == K_alive ||
        throw(DimensionMismatch("detect_probs has length $(length(detect_probs)), " *
                                "classify_matrix has $K_alive rows"))
    foreach(p -> _check_prob(p, "detect_probs"), detect_probs)

    with_dead = include_dead || (states !== nothing && length(states) == K_alive + 1)
    B_full = multievent_emission(detect_probs, classify_matrix)
    B = with_dead ? B_full : B_full[1:K_alive, :]
    K_mat = permutedims(B)

    n_states = size(K_mat, 2)
    n_obs = size(K_mat, 1)
    st = if states === nothing
        base = K_alive == 2 ? Symbol[:uninfected, :infected] :
               Symbol[Symbol(:state_, k) for k in 1:K_alive]
        with_dead ? vcat(base, Symbol[:dead]) : base
    else
        collect(Symbol, states)
    end
    ob = if observations === nothing
        if E == 2
            Symbol[:unobserved, :observed_uninfected, :observed_infected]
        elseif E == 3
            Symbol[:unobserved, :observed_unclassified, :observed_uninfected,
                   :observed_infected]
        else
            vcat(Symbol[:unobserved], Symbol[Symbol(:obs_, e) for e in 1:E])
        end
    else
        collect(Symbol, observations)
    end
    length(st) == n_states ||
        throw(DimensionMismatch("got $(length(st)) state labels for $n_states states"))
    length(ob) == n_obs ||
        throw(DimensionMismatch("got $(length(ob)) observation labels for $n_obs events"))

    dom = FiniteSpace(FiniteAxis(state_name, st))
    codom = FiniteSpace(FiniteAxis(obs_name, ob))
    return FiniteKernel(dom, codom, K_mat; atol=_kernel_atol(eltype(K_mat)))
end

function Chytridiomycosis.multistate_observation_kernel(fit::MultiEventFit;
                                                        occasion::Integer=1,
                                                        include_dead::Bool=true,
                                                        kwargs...)
    p = fit.parameters.detection
    1 <= occasion <= size(p, 2) || throw(BoundsError(p, (:, occasion)))
    return multistate_observation_kernel(view(p, :, occasion), fit.parameters.assignment;
                                         include_dead, kwargs...)
end

# ---------------------------------------------------------------------------------------------
# Swab-count observation kernels and unified `observation_kernel` dispatcher

function _swab_count_kernel(prevalences::AbstractVector{<:Real},
                            n_swabs::Integer;
                            sensitivity::Real=1,
                            specificity::Real=1,
                            states::Union{Nothing,AbstractVector{Symbol}}=nothing,
                            observations::Union{Nothing,AbstractVector{Symbol}}=nothing,
                            state_name::Symbol=:state,
                            obs_name::Symbol=:positive_swabs)
    n_swabs >= 1 || throw(ArgumentError("n_swabs must be at least 1, got $n_swabs"))
    isempty(prevalences) && throw(ArgumentError("prevalences must be non-empty"))
    foreach(π -> _check_prob(π, "prevalence"), prevalences)
    _check_prob(sensitivity, "sensitivity")
    _check_prob(specificity, "specificity")

    T = promote_type(eltype(prevalences), typeof(sensitivity), typeof(specificity))
    R = T <: Integer ? Rational{Int} : T
    n_states = length(prevalences)
    K = Matrix{R}(undef, n_swabs + 1, n_states)
    fp = one(R) - convert(R, specificity)
    sens = convert(R, sensitivity)
    for (j, π) in enumerate(prevalences)
        πR = convert(R, π)
        q = πR * sens + (one(R) - πR) * fp
        K[:, j] .= view(EcologicalMonitoring.occupancy_channel(q, n_swabs).likelihood, :, 2)
    end
    st = states === nothing ? Symbol[Symbol(:s, j) for j in 1:n_states] :
         collect(Symbol, states)
    ob = observations === nothing ? Symbol[Symbol(:k, k) for k in 0:n_swabs] :
         collect(Symbol, observations)
    length(st) == n_states ||
        throw(DimensionMismatch("got $(length(st)) state labels for $n_states states"))
    length(ob) == n_swabs + 1 ||
        throw(DimensionMismatch("got $(length(ob)) observation labels for $(n_swabs + 1) counts"))
    dom = FiniteSpace(FiniteAxis(state_name, st))
    codom = FiniteSpace(FiniteAxis(obs_name, ob))
    return FiniteKernel(dom, codom, K; atol=_kernel_atol(R))
end

function Chytridiomycosis.observation_kernel(e::CategoricalEmission; kwargs...)
    return hmm_observation_kernel(e; kwargs...)
end
function Chytridiomycosis.observation_kernel(prob::OutbreakHMMProblem; kwargs...)
    return hmm_observation_kernel(prob; kwargs...)
end
function Chytridiomycosis.observation_kernel(data::Wilber2022Data; kwargs...)
    return hmm_observation_kernel(data; kwargs...)
end
function Chytridiomycosis.observation_kernel(p::Mosher2018Parameters; kwargs...)
    return occupancy_observation_kernel(p; kwargs...)
end
function Chytridiomycosis.observation_kernel(prob::Mosher2018Problem; kwargs...)
    return occupancy_observation_kernel(prob; kwargs...)
end
function Chytridiomycosis.observation_kernel(fit::MultiEventFit; kwargs...)
    return multistate_observation_kernel(fit; kwargs...)
end

function Chytridiomycosis.observation_kernel(dists::AbstractVector{<:SwabLoadDistribution};
                                             n_swabs::Integer=1,
                                             kwargs...)
    probs = Float64[detection_probability(d) for d in dists]
    return _swab_count_kernel(probs, n_swabs; kwargs...)
end

function Chytridiomycosis.observation_kernel(d::SwabLoadDistribution;
                                             n_swabs::Integer=1,
                                             states::AbstractVector{Symbol}=Symbol[:uninfected,
                                                                                   :infected],
                                             kwargs...)
    return _swab_count_kernel(Float64[0.0, detection_probability(d)], n_swabs;
                              states, kwargs...)
end

function Chytridiomycosis.observation_kernel(kind::Symbol, args...; kwargs...)
    if kind === :occupancy
        return occupancy_observation_kernel(args...; kwargs...)
    elseif kind === :hmm
        return hmm_observation_kernel(args...; kwargs...)
    elseif kind === :wilber2022
        return hmm_observation_kernel(:wilber2022, args...; kwargs...)
    elseif kind === :multistate
        return multistate_observation_kernel(args...; kwargs...)
    elseif kind === :swab_count
        return _swab_count_kernel(args...; kwargs...)
    end
    return throw(ArgumentError("unknown observation_kernel kind :$kind; supported: " *
                               ":occupancy, :hmm, :wilber2022, :multistate, :swab_count"))
end

end # module ChytridiomycosisFiniteKernelsExt
