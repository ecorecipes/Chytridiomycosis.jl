# Glue to DynamicalResilience.jl and ResilienceCore.jl: which equilibria each model has and
# which of its terms are new infections. The resilience machinery itself lives there; this file
# only says where the models' equilibria are.

"""
    equilibrium_state(prob, state::Symbol) -> Vector{Float64}

A named equilibrium (or disease-free reference state) of a model, as a state vector in the
order of its ODE:

| problem | states |
|---|---|
| [`SchmidtSLIProblem`](@ref) | `:endemic` (eq. 2.3; it exists only above the invasion threshold), `:disease_free` (`[K, 0, 0]`) |
| [`BsalLarvalProblem`](@ref) | `:disease_free` (`[K, 0, 0, W*, 0]` with `W* =` [`disease_free_larvae`](@ref)) |
| [`LoadTipping`](@ref) | `:low_load` (the stable low load), `:threshold` (the unstable load above which load runs away) |
| [`MitchellPondProblem`](@ref) | `:disease_free` (`[0, 0, 0, K, 0]`, adults at capacity `K` with zero tadpoles, juveniles, and Bd) |
| [`MultiHostPoolProblem`](@ref) | `:disease_free` (`[H0..., zeros(n)..., 0.0]`, hosts at `H0` with zero infection and zoospores) |
| [`DoddingtonODEProblem`](@ref) | `:disease_free` (`[K, 0, …, 0]`, 14 states with adults at capacity `K` and zero Bd) |
| [`OverlappingHabitatProblem`](@ref) | `:disease_free` (`[N₁, N₂, 0, 0, 0, 0, 0, 0]`, both hosts susceptible and zero environmental Bd) |
| [`NestedChytridProblem`](@ref) | `:disease_free` (17-state `nested_disease_free` equilibrium for any [`ChytridBiology`](@ref)) |

Throws an `ArgumentError` if the model has no such state at its parameters (for example, no
endemic state below the invasion threshold, or no low load in the `:runaway` regime).
"""
function equilibrium_state end

function equilibrium_state(prob::SchmidtSLIProblem, state::Symbol)
    p = prob.p
    if state === :endemic
        eq = endemic_equilibrium(p)
        eq === nothing && throw(ArgumentError("no endemic state: K = $(p.K) is at or below the invasion " *
                                              "threshold $(invasion_threshold(p))"))
        return [eq.S, eq.L, eq.I]
    elseif state === :disease_free
        return [float(p.K), 0.0, 0.0]
    end
    throw(ArgumentError("a SchmidtSLIProblem has the states :endemic and :disease_free, not :$state"))
end

function equilibrium_state(prob::BsalLarvalProblem, state::Symbol)
    state === :disease_free ||
        throw(ArgumentError("a BsalLarvalProblem has the state :disease_free, not :$state"))
    return [float(prob.p.K), 0.0, 0.0, disease_free_larvae(prob.p, prob.stage), 0.0]
end

function equilibrium_state(m::LoadTipping, state::Symbol)
    eq = load_equilibria(m)
    S = state === :low_load ? eq.low : state === :threshold ? eq.threshold :
        throw(ArgumentError("a LoadTipping model has the states :low_load and :threshold, not :$state"))
    isfinite(S) || throw(ArgumentError("no :$state state in the $(tipping_regime(m)) regime"))
    return [S]
end

function equilibrium_state(prob::MitchellPondProblem, state::Symbol)
    state === :disease_free ||
        throw(ArgumentError("a MitchellPondProblem has the state :disease_free, not :$state"))
    return [0.0, 0.0, 0.0, float(prob.p.K), 0.0]
end

function equilibrium_state(prob::MultiHostPoolProblem, state::Symbol)
    state === :disease_free ||
        throw(ArgumentError("a MultiHostPoolProblem has the state :disease_free, not :$state"))
    n = nspecies(prob.p)
    return vcat(Float64.(prob.H0), zeros(Float64, n), 0.0)
end

function equilibrium_state(prob::DoddingtonODEProblem, state::Symbol)
    state === :disease_free ||
        throw(ArgumentError("a DoddingtonODEProblem has the state :disease_free, not :$state"))
    u = zeros(Float64, 14)
    u[1] = float(prob.p.K)
    return u
end

function equilibrium_state(prob::OverlappingHabitatProblem, state::Symbol)
    state === :disease_free ||
        throw(ArgumentError("an OverlappingHabitatProblem has the state :disease_free, not :$state"))
    return Float64[prob.p.N[1], prob.p.N[2], 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
end

function equilibrium_state(prob::NestedChytridProblem, state::Symbol)
    state === :disease_free ||
        throw(ArgumentError("a NestedChytridProblem has the state :disease_free, not :$state"))
    return nested_disease_free(prob.p, prob.biology)
end

# Analytic Jacobians for additional ODE models
function _mitchell_jacobian(p::MitchellParameters, u::AbstractVector)
    PX, PY, M, A, Z = u
    eZ = exp(-p.φ * Z)
    return [-(p.μP + p.ν * Z)  0.0               0.0                    0.0                     -p.ν * PX
            p.ν * Z            -(p.μP + p.αP)    0.0                    0.0                     p.ν * PX
            0.0                0.0               -(p.μJ + p.ε)          0.0                     0.0
            0.0                0.0               p.ε * (1 - A / p.K)    -(p.ε * M / p.K + p.μA) 0.0
            0.0                p.ρ               0.0                    0.0                     p.γ * (1 - p.φ * Z) * eZ - p.μZ]
end

function _daversa_jacobian(p::DaversaParameters, μ::AbstractVector, u::AbstractVector)
    n = nspecies(p)
    Z = u[2n + 1]
    J = zeros(Float64, 2n + 1, 2n + 1)
    removal = p.γ
    for i in 1:n
        H, I = u[i], u[n + i]
        J[i, i] = -μ[i]
        J[n + i, i] = p.β[i] * Z
        J[n + i, n + i] = -(p.β[i] * Z + μ[i] + p.σ[i])
        J[n + i, 2n + 1] = p.β[i] * (H - I)
        J[2n + 1, i] = -Z * p.β[i]
        J[2n + 1, n + i] = p.λ[i]
        removal += H * p.β[i]
    end
    J[2n + 1, 2n + 1] = -removal
    return J
end

function _doddington_jacobian(p::DoddingtonParameters, maturation::Symbol, u::AbstractVector, t::Real)
    A, LX, OX, JX, JMX, OJX, OJMX, LY, OY, JY, JMY, OJY, OJMY, Z = u
    ψt, εLt, εOt, mL, mO = _doddington_rates(p, t, maturation)
    λ = p.ν * Z
    J = zeros(Float64, 14, 14)
    J[1, 1] = -(mL * (JMX + JMY) + mO * (OJMX + OJMY)) / p.K - p.μA
    J[1, 5] = (1 - A / p.K) * mL
    J[1, 7] = (1 - A / p.K) * mO
    J[1, 11] = (1 - A / p.K) * mL
    J[1, 13] = (1 - A / p.K) * mO
    J[2, 1] = ψt
    J[2, 2] = -(p.μL + εLt + λ)
    J[2, 14] = -p.ν * LX
    J[3, 3] = -(p.μO + εOt + λ)
    J[3, 14] = -p.ν * OX
    J[4, 2] = εLt
    J[4, 4] = -p.μJ
    J[5, 5] = -(p.μJ + mL)
    J[6, 3] = εOt
    J[6, 6] = -p.μJ
    J[7, 7] = -(p.μJ + mO)
    J[8, 2] = λ
    J[8, 8] = -(p.μL + εLt)
    J[8, 14] = p.ν * LX
    J[9, 3] = λ
    J[9, 9] = -(p.μO + εOt)
    J[9, 14] = p.ν * OX
    J[10, 8] = εLt
    J[10, 10] = -(p.μJ + p.α)
    J[11, 11] = -(p.μJ + p.α + mL)
    J[12, 9] = εOt
    J[12, 12] = -(p.μJ + p.α)
    J[13, 13] = -(p.μJ + p.α + mO)
    J[14, 8] = p.ρ
    J[14, 9] = p.ρ
    J[14, 14] = -p.μZ
    return J
end

function _espira_jacobian(p::EspiraParameters, u::AbstractVector)
    S1, S2, I1, I2, _, _, E1, E2 = u
    S = (S1, S2)
    E = (E1, E2)
    J = zeros(Float64, 8, 8)
    for i in 1:2
        j = _other(i)
        c = p.κ[i] * p.ρ[i] * p.π[i]
        env_force = c * (E[i] + p.θ[i] * E[j])
        J[i, i] = -env_force
        J[i, 6 + i] = -c * S[i]
        J[i, 6 + j] = -c * S[i] * p.θ[i]
        J[2 + i, i] = env_force
        J[2 + i, 2 + i] = -p.γ[i]
        J[2 + i, 6 + i] = c * S[i]
        J[2 + i, 6 + j] = c * S[i] * p.θ[i]
        J[4 + i, 2 + i] = p.γ[i]
        J[6 + i, 2 + i] = p.α[i] / p.ε[i]
        J[6 + i, 6 + i] = -_loss(p, i)
    end
    return J
end

# Nonnegative-orthant directional Jacobian for NestedChytridProblem (central differences on
# strictly positive compartments, forward differences on zero-boundary compartments because
# `nested_flows` clamps negative abundances to 0).
function _nested_jacobian(prob::NestedChytridProblem, u0::AbstractVector;
                          t::Real = first(prob.tspan), h::Real = 1e-6)
    q = (prob.p, prob.biology, prob.treatment, prob.retention, Ref(float(t)))
    n = NESTED_Z
    f0 = zeros(Float64, n)
    fp = zeros(Float64, n)
    fm = zeros(Float64, n)
    nested_rhs!(f0, u0, q, float(t))
    J = zeros(Float64, n, n)
    u = copy(u0)
    for j in 1:n
        if u0[j] > h
            u[j] = u0[j] + h
            nested_rhs!(fp, u, q, float(t))
            u[j] = u0[j] - h
            nested_rhs!(fm, u, q, float(t))
            u[j] = u0[j]
            J[:, j] .= (fp .- fm) ./ (2 * h)
        else
            u[j] = u0[j] + h
            nested_rhs!(fp, u, q, float(t))
            u[j] = u0[j]
            J[:, j] .= (fp .- f0) ./ h
        end
    end
    return J
end

# The reduced one-host load equation dS/dt = ι + R S − c S/(h + S), with the model as parameters
load_tipping_reduced(u, m::LoadTipping, t) = [m.ι + net_growth_rate(m) * u[1] - m.c * u[1] / (m.h + u[1])]

"""
    to_ode_problem(m::LoadTipping; S0 = 0.0, tspan = (0.0, 365.0))

The one-host load equation `dS/dt = ι + (λ − σ + κ) S − c S/(h + S)` as an out-of-place
`ODEProblem` whose parameters are the `LoadTipping` model itself. Use it with DynamicalResilience's
`resilience_along`, varying a field with, for example,
`(m, ι) -> LoadTipping(ι, m.λ, m.σ, m.c, m.h, m.κ)`.
"""
to_ode_problem(m::LoadTipping; S0 = 0.0, tspan = (0.0, 365.0)) =
    ODEProblem(load_tipping_reduced, [float(S0)], float.(tspan), m)

"""
    linearise(prob::SchmidtSLIProblem; state = :endemic)            -> ContinuousJacobian
    linearise(prob::BsalLarvalProblem; state = :disease_free)       -> ContinuousJacobian
    linearise(m::LoadTipping; state = :low_load)                    -> ContinuousJacobian
    linearise(prob::MitchellPondProblem; state = :disease_free)     -> ContinuousJacobian
    linearise(prob::MultiHostPoolProblem; state = :disease_free)    -> ContinuousJacobian
    linearise(prob::DoddingtonODEProblem; state = :disease_free, t = first(prob.tspan)) -> ContinuousJacobian
    linearise(prob::OverlappingHabitatProblem; state = :disease_free) -> ContinuousJacobian
    linearise(prob::NestedChytridProblem; state = :disease_free, t = first(prob.tspan), h = 1e-6) -> ContinuousJacobian

ResilienceCore's `linearise` at a named equilibrium (or disease-free reference state) of a
model (see [`equilibrium_state`](@ref)): the Jacobian of its ODE there, with the equilibrium
attached, so that every ResilienceCore metric (`resilience`, `reactivity`, …) applies.

The Schmidt, load-tipping, Mitchell, Daversa (`MultiHostPoolProblem`), Doddington, and Espira
(`OverlappingHabitatProblem`) Jacobians are analytic; the larval Bsal Jacobian is computed by
automatic differentiation; and the 17-state [`NestedChytridProblem`](@ref) Jacobian uses
one-sided nonnegative-orthant finite differences on zero compartments and central differences
on positive compartments (matching [`invasion_growth_rate`](@ref) on the infected block).
For the pulsed/seasonal models ([`MitchellPondProblem`](@ref) and
[`DoddingtonODEProblem`](@ref)), the returned operator is the instantaneous continuous-time
Jacobian of the between-pulse ODE at the disease-free state (evaluated at time `t` for
Doddington).
"""
function ResilienceCore.linearise(prob::SchmidtSLIProblem; state::Symbol = :endemic)
    u = equilibrium_state(prob, state)
    return ContinuousJacobian(schmidt_jacobian(prob.p, u), u)
end

function ResilienceCore.linearise(prob::BsalLarvalProblem; state::Symbol = :disease_free)
    u = equilibrium_state(prob, state)
    return ResilienceCore.linearise(to_ode_problem(prob), u)
end

function ResilienceCore.linearise(m::LoadTipping; state::Symbol = :low_load)
    u = equilibrium_state(m, state)
    S = u[1]
    return ContinuousJacobian(fill(net_growth_rate(m) - m.c * m.h / (m.h + S)^2, 1, 1), u)
end

function ResilienceCore.linearise(prob::MitchellPondProblem; state::Symbol = :disease_free)
    u = equilibrium_state(prob, state)
    return ContinuousJacobian(_mitchell_jacobian(prob.p, u), u)
end

function ResilienceCore.linearise(prob::MultiHostPoolProblem; state::Symbol = :disease_free)
    u = equilibrium_state(prob, state)
    return ContinuousJacobian(_daversa_jacobian(prob.p, prob.μ, u), u)
end

function ResilienceCore.linearise(prob::DoddingtonODEProblem; state::Symbol = :disease_free,
                                  t::Real = first(prob.tspan))
    u = equilibrium_state(prob, state)
    return ContinuousJacobian(_doddington_jacobian(prob.p, prob.maturation, u, t), u)
end

function ResilienceCore.linearise(prob::OverlappingHabitatProblem; state::Symbol = :disease_free)
    u = equilibrium_state(prob, state)
    return ContinuousJacobian(_espira_jacobian(prob.p, u), u)
end

function ResilienceCore.linearise(prob::NestedChytridProblem; state::Symbol = :disease_free,
                                  t::Real = first(prob.tspan), h::Real = 1e-6)
    u = equilibrium_state(prob, state)
    return ContinuousJacobian(_nested_jacobian(prob, u; t = t, h = h), u)
end

"""
    reproduction_number(prob::SchmidtSLIProblem)  -> (R0, F, V, K)
    reproduction_number(prob::BsalLarvalProblem)  -> (R0, F, V, K)

R₀ by DynamicalResilience's general next-generation method, with the infection structure of each
model: for Schmidt's model the infected states are `L` and `I` and new infections `βSI` enter
`L`; with the larval stage they are `W_I`, `L` and `I`, new larval infections `λ_W W_S` enter
`W_I` and new adult infections `βSI + β_AW S W_I` enter `L` (carry-over through metamorphosis is a
transition). Equal to [`basic_reproduction_number`](@ref), which gives the same quantity in closed
form; this method also returns the next-generation matrix `K`.
"""
function DynamicalResilience.reproduction_number(prob::SchmidtSLIProblem)
    newinf(u, p, t) = [p.β * u[1] * u[3], zero(eltype(u))]
    return DynamicalResilience.reproduction_number(to_ode_problem(prob), equilibrium_state(prob, :disease_free);
                                                   infected = [2, 3], new_infections = newinf)
end

function DynamicalResilience.reproduction_number(prob::BsalLarvalProblem)
    function newinf(u, q, t)
        p, s = q
        S, L, I, WS, WI = u
        λW = s.adult_to_larva * I + s.larva_to_larva * WI
        return [λW * WS, p.β * S * I + s.larva_to_adult * S * WI, zero(eltype(u))]
    end
    return DynamicalResilience.reproduction_number(to_ode_problem(prob), equilibrium_state(prob, :disease_free);
                                                   infected = [5, 2, 3], new_infections = newinf)
end
