# Epidemiological observation functor stubs (Bridge 4; Catlab-free core layer per ADR 0009).
#
# Loading `FiniteKernels` activates the package extension `ChytridiomycosisFiniteKernelsExt`
# (`ext/ChytridiomycosisFiniteKernelsExt.jl`), compiling Chytridiomycosis's discrete detection
# and surveillance models (single- and two-species occupancy, hidden Markov outbreak models,
# multistate/multi-event capture–recapture, and swab-count surveys) into column-stochastic
# `FiniteKernels.FiniteKernel` channels suitable for Blackwell deficiency and EVSI analysis
# in `CategoricalDecisionAnalysis.jl`.

"""
    occupancy_observation_kernel(p_detect::Real, n_visits::Integer; fp_rate = 0,
                                 states = [:unoccupied, :occupied], observations = nothing,
                                 state_name = :occupancy, obs_name = :detections) -> FiniteKernel
    occupancy_observation_kernel(p_detect::AbstractVector{<:Real}; fp_rate = 0, ...) -> FiniteKernel
    occupancy_observation_kernel(p::Mosher2018Parameters; ...) -> FiniteKernel
    occupancy_observation_kernel(prob::Mosher2018Problem; ...) -> FiniteKernel

Compile a discrete site-occupancy detection model into a column-stochastic
`FiniteKernels.FiniteKernel` observation channel (preserving exact `Rational` entries when
given exact parameters).

- For single-season occupancy (Adams et al. 2010; MacKenzie et al. 2002) with per-visit
  detection probability `p_detect` over `n_visits` repeated surveys (and optional false-positive
  rate `fp_rate`, default `0`), maps true site state `[:unoccupied, :occupied]` to the
  exact binomial detection-count alphabet `[:d0, :d1, ..., :dn]`. Passing a vector of
  visit-specific detection probabilities computes the exact Poisson–binomial detection-count
  channel.
- For [`Mosher2018Parameters`](@ref) or [`Mosher2018Problem`](@ref), compiles the two-species
  host–pathogen single-survey detection matrix ([`detection_matrix`](@ref), columns `1:4`)
  mapping true states `[:A, :B, :U, :AB]` to observed states `[:A, :B, :U, :AB]`.

Requires `using FiniteKernels` (activates extension `ChytridiomycosisFiniteKernelsExt`).
"""
function occupancy_observation_kernel end

"""
    hmm_observation_kernel(emission_matrix::AbstractMatrix; states = nothing,
                           observations = nothing, state_name = :state,
                           obs_name = :observation, orientation = :rows) -> FiniteKernel
    hmm_observation_kernel(e::CategoricalEmission; kwargs...) -> FiniteKernel
    hmm_observation_kernel(prob::OutbreakHMMProblem; n_swabs = 10, ...) -> FiniteKernel
    hmm_observation_kernel(data::Wilber2022Data; n_swabs = 10, ...) -> FiniteKernel
    hmm_observation_kernel(:wilber2022; n_swabs = 10, cutoff = 1//4,
                           cutoff_rule = :exact, ...) -> FiniteKernel

Compile a hidden Markov model's discrete emission law into a column-stochastic
`FiniteKernels.FiniteKernel` observation channel mapping hidden disease states to discrete
survey outcomes (preserving exact `Rational` entries for exact inputs).

- A matrix `B` defaults to `orientation = :rows` (`B[k, o] = P(Y = o | X = k)`), matching
  [`CategoricalEmission`](@ref); pass `orientation = :columns` for column-stochastic input.
- For the Wilber et al. (2022) four-state outbreak HMM ([`OutbreakHMMProblem`](@ref),
  [`Wilber2022Data`](@ref), or `:wilber2022`), integrates the binomial swab-count model over
  uniform within-state prevalence (`U`: `p = 0`, `LP`: `p ∈ (0, ρ]`, `HP`: `p ∈ (ρ, 1]`,
  `E`: extirpated) in exact polynomial arithmetic to produce the normalized `4 × 4`
  observation channel from `[:U, :LP, :HP, :E]` to `[:U, :LP, :HP, :E]` for `n_swabs` frogs
  swabbed.

Requires `using FiniteKernels` (activates extension `ChytridiomycosisFiniteKernelsExt`).
"""
function hmm_observation_kernel end

"""
    multistate_observation_kernel(detect_probs::AbstractVector, classify_matrix::AbstractMatrix;
                                  states = nothing, observations = nothing,
                                  include_dead = false, state_name = :state,
                                  obs_name = :event) -> FiniteKernel
    multistate_observation_kernel(fit::MultiEventFit; occasion = 1,
                                  include_dead = true, kwargs...) -> FiniteKernel

Compile a multistate / multi-event capture–recapture observation process (matching
[`multievent_emission`](@ref), Brannelly et al. 2018, Hollanders et al. 2023, and Palomar
et al. 2023) into a column-stochastic `FiniteKernels.FiniteKernel` (preserving exact
`Rational` arithmetic when given exact parameters).

An animal in alive state `k` is encountered with probability `detect_probs[k]` and, given
encounter, produces seen event `e` with probability `classify_matrix[k, e]` (rows sum to
one); unencountered animals produce event 1 (`:unobserved`). Set `include_dead = true` (or
pass `length(states) == length(detect_probs) + 1`) to append the absorbing `:dead` state,
which always emits `:unobserved`.

Requires `using FiniteKernels` (activates extension `ChytridiomycosisFiniteKernelsExt`).
"""
function multistate_observation_kernel end

"""
    observation_kernel(model, args...; kwargs...) -> FiniteKernel

Unified dispatcher compiling Chytridiomycosis observation models into typed column-stochastic
`FiniteKernels.FiniteKernel` channels:

- [`CategoricalEmission`](@ref), [`OutbreakHMMProblem`](@ref), [`Wilber2022Data`](@ref) →
  [`hmm_observation_kernel`](@ref);
- [`Mosher2018Parameters`](@ref), [`Mosher2018Problem`](@ref) →
  [`occupancy_observation_kernel`](@ref);
- [`MultiEventFit`](@ref) → [`multistate_observation_kernel`](@ref);
- `SwabLoadDistribution` or `AbstractVector{<:SwabLoadDistribution}` (with keyword
  `n_swabs = 1`) → exact binomial positive-swab count channel using
  [`detection_probability`](@ref);
- Symbol tags `:occupancy`, `:hmm`, `:wilber2022`, `:multistate`, and `:swab_count`
  (`observation_kernel(:swab_count, prevalences, n_swabs; sensitivity = 1, specificity = 1)`)
  for direct parametric construction.

Requires `using FiniteKernels` (activates extension `ChytridiomycosisFiniteKernelsExt`).
"""
function observation_kernel end
