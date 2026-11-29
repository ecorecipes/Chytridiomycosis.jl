# Nested and stochastic models

```@meta
CurrentModule = Chytridiomycosis
```

!!! note "New models"
    These models are new work in this package, not published results.

One host–pathogen–microbiome model in which each piece of biology is a switch, anchored on
Schmidt et al. (2017), and its stochastic version. Both draw on one list of transitions, so
they cannot disagree.

```@docs
ChytridBiology
NestedChytridProblem
invasion_growth_rate
StochasticNestedProblem
```

## Declarative Catlab pullback stratification

The 48-model family of [`NestedChytridProblem`](@ref) also decomposes declaratively into
independent typed factors (`Disease ×_B Stage ×_B Treatment`) over a shared 2-type base net
(`[:host, :env]`), plus composable multi-species, seasonal, and spatial extensions.
[`NestedStratificationSpec`](@ref) and [`chytrid_stratification_spec`](@ref) work without
Catlab; loading `CategoricalPopulationDynamics` activates the genuine Catlab pullback methods
below.

```@docs
NestedStratificationSpec
chytrid_stratification_spec
ChytridPullbackModel
chytrid_type_net
chytrid_disease_factor
chytrid_stage_factor
chytrid_treatment_factor
chytrid_species_factor
chytrid_season_factor
chytrid_patch_factor
chytrid_pullback_model
chytrid_pullback_rhs!
chytrid_pullback_invasion_growth_rate
```

## Surrogate coarsening bounds

[`model_coarsening_bound`](@ref) emits a Catlab-free `ResilienceCore.CoarseningBound`
comparing a detailed [`NestedChytridProblem`](@ref) against a reduced surrogate in total
variation, ℓ¹, or spectral invasion-rate distance, ready for downstream compositional
fidelity bounds.

```@docs
model_coarsening_bound
```
