"""
    Chytridiomycosis

Models of amphibian chytridiomycosis (*Batrachochytrium dendrobatidis*, Bd, and
*B. salamandrivorans*, Bsal) in three categories: reference implementations of published models,
checked against the papers by validation targets; modified versions of published models; and new
models. Results from the last two are not published results. Published parameter values come
from a compendium that records units and provenance.
"""
module Chytridiomycosis

using CommonSolve: CommonSolve, solve
using LinearAlgebra: eigvals, diag
using OrdinaryDiffEqTsit5: Tsit5
using SciMLBase: SciMLBase, ODEProblem, VectorContinuousCallback, DiscreteCallback
using Distributions: Beta, Binomial, DiscreteNonParametric, LogNormal, NegativeBinomial, Normal,
    Poisson, logcdf, logpdf
using Random: Random, AbstractRNG
using Dates: Date, @dateformat_str
using LogDensityProblems: LogDensityProblems
using TOML
using ResilienceCore: ResilienceCore, ContinuousJacobian
using DynamicalResilience: DynamicalResilience
using EcologicalMonitoring: EcologicalMonitoring
import EcologicalMonitoring: detection_probability
using IntegralProjectionModels: IntegralProjectionModels
using StructuredPopulationCore: StructuredPopulationCore, ContinuousDomain, DiscreteDomain,
                                ProductDomain
import StructuredPopulationCore: to_ode_problem, to_discrete_problem, meshpoints,
                                 stable_distribution
using WildlifeEpidemiology: WildlifeEpidemiology
import WildlifeEpidemiology: next_generation_matrix

@doc """
    to_ode_problem(prob)

The `SciMLBase.ODEProblem` that `solve(prob)` integrates, for the problems that lower to a
single ODE: [`SchmidtSLIProblem`](@ref), [`BriggsLoadProblem`](@ref),
[`LoadTippingProblem`](@ref), [`LoadTipping`](@ref) (one host, pool fixed), [`BsalLarvalProblem`](@ref),
[`MultiHostPoolProblem`](@ref) (with its inoculation callback),
[`ZoosporePersistenceProblem`](@ref), [`RefugiaODEProblem`](@ref),
[`SeasonalBsalProblem`](@ref) (with its inflow switch times as `tstops`),
[`TransmissionSLIProblem`](@ref), [`SusceptibleChainProblem`](@ref),
[`CohabitationProblem`](@ref), [`DrawertODEProblem`](@ref),
[`BsalStageTemperatureProblem`](@ref), [`DoddingtonODEProblem`](@ref) (with its overwintering,
ageing and introduction callbacks), [`OverlappingHabitatProblem`](@ref) and
[`LoucaDOIProblem`](@ref) (method of lines over
DOI bins, with exposure, disturbance and end-of-run callbacks). Use it to solve with
other options or to pass the model to other SciML tools.
""" to_ode_problem

include("compendium.jl")
include("models/schmidt2017.jl")
include("models/briggs2010.jl")
include("models/briggs2010_seasonal.jl")
include("models/mitchell2008.jl")
include("novel/load_bdi.jl")
include("novel/load_tipping.jl")
include("novel/bsal_larval.jl")
include("novel/toad_postmetamorphic.jl")
include("novel/microbiome_treatment.jl")
include("novel/microbiome_treatment_stages.jl")
include("novel/microbiome_abundance.jl")
include("novel/frog_stochastic.jl")
include("novel/nested.jl")
include("novel/nested_stochastic.jl")
include("fitting/knapp2022.jl")
# Schmidt spatial, Briggs stages
include("models/schmidt2017_spatial.jl")
include("models/briggs2010_stages.jl")

# Phase 0 foundations
include("models/woodhams2008.jl")
include("units.jl")
include("thermal.jl")
include("validation.jl")
# Daversa et al. 2022: several host species sharing one zoospore pool
include("models/daversa2022.jl")

# Rumschlag et al. 2022 (needs the units layer)
include("models/zoospore_pool.jl")
include("models/rumschlag2022.jl")
include("fitting/rumschlag2022.jl")
# Doddington et al. 2013 midwife toads and a zoospore pool; Espira et al. 2022 two hosts with
# overlapping habitats and environmental transmission
include("models/doddington2013.jl")
include("models/espira2022.jl")
# Gajewski et al. 2021 and Sheets et al. 2021: Bd growth in culture against temperature
using Distributions: logccdf
include("models/gajewski2021.jl")
include("fitting/gajewski2021.jl")
include("models/sheets2021.jl")
include("fitting/sheets2021.jl")

# N5
using LinearAlgebra: svd, eigen, Symmetric, Diagonal
using Distributions: pdf
include("novel/swab_edna.jl")

# Miller et al. 2025 refugia CTMC
using Distributions: median, quantile
include("models/miller2025.jl")
include("fitting/miller2025_abc.jl")

# Bozzuto & Canessa 2019 seasonal Bsal model with a Floquet R0
include("models/bozzuto2019.jl")
# Bsal transmission functions: Malagon et al. 2020 and Tompros et al. 2022
include("models/bsal_transmission.jl")
include("fitting/malagon2020.jl")
include("fitting/tompros2022.jl")
# Drawert et al. 2017 stochastic individual-based Bd model with one-time interventions
include("models/drawert2017.jl")
include("models/drawert2017_decision.jl")
# Barnett et al. 2026 (bioRxiv preprint) agent-based model of imperfect Bd prophylaxis
include("models/barnett2026.jl")
using LinearAlgebra: cholesky, issuccess, norm, I
include("fitting/barnett2026.jl")
# Chowdhury et al. 2025 stage- and temperature-structured Bsal model of the eastern newt
include("models/chowdhury2025.jl")
# Integral projection models: generic machinery, and Wilber et al. 2016 Bd–R. muscosa IPM
using LinearAlgebra: LinearAlgebra, dot, mul!, logdet
using Distributions: UnivariateDistribution, cdf, ccdf, MvNormal
using SciMLBase: DiscreteProblem
include("ipm.jl")
include("ipm2d.jl")
include("models/wilber2016.jl")
include("fitting/wilber2016.jl")
# Wilber et al. 2017 hybrid IPM: zoospore pool, tadpoles, seasonality, demographic stochasticity
include("models/wilber2017.jl")
include("fitting/wilber2017.jl")
# NEW MODEL: two-trait IPM of Bd load and the load of an applied antifungal bacterium
include("novel/bacteria_ipm.jl")
include("fitting/bacteria_ipm.jl")
# Canessa et al. 2018 Bsal integral projection model and management actions
include("models/canessa2018.jl")
# Louca et al. 2014 DOI-distribution model of adults and tadpoles, Q_o and extinction risk
include("models/louca2014.jl")
# Load observation layer: qPCR units map, load likelihoods, Taylor's power law, operators
using Distributions: Gamma, Weibull, Exponential, TDist, logdiffcdf, mean, var,
    DiscreteUnivariateDistribution
include("observation/load_units.jl")
include("observation/load_likelihood.jl")
include("observation/load_taylor.jl")
include("observation/load_operators.jl")
# Generic HMM layer; Wilber et al. 2022 outbreak-state HMM and its companion analyses
using Distributions: Distributions, Cauchy, TDist
include("observation/hmm.jl")
include("models/wilber2022.jl")
include("fitting/wilber2022.jl")
# Multistate capture-recapture survival: generic multi-event / CTMC layer, Hollanders et al.
# 2023 (load-dependent mortality, robust design) and Palomar et al. 2023 (multi-event)
include("observation/multistate.jl")
include("models/hollanders2023.jl")
include("fitting/hollanders2023.jl")
include("models/palomar2023.jl")
include("fitting/palomar2023.jl")
# Woodhams et al. 2011: Briggs load model with adaptive immunity, treatments and culling
using SciMLBase: ContinuousCallback, CallbackSet
include("models/woodhams2011.jl")
# DiRenzo et al. 2014: log-linear mixed models of Bd intensity and zoospore output
using Distributions: std, Chisq
include("models/direnzo2014.jl")
include("fitting/direnzo2014.jl")
# Occupancy layer: single-season and dynamic multistate occupancy, two-species host-pathogen
# parameterisation; Mosher et al. 2018 (boreal toad-Bd) and Adams et al. 2010 (Bd occurrence)
include("observation/occupancy.jl")
include("models/mosher2018.jl")
include("fitting/mosher2018.jl")
include("models/adams2010.jl")
# Pradel (1996) temporal-symmetry model (robust design) and Hardy et al. 2023 boreal toads
include("observation/pradel.jl")
include("fitting/hardy2023.jl")
# Cook et al. 2022 stage-structured projection with itraconazole treatment of metamorphs
include("models/cook2022.jl")
# Disease-linked demography of Australian Litoria: Heard et al. 2024 (catch-curve survival,
# spatial metapopulation) and Turner et al. 2025 (age-classified PVA with watering scenarios)
include("models/heard2024.jl")
include("fitting/heard2024.jl")
include("models/turner2025.jl")
# Open-population capture–recapture (conditional Arnason–Schwarz, POPAN) and
# Brannelly et al. 2018 (Acris crepitans); covariate hurdle regression and Grear et al. 2025
using Dates: Dates
include("observation/cmr_open.jl")
include("models/brannelly2018.jl")
include("fitting/brannelly2018.jl")
include("observation/hurdle_regression.jl")
include("models/grear2025.jl")
include("fitting/grear2025.jl")
include("observation/kernels.jl")
include("resilience.jl")

export solve
export equilibrium_state
export observation_kernel, occupancy_observation_kernel, hmm_observation_kernel,
       multistate_observation_kernel, model_coarsening_bound
export ParameterRecord, compendium_sources, parameter_records, parameter_set
export SchmidtParameters, SchmidtSLIProblem, to_ode_problem, invasion_threshold,
       removal_fraction, basic_reproduction_number, endemic_equilibrium, hopf_threshold,
       wave_speed, scattered_colony_area, population_crash
export BriggsParameters, BriggsLoadProblem, transmission_rate, load_growth_rate,
       host_density_threshold
export BriggsStage, BriggsSeasonalParameters, BriggsSeasonalProblem, persistence_probability
export MitchellParameters, MitchellPondProblem
export ZoosporePool, pool_derivatives, pool_state, qpcr_zoospores, infectious_zoospores,
       viable_fraction
export RumschlagParameters, ZoosporePersistenceProblem, zoospore_lifespan, persistence_time,
       infection_probability, RumschlagCount, RumschlagTadpole, rumschlag2022_path,
       load_rumschlag2022, RumschlagModel, rumschlag_parameters, rumschlag_model_selection,
       rumschlag_covariance, rumschlag_summary
export Stinner, Logan10, SharpeSchoolfieldIkemoto, delayed_logistic, gajewski_curve,
       GajewskiParameters, optical_density, GajewskiRegime, GajewskiGrowthProblem,
       gajewski_prediction, regime_growth_rate, adjusted_limits, gajewski_summary
export gajewski2021_path, load_gajewski2021, GajewskiModel, GajewskiLogisticModel,
       gajewski_start, posterior_mode
export SheetsReading, sheets2021_path, load_sheets2021, SheetsGrowthModel, sheets_fits,
       sheets_tpc
export sheets_profile_interval
export LoadBDI, aggregation, load_distribution, mean_load, prevalence, infection_gain_rate,
       infection_loss_rate, swab, enzootic_pool, enzootic_load_distribution
export LoadTipping, LoadTippingProblem, pool_feedback, net_growth_rate, critical_immigration,
       tipping_regime, load_equilibria, critical_host_number, mean_time_to_runaway,
       low_state_distribution, pooled_load_equilibria, LoadTippingRecruitmentProblem
export BsalLarvalStage, BsalLarvalProblem, larval_reproduction_number, disease_free_larvae
export PostMetamorphicInfection, ToadStageProblem
export ProbioticLarvalProblem, ProbioticAbundanceProblem, StochasticFrogProblem
export ChytridBiology, NestedChytridProblem, invasion_growth_rate, StochasticNestedProblem,
       NestedStratificationSpec, ChytridPullbackModel, chytrid_stratification_spec,
       chytrid_type_net, chytrid_disease_factor, chytrid_stage_factor,
       chytrid_treatment_factor, chytrid_species_factor, chytrid_season_factor,
       chytrid_patch_factor, chytrid_pullback_model, chytrid_pullback_rhs!,
       chytrid_pullback_invasion_growth_rate
export KnappSwab, knapp2022_path, load_knapp2022, KnappLoadModel, parameter_names, predicted_loads,
    knapp_start, maximum_likelihood, profile_likelihood
export MicrobiomeTreatment, load_reducing_treatment, protection, protection_duration, reversion_rate, microbiome_reproduction_number,
       equilibrium_coverage, treatment_efficacy, mortality_reduction, effective_reproduction_number,
       critical_coverage, ProbioticSLIProblem, ProbioticPondProblem, ProbioticLoadProblem
# Schmidt spatial, Briggs stages
export SchmidtPDEProblem, SchmidtColonyProblem, front_position, front_speed
export BriggsLifeStages, BriggsStagedProblem, disease_free_stages

# Phase 0 foundations
export PathogenLoad, ZEPerSwab, ITS1CopiesPerSwab, Zoospores, SporangiaPerHost, load_value,
       convert_load, parameter_load, convert_rate, in_time_unit, survival_to_hazard,
       hazard_to_survival, time_unit
export ThermalPerformanceCurve, Briere, CardinalTPC, GaussianQuadratic, SharpeSchoolfield,
       Ratkowsky, PolynomialTPC, InterpolatedTPC, thermal_optimum, IsolateTPC, HostTPC,
       thermal_data, SeasonalTemperature, temperature_dependent
export WoodhamsParameters, intrinsic_growth_rate
export DaversaParameters, MultiHostPoolProblem, daversa_doses, species_reproduction_numbers,
       next_generation_matrix, daversa2022_path, MesocosmTank, load_daversa2022,
       observed_infected, predicted_infected, daversa_loglikelihood, tank_reproduction_numbers
export ValidationTarget, validation_targets, validation_target, reproduce, check_target
export DoddingtonParameters, DoddingtonODEProblem, DoddingtonStochasticProblem,
       doddington_outcome, doddington_outcomes, doddington_grid, excess_death_rate,
       doddington_exposure_trial
export EspiraParameters, OverlappingHabitatProblem, pickup_efficiency,
       community_reproduction_number, dilution_threshold, dilution_effect,
       espira_parameters_from_efficiencies

# N5
export BriggsMomentProblem, SurveyPond, SurveySample, SurveyObservation, SurveyModel,
       simulate_survey, sensitivity_rank, expected_information, observed_information,
       identifiable_combinations

# Bayesian Knapp fit
export KnappPosterior, knapp_prior, observed_swabs, pointwise_loglikelihood, psis_loo, waic,
       elpd_difference, turing_model

# Miller et al. 2025 refugia CTMC
export RefugiaParameters, RefugiaCTMCProblem, RefugiaODEProblem, transmissibility,
       refugia_initial_state, refugia_rates, refugia_stoichiometry, refugia_observation_weeks,
       RefugiaMesocosmData, miller2025_path, load_miller2025, load_miller2025_abc, loss_rate, RefugiaPrior,
       refugia_distance, refugia_abc, refugia_abc_summary

# Bozzuto & Canessa 2019 seasonal Bsal model
export BozzutoParameters, SeasonalBsalProblem, contact_scaling, contact_rate,
       transmission_probability, bsal_mortality, larval_inflow, disease_free_susceptibles,
       instantaneous_reproduction_number, averaged_reproduction_number, seasonal_factor,
       floquet_exponent, floquet_reproduction_number, target_proportion, floquet_elasticities,
       floquet_multipliers, periodic_reproduction_number
# Bsal transmission functions (Malagon et al. 2020; Tompros et al. 2022)
export TransmissionFunction, DensityDependent, FrequencyDependent, PowerLaw,
       QuadraticSaturation, StructuralSaturation, PrevalenceDependent, PrevalencePowerLaw,
       PrevalenceSaturation, HollingContact, infection_rate, force_of_infection,
       transmission_coefficient, TransmissionSLIProblem, SusceptibleChainProblem,
       susceptible_distribution, expected_susceptibles, MalagonParameters, contact_rate,
       CohabitationProblem, cohabitation_curve, final_size_reproduction_number,
       TomprosParameters, malagon2020_path, load_malagon2020, contact_means, contact_anova,
       fit_contact_function, fit_cohabitation, malagon_table_s1, tompros2022_path,
       TomprosTank, load_tompros2022, load_tompros_swabs, clean_infection_series,
       tompros_status, tompros_counts, TomprosModel, transmission_function,
       tompros_model_selection, likelihood_interval, tompros_negloglik
# Drawert et al. 2017 stochastic individual-based Bd model
export DrawertParameters, DrawertIBMProblem, DrawertODEProblem, DrawertIntervention,
       drawert_interventions, drawert_variant, model_variant, encystment_probability,
       sporangium_loss_rate, nondimensional_parameters, nondimensional_ranges,
       nondimensional_distance, equilibrium_load_ratio, drawert2017_path, load_drawert2017,
       load_drawert2017_reproduction, drawert2017_draws, drawert_run_seed, load_drawert_decisions,
       load_drawert_decision_draws, drawert_outcome_table, drawert_survey_study,
       survey_loglikelihood,
       drawert_summary, outcome_class, survival_group, intervention_effect
# Barnett et al. 2026 (bioRxiv preprint) agent-based model of imperfect Bd prophylaxis
export BarnettParameters, BarnettVaccine, barnett_vaccine, BarnettABMProblem, barnett_summary,
       barnett_relative_change, barnett2026_path, load_barnett2026,
       BarnettBACIModel
# Chowdhury et al. 2025 stage- and temperature-structured Bsal model
export ChowdhuryParameters, BsalStageTemperatureProblem, chowdhury_scenarios,
       stage_transmission_rates, stage_totals, stage_decline_time, stage_disease_free_state,
       stage_next_generation_matrix, stage_reproduction_numbers, stage_elasticities
# Integral projection models (generic) and Wilber et al. 2016
export IPMMesh, meshpoints, meshwidth, meshedges, IPMKernel, DiscretizedIPM, discretize,
       projection_matrix, population_growth_rate, stable_distribution, sensitivity_matrix,
       elasticity_matrix, absorption_times, eviction, mesh_convergence, load_summary
export WilberParameters, LoadTransmission, BdIPMProblem, BdIPMSolution, to_discrete_problem,
       stable_load_distribution, mean_time_to_death, vital_rate_elasticities, wilber2016_path,
       load_wilber2016, WilberFit, fit_wilber2016, WilberRegression, growth_rate_bootstrap
# IPM additions (environmental reservoir, demographic stochasticity) and Wilber et al. 2017
export reservoir_reproduction_number, demographic_projection, demographic_projection!
export Wilber2017Parameters, zoospore_survival, annual_demography_matrix, HybridIPMProblem,
       HybridIPMSolution, hybrid_summary, wilber2017_temperature, extinction_curve, stasis_load,
       extinction_sensitivity, sensitivity_weights, wilber2017_path, load_wilber2017,
       Wilber2017Transmission, Wilber2017Regression, posterior_summary, posterior_draws
# Two-trait IPM layer and the NEW Bd–bacteria IPM (Bd load and applied J. lividum load)
export IPMMesh2D, BacteriaIPMParameters, BacteriaIPMProblem, BacteriaIPMSolution,
       bacteria_ipm_summary, joint_load_distribution, KnappJointModel, knapp_joint_params,
       knapp_joint_start
# Canessa et al. 2018 Bsal integral projection model and management actions
export CanessaDraw, canessa2018_path, load_canessa2018, CanessaAction, canessa_actions,
       canessa_action, canessa_growth_coefficients, CanessaParameters, canessa_survival,
       canessa_transmission, canessa_initial_load, canessa_growth_mean, canessa_growth_variance,
       CanessaIPMProblem, canessa_density_ratio, canessa_cohort_survival, canessa_dispersal,
       canessa_ensemble, canessa_summary, canessa_outcome_table, CanessaSIParameters,
       CanessaSIProblem,
       required_reduction, final_size_transmission, final_density_ratio
# Louca et al. 2014 DOI-distribution model and Monte Carlo extinction risk
export LoucaParameters, LoucaDOIProblem, tadpoles_tolerate, louca_breeding_shape,
       louca_breeding_rate, louca_transmission, louca_fecundity_factor,
       louca_metamorphosis_success, louca_base_mortality, louca_disease_mortality,
       louca_load_rates, louca_load_speed, louca_within_host_capacity, louca_within_host_loss,
       louca_competition, louca_turnover, reproduction_quotient, louca_jacobian,
       louca_growth_rate, louca_tolerance_from_slope, louca_survival_curve,
       louca_transmission_from_growth, louca_endemic_transmission, louca_outcome,
       louca_ranges, louca_sample, louca_monte_carlo, louca_risk_effects,
       louca_outcome_probabilities, louca2014_path, load_louca2014
# Load observation layer
export QPCRStandardCurve, qpcr_efficiency, standard_quantity, cycle_threshold, longo_strains,
       strain_copy_number, restandardize, dsdna_mass, genome_equivalents, shed_viability,
       LoadHurdleModel, hurdle_distribution, fit_positive_loads, compare_load_families,
       TaylorPowerLawProblem, load_moments, SchrockGroup, schrock2024_path, load_schrock2024,
       schrock_taylor_slopes, schrock_family_fractions, SwabLoadDistribution, detection_probability, swab_logpdf,
       swab_loglikelihood, swab_distribution
# Generic hidden Markov models
export hmm_forward, hmm_loglikelihood, hmm_backward, hmm_posterior, hmm_viterbi, hmm_sample,
       CategoricalEmission, emission_likelihoods, CovariateTransitions, HMMLogDensity
# Wilber et al. 2022 outbreak-state HMM, decline regression and path analysis
export wilber2022_path, Wilber2022Data, wilber2022_data, wilber2022_emission,
       OutbreakHMMProblem, Wilber2022Parameters, wilber2022_parameters,
       outbreak_transition_matrix, outbreak_rates, outbreak_sequences,
       outbreak_state_probabilities, outbreak_viterbi, OutbreakHMMFit, looic,
       wilber2022_effect, wilber2022_fit, Wilber2022DeclineProblem, Wilber2022DeclineFit,
       decline_effect, predicted_decline, wilber2022_decline, wilber2022_path_analysis
# Multistate capture-recapture survival (generic layer, Hollanders 2023, Palomar 2023)
export ctmc_transition, infection_generator, survival_transition, multievent_emission,
       robust_design_likelihoods, quasistationary_distribution, MultiEventStructure,
       MultiEventProblem, multievent_parameters, simulate_capture_histories, MultiEventFit,
       qaic
export hollanders2023_path, Hollanders2023Data, load_hollanders2023,
       hollanders2023_summary_data, load_hazard_ratio, hollanders2023_draws_path,
       hollanders2023_posterior, CTMultistateProblem, hollanders2023_load_model,
       CTMultistateFit, hollanders2023_start, hollanders2023_summary, hollanders2023_fit,
       hollanders2023_refit_path
export palomar2023_structure, palomar2023_models, palomar2023_parameters,
       palomar2023_implied_prevalence, palomar2023_model_selection,
       palomar2023_swabbing_experiment
# Occupancy models (generic layer, Mosher 2018, Adams 2010)
export occupancy_loglikelihood, occupancy_mle, dynamic_occupancy_loglikelihood,
       simulate_dynamic_occupancy, two_species_initial, two_species_transition,
       two_species_detection, two_species_code, two_species_records
export Mosher2018Parameters, Mosher2018Problem, initial_state, transition_matrix,
       detection_matrix, simulate_mosher2018, Mosher2018Data, mosher2018_path,
       Mosher2018Model, mosher2018_site_parameters, mosher2018_loglikelihood
export load_mosher2018, mosher2018_models, mosher2018_model, mosher2018_model_selection,
       mosher2018_parameters_at
export finite_population_occurrence
export SingleSeasonOccupancyModel, adams2010_coefficients, adams2010_odds_ratio,
       adams2010_occupancy

# Woodhams et al. 2011 adaptive immunity and treatments
export ImmuneFrogParameters, FrogTreatment, ConstantPoolFrogProblem, infection_fraction,
       constant_pool_load, time_to_lethal_load, constant_pool_equilibria,
       ImmunePopulationParameters, DensityReduction, ImmunePopulationProblem
# DiRenzo et al. 2014 log-linear load and zoospore output trajectories
export DiRenzoParameters, direnzo_trajectory, daily_percent_increase, direnzo_t_statistic,
       DiRenzoSeries, DiRenzoLoadModel, direnzo_covariance, DiRenzoFrog, direnzo2014_path,
       load_direnzo2014, direnzo_summary, direnzo_logrank
# Pradel temporal-symmetry model and Hardy et al. 2023
export PradelGroup, pradel_capture_probability, pradel_loglikelihood, pradel_abundance,
       PradelProblem, PradelFit, pradel_se, pradel_derived, pradel_coefficient, simulate_pradel
export hardy2023_path, Hardy2023Site, load_hardy2023, hardy2023_captures, hardy2023_problem,
       hardy2023_fit, hardy2023_model_set, hardy2023_summary
export CookParameters, CookProjectionProblem, CookProjectionSolution, cook_growth_rate,
       cook_treatment_grid, cook_projection_matrix
export HeardParameters, heard_scenario_grid, heard_projection_matrix, heard_survival_sd,
       heard_lambda, HeardMetapopulationProblem, HeardMetapopulationSolution, heard_persistence,
       heard_persistence_grid, heard2024_path, heard2024_landscapes
export HeardAgeRecord, load_heard2024, HeardCatchCurve, heard_loglikelihood, heard_survival,
       HeardCatchCurveFit, heard_survival_summary
export TurnerParameters, turner_egg_multiplier, turner_juvenile_multiplier,
       turner_tadpole_multiplier, turner_egg_ceiling, turner_watering_sequence, turner2025_path,
       load_turner2025, load_turner2025_survival_array, turner2025_archive_path,
       TurnerPVAProblem, TurnerPVASolution, turner_extinction_probability,
       turner_minimum_population
export turner_quasi_extinction_probability
# Open-population capture–recapture layer (conditional Arnason–Schwarz, POPAN)
export ArnasonSchwarzProblem, ArnasonSchwarzFit, arnason_schwarz_parameters, PopanProblem,
       PopanFit, popan_parameters, akaike_weights
# Brannelly et al. 2018 multistate CMR and POPAN (Acris crepitans)
export brannelly2018_path, Brannelly2018Data, load_brannelly2018, brannelly2018_summary,
       brannelly2018_structure, brannelly2018_models, brannelly2018_popan_models,
       brannelly2018_parameters, brannelly2018_fit, brannelly2018_model_selection,
       brannelly2018_survival, brannelly2018_popan
# Hurdle regression layer and Grear et al. 2025 pan-amphibian hurdle model
export HurdleRegressionProblem, hurdle_coefficients, posterior_mode, phylogenetic_correlation
export grear2025_path, Grear2025Data, load_grear2025, grear2025_summary,
       grear2025_phylogeny_path, grear2025_phylogeny, Grear2025Problem, grear2025_fit,
       grear2025_temperature_optimum
export grear2025_impute, grear2025_printed_intervals, grear2025_coefficient_check

end # module Chytridiomycosis
