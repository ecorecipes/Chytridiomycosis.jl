# Phase D Wave 2 — Bridge 3 & Bridge 4 tests:
# - ChytridiomycosisFiniteKernelsExt observation functors (occupancy, HMM / Wilber 2022,
#   multistate CMR, swab-count) + Blackwell dominance & EVSI design comparison
# - Expanded ResilienceCore.linearise & equilibrium_state (Mitchell, Daversa, Doddington,
#   Espira, NestedChytridProblem)
# - model_coarsening_bound -> ResilienceCore.CoarseningBound

using Chytridiomycosis
using DecisionAnalysis
using FiniteKernels
using LinearAlgebra: eigvals
using OrdinaryDiffEqTsit5: ODEProblem
using Random: Xoshiro
using Test

@testset "Observation kernels, expanded linearise, and coarsening bounds" begin
    RC = Chytridiomycosis.ResilienceCore

    @testset "Occupancy observation kernels & Blackwell dominance" begin
        # Exact Rational preservation
        k1 = occupancy_observation_kernel(3 // 5, 1)
        k3 = occupancy_observation_kernel(3 // 5, 3)
        @test k1 isa FiniteKernel && k3 isa FiniteKernel
        @test eltype(k1) == Rational{Int} && eltype(k3) == Rational{Int}
        @test is_stochastic(k1; atol = 0) && is_stochastic(k3; atol = 0)
        @test axis_names(k1.dom) == [:occupancy]
        @test labels(first(factors(k1.dom))) == [:unoccupied, :occupied]
        @test labels(first(factors(k1.codom))) == [:d0, :d1]
        @test labels(first(factors(k3.codom))) == [:d0, :d1, :d2, :d3]

        M1 = kernel_matrix(k1)
        M3 = kernel_matrix(k3)
        @test M1 == Rational{Int}[1 2 // 5; 0 3 // 5]
        @test M3[:, 1] == Rational{Int}[1, 0, 0, 0]
        @test M3[:, 2] == Rational{Int}[(2 // 5)^3, 3 * (3 // 5) * (2 // 5)^2,
                                        3 * (3 // 5)^2 * (2 // 5), (3 // 5)^3]

        # Exact false-positive channel
        k3_fp = occupancy_observation_kernel(4 // 5, 3; fp_rate = 1 // 10)
        @test eltype(k3_fp) == Rational{Int}
        @test is_stochastic(k3_fp; atol = 0)
        @test kernel_matrix(k3_fp)[1, 1] == (9 // 10)^3

        # Exact Blackwell dominance: k3 garbles to k1 via exact hypergeometric Markov kernel G
        G = Rational{Int}[1 2 // 3 1 // 3 0; 0 1 // 3 2 // 3 1]
        @test G * kernel_matrix(k3) == kernel_matrix(k1)
        k1_fp = occupancy_observation_kernel(4 // 5, 1; fp_rate = 1 // 10)
        @test G * kernel_matrix(k3_fp) == kernel_matrix(k1_fp)

        # EVSI strictly improves with 3 visits vs 1 visit, and compares eDNA vs swab designs
        payoff = PayoffTable([:monitor, :treat], [:unoccupied, :occupied],
                             Rational{Int}[100 10; 70 75])
        prob = DecisionProblem(payoff, FiniteBelief([:unoccupied, :occupied], [1 // 2, 1 // 2]))
        e1 = Experiment(kernel_matrix(k1); signals = [:d0, :d1], states = [:unoccupied, :occupied])
        e3 = Experiment(kernel_matrix(k3); signals = [:d0, :d1, :d2, :d3],
                        states = [:unoccupied, :occupied])
        @test evsi(prob, e3) > evsi(prob, e1) > 0

        # Competing monitoring designs: high-sensitivity eDNA vs visual swabbing
        k_edna = occupancy_observation_kernel(9 // 10, 2; fp_rate = 1 // 20)
        k_swab = occupancy_observation_kernel(2 // 5, 2; fp_rate = 0)
        @test is_stochastic(k_edna; atol = 0) && is_stochastic(k_swab; atol = 0)
        e_edna = Experiment(kernel_matrix(k_edna); signals = [:d0, :d1, :d2],
                            states = [:unoccupied, :occupied])
        e_swab = Experiment(kernel_matrix(k_swab); signals = [:d0, :d1, :d2],
                            states = [:unoccupied, :occupied])
        @test evsi(prob, e_edna) > evsi(prob, e_swab)

        # Heterogeneous visit detection vector (exact Poisson-binomial)
        k_het = occupancy_observation_kernel([1 // 2, 3 // 5]; fp_rate = [0 // 1, 1 // 10])
        @test eltype(k_het) == Rational{Int} && is_stochastic(k_het; atol = 0)
        @test kernel_matrix(k_het)[:, 1] == Rational{Int}[9 // 10, 1 // 10, 0]
        @test kernel_matrix(k_het)[:, 2] == Rational{Int}[1 // 5, 1 // 2, 3 // 10]

        # Mosher 2018 two-species host-pathogen occupancy
        mp = Mosher2018Parameters(:mosher2018)
        km = occupancy_observation_kernel(mp)
        @test km isa FiniteKernel && is_stochastic(km)
        @test kernel_matrix(km) ≈ permutedims(detection_matrix(mp)[:, 1:4])
        @test occupancy_observation_kernel(Mosher2018Problem(mp)) == km
        @test observation_kernel(mp) == km
        @test observation_kernel(Mosher2018Problem(mp)) == km

        # Exact Rational Mosher2018Parameters
        mp_rat = Mosher2018Parameters(; ψA = 1 // 2, ψBA = 1 // 2, ψBa = 0 // 1,
                                      γA = 1 // 5, γAB = 1 // 10, γB = 1 // 10, γBA = 1 // 5,
                                      εA = 1 // 10, εAB = 1 // 5, εB = 1 // 10, εBA = 1 // 10,
                                      pA = 4 // 5, rA = 3 // 5, rBA = 7 // 10)
        km_rat = occupancy_observation_kernel(mp_rat)
        @test eltype(km_rat) == Rational{Int} && is_stochastic(km_rat; atol = 0)

        @test_throws ArgumentError occupancy_observation_kernel(0.5, 0)
        @test_throws ArgumentError occupancy_observation_kernel(1.2, 2)
    end

    @testset "HMM observation kernels (generic & Wilber 2022)" begin
        B = Rational{Int}[9 // 10 1 // 10; 1 // 4 3 // 4; 1 // 2 1 // 2]
        em = CategoricalEmission(B)
        kh = hmm_observation_kernel(em; states = [:U, :LP, :HP], observations = [:neg, :pos])
        @test eltype(kh) == Rational{Int} && is_stochastic(kh; atol = 0)
        @test kernel_matrix(kh) == permutedims(B)
        @test hmm_observation_kernel(permutedims(B); states = [:U, :LP, :HP],
                                     observations = [:neg, :pos], orientation = :columns) == kh
        @test observation_kernel(em; states = [:U, :LP, :HP], observations = [:neg, :pos]) == kh

        # Wilber 2022 outbreak-state HMM (exact rational & Float64)
        kw_low = hmm_observation_kernel(:wilber2022; n_swabs = 2, cutoff = 1 // 4)
        kw_hi = hmm_observation_kernel(:wilber2022; n_swabs = 12, cutoff = 1 // 4)
        @test eltype(kw_low) <: Rational && eltype(kw_hi) <: Rational
        @test is_stochastic(kw_low; atol = 0) && is_stochastic(kw_hi; atol = 0)
        @test size(kernel_matrix(kw_low)) == (4, 4)
        @test labels(first(factors(kw_low.dom))) == [:U, :LP, :HP, :E]
        @test labels(first(factors(kw_low.codom))) == [:U, :LP, :HP, :E]
        Mw = kernel_matrix(kw_low)
        @test Mw[:, 1] == [1, 0, 0, 0]
        @test Mw[:, 4] == [0, 0, 0, 1]
        # Exact undetected probability matches Wilber's integral normalised by ρ
        @test Float64(Mw[1, 2]) ≈ Chytridiomycosis._w22_undetected(2, 0.0, 0.25) / 0.25
        # More swabs -> strictly better diagonal classification accuracy on LP & HP
        @test kernel_matrix(kw_hi)[2, 2] > kernel_matrix(kw_low)[2, 2]
        @test kernel_matrix(kw_hi)[3, 3] > kernel_matrix(kw_low)[3, 3]

        # Direct dispatch on Wilber2022Data and OutbreakHMMProblem (synthetic minimal data)
        syn = Wilber2022Data([1], 2004:2006, [0 1 2], [5 5 5], [0 1 3],
                             zeros(1, 3), zeros(1, 3), zeros(1, 3), fill(0.5, 1, 3),
                             falses(1, 3), ones(1, 3, 4),
                             (abundance = (mean = 0.0, sd = 1.0),
                              temperature = (mean = 0.0, sd = 1.0),
                              snow = (mean = 0.0, sd = 1.0)),
                             0.25, :exact, :presence)
        ohmm = OutbreakHMMProblem(syn; model = :full)
        kw_data = hmm_observation_kernel(syn; n_swabs = 8)
        kw_prob = hmm_observation_kernel(ohmm; n_swabs = 8)
        @test is_stochastic(kw_data) && kw_data == kw_prob
        @test observation_kernel(ohmm; n_swabs = 8) == kw_prob
        @test observation_kernel(:wilber2022; n_swabs = 2, cutoff = 1 // 4) == kw_low
    end

    @testset "Multistate capture-recapture & swab-count observation kernels" begin
        # 2 alive states (uninfected, infected), 3 seen events (unclassified, uninfected, infected)
        p_det = Rational{Int}[3 // 5, 4 // 5]
        classify = Rational{Int}[1 // 5 4 // 5 0;
                                 1 // 4 1 // 20 7 // 10]
        km_alive = multistate_observation_kernel(p_det, classify)
        @test eltype(km_alive) == Rational{Int} && is_stochastic(km_alive; atol = 0)
        @test size(kernel_matrix(km_alive)) == (4, 2)
        @test labels(first(factors(km_alive.dom))) == [:uninfected, :infected]
        @test labels(first(factors(km_alive.codom))) ==
              [:unobserved, :observed_unclassified, :observed_uninfected, :observed_infected]
        @test kernel_matrix(km_alive) == permutedims(multievent_emission(p_det, classify)[1:2, :])

        km_dead = multistate_observation_kernel(p_det, classify; include_dead = true)
        @test size(kernel_matrix(km_dead)) == (4, 3)
        @test labels(first(factors(km_dead.dom))) == [:uninfected, :infected, :dead]
        @test kernel_matrix(km_dead)[:, 3] == Rational{Int}[1, 0, 0, 0]
        @test kernel_matrix(km_dead) == permutedims(multievent_emission(p_det, classify))

        # Unified dispatcher for multistate and swab-count
        @test observation_kernel(:multistate, p_det, classify) == km_alive
        ksw = observation_kernel(:swab_count, Rational{Int}[0, 1 // 4, 3 // 4], 4;
                                 sensitivity = 9 // 10, specificity = 19 // 20,
                                 states = [:U, :LP, :HP])
        @test eltype(ksw) == Rational{Int} && is_stochastic(ksw; atol = 0)
        @test size(kernel_matrix(ksw)) == (5, 3)

        # SwabLoadDistribution dispatcher
        d_low = SwabLoadDistribution(0.2, [1.0], [2.0], [1.0]; σ = 0.2, lod = 10.0)
        d_high = SwabLoadDistribution(0.8, [3.0], [4.0], [1.0]; σ = 0.2, lod = 10.0)
        ksd = observation_kernel([d_low, d_high]; n_swabs = 3, states = [:low, :high])
        @test is_stochastic(ksd) && size(kernel_matrix(ksd)) == (4, 2)
        ksd1 = observation_kernel(d_high; n_swabs = 2)
        @test is_stochastic(ksd1) && size(kernel_matrix(ksd1)) == (3, 2)
    end

    @testset "Expanded ResilienceCore.linearise & equilibrium_state" begin
        # 1. MitchellPondProblem
        pm = MitchellParameters(:mitchell2008)
        mprob = MitchellPondProblem(pm)
        um = equilibrium_state(mprob, :disease_free)
        @test um == [0.0, 0.0, 0.0, pm.K, 0.0]
        Jm = RC.linearise(mprob)
        @test Jm isa RC.ContinuousJacobian
        @test size(Jm.J) == (5, 5) && Jm.equilibrium == um
        Jm_ad = RC.linearise(ODEProblem(Chytridiomycosis.mitchell_rhs!, um, (0.0, 1.0), pm), um;
                             check = false)
        @test Jm.J ≈ Jm_ad.J atol = 1e-10
        @test Jm.J[5, 5] ≈ pm.γ - pm.μZ
        @test_throws ArgumentError equilibrium_state(mprob, :endemic)

        # 2. MultiHostPoolProblem (Daversa 2022)
        pd = DaversaParameters(:daversa2022)
        H0 = [10.0, 10.0, 10.0]
        dprob = MultiHostPoolProblem(pd, H0)
        ud = equilibrium_state(dprob, :disease_free)
        @test length(ud) == 7 && ud[1:3] == H0 && all(iszero, ud[4:7])
        Jd = RC.linearise(dprob)
        @test Jd isa RC.ContinuousJacobian && size(Jd.J) == (7, 7)
        Jd_ad = RC.linearise(to_ode_problem(dprob), ud)
        @test Jd.J ≈ Jd_ad.J atol = 1e-10
        # Infected block spectral abscissa has same sign as R0 - 1
        R0_d = basic_reproduction_number(pd, H0)
        @test (maximum(real, eigvals(Jd.J[4:7, 4:7])) > 0) == (R0_d > 1)

        # 3. DoddingtonODEProblem
        pdod = DoddingtonParameters(:doddington2013)
        dodprob = DoddingtonODEProblem(pdod)
        udod = equilibrium_state(dodprob, :disease_free)
        @test length(udod) == 14 && udod[1] == pdod.K && all(iszero, udod[2:14])
        Jdod0 = RC.linearise(dodprob; t = 0.0)
        @test Jdod0 isa RC.ContinuousJacobian && size(Jdod0.J) == (14, 14)
        @test RC.isstable(Jdod0)
        Jdod_ad = RC.linearise(to_ode_problem(dodprob), udod; t = 0.4, check = false)
        @test RC.linearise(dodprob; t = 0.4).J ≈ Jdod_ad.J atol = 1e-10

        # 4. OverlappingHabitatProblem (Espira 2022)
        pe = espira_parameters_from_efficiencies(0.5, 0.5, 0.8; θ₂ = 0.5)
        eprob = OverlappingHabitatProblem(pe)
        ue = equilibrium_state(eprob, :disease_free)
        @test length(ue) == 8 && ue[1:2] == [pe.N[1], pe.N[2]] && all(iszero, ue[3:8])
        Je = RC.linearise(eprob)
        @test Je isa RC.ContinuousJacobian && size(Je.J) == (8, 8)
        Je_ad = RC.linearise(to_ode_problem(eprob), ue)
        @test Je.J ≈ Je_ad.J atol = 1e-10
        inf_e = [3, 4, 7, 8]
        @test (maximum(real, eigvals(Je.J[inf_e, inf_e])) > 0) ==
              (community_reproduction_number(pe) > 1)

        # 5. NestedChytridProblem
        ps = SchmidtParameters(:schmidt2017)
        for bio in (ChytridBiology(),
                    ChytridBiology(latent = true),
                    ChytridBiology(latent = true, load = true, environment = true,
                                   larvae = true, larval_infection = true, carry_over = 0.5))
            nprob = NestedChytridProblem(ps, bio)
            un = equilibrium_state(nprob, :disease_free)
            @test un == Chytridiomycosis.nested_disease_free(ps, bio)
            du = zeros(17)
            Chytridiomycosis.nested_rhs!(du, un, (ps, bio, MicrobiomeTreatment(), 0.0, Ref(0.0)), 0.0)
            @test maximum(abs, du) < 1e-12
            Jn = RC.linearise(nprob)
            @test Jn isa RC.ContinuousJacobian && size(Jn.J) == (17, 17)
            infected = vcat([Chytridiomycosis.nested_index(s, 1, k) for s in 1:2 for k in 2:4],
                            [Chytridiomycosis.NESTED_Z])
            @test maximum(real, eigvals(Jn.J[infected, infected])) ≈
                  invasion_growth_rate(ps, bio) atol = 1e-4
        end
        # Schmidt SLI subblock agreement for ChytridBiology(latent = true)
        nprob_sli = NestedChytridProblem(ps, ChytridBiology(latent = true))
        Jn_sli = RC.linearise(nprob_sli)
        idx_sli = [Chytridiomycosis.nested_index(2, 1, 1),
                   Chytridiomycosis.nested_index(2, 1, 2),
                   Chytridiomycosis.nested_index(2, 1, 4)]
        @test Jn_sli.J[idx_sli, idx_sli] ≈
              RC.linearise(SchmidtSLIProblem(ps); state = :disease_free).J atol = 1e-5
    end

    @testset "NestedChytridProblem model_coarsening_bound (Bridge 3)" begin
        ps = SchmidtParameters(:schmidt2017)
        bio_full = ChytridBiology(latent = true, load = true, environment = true)
        bio_mid = ChytridBiology(latent = true)
        bio_min = ChytridBiology()

        p_full = NestedChytridProblem(ps, bio_full; tspan = (0.0, 5.0))
        p_mid = NestedChytridProblem(ps, bio_mid; tspan = (0.0, 5.0))
        p_min = NestedChytridProblem(ps, bio_min; tspan = (0.0, 5.0))

        # Self-comparison yields exact zero bound
        b_zero = model_coarsening_bound(p_full, p_full)
        @test b_zero isa RC.CoarseningBound
        @test b_zero.error_bound == 0.0 && b_zero.metric === :tv

        # Full vs minimal surrogate: TV, L1, spectral
        b_tv = model_coarsening_bound(p_full, p_min; fine_model = :full_nested,
                                      coarse_model = :si_surrogate)
        b_l1 = model_coarsening_bound(p_full, p_min; metric = :l1, fine_model = :full_nested,
                                      coarse_model = :si_surrogate)
        b_sp = model_coarsening_bound(p_full, p_min; metric = :spectral, fine_model = :full_nested,
                                      coarse_model = :si_surrogate)
        @test 0.0 < b_tv.error_bound <= 1.0
        @test b_l1.error_bound ≈ 2.0 * b_tv.error_bound
        @test b_sp.error_bound ≈
              abs(invasion_growth_rate(ps, bio_full) - invasion_growth_rate(ps, bio_min))

        # Compositional triangle inequality via ResilienceCore.compose_bounds
        b_fm = model_coarsening_bound(p_full, p_mid; fine_model = :full, coarse_model = :mid)
        b_mc = model_coarsening_bound(p_mid, p_min; fine_model = :mid, coarse_model = :min)
        b_chain = RC.compose_bounds(b_fm, b_mc)
        @test b_chain.fine_model === :full && b_chain.coarse_model === :min
        @test b_tv.error_bound <= b_chain.error_bound + 1e-10

        # Shorthand constructor & provenance ledger emission
        b_short = model_coarsening_bound(ps, bio_full, bio_min; tspan = (0.0, 5.0))
        @test b_short.error_bound ≈ b_tv.error_bound
        ledger = RC.derivation_ledger(b_tv)
        @test length(ledger.events) == 1 && ledger.events[1].kind === :approximate
        @test ledger.events[1].error_bound == b_tv.error_bound
    end
end
