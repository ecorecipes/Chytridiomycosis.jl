# Ecosystem unification & delegation parity tests (Track B.4a):
# Verify that Chytridiomycosis's thermal/NGM, observation/channel, 1D & 2D IPM, and
# DecisionAnalysis primitives delegate cleanly to WildlifeEpidemiology, EcologicalMonitoring,
# IntegralProjectionModels, and StructuredPopulationCore with matching numerical results and
# zero export clashes.

using Chytridiomycosis
using CommonSolve: CommonSolve
using DecisionAnalysis
using Distributions: Normal, mean, pdf
using EcologicalMonitoring: EcologicalMonitoring
using FiniteKernels: FiniteKernel, kernel_matrix
using IntegralProjectionModels: IntegralProjectionModels
using LogDensityProblems: LogDensityProblems
using Random: Xoshiro
using StructuredPopulationCore: StructuredPopulationCore, ContinuousDomain, DiscreteDomain,
    ProductDomain
using Test
using WildlifeEpidemiology: WildlifeEpidemiology

@testset "Ecosystem unification & delegation parity" begin
    C = Chytridiomycosis
    WE = WildlifeEpidemiology
    EM = EcologicalMonitoring
    IPM = IntegralProjectionModels
    SPC = StructuredPopulationCore

    @testset "Unified verb identities (zero export clashes)" begin
        @test C.next_generation_matrix === WE.next_generation_matrix
        @test C.detection_probability === EM.detection_probability
        @test C.meshpoints === SPC.meshpoints
        @test C.stable_distribution === SPC.stable_distribution
        @test C.stable_distribution === IPM.stable_distribution
        @test C.to_ode_problem === SPC.to_ode_problem
        @test C.to_discrete_problem === SPC.to_discrete_problem
        @test C.solve === CommonSolve.solve
    end

    @testset "Thermal & NGM delegation (WildlifeEpidemiology)" begin
        @test ThermalPerformanceCurve <: WE.AbstractTPC

        # Brière <-> WildlifeEpidemiology.BriereTPC
        b = Briere(; Tmin = 2.0, Topt = 18.0, Tmax = 27.0, rmax = 1.0)
        b_we = WE.BriereTPC(b)
        @test b_we isa WE.BriereTPC
        for T in (-2.0, 0.0, 2.0, 8.5, 18.0, 24.3, 27.0, 31.0)
            @test b(T) == WE.evaluate_tpc(b_we, T)
            @test WE.evaluate_tpc(b, T) == WE.evaluate_tpc(b_we, T)
        end
        @test thermal_optimum(b) == WE.tpc_optimum(b_we).Topt
        @test WE.tpc_optimum(b) == WE.tpc_optimum(b_we)
        @test WE.tpc_derivative(b, 12.0) ≈ WE.tpc_derivative(b_we, 12.0) rtol = 1.0e-12
        @test b(big"18.0") isa BigFloat

        # GaussianQuadratic <-> GaussianTPC (rising) + QuadraticTPC (falling)
        gq = GaussianQuadratic(; rmax = 2.0, Topt = 20.0, σ = 3.0, CTmax = 26.0)
        g_we = WE.GaussianTPC(2.0, 20.0, sqrt(2.0) * 3.0)
        q_we = WE.QuadraticTPC(2.0 / 36.0, 14.0, 26.0)
        for T in (5.0, 14.0, 20.0)
            @test gq(T) == WE.evaluate_tpc(g_we, T)
        end
        for T in (21.5, 24.0, 26.0, 30.0)
            @test gq(T) == WE.evaluate_tpc(q_we, T)
        end
        @test thermal_optimum(gq) == WE.tpc_optimum(g_we).Topt == 20.0
        @test WE.tpc_derivative(gq, 15.0) ≈ WE.tpc_derivative(g_we, 15.0) rtol = 1.0e-12

        # SharpeSchoolfield (high-T) <-> SharpeSchoolfieldTPC
        ss = SharpeSchoolfield(; r_ref = 1.0, E = 0.65, Eh = 3.0, Th = 30.0, Tref = 20.0)
        ss_we = WE.SharpeSchoolfieldTPC(ss)
        @test ss_we isa WE.SharpeSchoolfieldTPC
        for T in (4.0, 15.0, 20.0, 28.0, 35.0)
            @test ss(T) == WE.evaluate_tpc(ss_we, T)
        end
        @test thermal_optimum(ss) == WE.tpc_optimum(ss_we).Topt
        @test WE.tpc_derivative(ss, 20.0) ≈ WE.tpc_derivative(ss_we, 20.0) rtol = 1.0e-12
        ssl = SharpeSchoolfield(; r_ref = 1.0, E = 0.65, Eh = 3.0, Th = 30.0, El = 2.0, Tl = 5.0)
        @test_throws ArgumentError WE.SharpeSchoolfieldTPC(ssl)

        # Native WildlifeEpidemiology TPCs work with thermal_optimum, IsolateTPC, HostTPC
        @test thermal_optimum(b_we) == WE.tpc_optimum(b_we).Topt
        @test thermal_optimum(g_we) == 20.0
        @test thermal_optimum(q_we) == 20.0
        @test thermal_optimum(ss_we) == WE.tpc_optimum(ss_we).Topt
        # Bounded range fallback when global optimum lies outside range
        @test thermal_optimum(b; range = (2.0, 10.0)) ≈ 10.0 atol = 1.0e-4
        iso_we = IsolateTPC("Bd", "test", "GPL", "r", b_we, :none)
        host_we = HostTPC("Rana muscosa", "immune", g_we, :none)
        @test iso_we(18.0) == b_we(18.0) && host_we(20.0) == 2.0

        # Next-generation matrix delegation (Daversa 2022, Espira 2022, Chowdhury 2025)
        pd = DaversaParameters(:daversa2022)
        H = [4.0, 4.0, 4.0]
        nd = next_generation_matrix(pd, H)
        @test nd.R0 ≈ sum(species_reproduction_numbers(pd, H)) rtol = 1.0e-12
        pe = EspiraParameters(;
            N = (100, 50), γ = (0.1, 0.2), κ = (2.0, 1.0),
            ρ = (0.01, 0.05), π = (0.02, 0.005), α = (5.0, 3.0),
            ε = (2.0, 1.0), θ = (0.25, 0.5), μ = 0.5
        )
        Ke_full = next_generation_matrix(pe; reduced = false)
        @test size(Ke_full) == (4, 4)
        @test next_generation_matrix(pe; reduced = true) == Ke_full[1:2, 1:2]
        pc = ChowdhuryParameters(:chowdhury2025; temperature = 14.0, K = 5.0)
        nc = stage_next_generation_matrix(pc)
        ngm_direct = WE.next_generation_matrix(nc.F, nc.V)
        @test nc.K == ngm_direct.K && nc.R0 == ngm_direct.r0
    end

    @testset "Observation & channel delegation (EcologicalMonitoring)" begin
        # Single-season occupancy likelihood parity
        Y = Union{Missing, Int}[1 0 1; 0 0 0; 0 1 missing; missing missing missing]
        data = EM.OccupancyData(Y)
        ψ, p = 0.65, 0.42
        @test occupancy_loglikelihood(Y, ψ, p) ≈
            EM.occupancy_loglikelihood(data, [log(ψ / (1 - ψ)), log(p / (1 - p))]) rtol = 1.0e-13
        # Boundary probabilities still supported cleanly
        @test occupancy_loglikelihood([1, 0], 1.0, 0.5) ≈ log(0.25)
        @test occupancy_loglikelihood([0, 0], 0.0, 0.5) == 0.0
        @test_throws ArgumentError occupancy_loglikelihood([2, 0], 0.5, 0.5)

        # occupancy_mle <-> EcologicalMonitoring.fit_occupancy
        rng = Xoshiro(42)
        N, K = 200, 4
        occ = rand(rng, N) .< 0.6
        Ys = [occ[i] && rand(rng) < 0.4 ? 1 : 0 for i in 1:N, j in 1:K]
        m_chy = occupancy_mle(Ys)
        m_em = EM.fit_occupancy(Ys)
        @test m_chy.ψ == m_em.mean_psi
        @test m_chy.p == m_em.mean_p
        @test m_chy.se_ψ == m_em.mean_psi_se
        @test m_chy.se_p == m_em.mean_p_se
        @test m_chy.loglik == m_em.loglik
        @test m_chy.naive == m_em.naive_occupancy

        # SingleSeasonOccupancyModel backed by OccupancyData & fit_occupancy
        x = randn(rng, N)
        z = randn(rng, N, K)
        Xψ = hcat(ones(N), x)
        Xp = cat(ones(N, K), z; dims = 3)
        mod = SingleSeasonOccupancyModel(
            Ys, Xψ, Xp; ψnames = ["ψ0", "ψx"],
            pnames = ["p0", "pz"]
        )
        @test mod.data isa EM.OccupancyData
        θtest = [0.2, -0.3, -0.4, 0.5]
        @test LogDensityProblems.logdensity(mod, θtest) ==
            EM.occupancy_loglikelihood(mod.data, θtest)
        fit_mod = maximum_likelihood(mod)
        fit_em = EM.fit_occupancy(mod.data; maxiter = 2000, g_tol = 1.0e-6)
        @test fit_mod.θ == fit_em.coef
        @test fit_mod.se == fit_em.se
        @test fit_mod.loglik == fit_em.loglik

        # POPAN delegation parity
        rng_cmr = Xoshiro(99)
        Ntrue, Tn = 250, 5
        Hs = zeros(Int, Ntrue, Tn)
        for i in 1:Ntrue
            b = rand(rng_cmr, 1:Tn)
            alive = true
            for t in b:Tn
                t > b && (alive &= rand(rng_cmr) < 0.78)
                alive || break
                Hs[i, t] = rand(rng_cmr) < 0.45
            end
        end
        pfit_chy = solve(
            PopanProblem(
                Hs; survival = :constant, detection = :constant,
                entry = :time
            )
        )
        pfit_em = EM.fit_popan(
            Hs; phi = :constant, p = :constant, entry = :time,
            maxiter = 3000
        )
        @test pfit_chy.loglik ≈ pfit_em.loglik rtol = 1.0e-12
        @test pfit_chy.N ≈ pfit_em.N rtol = 1.0e-12
        @test pfit_chy.parameters.survival ≈ pfit_em.phi rtol = 1.0e-12
        @test pfit_chy.parameters.detection ≈ pfit_em.p rtol = 1.0e-12
        @test pfit_chy.parameters.entry ≈ pfit_em.b rtol = 1.0e-12

        # Pradel parity on standard single-group histories
        Hcap = Hs[[any(==(1), view(Hs, i, :)) for i in 1:Ntrue], :]
        pr_em = EM.fit_pradel(Hcap; phi = :constant, f = :constant, p = :constant)
        g = PradelGroup(Hcap)
        design = (φ = ones(Tn - 1, 1), f = ones(Tn - 1, 1), p = ones(Tn, 1))
        pr_chy = solve(PradelProblem([g], [design]))
        @test pr_chy.loglik ≈ pr_em.loglik rtol = 1.0e-6
        @test pr_chy.groups[1].φ[1] ≈ pr_em.phi[1] rtol = 1.0e-4
        @test pr_chy.groups[1].f[1] ≈ pr_em.f[1] rtol = 1.0e-4
        @test pr_chy.groups[1].p[1] ≈ pr_em.p[1] rtol = 1.0e-4

        # Detection probability unified verb on SwabLoadDistribution
        sw = SwabLoadDistribution(
            0.7, [1.0, 3.0], [2.0, 4.0], [0.4, 0.6]; σ = 0.2,
            lod = 10.0
        )
        @test EM.detection_probability(sw) == detection_probability(sw)

        # FiniteKernels occupancy channel delegation parity (exact Rational)
        k_chy = occupancy_observation_kernel(3 // 5, 3; fp_rate = 1 // 10)
        k_em = FiniteKernel(EM.occupancy_channel(3 // 5, 3; fp_rate = 1 // 10))
        @test kernel_matrix(k_chy) == kernel_matrix(k_em)
        @test eltype(k_chy) == Rational{Int}
        k_vec_chy = occupancy_observation_kernel(
            [1 // 2, 3 // 5];
            fp_rate = [0 // 1, 1 // 10]
        )
        k_vec_em = FiniteKernel(
            EM.occupancy_channel(
                [1 // 2, 3 // 5];
                fp_rate = [0 // 1, 1 // 10]
            )
        )
        @test kernel_matrix(k_vec_chy) == kernel_matrix(k_vec_em)
    end

    @testset "1D & 2D IPM delegation (StructuredPopulationCore & IntegralProjectionModels)" begin
        # 1D IPMMesh <-> ContinuousDomain
        m = IPMMesh(-5.0, 18.0, 40)
        @test m.domain isa ContinuousDomain{Float64}
        @test ContinuousDomain(m) === m.domain
        @test IPMMesh(m.domain) == m
        @test length(m) == SPC.n_states(m.domain) == 40
        @test meshwidth(m) == SPC.step_size(m.domain)
        @test meshedges(m) == SPC.bounds(m.domain)
        @test meshpoints(m) == SPC.meshpoints(m.domain)

        # discretize (midpoint, :none and :boundary) <-> PKernel + materialize
        pw = WilberParameters(:wilber2016; set = "deposited")
        kern = IPMKernel(pw; temperature = 16.0)
        for (ev_sym, ev_enum) in
            ((:none, IPM.NoCorrection), (:boundary, IPM.DiscreteExtrema))
            d = discretize(kern, m; integration = :midpoint, eviction = ev_sym)
            pk = IPM.PKernel(
                x -> kern.survival(x) * (1 - kern.loss(x)),
                C._DistGrowth(kern.growth), m.domain; eviction = ev_enum
            )
            @test d.P == IPM.materialize(pk)
        end

        # eviction <-> growth_tails
        ev = eviction(kern, m)
        g = C._DistGrowth(kern.growth)
        @test ev.growth == [sum(IPM.growth_tails(g, x, m.domain)) for x in meshpoints(m)]

        # projection_matrix <-> MegaKernel + materialize
        d = discretize(kern, m)
        φ = 0.35
        A = projection_matrix(d, φ)
        mk = IPM.MegaKernel(;
            states = (uninfected = DiscreteDomain([:S]), infected = m.domain),
            uninfected_to_uninfected = IPM.MatrixKernel(
                fill(
                    d.uninfected_survival *
                        (1 - φ), 1, 1
                )
            ),
            infected_to_uninfected = IPM.MatrixKernel(reshape(d.loss, 1, :)),
            uninfected_to_infected = IPM.MatrixKernel(
                reshape(
                    d.uninfected_survival *
                        φ .*
                        d.recruitment,
                    :, 1
                )
            ),
            infected_to_infected = IPM.MatrixKernel(d.P)
        )
        @test A == IPM.materialize(mk)

        # Eigenanalysis <-> IntegralProjectionModels / StructuredPopulationCore
        @test population_growth_rate(A) == IPM.lambda(A)
        @test stable_distribution(A) == SPC.stable_distribution(A)
        @test C.sensitivity_matrix(A) == IPM.sensitivity(A)
        @test elasticity_matrix(A) == IPM.elasticity(A)

        # demographic_projection! <-> StructuredPopulationCore.demographic_step!
        Tmat = [0.5 0.0 0.0; 0.3 0.85 0.0; 0.0 0.05 0.95]
        Fmat = [0.0 0.0 1.5; 0.0 0.0 0.0; 0.0 0.0 0.0]
        n0 = [40, 20, 10]
        out_chy = demographic_projection(Xoshiro(123), Tmat, Fmat, Float64.(n0))
        out_spc = SPC.demographic_step(Xoshiro(123), n0, Tmat, Fmat)
        @test out_chy == Float64.(out_spc)

        # 2D IPMMesh2D <-> ProductDomain{2}
        mx = IPMMesh(-5.0, 18.0, 12)
        my = IPMMesh(0.0, 14.0, 8)
        m2 = IPMMesh2D(mx, my)
        @test m2.domain isa ProductDomain{2}
        @test ProductDomain(m2) === m2.domain
        @test IPMMesh2D(m2.domain) == m2
        @test length(m2) == SPC.n_states(m2.domain) == 96
        @test size(m2) == size(m2.domain) == (12, 8)
        @test meshpoints(m2) == SPC.axis_meshpoints(m2.domain)
        v = collect(1.0:96.0)
        @test C._mesh_marginals(m2, v) == (
            SPC.marginal(m2.domain, v, 1),
            SPC.marginal(m2.domain, v, 2),
        )

        # 2D uncoupled BacteriaIPM <-> ProductKernel + materialize
        p_unc = BacteriaIPMParameters(;
            κ_survival = 0.0, κ_growth = 0.0, κ_clearance = 0.0,
            ρ = 0.0, r = 0.0
        )
        pc_unc = C._bacteria_pieces(p_unc, m2, 16.0)
        pk_prod = IPM.ProductKernel(
            (
                IPM.MatrixKernel(pc_unc.d0.P),
                IPM.MatrixKernel(pc_unc.S_keep),
            ),
            m2.domain
        )
        @test pc_unc.PI == IPM.materialize(pk_prod)

        # 2D coupled BacteriaIPM <-> PKernel / CustomKernel on ProductDomain
        p_cpl = BacteriaIPMParameters(;
            κ_survival = 1.5, κ_growth = 0.8, κ_clearance = 0.4,
            ρ = 0.05, r = 0.25, σy = 0.8
        )
        m2_fine = IPMMesh2D(IPMMesh(-5.0, 18.0, 14), IPMMesh(0.0, 14.0, 18))
        pk2d = C._bacteria_2d_pkernel(p_cpl, m2_fine, 16.0)
        M_pk = IPM.materialize(pk2d)
        ck2d = IPM.CustomKernel(
            (x′, y′, x, y) -> pk2d.survival(x, y) *
                pk2d.growth(x′, y′, x, y),
            m2_fine.domain
        )
        M_ck = IPM.materialize(ck2d)
        @test M_pk ≈ M_ck rtol = 1.0e-13
        # Interior columns (away from y upper-boundary absorption) agree closely with exact y-CDF
        pc_cpl = C._bacteria_pieces(p_cpl, m2_fine, 16.0)
        mid_col = SPC.cartesian_to_linear(m2_fine.domain, 7, 9)
        @test sum(view(M_pk, :, mid_col)) ≈ sum(view(pc_cpl.PI, :, mid_col)) rtol = 0.03
    end

    @testset "DecisionAnalysis adapters for migrated IPM & nested models" begin
        # 1D BdIPMProblem
        pw = WilberParameters(:wilber2016; set = "deposited")
        bd_prob = BdIPMProblem(
            pw; temperature = 20.0, mesh = IPMMesh(:wilber2016; n = 40),
            days = 60.0
        )
        bd_belief = SampleBelief((; b00 = [pw.b00 - 0.5, pw.b00, pw.b00 + 0.5]))
        bd_actions = [:warm_20C => nothing, :cool_12C => (; temperature = 12.0)]
        bd_tbl = outcomes(bd_prob, bd_actions, bd_belief; replicates = 1, seed = 1)
        @test size(bd_tbl.values, 1) == 2 && size(bd_tbl.values, 2) == 3
        # Cooler temperature lowers Bd mortality on this frog species
        warm_surv = mean(
            bd_tbl.values[
                1, :, 1,
                findfirst(==(:survival_fraction), bd_tbl.outcomes),
            ]
        )
        cool_surv = mean(
            bd_tbl.values[
                2, :, 1,
                findfirst(==(:survival_fraction), bd_tbl.outcomes),
            ]
        )
        @test cool_surv > warm_surv
        @test_throws ArgumentError DecisionAnalysis.apply_action(bd_prob, (; bogus = 1.0))

        # 2D BacteriaIPMProblem
        bp = BacteriaIPMParameters(; κ_survival = 2.5, κ_growth = 1.5, κ_clearance = 1.0)
        b_prob = BacteriaIPMProblem(
            bp; temperature = 16.0,
            xmesh = IPMMesh(:wilber2016; n = 20),
            ymesh = IPMMesh(0.0, 14.0, 12),
            uninfected = 80.0, infected = 20.0, days = 45.0
        )
        b_belief = SampleBelief((; decline = [0.12, 0.2]))
        b_actions = [
            :no_bath => nothing,
            :bath_d0 => (; day = 0.0, coverage = 0.9),
            :two_baths => [(day = 0.0, coverage = 0.9), (day = 18.0, coverage = 0.9)],
        ]
        b_tbl = outcomes(b_prob, b_actions, b_belief; replicates = 1, seed = 1)
        sf_idx = findfirst(==(:survival_fraction), b_tbl.outcomes)
        @test mean(b_tbl.values[3, :, 1, sf_idx]) > mean(b_tbl.values[1, :, 1, sf_idx])
        @test_throws ArgumentError DecisionAnalysis.apply_action(b_prob, (; unknown = 1))

        # NestedChytridProblem
        ps = SchmidtParameters(:schmidt2017)
        bio = ChytridBiology(; latent = true)
        n_prob = NestedChytridProblem(ps, bio; tspan = (0.0, 2.0))
        tr = MicrobiomeTreatment(; efficacy = 0.99, half_life = 2.0, direct = 40.0)
        n_belief = SampleBelief((; K = [20.0, 25.0]))
        n_actions = [
            :none => nothing,
            :treat_80 => (; treatment = tr, coverage = 0.8),
        ]
        n_tbl = outcomes(n_prob, n_actions, n_belief; replicates = 1, seed = 1)
        fa_idx = findfirst(==(:final_adults), n_tbl.outcomes)
        @test mean(n_tbl.values[2, :, 1, fa_idx]) > mean(n_tbl.values[1, :, 1, fa_idx])
        @test_throws ArgumentError DecisionAnalysis.apply_action(n_prob, (; bad_key = 1))
    end
end
