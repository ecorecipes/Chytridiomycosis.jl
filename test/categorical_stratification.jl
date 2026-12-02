using Chytridiomycosis
using CategoricalPopulationDynamics
using ResilienceCore
using Test

const RC = ResilienceCore
const CPD = CategoricalPopulationDynamics

@testset "Declarative Catlab pullback stratification of NestedChytridProblem" begin
    p = SchmidtParameters(:schmidt2017)

    # -----------------------------------------------------------------------------------------
    # 1. Catlab-free core: NestedStratificationSpec & ResilienceCore provenance ledger
    # -----------------------------------------------------------------------------------------
    @testset "Catlab-free core spec and provenance ledger" begin
        bio_min = ChytridBiology()
        spec_min = chytrid_stratification_spec(bio_min)
        @test spec_min isa NestedStratificationSpec
        @test spec_min.disease_classes == [:S, :I_heavy]
        @test !spec_min.has_environment
        @test spec_min.stages == [:adult]
        @test spec_min.treatments == [:untreated, :treated]
        @test spec_min.species == [:host]
        @test isempty(spec_min.seasons)
        @test isempty(spec_min.patches)
        @test :adult_infection in spec_min.active_processes
        @test !(:latency in spec_min.active_processes)
        @test !(:shedding in spec_min.active_processes)
        @test !(:larval_infection in spec_min.active_processes)
        @test !(:metamorphosis_clear in spec_min.active_processes)
        @test occursin("4 host, 0 env", sprint(show, spec_min))

        bio_full = ChytridBiology(
            :wang2021; latent = true, environment = true, load = true,
            recovery = true, larvae = true, larval_infection = true
        )
        spec_full = chytrid_stratification_spec(
            bio_full;
            species = [:salamandra, :triturus],
            patches = [:north, :south],
            seasons = [:winter, :spring, :summer, :autumn]
        )
        @test spec_full.disease_classes == [:S, :L, :I_light, :I_heavy]
        @test spec_full.has_environment
        @test spec_full.stages == [:larva, :adult]
        @test spec_full.species == [:salamandra, :triturus]
        @test spec_full.patches == [:north, :south]
        @test spec_full.seasons == [:winter, :spring, :summer, :autumn]
        for proc in (
                :adult_infection, :larval_infection, :latency, :load_progression, :recovery,
                :metamorphosis_clear, :metamorphosis_carry, :microbiome_spread,
                :microbiome_loss, :disease_mortality, :adult_mortality, :larval_mortality,
                :shedding, :pool_decay, :dispersal, :env_flow,
            )
            @test proc in spec_full.active_processes
        end
        @test spec_full == chytrid_stratification_spec(
            bio_full;
            species = [:salamandra, :triturus],
            patches = [:north, :south],
            seasons = [:winter, :spring, :summer, :autumn]
        )
        @test_throws ArgumentError chytrid_stratification_spec(bio_min; species = Symbol[])
        @test_throws ArgumentError chytrid_stratification_spec(bio_min; species = [:a, :a])
        @test_throws ArgumentError chytrid_stratification_spec(bio_min; patches = [:p, :p])
        @test_throws ArgumentError chytrid_stratification_spec(bio_min; seasons = [:s, :s])

        # Provenance ledger on ChytridBiology and NestedChytridProblem
        bio_ledger = RC.derivation_ledger(bio_full)
        @test bio_ledger isa RC.ModelLedger
        @test length(bio_ledger.events) == 1
        @test bio_ledger.events[1].kind === :specify
        @test bio_ledger.metadata[:has_environment] == true
        @test Set(bio_ledger.metadata[:switches]) ==
            Set([:latent, :environment, :load, :recovery, :larvae, :larval_infection])
        @test occursin("chytrid_biology", RC.ledger_markdown(bio_ledger))

        tr = MicrobiomeTreatment(
            efficacy = 0.7, tolerance = 0.4, shedding_reduction = 0.3,
            half_life = 1.5, direct = 2.0
        )
        prob = NestedChytridProblem(p, bio_full, tr; treat = :both, coverage = 0.6, retention = 0.5)
        @test chytrid_stratification_spec(prob) == chytrid_stratification_spec(bio_full)

        prob_ledger = RC.derivation_ledger(prob)
        @test prob_ledger isa RC.ModelLedger
        @test count(e -> e.kind === :parameterize, prob_ledger.events) == length(parameter_records(:schmidt2017))
        @test count(e -> e.kind === :specify, prob_ledger.events) == 1
        @test count(e -> e.kind === :intervene, prob_ledger.events) == 1
        @test prob_ledger.metadata[:retention] == 0.5
        @test prob_ledger.metadata[:coverage] == 0.6
        pd = RC.ledger_dict(prob_ledger)
        @test pd["schema"] == RC.DERIVATION_LEDGER_SCHEMA
        @test occursin("nested_chytrid_problem", RC.ledger_markdown(prob_ledger))

        # Custom SchmidtParameters emit an explicit :parameterize record rather than silent mismatch
        p_custom = Chytridiomycosis.with(p; K = 12.0)
        prob_custom = NestedChytridProblem(p_custom, bio_min, tr)
        custom_ledger = RC.derivation_ledger(prob_custom)
        param_evs = filter(e -> e.kind === :parameterize, custom_ledger.events)
        @test length(param_evs) == 1
        @test param_evs[1].witness[:K] == 12.0
    end

    # -----------------------------------------------------------------------------------------
    # 2. Type net and individual declarative factor nets
    # -----------------------------------------------------------------------------------------
    @testset "2-type base net and declarative factors" begin
        tn_env = chytrid_type_net(; environment = true, dispersal = false)
        @test sname(tn_env) == [:host, :env]
        @test :adult_infection in tname(tn_env)
        @test :larval_infection in tname(tn_env)
        @test :shedding in tname(tn_env)
        @test :pool_decay in tname(tn_env)
        @test !(:dispersal in tname(tn_env))

        tn_noenv = chytrid_type_net(; environment = false, dispersal = false)
        @test sname(tn_noenv) == [:host]
        @test !(:shedding in tname(tn_noenv))
        @test !(:pool_decay in tname(tn_noenv))

        tn_disp = chytrid_type_net(; environment = true, dispersal = true)
        @test :dispersal in tname(tn_disp)
        @test :env_flow in tname(tn_disp)

        bio = ChytridBiology(
            :wang2021; latent = true, environment = true, larvae = true,
            larval_infection = true
        )
        f_dis = chytrid_disease_factor(bio, tn_env)
        f_stg = chytrid_stage_factor(bio, tn_env)
        f_trt = chytrid_treatment_factor(MicrobiomeTreatment(), tn_env; retention = 0.4)
        @test sname(f_dis.net) == [:S, :L, :I_heavy, :Z]
        @test sname(f_stg.net) == [:larva, :adult, :pool]
        @test sname(f_trt.net) == [:untreated, :treated, :pool]

        # Adult infection vs larval infection stay strictly separated in Disease ×_B Stage
        ds = pullback_stratify(f_dis, f_stg; name_a = :disease, name_b = :stage)
        @test n_states(ds) == 3 * 2 + 1  # 6 host states + 1 shared Z pool
        adult_inf_t = [
            t for t in 1:n_transitions(ds.typed.net)
                if tname(tn_env, ds.typed.type_map[:T](t)) === :adult_infection
        ]
        larval_inf_t = [
            t for t in 1:n_transitions(ds.typed.net)
                if tname(tn_env, ds.typed.type_map[:T](t)) === :larval_infection
        ]
        @test length(adult_inf_t) == 1
        @test length(larval_inf_t) == 1
        @test sname(ds.typed.net, only(sources(ds.typed.net, adult_inf_t[1]))) === :S_adult
        @test sname(ds.typed.net, only(targets(ds.typed.net, adult_inf_t[1]))) === :L_adult
        @test sname(ds.typed.net, only(sources(ds.typed.net, larval_inf_t[1]))) === :S_larva
        @test sname(ds.typed.net, only(targets(ds.typed.net, larval_inf_t[1]))) === :I_heavy_larva
    end

    # -----------------------------------------------------------------------------------------
    # 3. Exhaustive 48-model equivalence proof: pullback RHS & invasion growth rate
    # -----------------------------------------------------------------------------------------
    @testset "Exhaustive 48-model equivalence proof" begin
        tr = MicrobiomeTreatment(
            efficacy = 0.65,
            tolerance = 0.45,
            shedding_reduction = 0.35,
            half_life = 1.2,
            direct = 3.5,
            abundance_half_life = 0.25,
            protective_fold = 10.0,
        )
        retention = 0.35
        t_eval = 0.18
        clock_val = 0.04

        stage_pairs = ((false, false), (true, false), (true, true))
        n_checked = 0

        for latent in (false, true),
                environment in (false, true),
                load in (false, true),
                recovery in (false, true),
                (larvae, larval_infection) in stage_pairs

            n_checked += 1
            bio = ChytridBiology(;
                latent = latent,
                environment = environment,
                load = load,
                recovery = recovery,
                larvae = larvae,
                larval_infection = larval_infection,
                carry_over = 0.42,
                light_shedding = 0.15,
                environmental_fraction = 0.6,
                pool_half_life = 21 / 365,
            )

            clock_pb = Ref(clock_val)
            clock_ref = Ref(clock_val)
            model = chytrid_pullback_model(p, bio, tr; retention = retention, clock = clock_pb)
            @test model isa ChytridPullbackModel

            # Exact state-count & shared-pool structural invariants
            n_env = count(c -> c.state_type === :env, model.state_coords)
            n_host = count(c -> c.state_type === :host, model.state_coords)
            expected_host = (2 + Int(latent) + Int(load)) * (larvae ? 2 : 1) * 2
            @test n_env == (environment ? 1 : 0)
            @test n_host == expected_host
            @test n_states(model.stratification) == expected_host + n_env

            # Strictly positive test state on all active pullback compartments
            nS = length(model.state_coords)
            u_pb = [0.7 + 0.31 * i + 0.07 * sin(Float64(i)) for i in 1:nS]
            u_17 = Chytridiomycosis.chytrid_embed_state(model, u_pb)

            du_pb = zeros(nS)
            du_17 = zeros(Chytridiomycosis.NESTED_Z)
            chytrid_pullback_rhs!(du_pb, u_pb, model, t_eval)
            Chytridiomycosis.nested_rhs!(du_17, u_17, (p, bio, tr, retention, clock_ref), t_eval)

            # Exact match on all active compartments AND identically zero flow on all inactive ones
            du_pb_embedded = Chytridiomycosis.chytrid_embed_state(model, du_pb)
            max_err = maximum(abs.(du_pb_embedded .- du_17))
            @test max_err < 1.0e-12

            inactive = setdiff(1:Chytridiomycosis.NESTED_Z, model.nested_indices)
            @test all(i -> abs(du_17[i]) == 0.0, inactive)

            # Invasion growth rate matches nested.jl across ALL 48 models
            r_pb = chytrid_pullback_invasion_growth_rate(model)
            r_ref = invasion_growth_rate(p, bio)
            @test isapprox(r_pb, r_ref; atol = 1.0e-10, rtol = 1.0e-10)
        end

        @test n_checked == 48

        # Boundary parameter cases: carry_over ∈ {0.0, 1.0}, retention ∈ {0.0, 1.0}, light_shedding = 0.0
        for co in (0.0, 1.0), ret in (0.0, 1.0), ls in (0.0, 0.2)
            bio = ChytridBiology(;
                latent = true, environment = true, load = true, recovery = true,
                larvae = true, larval_infection = true, carry_over = co, light_shedding = ls
            )
            model = chytrid_pullback_model(p, bio, tr; retention = ret)
            nS = length(model.state_coords)
            u_pb = [0.5 + 0.2 * i for i in 1:nS]
            u_17 = Chytridiomycosis.chytrid_embed_state(model, u_pb)
            du_pb, du_17 = zeros(nS), zeros(Chytridiomycosis.NESTED_Z)
            chytrid_pullback_rhs!(du_pb, u_pb, model, 0.1)
            Chytridiomycosis.nested_rhs!(du_17, u_17, (p, bio, tr, ret, Ref(0.0)), 0.1)
            @test maximum(abs.(Chytridiomycosis.chytrid_embed_state(model, du_pb) .- du_17)) < 1.0e-12
        end

        # Full ODE trajectory equivalence via to_ode_problem
        bio_ode = ChytridBiology(
            :wang2021; latent = true, environment = true, load = true,
            recovery = true, larvae = true, larval_infection = true
        )
        model_ode = chytrid_pullback_model(p, bio_ode, tr; retention = 0.5)
        u0_pb = Chytridiomycosis.chytrid_disease_free_state(model_ode)
        idx_inf = findfirst(
            c -> c.disease === :I_heavy && c.stage === :adult && c.treatment === :untreated,
            model_ode.state_coords
        )
        u0_pb[idx_inf] += 0.05
        u0_17 = Chytridiomycosis.chytrid_embed_state(model_ode, u0_pb)

        sol_pb = solve(
            to_ode_problem(model_ode; u0 = u0_pb, tspan = (0.0, 0.5)),
            Chytridiomycosis.Tsit5(); abstol = 1.0e-11, reltol = 1.0e-10
        )
        sol_pb_direct = solve(
            model_ode; u0 = u0_pb, tspan = (0.0, 0.5),
            abstol = 1.0e-11, reltol = 1.0e-10
        )
        sol_ref = solve(
            Chytridiomycosis.ODEProblem(
                Chytridiomycosis.nested_rhs!, u0_17, (0.0, 0.5),
                (p, bio_ode, tr, 0.5, Ref(0.0))
            ),
            Chytridiomycosis.Tsit5(); abstol = 1.0e-11, reltol = 1.0e-10
        )
        @test maximum(abs.(Chytridiomycosis.chytrid_embed_state(model_ode, sol_pb(0.5)) .- sol_ref(0.5))) < 1.0e-8
        @test maximum(abs.(sol_pb(0.5) .- sol_pb_direct(0.5))) < 1.0e-12

        # Subthreshold invasion growth rate (< 0) without phantom zero eigenvalues
        p_low = Chytridiomycosis.with(p; K = 0.5)
        bio_sub = ChytridBiology(; latent = true, environment = true, larvae = true, larval_infection = false)
        @test chytrid_pullback_invasion_growth_rate(p_low, bio_sub) < 0.0
    end

    # -----------------------------------------------------------------------------------------
    # 4. ResilienceCore.check_naturality between pullback RHS and nested_rhs!
    # -----------------------------------------------------------------------------------------
    @testset "ResilienceCore.check_naturality square" begin
        tr = MicrobiomeTreatment(
            efficacy = 0.5, tolerance = 0.3, shedding_reduction = 0.25,
            half_life = 2.0, direct = 1.5, abundance_half_life = 0.5, protective_fold = 5.0
        )
        bio = ChytridBiology(
            :wang2021; latent = true, environment = true, load = true,
            recovery = true, larvae = true, larval_infection = true
        )
        retention = 0.6
        model = chytrid_pullback_model(p, bio, tr; retention = retention)

        α(v) = Chytridiomycosis.chytrid_embed_state(model, v)
        function eval_pb(t)
            return function (u)
                du = zeros(length(u))
                chytrid_pullback_rhs!(du, u, model, t)
                return du
            end
        end
        function eval_nested(t)
            q = (p, bio, tr, retention, Ref(0.0))
            return function (u17)
                du = zeros(Chytridiomycosis.NESTED_Z)
                Chytridiomycosis.nested_rhs!(du, u17, q, t)
                return du
            end
        end

        u0_pb = [1.0 + 0.17 * i for i in 1:length(model.state_coords)]
        rep = RC.check_naturality(
            "chytrid_pullback_vs_nested_rhs",
            eval_pb(0.25), eval_nested(0.25), α, u0_pb;
            step_name = :rhs_t025, tolerance = 1.0e-12
        )
        @test rep.passed
        @test rep.max_defect < 1.0e-12
        @test rep.event.kind === :naturality_check
        @test rep.event.verification === :checked_runtime

        # Multi-step Euler naturality case across waning-protection timepoints
        dt = 1.0e-3
        step_pb(t) = u -> begin
            du = zeros(length(u))
            chytrid_pullback_rhs!(du, u, model, t)
            u .+ dt .* du
        end
        step_nested(t) = u17 -> begin
            du = zeros(Chytridiomycosis.NESTED_Z)
            Chytridiomycosis.nested_rhs!(du, u17, (p, bio, tr, retention, Ref(0.0)), t)
            u17 .+ dt .* du
        end
        ncase = RC.NaturalityCase(
            "chytrid_euler_steps",
            [
                :t0 => (step_pb(0.0), step_nested(0.0)),
                :t1 => (step_pb(0.1), step_nested(0.1)),
                :t2 => (step_pb(0.3), step_nested(0.3)),
            ],
            α; tolerance = 1.0e-12
        )
        rep_cum = RC.check_naturality(ncase, u0_pb; cumulative = true)
        @test rep_cum.passed
        @test rep_cum.max_defect < 1.0e-12
    end

    # -----------------------------------------------------------------------------------------
    # 5. Zero-boilerplate ecological pullback extensions: multi-species, spatial, seasonal, 4-way
    # -----------------------------------------------------------------------------------------
    @testset "Multi-species pullback (shared zoospore pool)" begin
        bio = ChytridBiology(; latent = true, environment = true)
        m_sp = chytrid_pullback_model(
            p, bio;
            species = [:salamandra, :triturus],
            susceptibility = Dict(:salamandra => 1.0, :triturus => 0.35),
            shedding = Dict(:salamandra => 1.0, :triturus => 0.25)
        )

        # 3 disease classes × 1 stage × 2 treatments × 2 species = 12 host states, 1 shared Z pool!
        @test count(c -> c.state_type === :host, m_sp.state_coords) == 12
        @test count(c -> c.state_type === :env, m_sp.state_coords) == 1
        @test n_states(m_sp.stratification) == 13
        @test Set(c.species for c in m_sp.state_coords if c.state_type === :host) ==
            Set([:salamandra, :triturus])
        @test m_sp.nested_indices === nothing
        @test_throws ArgumentError Chytridiomycosis.chytrid_embed_state(m_sp, zeros(13))

        # Verify differential shedding into the single shared pool :Z
        u = zeros(13)
        i_sal = findfirst(
            c -> c.disease === :I_heavy && c.treatment === :untreated && c.species === :salamandra,
            m_sp.state_coords
        )
        i_tri = findfirst(
            c -> c.disease === :I_heavy && c.treatment === :untreated && c.species === :triturus,
            m_sp.state_coords
        )
        i_Z = findfirst(c -> c.state_type === :env, m_sp.state_coords)
        u[i_sal] = 2.0
        u[i_tri] = 4.0
        du = zeros(13)
        chytrid_pullback_rhs!(du, u, m_sp, 0.0)
        @test du[i_Z] ≈ 1.0 * 2.0 + 0.25 * 4.0

        # Verify differential susceptibility from the shared zoospore pool
        u2 = zeros(13)
        i_S_sal = findfirst(
            c -> c.disease === :S && c.treatment === :untreated && c.species === :salamandra,
            m_sp.state_coords
        )
        i_S_tri = findfirst(
            c -> c.disease === :S && c.treatment === :untreated && c.species === :triturus,
            m_sp.state_coords
        )
        i_L_sal = findfirst(
            c -> c.disease === :L && c.treatment === :untreated && c.species === :salamandra,
            m_sp.state_coords
        )
        i_L_tri = findfirst(
            c -> c.disease === :L && c.treatment === :untreated && c.species === :triturus,
            m_sp.state_coords
        )
        u2[i_S_sal] = 10.0
        u2[i_S_tri] = 10.0
        u2[i_Z] = 5.0
        du2 = zeros(13)
        chytrid_pullback_rhs!(du2, u2, m_sp, 0.0)
        @test du2[i_L_sal] > 0
        @test isapprox(du2[i_L_tri] / du2[i_L_sal], 0.35; rtol = 1.0e-12)
    end

    @testset "Spatial 2-patch pullback (host dispersal + hydrological flow)" begin
        bio = ChytridBiology(;
            latent = true, environment = true, larvae = true, larval_infection = true,
            carry_over = 0.5
        )
        D_host = [0.0 0.1; 0.25 0.0]   # north -> south at 0.25, south -> north at 0.1
        F_env = [0.0 0.0; 0.8 0.0]     # unidirectional downstream flow north -> south at 0.8

        m_sp = chytrid_pullback_model(
            p, bio;
            patches = [:north, :south],
            host_dispersal = D_host,
            env_flow = F_env
        )

        # 3 disease × 2 stages × 2 treatments × 2 patches = 24 host states + 2 patch pools = 26
        @test count(c -> c.state_type === :host, m_sp.state_coords) == 24
        @test count(c -> c.state_type === :env, m_sp.state_coords) == 2
        @test length(m_sp.steps) == 3  # Disease × Stage, × Treatment, × Patch
        @test Set(c.patch for c in m_sp.state_coords) == Set([:north, :south])

        # Verify dispersal & env_flow transitions were wired by the pullback
        disp_ts = findall(==(:dispersal), m_sp.t_kind)
        flow_ts = findall(==(:env_flow), m_sp.t_kind)
        @test length(disp_ts) == 12 * 2  # 12 host compartments × 2 directed dispersal edges
        @test length(flow_ts) == 1       # 1 directed downstream edge north_pool -> south_pool

        # Check hydrological transport & patch-local shedding in RHS
        i_Zn = findfirst(c -> c.state_type === :env && c.patch === :north, m_sp.state_coords)
        i_Zs = findfirst(c -> c.state_type === :env && c.patch === :south, m_sp.state_coords)
        i_In = findfirst(
            c -> c.disease === :I_heavy && c.stage === :adult &&
                c.treatment === :untreated && c.patch === :north, m_sp.state_coords
        )
        i_Is = findfirst(
            c -> c.disease === :I_heavy && c.stage === :adult &&
                c.treatment === :untreated && c.patch === :south, m_sp.state_coords
        )
        u = zeros(length(m_sp.state_coords))
        u[i_In] = 3.0
        u[i_Zn] = 2.0
        du = zeros(length(m_sp.state_coords))
        chytrid_pullback_rhs!(du, u, m_sp, 0.0)
        μZ = log(2) / bio.pool_half_life
        # North pool gains shedding from north (3.0), loses decay (2 μZ) and downstream flow (0.8 * 2)
        @test du[i_Zn] ≈ 3.0 - μZ * 2.0 - 0.8 * 2.0
        # South pool receives ONLY downstream flow (0.8 * 2) — ZERO direct shedding from north!
        @test du[i_Zs] ≈ 0.8 * 2.0
        # North infected adults disperse into south infected adults at rate 0.25 * 3.0
        @test du[i_Is] ≈ 0.25 * 3.0
    end

    @testset "Seasonal 4-season pullback with ThermalPerformanceCurve" begin
        bio = ChytridBiology(; latent = true, environment = true)
        seasons = [:winter, :spring, :summer, :autumn]
        tpc = Briere(; Tmin = 4.0, Topt = 15.0, Tmax = 24.0, rmax = 1.0)
        temps = [5.0, 14.0, 21.0, 12.0]

        m_seas = chytrid_pullback_model(
            p, bio;
            seasons = seasons,
            thermal_multipliers = tpc,
            temperatures = temps
        )

        # 3 disease × 1 stage × 2 treatments × 4 seasons = 24 host states + 1 shared pool
        @test count(c -> c.state_type === :host, m_seas.state_coords) == 24
        @test count(c -> c.state_type === :env, m_seas.state_coords) == 1

        # Verify cyclic season progression on :adult_infection and TPC weight modulation
        raw = [tpc(T) for T in temps]
        expected_mults = raw ./ maximum(raw)
        inf_ts = findall(==(:adult_infection), m_seas.t_kind)
        @test length(inf_ts) == 2 * 4  # 2 treatments × 4 seasons
        for t_idx in inf_ts
            cs = m_seas.state_coords[m_seas.t_src[t_idx]]
            ct = m_seas.state_coords[m_seas.t_tgt[t_idx]]
            s_pos = findfirst(==(cs.season), seasons)
            @test ct.season === seasons[mod1(s_pos + 1, 4)]
            @test isapprox(m_seas.t_weight[t_idx], expected_mults[s_pos]; rtol = 1.0e-12)
        end

        # Also works with SeasonalTemperature and Dict / Vector thermal_multipliers
        stemp = SeasonalTemperature(; mean = 13.0, amplitude = 7.0, peak = 200.0, period = 365.0)
        tn = chytrid_type_net(; environment = true)
        f_st = chytrid_season_factor(seasons, tn; thermal_multipliers = tpc, temperatures = stemp)
        @test n_states(f_st) == 5  # 4 seasons + 1 shared pool
        f_vec = chytrid_season_factor(seasons, tn; thermal_multipliers = [0.2, 0.8, 1.0, 0.5])
        @test n_states(f_vec) == 5
        f_dict = chytrid_season_factor(
            seasons, tn;
            thermal_multipliers = Dict(:winter => 0.2, :spring => 0.8, :summer => 1.0, :autumn => 0.5)
        )
        @test n_states(f_dict) == 5
    end

    @testset "Full 5-way Disease × Stage × Treatment × Species × Patch pullback" begin
        bio = ChytridBiology(; environment = true, larvae = true, larval_infection = true, carry_over = 0.5)
        D = [0.0 0.1; 0.1 0.0]
        F = [0.0 0.0; 0.3 0.0]
        m5 = chytrid_pullback_model(
            p, bio;
            species = [:salamandra, :triturus],
            patches = [:upstream, :downstream],
            susceptibility = [1.0, 0.5],
            shedding = [1.0, 0.4],
            host_dispersal = D,
            env_flow = F
        )

        # 2 disease × 2 stages × 2 treatments × 2 species × 2 patches = 32 host + 2 patch pools = 34
        @test count(c -> c.state_type === :host, m5.state_coords) == 32
        @test count(c -> c.state_type === :env, m5.state_coords) == 2
        @test length(m5.steps) == 4  # 5 factors -> 4 iterated pullback steps
        u0 = Chytridiomycosis.chytrid_disease_free_state(m5)
        du = zeros(length(u0))
        chytrid_pullback_rhs!(du, u0, m5, 0.0)
        @test maximum(abs, du) < 1.0e-10  # disease-free state is an exact equilibrium!
    end

    # -----------------------------------------------------------------------------------------
    # 6. Unified ResilienceCore.derivation_ledger(model)
    # -----------------------------------------------------------------------------------------
    @testset "Unified ResilienceCore.derivation_ledger for ChytridPullbackModel" begin
        bio = ChytridBiology(
            :wang2021; latent = true, environment = true, larvae = true,
            larval_infection = true
        )
        tr = MicrobiomeTreatment(efficacy = 0.8, tolerance = 0.2, half_life = 1.0)
        prob = NestedChytridProblem(p, bio, tr; retention = 0.5)
        m = chytrid_pullback_model(
            prob; patches = [:north, :south],
            host_dispersal = [0.0 0.1; 0.1 0.0], env_flow = [0.0 0.0; 0.2 0.0]
        )

        ledger = RC.derivation_ledger(m)
        @test ledger isa RC.ModelLedger
        @test ledger.metadata[:type] === :ChytridPullbackModel
        @test ledger.metadata[:n_pullback_steps] == 3
        @test ledger.metadata[:factors] == [:disease, :stage, :treatment, :patch]

        # ParameterRecord provenance chained in
        param_evs = filter(e -> e.kind === :parameterize, ledger.events)
        @test length(param_evs) == length(parameter_records(:schmidt2017))

        # Every Catlab pullback step appears as a :stratify event with commutes == true
        strat_evs = filter(e -> e.kind === :stratify, ledger.events)
        @test length(strat_evs) == length(m.steps) == 3
        @test all(e -> e.witness[:commutes] === true, strat_evs)
        @test all(e -> e.verification === :checked_runtime, strat_evs)

        # Every factor appears as a :type event
        type_evs = filter(e -> e.kind === :type, ledger.events)
        @test length(type_evs) == length(m.factors) == 4

        # Deterministic JSON-ready dict and Markdown rendering
        d = RC.ledger_dict(ledger)
        @test d["schema"] == RC.DERIVATION_LEDGER_SCHEMA
        @test d["model_name"] == "chytrid_pullback_model"
        @test length(d["events"]) == length(ledger.events)
        md = RC.ledger_markdown(ledger)
        @test occursin("# Derivation Ledger: `chytrid_pullback_model`", md)
        @test occursin("`:stratify`", md)
        @test occursin("`:parameterize`", md)
    end
end
