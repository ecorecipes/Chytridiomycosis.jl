# Thermal performance curves: rate as a function of temperature (°C), for pathogen isolates
# and hosts, plus seasonal temperature forcing.
#
# The review gives no functional form (§9.1), so these are the standard families of thermal
# biology. The published primary data are mostly cardinal temperatures (limits and optima)
# and a few fitted curves (Kelly et al. 2024 polynomials). Those live in the compendium.

const BOLTZMANN_EV = 8.617333262e-5          # eV K⁻¹ (CODATA 2018)
const KELVIN_OFFSET = 273.15

"""
    ThermalPerformanceCurve

Supertype of the thermal performance curves, subtyping `WildlifeEpidemiology.AbstractTPC`.
Every curve `c` is callable as `c(T)` with `T` in °C (via
`WildlifeEpidemiology.evaluate_tpc`), and returns a rate in the units of whatever it was
built from. The curves are generic in the number type, so they work with automatic
differentiation.

Families: [`Briere`](@ref), [`CardinalTPC`](@ref), [`GaussianQuadratic`](@ref),
[`SharpeSchoolfield`](@ref), [`Ratkowsky`](@ref), [`PolynomialTPC`](@ref) and
[`InterpolatedTPC`](@ref). Standard curves ([`Briere`](@ref), [`GaussianQuadratic`](@ref),
and high-temperature [`SharpeSchoolfield`](@ref)) delegate evaluation and analytical optima
to `WildlifeEpidemiology`. Use [`thermal_optimum`](@ref) to locate a curve's peak.
"""
abstract type ThermalPerformanceCurve <: WildlifeEpidemiology.AbstractTPC end

"""
    Briere(; a, Tmin, Tmax, m = 2)
    Briere(; Tmin, Topt, Tmax, rmax)

The Brière curve (Brière et al. 1999), `r(T) = a T (T − Tmin) (Tmax − T)^(1/m)`, for
`Tmin < T < Tmax` and zero outside. `m = 2` is Brière-1, and a free `m` is Brière-2. It is
left-skewed, with an abrupt fall near `Tmax`.

The second form takes the cardinal temperatures and the peak rate, which is what most chytrid
papers report. The optimum satisfies `1/m = (Tmax − Topt)(1/Topt + 1/(Topt − Tmin))`, which
fixes `m`, and then `a` gives `r(Topt) = rmax`. It needs `0 ≤ Tmin < Topt < Tmax`.

For standard positive `Float64` parameters with `Tmin ≥ 0`, evaluation and analytical optima
delegate to `WildlifeEpidemiology.BriereTPC`.
"""
struct Briere{R<:Real} <: ThermalPerformanceCurve
    a::R
    Tmin::R
    Tmax::R
    m::R
end

function Briere(; Tmin, Tmax, a=nothing, m=nothing, Topt=nothing, rmax=nothing)
    Tmin < Tmax || throw(ArgumentError("need Tmin < Tmax"))
    if Topt === nothing
        a === nothing && throw(ArgumentError("give either a (and m) or Topt and rmax"))
        m = m === nothing ? 2 : m
        m > 0 || throw(ArgumentError("need m > 0"))
        return Briere(promote(a, Tmin, Tmax, m)...)
    end
    (a === nothing && m === nothing && rmax !== nothing) ||
        throw(ArgumentError("with Topt give rmax, and not a or m"))
    0 <= Tmin < Topt < Tmax || throw(ArgumentError("need 0 ≤ Tmin < Topt < Tmax"))
    m = 1 / ((Tmax - Topt) * (1 / Topt + 1 / (Topt - Tmin)))
    a = rmax / (Topt * (Topt - Tmin) * (Tmax - Topt)^(1 / m))
    return Briere(promote(a, Tmin, Tmax, m)...)
end

function WildlifeEpidemiology.BriereTPC(c::Briere)
    return WildlifeEpidemiology.BriereTPC(c.a, c.Tmin, c.Tmax; m=c.m)
end

function _briere_delegatable(c::Briere)
    return c isa Briere{Float64} &&
           isfinite(c.a) && c.a > 0.0 &&
           isfinite(c.Tmin) && c.Tmin >= 0.0 &&
           isfinite(c.Tmax) && c.Tmax > 0.0 &&
           isfinite(c.m) && c.m > 0.0
end

function WildlifeEpidemiology.evaluate_tpc(c::Briere, T::Real)
    if _briere_delegatable(c)
        return WildlifeEpidemiology.evaluate_tpc(WildlifeEpidemiology.BriereTPC(c), T)
    end
    return c.Tmin < T < c.Tmax ? c.a * T * (T - c.Tmin) * (c.Tmax - T)^(1 / c.m) :
           zero(c.a * T)
end

function WildlifeEpidemiology.tpc_optimum(c::Briere)
    return WildlifeEpidemiology.tpc_optimum(WildlifeEpidemiology.BriereTPC(c))
end

"""
    CardinalTPC(; Tmin, Topt, Tmax, rmax)

The cardinal temperature model with inflection (Rosso et al. 1993). It is set directly by the
three cardinal temperatures and the rate at the optimum:

    r(T) = rmax (T − Tmax)(T − Tmin)² /
           ((Topt − Tmin)[(Topt − Tmin)(T − Topt) − (Topt − Tmax)(Topt + Tmin − 2T)])

for `Tmin < T < Tmax`, and zero outside. Rosso et al. require `Topt > (Tmin + Tmax)/2`, and
the constructor enforces it. Bsal's reported cardinal temperatures (optimum 10–15 °C,
growth from 5 to 22 °C; Martel et al. 2013) fall outside that domain; use [`Briere`](@ref)
for them.
"""
struct CardinalTPC{R<:Real} <: ThermalPerformanceCurve
    Tmin::R
    Topt::R
    Tmax::R
    rmax::R
end

function CardinalTPC(; Tmin, Topt, Tmax, rmax)
    Tmin < Topt < Tmax || throw(ArgumentError("need Tmin < Topt < Tmax"))
    Topt > (Tmin + Tmax) / 2 ||
        throw(ArgumentError("the cardinal temperature model needs Topt > (Tmin + Tmax)/2"))
    return CardinalTPC(promote(Tmin, Topt, Tmax, rmax)...)
end

function WildlifeEpidemiology.evaluate_tpc(c::CardinalTPC, T::Real)
    c.Tmin < T < c.Tmax || return zero(c.rmax * T)
    d = (c.Topt - c.Tmin) * ((c.Topt - c.Tmin) * (T - c.Topt) -
                             (c.Topt - c.Tmax) * (c.Topt + c.Tmin - 2T))
    return c.rmax * (T - c.Tmax) * (T - c.Tmin)^2 / d
end

function WildlifeEpidemiology.tpc_optimum(c::CardinalTPC)
    return (; Topt=Float64(c.Topt), rmax=Float64(c.rmax))
end

"""
    GaussianQuadratic(; rmax, Topt, σ, CTmax)

A Gaussian rise and a quadratic fall (Deutsch et al. 2008):
`rmax exp(−((T − Topt)/(2σ))²)` for `T ≤ Topt`, and
`rmax (1 − ((T − Topt)/(Topt − CTmax))²)` for `Topt < T < CTmax`. It is zero from `CTmax`
up. The curve is asymmetric, with a long cool tail and an abrupt upper decline.

For positive `Float64` parameters, the rising and falling flanks delegate to
`WildlifeEpidemiology.GaussianTPC` and `WildlifeEpidemiology.QuadraticTPC`.
"""
struct GaussianQuadratic{R<:Real} <: ThermalPerformanceCurve
    rmax::R
    Topt::R
    σ::R
    CTmax::R
end

function GaussianQuadratic(; rmax, Topt, σ, CTmax)
    Topt < CTmax || throw(ArgumentError("need Topt < CTmax"))
    σ > 0 || throw(ArgumentError("need σ > 0"))
    return GaussianQuadratic(promote(rmax, Topt, σ, CTmax)...)
end

function _gq_delegatable(c::GaussianQuadratic)
    return c isa GaussianQuadratic{Float64} &&
           isfinite(c.rmax) && c.rmax > 0.0 &&
           isfinite(c.Topt) && isfinite(c.σ) && c.σ > 0.0 &&
           isfinite(c.CTmax) && c.CTmax > c.Topt
end

function WildlifeEpidemiology.evaluate_tpc(c::GaussianQuadratic, T::Real)
    if _gq_delegatable(c)
        if T <= c.Topt
            return WildlifeEpidemiology.evaluate_tpc(WildlifeEpidemiology.GaussianTPC(c.rmax,
                                                                                      c.Topt,
                                                                                      sqrt(2.0) *
                                                                                      c.σ),
                                                     T)
        end
        scale = c.rmax / (c.CTmax - c.Topt)^2
        return WildlifeEpidemiology.evaluate_tpc(WildlifeEpidemiology.QuadraticTPC(scale,
                                                                                   2.0 *
                                                                                   c.Topt -
                                                                                   c.CTmax,
                                                                                   c.CTmax),
                                                 T)
    end
    T <= c.Topt && return c.rmax * exp(-((T - c.Topt) / (2c.σ))^2)
    T < c.CTmax && return c.rmax * (1 - ((T - c.Topt) / (c.Topt - c.CTmax))^2)
    return zero(c.rmax * T)
end

function WildlifeEpidemiology.tpc_optimum(c::GaussianQuadratic)
    return WildlifeEpidemiology.tpc_optimum(WildlifeEpidemiology.GaussianTPC(c.rmax, c.Topt,
                                                                             sqrt(2.0) *
                                                                             c.σ))
end

"""
    SharpeSchoolfield(; r_ref, E, Eh, Th, El = nothing, Tl = nothing, Tref = 20)

The Sharpe–Schoolfield curve (Schoolfield, Sharpe & Magnuson 1981). It is an Arrhenius rise
with activation energy `E` (eV), divided by terms for enzyme inactivation at high, and
optionally low, temperatures:

    r(T) = r_ref exp(E/k (1/Tref − 1/T)) /
           (1 + exp(Eh/k (1/Th − 1/T)) + exp(El/k (1/T − 1/Tl)))

Temperatures are given in °C and converted to kelvin, and `k` is Boltzmann's constant in
eV K⁻¹. `Eh, El > 0`, and each inactivation term equals 1 at its half-inactivation
temperature `Th` or `Tl`. Leave out `El` and `Tl` to drop low-temperature inactivation.
`r_ref` is the uninhibited rate at `Tref`.

When low-temperature inactivation is omitted and `Eh > E > 0`, evaluation and analytical
optima delegate to `WildlifeEpidemiology.SharpeSchoolfieldTPC`.
"""
struct SharpeSchoolfield{R<:Real} <: ThermalPerformanceCurve
    r_ref::R
    E::R
    Eh::R
    Th::R
    El::R
    Tl::R
    Tref::R
    low::Bool
end

function SharpeSchoolfield(; r_ref, E, Eh, Th, El=nothing, Tl=nothing, Tref=20)
    (El === nothing) == (Tl === nothing) ||
        throw(ArgumentError("give both El and Tl, or neither"))
    low = El !== nothing
    vals = promote(r_ref, E, Eh, Th, low ? El : 0, low ? Tl : 0, Tref)
    return SharpeSchoolfield(vals..., low)
end

function WildlifeEpidemiology.SharpeSchoolfieldTPC(c::SharpeSchoolfield)
    c.low &&
        throw(ArgumentError("WildlifeEpidemiology.SharpeSchoolfieldTPC supports high-temperature inactivation only"))
    return WildlifeEpidemiology.SharpeSchoolfieldTPC(c.r_ref, c.E, c.Eh, c.Th, c.Tref;
                                                     boltzmann=BOLTZMANN_EV)
end

function _ss_delegatable(c::SharpeSchoolfield)
    return !c.low && c isa SharpeSchoolfield{Float64} &&
           isfinite(c.r_ref) && c.r_ref > 0.0 &&
           isfinite(c.E) && c.E > 0.0 &&
           isfinite(c.Eh) && c.Eh > c.E &&
           isfinite(c.Th) && c.Th > -KELVIN_OFFSET &&
           isfinite(c.Tref) && c.Tref > -KELVIN_OFFSET
end

function WildlifeEpidemiology.evaluate_tpc(c::SharpeSchoolfield, T::Real)
    if _ss_delegatable(c)
        return WildlifeEpidemiology.evaluate_tpc(WildlifeEpidemiology.SharpeSchoolfieldTPC(c),
                                                 T)
    end
    K(x) = x + KELVIN_OFFSET
    k, TK = BOLTZMANN_EV, K(T)
    num = c.r_ref * exp(c.E / k * (1 / K(c.Tref) - 1 / TK))
    den = 1 + exp(c.Eh / k * (1 / K(c.Th) - 1 / TK))
    c.low && (den += exp(c.El / k * (1 / TK - 1 / K(c.Tl))))
    return num / den
end

function WildlifeEpidemiology.tpc_optimum(c::SharpeSchoolfield)
    if _ss_delegatable(c)
        return WildlifeEpidemiology.tpc_optimum(WildlifeEpidemiology.SharpeSchoolfieldTPC(c))
    end
    Topt = _golden_optimum(c, -5.0, 45.0, 0.01)
    return (; Topt, rmax=Float64(c(Topt)))
end

"""
    Ratkowsky(; b, Tmin, c, Tmax)

The Ratkowsky model for microbial growth (Ratkowsky et al. 1983):
`√r = b (T − Tmin)(1 − exp(c (T − Tmax)))` for `Tmin < T < Tmax`, and zero outside.
"""
struct Ratkowsky{R<:Real} <: ThermalPerformanceCurve
    b::R
    Tmin::R
    c::R
    Tmax::R
end

function Ratkowsky(; b, Tmin, c, Tmax)
    Tmin < Tmax || throw(ArgumentError("need Tmin < Tmax"))
    return Ratkowsky(promote(b, Tmin, c, Tmax)...)
end

function WildlifeEpidemiology.evaluate_tpc(c::Ratkowsky, T::Real)
    return c.Tmin < T < c.Tmax ?
           (c.b * (T - c.Tmin) * (1 - exp(c.c * (T - c.Tmax))))^2 : zero(c.b * T)
end

"""
    PolynomialTPC(coefficients; Tmin = -Inf, Tmax = Inf, nonnegative = true)

A polynomial in temperature, `Σ coefficients[k+1] T^k`. This is the form Kelly et al. (2024)
fitted to the growth rates of each Bsal isolate. Outside `[Tmin, Tmax]`, the range the
polynomial was fitted on, it returns zero rather than extrapolating. With
`nonnegative = true`, negative values are set to zero.
"""
struct PolynomialTPC{R<:Real} <: ThermalPerformanceCurve
    coefficients::Vector{R}
    Tmin::Float64
    Tmax::Float64
    nonnegative::Bool
end

function PolynomialTPC(coefficients::AbstractVector{<:Real}; Tmin::Real=-Inf,
                       Tmax::Real=Inf,
                       nonnegative::Bool=true)
    return PolynomialTPC(collect(float.(coefficients)), Float64(Tmin), Float64(Tmax),
                         nonnegative)
end

function WildlifeEpidemiology.evaluate_tpc(c::PolynomialTPC, T::Real)
    c.Tmin <= T <= c.Tmax || return zero(first(c.coefficients) * T)
    y = evalpoly(T, c.coefficients)
    return c.nonnegative ? max(y, zero(y)) : y
end

"""
    InterpolatedTPC(temperatures, values; extrapolation = :zero)

A rate measured at a few temperatures, interpolated linearly between them. Outside the
measured range it is zero (`extrapolation = :zero`) or the nearest measured value
(`:flat`). Use it when the data are too sparse to choose a family, as with Woodhams et al.'s
(2008) zoospore rates at four temperatures (`thermal_data(:woodhams2008, :mZ; set_prefix =
"table1")`).
"""
struct InterpolatedTPC{R<:Real} <: ThermalPerformanceCurve
    temperatures::Vector{Float64}
    values::Vector{R}
    extrapolation::Symbol
end

function InterpolatedTPC(temperatures::AbstractVector{<:Real},
                         values::AbstractVector{<:Real};
                         extrapolation::Symbol=:zero)
    length(temperatures) == length(values) >= 2 ||
        throw(ArgumentError("need at least two temperatures, one value each"))
    extrapolation in (:zero, :flat) ||
        throw(ArgumentError("extrapolation is :zero or :flat"))
    i = sortperm(temperatures)
    allunique(temperatures) || throw(ArgumentError("temperatures must be distinct"))
    return InterpolatedTPC(Float64.(temperatures[i]), collect(values[i]), extrapolation)
end

function WildlifeEpidemiology.evaluate_tpc(c::InterpolatedTPC, T::Real)
    ts, vs = c.temperatures, c.values
    if T < ts[1] || T > ts[end]
        c.extrapolation === :zero && return zero(vs[1] * T)
        return T < ts[1] ? vs[1] * one(T) : vs[end] * one(T)
    end
    j = clamp(searchsortedlast(ts, T), 1, length(ts) - 1)
    w = (T - ts[j]) / (ts[j + 1] - ts[j])
    return (1 - w) * vs[j] + w * vs[j + 1]
end

function _golden_optimum(c, lo::Float64, hi::Float64, step::Real)
    Ts = lo:step:hi
    i = argmax(c.(Ts))
    a, b = max(lo, Ts[i] - step), min(hi, Ts[i] + step)
    φ = (sqrt(5) - 1) / 2
    for _ in 1:60
        x1, x2 = b - φ * (b - a), a + φ * (b - a)
        c(x1) >= c(x2) ? (b = x2) : (a = x1)
    end
    return (a + b) / 2
end

function _analytical_optimum(c::WildlifeEpidemiology.BriereTPC)
    return WildlifeEpidemiology.tpc_optimum(c).Topt
end
function _analytical_optimum(c::WildlifeEpidemiology.QuadraticTPC)
    return WildlifeEpidemiology.tpc_optimum(c).Topt
end
function _analytical_optimum(c::WildlifeEpidemiology.GaussianTPC)
    return WildlifeEpidemiology.tpc_optimum(c).Topt
end
function _analytical_optimum(c::WildlifeEpidemiology.SharpeSchoolfieldTPC)
    return WildlifeEpidemiology.tpc_optimum(c).Topt
end
function _analytical_optimum(c::Briere)
    return _briere_delegatable(c) ? WildlifeEpidemiology.tpc_optimum(c).Topt : nothing
end
function _analytical_optimum(c::GaussianQuadratic)
    return _gq_delegatable(c) ? WildlifeEpidemiology.tpc_optimum(c).Topt : nothing
end
function _analytical_optimum(c::CardinalTPC)
    return c.rmax > 0 ? WildlifeEpidemiology.tpc_optimum(c).Topt : nothing
end
function _analytical_optimum(c::SharpeSchoolfield)
    return _ss_delegatable(c) ? WildlifeEpidemiology.tpc_optimum(c).Topt : nothing
end
_analytical_optimum(::WildlifeEpidemiology.AbstractTPC) = nothing

"""
    thermal_optimum(c::WildlifeEpidemiology.AbstractTPC; range = (-5, 45), step = 0.01) -> Float64

The temperature (°C) at which `c` peaks within `range`. For curves with a closed-form
unimodal optimum in `WildlifeEpidemiology` ([`Briere`](@ref), [`GaussianQuadratic`](@ref),
[`CardinalTPC`](@ref), high-temperature [`SharpeSchoolfield`](@ref), and the concrete
`WildlifeEpidemiology.AbstractTPC` families) whose peak lies inside `range`, delegates to
`WildlifeEpidemiology.tpc_optimum`; otherwise searches a grid of spacing `step` and refines
with golden-section search.
"""
function thermal_optimum(c::WildlifeEpidemiology.AbstractTPC; range=(-5.0, 45.0),
                         step::Real=0.01)
    lo, hi = float.(range)
    opt = _analytical_optimum(c)
    if opt !== nothing && lo <= opt <= hi
        return Float64(opt)
    end
    return _golden_optimum(c, lo, hi, step)
end

"""
    IsolateTPC(pathogen, isolate, lineage, trait, curve, source)
    IsolateTPC(key::Symbol, isolate::AbstractString)

A thermal performance curve for one trait of one pathogen isolate, with its provenance. It is
callable like its `curve`.

- `pathogen`: `"Bd"` or `"Bsal"`.
- `trait`: for example `"growth rate r (day⁻¹)"`.
- `source`: the compendium key.

The keyed form builds the curve from the compendium. So far this means
`IsolateTPC(:kelly2024, "Eifel2019")`: Kelly et al.'s (2024) fitted polynomial for that
isolate, on the 0–30 °C range they tested.
"""
struct IsolateTPC{C<:WildlifeEpidemiology.AbstractTPC}
    pathogen::String
    isolate::String
    lineage::String
    trait::String
    curve::C
    source::Symbol
end

(c::IsolateTPC)(T) = c.curve(T)

function IsolateTPC(key::Symbol, isolate::AbstractString)
    key === :kelly2024 ||
        throw(ArgumentError("no isolate curves for $key; the compendium has :kelly2024"))
    recs = parameter_records(key)
    any(r -> r.set == isolate, recs) ||
        throw(ArgumentError("$key has no isolate \"$isolate\""))
    p = parameter_set(key; set=isolate)
    coefs = [getfield(p, Symbol("c$k")) for k in 0:4 if haskey(p, Symbol("c$k"))]
    sys = recs[findfirst(r -> r.set == isolate, recs)].system
    return IsolateTPC(get(sys, "pathogen", "Bsal"), String(isolate),
                      get(sys, "lineage", ""),
                      "growth rate r (day⁻¹), total counts (GrowthCurver)",
                      PolynomialTPC(coefs; Tmin=p.T_tested_min, Tmax=p.T_tested_max), key)
end

"""
    HostTPC(species, trait, curve, source)

A thermal performance curve for a host trait, such as performance, immune function or
survival of infection. It is kept separate from pathogen curves ([`IsolateTPC`](@ref)) so
that thermal mismatch can be built from the two. It is callable like its `curve`. No host
curve has yet been verified for the compendium.
"""
struct HostTPC{C<:WildlifeEpidemiology.AbstractTPC}
    species::String
    trait::String
    curve::C
    source::Symbol
end

(c::HostTPC)(T) = c.curve(T)

"""
    thermal_data(key::Symbol, symbol::Symbol; set_prefix = "") -> (temperatures, values)

The values of compendium symbol `symbol` measured at several temperatures. It reads the
records whose `system.temperature_C` is a number and whose parameter set starts with
`set_prefix`, sorted by temperature. For example, `thermal_data(:woodhams2008, :mZ;
set_prefix = "table1")` gives the encystment rates of Table 1. Pass them to
[`InterpolatedTPC`](@ref) or to a fit.
"""
function thermal_data(key::Symbol, symbol::Symbol; set_prefix::AbstractString="")
    recs = [r
            for r in parameter_records(key)
            if r.symbol === symbol &&
                   startswith(r.set, set_prefix) &&
                   get(r.system, "temperature_C", "") isa Real]
    isempty(recs) &&
        throw(ArgumentError("$key has no $symbol records at stated temperatures"))
    Ts = [Float64(r.system["temperature_C"]) for r in recs]
    allunique(Ts) ||
        throw(ArgumentError("$key.$symbol: several records at one temperature; " *
                            "narrow them with set_prefix"))
    i = sortperm(Ts)
    return Ts[i], [r.value for r in recs][i]
end

"""
    SeasonalTemperature(; mean, amplitude, peak, period = 365)

A sinusoidal temperature (°C) through the year:
`T(t) = mean + amplitude cos(2π (t − peak)/period)`. The phase is stated explicitly as the
time `peak` of the warmest point, in the same time unit as `period`. Callable as `T(t)`.
"""
Base.@kwdef struct SeasonalTemperature{R<:Real}
    mean::R
    amplitude::R
    peak::R
    period::R = 365.0
end

function SeasonalTemperature(mean, amplitude, peak, period)
    return SeasonalTemperature(promote(mean, amplitude, peak, period)...)
end

(s::SeasonalTemperature)(t) = s.mean + s.amplitude * cos(2π * (t - s.peak) / s.period)

"""
    temperature_dependent(rate, T) -> t -> rate(T(t))

Compose a rate function of temperature (a [`ThermalPerformanceCurve`](@ref), an
[`IsolateTPC`](@ref) or any callable) with a temperature series `T(t)`, such as a
[`SeasonalTemperature`](@ref) or an interpolant of observed temperatures. The result is a
time-varying rate to use inside an ODE, SDE or jump right-hand side.
"""
temperature_dependent(rate, T) = t -> rate(T(t))

# ---- Thermal performance curves of Gajewski et al. (2021) ----------------------------------
# Three families from the five that Gajewski et al. (2021, doi:10.1002/ece3.8379) fitted to Bd
# optical density; the other two are Briere (Brière-2) and Ratkowsky above. The forms are those
# of the authors' code (Zenodo doi:10.5281/zenodo.4525954, TPCurves.R and the JAGS models).

"""
    Stinner(; C, k1, k2, Topt)

The Stinner et al. (1974) curve, as coded by Gajewski et al. (2021):
`C / (1 + exp(k1 + k2 T))` for `T < Topt` and `C / (1 + exp(k1 + k2 (2Topt − T)))` from
`Topt` up. With `k2 < 0` it rises to a plateau near `C` and is symmetric about `Topt`. It never
reaches zero.
"""
struct Stinner{R<:Real} <: ThermalPerformanceCurve
    C::R
    k1::R
    k2::R
    Topt::R
end

Stinner(; C, k1, k2, Topt) = Stinner(promote(C, k1, k2, Topt)...)

function WildlifeEpidemiology.evaluate_tpc(c::Stinner, T::Real)
    return T < c.Topt ? c.C / (1 + exp(c.k1 + c.k2 * T)) :
           c.C / (1 + exp(c.k1 + c.k2 * (2c.Topt - T)))
end

"""
    Logan10(; α, c, b, Tmax, ΔT)

The Logan-10 curve (Logan et al. 1976), as coded by Gajewski et al. (2021):
`α (1/(1 + c exp(−b T)) − exp(−(Tmax − T)/ΔT))` for `T < Tmax`, and zero from `Tmax` up. Just
below `Tmax` it is negative; the code does not clip it, and neither does this curve.
"""
struct Logan10{R<:Real} <: ThermalPerformanceCurve
    α::R
    c::R
    b::R
    Tmax::R
    ΔT::R
end

Logan10(; α, c, b, Tmax, ΔT) = Logan10(promote(α, c, b, Tmax, ΔT)...)

function WildlifeEpidemiology.evaluate_tpc(c::Logan10, T::Real)
    return T < c.Tmax ?
           c.α * (1 / (1 + c.c * exp(-c.b * T)) - exp(-(c.Tmax - T) / c.ΔT)) : zero(c.α * T)
end

"""
    SharpeSchoolfieldIkemoto(; ρ, TΦ, ΔHA, ΔHL, TL, ΔHH, TH, R = 1.987,
                             kelvin_offset = 273.15)

The Sharpe–Schoolfield–Ikemoto curve (Ikemoto 2005), as coded by Gajewski et al. (2021):

    r(T) = ρ (T/TΦ) exp(ΔHA/R (1/TΦ − 1/T)) /
           (1 + exp(ΔHL/R (1/TL − 1/T)) + exp(ΔHH/R (1/TH − 1/T)))

with `T` in kelvin, the enthalpies `ΔHA`, `ΔHL < 0`, `ΔHH` in cal mol⁻¹, `R` in
cal K⁻¹ mol⁻¹, and `TΦ` the intrinsic optimum temperature (K). It is called with `T` in °C,
converted by adding `kelvin_offset`. Unlike [`SharpeSchoolfield`](@ref) it has the factor
`T/TΦ`, from Eyring's rate theory.
"""
struct SharpeSchoolfieldIkemoto{R<:Real} <: ThermalPerformanceCurve
    ρ::R
    TΦ::R
    ΔHA::R
    ΔHL::R
    TL::R
    ΔHH::R
    TH::R
    R::R
    kelvin_offset::R
end

function SharpeSchoolfieldIkemoto(; ρ, TΦ, ΔHA, ΔHL, TL, ΔHH, TH, R=1.987,
                                  kelvin_offset=KELVIN_OFFSET)
    return SharpeSchoolfieldIkemoto(promote(ρ, TΦ, ΔHA, ΔHL, TL, ΔHH, TH, R,
                                            kelvin_offset)...)
end

function WildlifeEpidemiology.evaluate_tpc(c::SharpeSchoolfieldIkemoto, T::Real)
    x = T + c.kelvin_offset
    num = c.ρ * (x / c.TΦ) * exp(c.ΔHA / c.R * (1 / c.TΦ - 1 / x))
    den = 1 + exp(c.ΔHL / c.R * (1 / c.TL - 1 / x)) + exp(c.ΔHH / c.R * (1 / c.TH - 1 / x))
    return num / den
end
