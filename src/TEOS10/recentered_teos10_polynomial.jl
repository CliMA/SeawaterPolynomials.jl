#####
##### The TEOS-10 density anomaly polynomial r′(τ, s, ζ), re-centered about a reference state
##### on each vertical level.
#####
##### r′ ≈ 1028 kg m⁻³ while the density differences that drive ocean circulation are 10⁵ to 10⁷
##### times smaller, so that evaluating r′ in single precision and then differencing leaves few
##### significant digits. The Taylor expansion of a polynomial about any point is exact and
##### finite. Evaluating that expansion without its constant term returns the small difference
##### r′(τ, s, ζ) - r′(τ₀, s₀, ζ₀) directly, with a relative error of the order of machine epsilon.
#####

# Rᵢⱼₘ multiplies sⁱ τʲ ζᵐ in r′, with i + j ≤ anomaly_polynomial_degrees[m+1]
const anomaly_polynomial_degrees = (6, 4, 2, 1)

@inline function is_anomaly_monomial(i, j, m)
    m in 0:length(anomaly_polynomial_degrees)-1 || return false
    return i ≥ 0 && j ≥ 0 && i + j ≤ anomaly_polynomial_degrees[m+1]
end

const anomaly_monomials = [(i, j, m) for m in 0:length(anomaly_polynomial_degrees)-1
                                     for j in 0:anomaly_polynomial_degrees[m+1]
                                     for i in 0:anomaly_polynomial_degrees[m+1]-j]

subscript(n) = ('₀', '₁', '₂', '₃', '₄', '₅', '₆')[n+1]
anomaly_coefficient(i, j, m) = getfield(@__MODULE__, Symbol(:R, subscript(i), subscript(j), subscript(m)))

# The constant term of the re-centered polynomial, r′(τ₀, s₀, ζ₀), is not stored
const recentered_monomials = filter(!=((0, 0, 0)), anomaly_monomials)

recentered_index(i, j, m) = findfirst(==((i, j, m)), recentered_monomials)

"""
    recentered_coefficients(s₀, τ₀, ζ₀)

Return the coefficients of the Taylor expansion of the TEOS-10 density anomaly polynomial
`r′(τ, s, ζ)` about `(τ₀, s₀, ζ₀)`, ordered as `recentered_monomials`. The coefficient of
`δsᵃ δτᵇ δζᶜ` is

```math
\\sum_{i ≥ a, j ≥ b, m ≥ c} R_{ijm} \\binom{i}{a} \\binom{j}{b} \\binom{m}{c} s₀^{i-a} τ₀^{j-b} ζ₀^{m-c} ,
```

which is evaluated with the arithmetic of the arguments (use `BigFloat` to get every
coefficient correctly rounded on conversion to a lower precision).
"""
function recentered_coefficients(s₀::FT, τ₀::FT, ζ₀::FT) where FT
    return map(recentered_monomials) do (a, b, c)
        sum(FT(anomaly_coefficient(i, j, m)) *
            binomial(i, a) * binomial(j, b) * binomial(m, c) *
            s₀^(i - a) * τ₀^(j - b) * ζ₀^(m - c)
            for (i, j, m) in anomaly_monomials if i ≥ a && j ≥ b && m ≥ c)
    end
end

#####
##### Horner evaluation of the re-centered polynomial and its derivatives.
#####
##### The expressions are generated from the list of monomials, so that kernels execute
##### straight-line code that reads each coefficient `C[n, k]` once.
#####

# Horner's rule in `x` for `terms` ordered from low to high degree; `nothing` is a term that is absent
function horner_expression(x, terms)
    accumulated = nothing
    for term in reverse(terms)
        accumulated = isnothing(accumulated) ? term :
                      isnothing(term) ? :($accumulated * $x) :
                                        :(muladd($accumulated, $x, $term))
    end
    return accumulated
end

# Nested Horner's rule in δζ, then δτ, then δs, where `term(i, j, m)` multiplies δsⁱ δτʲ δζᵐ
function nested_horner_expression(term)
    ζ_terms = map(0:length(anomaly_polynomial_degrees)-1) do m
        degree = anomaly_polynomial_degrees[m+1]
        τ_terms = [horner_expression(:δs, [term(i, j, m) for i in 0:degree-j]) for j in 0:degree]
        horner_expression(:δτ, τ_terms)
    end
    return horner_expression(:δζ, ζ_terms)
end

function recentered_term(i, j, m, multiplicity=1)
    is_anomaly_monomial(i, j, m) && (i, j, m) != (0, 0, 0) || return nothing
    coefficient = :(C[$(recentered_index(i, j, m)), k])
    return multiplicity == 1 ? coefficient : :($multiplicity * $coefficient)
end

@eval begin
    """
        r″(δs, δτ, δζ, k, C)

    Return `r′(τ₀ + δτ, s₀ + δs, ζ₀ + δζ) - r′(τ₀, s₀, ζ₀)`, where `C[:, k]` are the
    `recentered_coefficients` of `r′` about `(τ₀, s₀, ζ₀)`.
    """
    @inline r″(δs, δτ, δζ, k, C) =
        @inbounds $(nested_horner_expression((i, j, m) -> recentered_term(i, j, m)))

    """
        ∂r″∂τ(δs, δτ, δζ, k, C)

    Return the derivative of `r′(τ, s, ζ)` with respect to `τ` at `(τ₀ + δτ, s₀ + δs, ζ₀ + δζ)`,
    where `C[:, k]` are the `recentered_coefficients` of `r′` about `(τ₀, s₀, ζ₀)`.
    """
    @inline ∂r″∂τ(δs, δτ, δζ, k, C) =
        @inbounds $(nested_horner_expression((i, j, m) -> recentered_term(i, j + 1, m, j + 1)))

    """
        ∂r″∂s(δs, δτ, δζ, k, C)

    Return the derivative of `r′(τ, s, ζ)` with respect to `s` at `(τ₀ + δτ, s₀ + δs, ζ₀ + δζ)`,
    where `C[:, k]` are the `recentered_coefficients` of `r′` about `(τ₀, s₀, ζ₀)`.
    """
    @inline ∂r″∂s(δs, δτ, δζ, k, C) =
        @inbounds $(nested_horner_expression((i, j, m) -> recentered_term(i + 1, j, m, i + 1)))
end

#####
##### Re-centered polynomial
#####

"""
    struct RecenteredTEOS10SeawaterPolynomial{FT, C, V} <: AbstractSeawaterPolynomial

The polynomial approximation to the TEOS-10 standard equation of state for seawater of
`TEOS10SeawaterPolynomial`, re-centered about a reference state on each vertical level.
"""
struct RecenteredTEOS10SeawaterPolynomial{FT, C<:AbstractMatrix{FT}, V<:AbstractVector{FT}} <: AbstractSeawaterPolynomial
                     coefficients :: C
            reference_temperature :: V
               reference_salinity :: V
        reference_scaled_salinity :: V
    reference_geopotential_height :: V
end

const precision_of_recentering = 256

"""
    RecenteredTEOS10SeawaterPolynomial([FT=Float64,] reference_temperature,
                                                     reference_salinity,
                                                     reference_geopotential_height)

Return the polynomial approximation to the TEOS-10 standard equation of state for seawater
of [`TEOS10SeawaterPolynomial`](@ref), re-centered on each vertical level `k` about the
reference state

- `reference_temperature[k]`: conservative temperature `θ₀` [°C],
- `reference_salinity[k]`: absolute salinity `Sᴬ₀` [g/kg],
- `reference_geopotential_height[k]`: geopotential height `Z₀` [m].

The three profiles are first converted to `FT`, so that the reference state used by kernels
is exactly the state about which the polynomial is re-centered. The coefficients of the
re-centered polynomial are then computed in extended precision (which requires the profiles
to be CPU arrays) and rounded to `FT`. The result holds, with `Nz = length(reference_temperature)`,

- `coefficients`: `$(length(recentered_monomials)) × Nz` matrix; `coefficients[:, k]` are the coefficients of
  all the monomials of the Taylor expansion of the density anomaly polynomial about the
  reference state of level `k`, except the constant,
- `reference_temperature`, `reference_salinity`, `reference_geopotential_height`: the
  profiles in `FT`,
- `reference_scaled_salinity`: `s₀ = √((Sᴬ₀ + 32) / Sₐᵤ)`.

The array types are type parameters, and `RecenteredTEOS10SeawaterPolynomial(coefficients,
reference_temperature, reference_salinity, reference_scaled_salinity, reference_geopotential_height)`
rebuilds the polynomial with other arrays (for example, GPU arrays) holding the same values,
which is what `Adapt.adapt` does.

The re-centered polynomial evaluates the density difference from the reference state of a level
[`ρ″`](@ref SeawaterPolynomials.ρ″) without subtracting two large numbers, which makes it
accurate in single precision; see [`RecenteredTEOS10EquationOfState`](@ref).
"""
function RecenteredTEOS10SeawaterPolynomial(FT::DataType, reference_temperature,
                                                          reference_salinity,
                                                          reference_geopotential_height)

    Nz = length(reference_temperature)

    length(reference_salinity) == length(reference_geopotential_height) == Nz ||
        throw(ArgumentError("The reference temperature, salinity and geopotential height " *
                            "must have the same length."))

    θ₀ = convert(Vector{FT}, vec(collect(reference_temperature)))
    Sᴬ₀ = convert(Vector{FT}, vec(collect(reference_salinity)))
    Z₀ = convert(Vector{FT}, vec(collect(reference_geopotential_height)))

    all(S -> S + ΔS > 0, Sᴬ₀) ||
        throw(ArgumentError("The reference salinity must be larger than -$ΔS g/kg."))

    s₀ = zeros(FT, Nz)
    coefficients = zeros(FT, length(recentered_monomials), Nz)

    setprecision(BigFloat, precision_of_recentering) do
        for k in 1:Nz
            s₀ᵏ = s(BigFloat(Sᴬ₀[k]))
            τ₀ᵏ = τ(BigFloat(θ₀[k]))
            ζ₀ᵏ = ζ(BigFloat(Z₀[k]))
            s₀[k] = s₀ᵏ
            coefficients[:, k] .= recentered_coefficients(s₀ᵏ, τ₀ᵏ, ζ₀ᵏ)
        end
    end

    return RecenteredTEOS10SeawaterPolynomial(coefficients, θ₀, Sᴬ₀, s₀, Z₀)
end

RecenteredTEOS10SeawaterPolynomial(reference_temperature, reference_salinity, reference_geopotential_height) =
    RecenteredTEOS10SeawaterPolynomial(Float64, reference_temperature,
                                                reference_salinity,
                                                reference_geopotential_height)

Adapt.adapt_structure(to, polynomial::RecenteredTEOS10SeawaterPolynomial) =
    RecenteredTEOS10SeawaterPolynomial(Adapt.adapt(to, polynomial.coefficients),
                                       Adapt.adapt(to, polynomial.reference_temperature),
                                       Adapt.adapt(to, polynomial.reference_salinity),
                                       Adapt.adapt(to, polynomial.reference_scaled_salinity),
                                       Adapt.adapt(to, polynomial.reference_geopotential_height))

Base.eltype(::RecenteredTEOS10SeawaterPolynomial{FT}) where FT = FT

Base.summary(polynomial::RecenteredTEOS10SeawaterPolynomial{FT}) where FT =
    string("RecenteredTEOS10SeawaterPolynomial{$FT} with ",
           length(polynomial.reference_temperature), " reference levels")

with_float_type(::Type{FT}, polynomial::RecenteredTEOS10SeawaterPolynomial{FT}) where FT = polynomial

with_float_type(FT, polynomial::RecenteredTEOS10SeawaterPolynomial) =
    RecenteredTEOS10SeawaterPolynomial(FT, polynomial.reference_temperature,
                                           polynomial.reference_salinity,
                                           polynomial.reference_geopotential_height)

const RecenteredEOS₁₀ = BoussinesqEquationOfState{<:RecenteredTEOS10SeawaterPolynomial}
const RecenteredTEOS10EquationOfState{FT} = BoussinesqEquationOfState{<:RecenteredTEOS10SeawaterPolynomial, FT} where FT

"""
    RecenteredTEOS10EquationOfState([FT=Float64,] reference_temperature,
                                                  reference_salinity,
                                                  reference_geopotential_height;
                                    reference_density = 1020)

Return a `BoussinesqEquationOfState` with a [`RecenteredTEOS10SeawaterPolynomial`](@ref) of
float type `FT`, which is the equation of state of [`TEOS10EquationOfState`](@ref) re-centered
on each vertical level `k` about the conservative temperature `reference_temperature[k]`, the
absolute salinity `reference_salinity[k]`, and the geopotential height
`reference_geopotential_height[k]`.

With `θ₀`, `Sᴬ₀`, `Z₀` the reference profiles (after their conversion to `FT`), the
re-centered equation of state provides

- `ρ″(θ, Sᴬ, δZ, k, eos)`: the density difference from the reference state of level `k`,
  `ρ′(θ, Sᴬ, Z₀[k] + δZ, eos) - ρ′(θ₀[k], Sᴬ₀[k], Z₀[k], eos)`,
- `thermal_sensitivity(θ, Sᴬ, δZ, k, eos)` and `haline_sensitivity(θ, Sᴬ, δZ, k, eos)`: the
  sensitivities `- ∂ρ/∂θ` and `∂ρ/∂Sᴬ` at `(θ, Sᴬ, Z₀[k] + δZ)`, which are derivatives of the
  same re-centered polynomial,
- `thermal_expansion(θ, Sᴬ, δZ, k, eos)` and `haline_contraction(θ, Sᴬ, δZ, k, eos)`,

where `δZ` is the vertical displacement [m] from `Z₀[k]`, positive upwards. These are algebraic
identities, so that in double precision they agree with `TEOS10EquationOfState` to round-off.
In single precision they avoid subtracting nearly equal numbers, *provided that the
caller passes a displacement `δZ` that was itself not computed as the difference of two heights*.
`k` must be a valid index of the reference profiles.

The functions `ρ`, `ρ′`, `thermal_sensitivity`, `haline_sensitivity`, `thermal_expansion` and
`haline_contraction` of `(θ, Sᴬ, Z, eos)` are those of `TEOS10EquationOfState`.

Example
=======

```jldoctest
using SeawaterPolynomials: ρ″
using SeawaterPolynomials.TEOS10: RecenteredTEOS10EquationOfState

reference_temperature = [1, 2, 10]
reference_salinity = [34.7, 34.8, 35]
reference_geopotential_height = [-4000, -2000, -100]

eos = RecenteredTEOS10EquationOfState(Float32, reference_temperature,
                                               reference_salinity,
                                               reference_geopotential_height)

ρ″(1.01f0, 34.7f0, 0f0, 1, eos)

# output
-0.001768838f0
```
"""
RecenteredTEOS10EquationOfState(FT::DataType, reference_temperature,
                                              reference_salinity,
                                              reference_geopotential_height;
                                reference_density = 1020) =
    BoussinesqEquationOfState(RecenteredTEOS10SeawaterPolynomial(FT, reference_temperature,
                                                                     reference_salinity,
                                                                     reference_geopotential_height),
                              reference_density)

RecenteredTEOS10EquationOfState(reference_temperature, reference_salinity, reference_geopotential_height; kw...) =
    RecenteredTEOS10EquationOfState(Float64, reference_temperature,
                                             reference_salinity,
                                             reference_geopotential_height; kw...)

#####
##### Density difference from the reference state, and sensitivities
#####

# Return (δs, δτ, δζ, s). δs = s - s₀ is computed from s² - s₀² = (Sᴬ - Sᴬ₀) / Sₐᵤ
# rather than by subtracting two square roots.
@inline function recentered_coordinates(θ, Sᴬ, δZ, k, polynomial::RecenteredTEOS10SeawaterPolynomial{FT}) where FT
    θᶜ = convert(FT, θ)
    Sᶜ = convert(FT, Sᴬ)
    sᶜ = s(Sᶜ)

    @inbounds begin
        θ₀ = polynomial.reference_temperature[k]
        Sᴬ₀ = polynomial.reference_salinity[k]
        s₀ = polynomial.reference_scaled_salinity[k]
    end

    δs = (Sᶜ - Sᴬ₀) / (FT(Sₐᵤ) * (sᶜ + s₀))
    δτ = τ(θᶜ - θ₀)
    δζ = ζ(convert(FT, δZ))

    return δs, δτ, δζ, sᶜ
end

@inline function ρ″(θ, Sᴬ, δZ, k, eos::RecenteredEOS₁₀)
    polynomial = eos.seawater_polynomial
    δs, δτ, δζ, sᶜ = recentered_coordinates(θ, Sᴬ, δZ, k, polynomial)
    return r″(δs, δτ, δζ, k, polynomial.coefficients)
end

@inline function thermal_sensitivity(θ, Sᴬ, δZ, k, eos::RecenteredTEOS10EquationOfState{FT}) where FT
    polynomial = eos.seawater_polynomial
    δs, δτ, δζ, sᶜ = recentered_coordinates(θ, Sᴬ, δZ, k, polynomial)
    return - ∂r″∂τ(δs, δτ, δζ, k, polynomial.coefficients) / FT(θᵤ)
end

@inline function haline_sensitivity(θ, Sᴬ, δZ, k, eos::RecenteredTEOS10EquationOfState{FT}) where FT
    polynomial = eos.seawater_polynomial
    δs, δτ, δζ, sᶜ = recentered_coordinates(θ, Sᴬ, δZ, k, polynomial)
    return ∂r″∂s(δs, δτ, δζ, k, polynomial.coefficients) / (2 * FT(Sₐᵤ) * sᶜ)
end

#####
##### Functions of (θ, Sᴬ, Z), as for TEOS10SeawaterPolynomial
#####

@inline ρ(θ, Sᴬ, Z, ::RecenteredEOS₁₀) = _ρ(τ(θ), s(Sᴬ), ζ(Z))
@inline ρ′(θ, Sᴬ, Z, eos::RecenteredEOS₁₀) = r′(τ(θ), s(Sᴬ), ζ(Z)) - eos.reference_density
@inline thermal_sensitivity(θ, Sᴬ, Z, ::RecenteredEOS₁₀) = _a(τ(θ), s(Sᴬ), ζ(Z))
@inline haline_sensitivity(θ, Sᴬ, Z, ::RecenteredEOS₁₀) = _b(τ(θ), s(Sᴬ), ζ(Z)) / s(Sᴬ)
