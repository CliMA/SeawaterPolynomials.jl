using
    Test,
    Random,
    SeawaterPolynomials,
    SeawaterPolynomials.SecondOrderSeawaterPolynomials,
    SeawaterPolynomials.TEOS10

using SeawaterPolynomials: AbstractSeawaterPolynomial, BoussinesqEquationOfState

import GibbsSeaWater

""" Test instantiation of a RoquetSeawaterPolynomial."""
function instantiate_roquet_polynomial(FT, coefficient_set)
    polynomial = RoquetSeawaterPolynomial(FT, coefficient_set)
    return typeof(polynomial) <: AbstractSeawaterPolynomial
end

""" Test instantiation of a RoquetEquationOfState."""
function instantiate_roquet_equation_of_state(FT, coefficient_set)
    eos = RoquetEquationOfState(FT, coefficient_set)
    return typeof(eos) <: BoussinesqEquationOfState
end

""" Test instantiation of TEOS10SeawaterPolynomial."""
function instantiate_teos10_polynomial(FT)
    polynomial = TEOS10SeawaterPolynomial(FT)
    return typeof(polynomial) <: AbstractSeawaterPolynomial
end

""" Test instantiation of a RoquetEquationOfState."""
function instantiate_teos10_equation_of_state(FT)
    eos = TEOS10EquationOfState(FT)
    return typeof(eos) <: BoussinesqEquationOfState
end

#####
##### Utilities for testing the re-centered TEOS-10 polynomial
#####

root_mean_square(x) = sqrt(sum(abs2, x) / length(x))

# The "deep" and "global" samples of ocean states of Oceananigans' single-precision
# validation (validation/single_precision/cancellation_errors.jl), on which Float32 errors
# of `ρ′` were first measured.
const deep_ocean = (temperature_range = (0, 4), salinity_range = (34.6, 35), depth_range = (-5000, -1000))
const global_ocean = (temperature_range = (-2, 30), salinity_range = (30, 38), depth_range = (-5500, 0))

function ocean_sample(samples; temperature_range, salinity_range, depth_range, seed = 42)
    rng = Xoshiro(seed)
    uniform_sample(range) = Float32.(range[1] .+ (range[2] - range[1]) .* rand(rng, samples))
    θ = uniform_sample(temperature_range)
    Sᴬ = uniform_sample(salinity_range)
    Z = uniform_sample(depth_range)
    return θ, Sᴬ, Z
end

""" Return `Nz` uniformly spaced levels spanning `depth_range`, and the level that each `Z` belongs to. """
function sample_levels(Z, depth_range, Nz)
    Δz = (depth_range[2] - depth_range[1]) / Nz
    Z₀ = [depth_range[1] + (k - 1/2) * Δz for k in 1:Nz]
    k = [clamp(floor(Int, (Zₙ - depth_range[1]) / Δz) + 1, 1, Nz) for Zₙ in Z]
    return Z₀, k
end

""" Return the mean of `c` on each of the `Nz` levels, like a horizontal-mean reference profile. """
level_mean(c, k, Nz) = [sum(Float64, c[k .== level]) / count(==(level), k) for level in 1:Nz]

"""
Return reference profiles for the sample `(θ, Sᴬ, Z)` and the level of each sample:
the level means of the sample, shifted by `temperature_shift` and `salinity_shift`.
"""
function sample_reference(θ, Sᴬ, Z, depth_range, Nz; temperature_shift = 0, salinity_shift = 0)
    Z₀, k = sample_levels(Z, depth_range, Nz)
    θ₀ = level_mean(θ, k, Nz) .+ temperature_shift
    Sᴬ₀ = level_mean(Sᴬ, k, Nz) .+ salinity_shift
    return θ₀, Sᴬ₀, Z₀, k
end

"""
Return the largest errors over a sample of ocean states of the Float64 re-centered equation of
state against the `TEOS10EquationOfState` evaluated in `BigFloat`.
"""
function recentered_float64_errors(samples, Nz; depth_range, temperature_shift = 0, salinity_shift = 0, kw...)
    θ, Sᴬ, Z = ocean_sample(samples; depth_range, kw...)
    θ₀, Sᴬ₀, Z₀, k = sample_reference(θ, Sᴬ, Z, depth_range, Nz; temperature_shift, salinity_shift)

    eos = RecenteredTEOS10EquationOfState(Float64, θ₀, Sᴬ₀, Z₀)
    teos10 = TEOS10EquationOfState(Float64)

    density_error = 0.0
    relative_density_error = 0.0
    float64_density_difference = 0.0
    thermal_error = 0.0
    haline_error = 0.0
    tabulated_thermal_difference = 0.0
    tabulated_haline_difference = 0.0

    setprecision(BigFloat, 256) do
        ρ′(θ, Sᴬ, Z) = SeawaterPolynomials.ρ′(θ, Sᴬ, Z, teos10)
        δ = big"1e-30"

        for n in 1:samples
            θₙ, Sₙ, kₙ = Float64(θ[n]), Float64(Sᴬ[n]), k[n]
            δZ = Float64(Z[n]) - Z₀[kₙ]
            θᵣ, Sᵣ, Zᵣ = big(θ₀[kₙ]), big(Sᴬ₀[kₙ]), big(Z₀[kₙ])
            θᵇ, Sᵇ, Zᵇ = big(θₙ), big(Sₙ), Zᵣ + big(δZ)

            exact = ρ′(θᵇ, Sᵇ, Zᵇ) - ρ′(θᵣ, Sᵣ, Zᵣ)
            ρ″ = SeawaterPolynomials.ρ″(θₙ, Sₙ, δZ, kₙ, eos)

            # Round-off is measured against the sum of the changes of density with temperature,
            # salinity and height: `exact` itself can be arbitrarily small when they compensate.
            scale = abs(ρ′(θᵇ, Sᵇ, Zᵇ) - ρ′(θᵣ, Sᵇ, Zᵇ)) +
                    abs(ρ′(θᵣ, Sᵇ, Zᵇ) - ρ′(θᵣ, Sᵣ, Zᵇ)) +
                    abs(ρ′(θᵣ, Sᵣ, Zᵇ) - ρ′(θᵣ, Sᵣ, Zᵣ))

            density_error = max(density_error, abs(ρ″ - exact) / scale)
            relative_density_error = max(relative_density_error, abs(ρ″ - exact) / abs(exact))

            Zₙ = Z₀[kₙ] + δZ
            float64_difference = ρ′(θₙ, Sₙ, Zₙ) - ρ′(θ₀[kₙ], Sᴬ₀[kₙ], Z₀[kₙ])
            float64_density_difference = max(float64_density_difference, abs(ρ″ - float64_difference))

            a_exact = - (ρ′(θᵇ + δ, Sᵇ, Zᵇ) - ρ′(θᵇ - δ, Sᵇ, Zᵇ)) / 2δ
            b_exact = (ρ′(θᵇ, Sᵇ + δ, Zᵇ) - ρ′(θᵇ, Sᵇ - δ, Zᵇ)) / 2δ
            a = SeawaterPolynomials.thermal_sensitivity(θₙ, Sₙ, δZ, kₙ, eos)
            b = SeawaterPolynomials.haline_sensitivity(θₙ, Sₙ, δZ, kₙ, eos)
            a_tabulated = SeawaterPolynomials.thermal_sensitivity(θₙ, Sₙ, Zₙ, teos10)
            b_tabulated = SeawaterPolynomials.haline_sensitivity(θₙ, Sₙ, Zₙ, teos10)

            thermal_error = max(thermal_error, abs(a / a_exact - 1))
            haline_error = max(haline_error, abs(b / b_exact - 1))
            tabulated_thermal_difference = max(tabulated_thermal_difference, abs(a / a_tabulated - 1))
            tabulated_haline_difference = max(tabulated_haline_difference, abs(b / b_tabulated - 1))
        end
    end

    return (; density_error, relative_density_error, float64_density_difference, thermal_error, haline_error,
              tabulated_thermal_difference, tabulated_haline_difference)
end

"""
Return Float32 errors of the re-centered equation of state and of `TEOS10EquationOfState`
against Float64 `TEOS10EquationOfState`, for the same (Float32-representable) inputs.
"""
function recentered_float32_errors(samples, Nz; depth_range, temperature_contrast = 0.01, kw...)
    θ, Sᴬ, Z = ocean_sample(samples; depth_range, kw...)
    θ₀, Sᴬ₀, Z₀, k = sample_reference(θ, Sᴬ, Z, depth_range, Nz)

    eos = RecenteredTEOS10EquationOfState(Float32, θ₀, Sᴬ₀, Z₀)
    teos10 = TEOS10EquationOfState(Float32)
    teos10_float64 = TEOS10EquationOfState(Float64)

    polynomial = eos.seawater_polynomial
    θᵣ = Float64.(polynomial.reference_temperature[k])
    Sᵣ = Float64.(polynomial.reference_salinity[k])
    Zᵣ = Float64.(polynomial.reference_geopotential_height[k])

    # The Float32 displacement is an input, as it is in a model that carries the displacement
    δZ = Float32.(Float64.(Z) .- Zᵣ)
    θ⁺ = θ .+ Float32(temperature_contrast)

    θ₆₄, θ⁺₆₄, S₆₄, Z₆₄ = Float64.(θ), Float64.(θ⁺), Float64.(Sᴬ), Zᵣ .+ Float64.(δZ)
    Z₃₂ = Float32.(Z₆₄)

    ρ′₆₄ = SeawaterPolynomials.ρ′.(θ₆₄, S₆₄, Z₆₄, Ref(teos10_float64))
    ρ″₆₄ = ρ′₆₄ .- SeawaterPolynomials.ρ′.(θᵣ, Sᵣ, Zᵣ, Ref(teos10_float64))
    Δρ₆₄ = SeawaterPolynomials.ρ′.(θ⁺₆₄, S₆₄, Z₆₄, Ref(teos10_float64)) .- ρ′₆₄
    a₆₄ = SeawaterPolynomials.thermal_sensitivity.(θ₆₄, S₆₄, Z₆₄, Ref(teos10_float64))
    b₆₄ = SeawaterPolynomials.haline_sensitivity.(θ₆₄, S₆₄, Z₆₄, Ref(teos10_float64))

    ρ″ = SeawaterPolynomials.ρ″.(θ, Sᴬ, δZ, k, Ref(eos))
    Δρ = SeawaterPolynomials.ρ″.(θ⁺, Sᴬ, δZ, k, Ref(eos)) .- ρ″
    a = SeawaterPolynomials.thermal_sensitivity.(θ, Sᴬ, δZ, k, Ref(eos))
    b = SeawaterPolynomials.haline_sensitivity.(θ, Sᴬ, δZ, k, Ref(eos))

    ρ′ = SeawaterPolynomials.ρ′.(θ, Sᴬ, Z₃₂, Ref(teos10))
    Δρ′ = SeawaterPolynomials.ρ′.(θ⁺, Sᴬ, Z₃₂, Ref(teos10)) .- ρ′

    return (density_error = root_mean_square(ρ″ .- ρ″₆₄),
            maximum_density_error = maximum(abs, ρ″ .- ρ″₆₄),
            contrast_error = root_mean_square(Δρ .- Δρ₆₄) / root_mean_square(Δρ₆₄),
            thermal_error = root_mean_square(a ./ a₆₄ .- 1),
            haline_error = root_mean_square(b ./ b₆₄ .- 1),
            teos10_density_error = root_mean_square(ρ′ .- ρ′₆₄),
            teos10_contrast_error = root_mean_square(Δρ′ .- Δρ₆₄) / root_mean_square(Δρ₆₄))
end

contains_float64(x) = x isa Float64
contains_float64(x::Expr) = any(contains_float64, x.args)
contains_float64(x::Core.PiNode) = contains_float64(x.val)
contains_float64(x::Core.ReturnNode) = isdefined(x, :val) && contains_float64(x.val)

""" Return whether the optimized code of `f(arguments...)` computes or holds any `Float64`. """
function computes_in_float64(f, arguments...)
    code, return_type = only(Base.code_typed(f, typeof(arguments)))
    types = [Core.Compiler.widenconst(type) for type in code.ssavaluetypes]
    return return_type == Float64 || Float64 in types || any(contains_float64, code.code)
end

allocations(f, arguments...) = @allocated f(arguments...)

const Adapt = SeawaterPolynomials.Adapt

""" An adaptor that replaces every `Array` with a view of it, as GPU adaptors replace it with a device array. """
struct ViewAdaptor end

Adapt.adapt_storage(::ViewAdaptor, a::Array) = view(a, axes(a)...)

@testset "Second-order seawater polynomials" begin
    for coefficient_set in (
                            :Linear,
                            :Cabbeling,
                            :CabbelingThermobaricity,
                            :Freezing,
                            :SecondOrder,
                            :SimplestRealistic
                           )

        for FT in (Float64, Float32)
            @test instantiate_roquet_polynomial(FT, coefficient_set)
            @test instantiate_roquet_equation_of_state(FT, coefficient_set)

            eos = RoquetEquationOfState(FT, coefficient_set)

            @test SeawaterPolynomials.ρ′(0, 0, 0, eos) == 0
            @test SeawaterPolynomials.haline_sensitivity(0, 0, 0, eos) ==
                    eos.seawater_polynomial.R₁₀₀
            @test SeawaterPolynomials.thermal_sensitivity(0, 0, 0, eos) ==
                    - eos.seawater_polynomial.R₀₁₀

            # Sensitivities are consistent with derivatives of ρ′:
            # thermal_sensitivity = -∂ρ′/∂θ and haline_sensitivity = +∂ρ′/∂Sᴬ
            θ, Sᴬ, Z, δ = 10.0, 35.0, -1000.0, 1e-3
            ρ′(θ, Sᴬ) = SeawaterPolynomials.ρ′(θ, Sᴬ, Z, RoquetEquationOfState(Float64, coefficient_set))
            ∂ρ′∂θ = (ρ′(θ + δ, Sᴬ) - ρ′(θ - δ, Sᴬ)) / 2δ
            ∂ρ′∂S = (ρ′(θ, Sᴬ + δ) - ρ′(θ, Sᴬ - δ)) / 2δ
            @test SeawaterPolynomials.thermal_sensitivity(FT(θ), FT(Sᴬ), FT(Z), eos) ≈ - ∂ρ′∂θ rtol=1e-4
            @test SeawaterPolynomials.haline_sensitivity(FT(θ), FT(Sᴬ), FT(Z), eos) ≈ ∂ρ′∂S rtol=1e-4

            # Warm water expands and salty water contracts
            @test SeawaterPolynomials.thermal_expansion(θ, Sᴬ, Z, eos) > 0
            @test SeawaterPolynomials.haline_contraction(θ, Sᴬ, Z, eos) > 0
        end
    end

end

@testset "TEOS-10 seawater polynomials" begin
    for FT in (Float64, Float32)
        @test instantiate_teos10_polynomial(FT)
        @test instantiate_teos10_equation_of_state(FT)

        eos = TEOS10EquationOfState(FT)
        # Test/check values from Roquet et al. (2014).
        θ = 10.0    # [C]
        S = 30.0    # [g/kg]
        Z = - 1e3 # [m]

        τ = SeawaterPolynomials.TEOS10.τ(θ)
        s = SeawaterPolynomials.TEOS10.s(S)
        ζ = SeawaterPolynomials.TEOS10.ζ(Z)

        @test SeawaterPolynomials.TEOS10.r₀(ζ) ≈ 4.59763035
        @test SeawaterPolynomials.TEOS10.r′(τ, s, ζ) ≈ 1022.85377

        @test SeawaterPolynomials.ρ(θ, S, Z, eos) ≈ 1027.45140
        
        @test SeawaterPolynomials.TEOS10.thermal_sensitivity(θ, S, Z, eos) ≈ 0.179646281
        @test SeawaterPolynomials.TEOS10.haline_sensitivity(θ, S, Z, eos) ≈ 0.765555368
    end

end

@testset "Re-centered TEOS-10 seawater polynomial" begin
    θ₀ = [1, 2, 10.3]
    Sᴬ₀ = [34.7, 34.8, 35.1]
    Z₀ = [-4000, -2000, -100]

    @testset "Polynomial structure" begin
        coefficient_names = filter(name -> occursin(r"^R[₀-₆]{3}$", string(name)), names(TEOS10; all=true))
        @test length(coefficient_names) == 52
        @test length(TEOS10.anomaly_monomials) == 52
        @test Set(Symbol(:R, TEOS10.subscript.(monomial)...) for monomial in TEOS10.anomaly_monomials) == Set(coefficient_names)
        @test length(TEOS10.recentered_monomials) == 51
        @test !((0, 0, 0) in TEOS10.recentered_monomials)

        # Re-centering about the origin returns the original coefficients
        coefficients = TEOS10.recentered_coefficients(0.0, 0.0, 0.0)
        @test all(coefficients[n] == TEOS10.anomaly_coefficient(monomial...)
                  for (n, monomial) in enumerate(TEOS10.recentered_monomials))
    end

    @testset "Instantiation [$FT]" for FT in (Float64, Float32)
        polynomial = RecenteredTEOS10SeawaterPolynomial(FT, θ₀, Sᴬ₀, Z₀)
        @test polynomial isa AbstractSeawaterPolynomial
        @test eltype(polynomial) == FT
        @test size(polynomial.coefficients) == (51, 3)
        @test eltype(polynomial.coefficients) == FT
        @test polynomial.reference_temperature == FT.(θ₀)
        @test polynomial.reference_salinity == FT.(Sᴬ₀)
        @test polynomial.reference_geopotential_height == FT.(Z₀)
        @test polynomial.reference_scaled_salinity ≈ TEOS10.s.(Sᴬ₀)

        eos = RecenteredTEOS10EquationOfState(FT, θ₀, Sᴬ₀, Z₀)
        @test eos isa BoussinesqEquationOfState
        @test eos isa RecenteredTEOS10EquationOfState{FT}
        @test eltype(eos) == FT
        @test eos.reference_density === FT(1020)
        @test RecenteredTEOS10EquationOfState(FT, θ₀, Sᴬ₀, Z₀; reference_density=1026).reference_density === FT(1026)
        @test repr(eos) == "BoussinesqEquationOfState{$FT}:\n" *
                           "├── seawater_polynomial: RecenteredTEOS10SeawaterPolynomial{$FT} with 3 reference levels\n" *
                           "└── reference_density: 1020.0"

        # The density difference from the reference state vanishes at the reference state
        for k in 1:3
            @test SeawaterPolynomials.ρ″(FT(θ₀[k]), FT(Sᴬ₀[k]), 0, k, eos) === zero(FT)
            @test SeawaterPolynomials.density_perturbation(FT(θ₀[k]), FT(Sᴬ₀[k]), 0, k, eos) === zero(FT)
        end

        # Functions of (θ, Sᴬ, Z) are those of TEOS10EquationOfState
        teos10 = TEOS10EquationOfState(FT)
        θ, Sᴬ, Z = FT(10), FT(30), FT(-1e3)
        for f in (SeawaterPolynomials.ρ,
                  SeawaterPolynomials.ρ′,
                  SeawaterPolynomials.thermal_sensitivity,
                  SeawaterPolynomials.haline_sensitivity,
                  SeawaterPolynomials.thermal_expansion,
                  SeawaterPolynomials.haline_contraction)

            @test f(θ, Sᴬ, Z, eos) === f(θ, Sᴬ, Z, teos10)
        end

        a = SeawaterPolynomials.thermal_sensitivity(θ, Sᴬ, 1, 2, eos)
        b = SeawaterPolynomials.haline_sensitivity(θ, Sᴬ, 1, 2, eos)
        @test SeawaterPolynomials.thermal_expansion(θ, Sᴬ, 1, 2, eos) === a / eos.reference_density
        @test SeawaterPolynomials.haline_contraction(θ, Sᴬ, 1, 2, eos) === b / eos.reference_density
    end

    @test RecenteredTEOS10SeawaterPolynomial(θ₀, Sᴬ₀, Z₀) isa RecenteredTEOS10SeawaterPolynomial{Float64}
    @test RecenteredTEOS10EquationOfState(θ₀, Sᴬ₀, Z₀) isa RecenteredTEOS10EquationOfState{Float64}
    @test_throws ArgumentError RecenteredTEOS10SeawaterPolynomial(θ₀, Sᴬ₀, Z₀[1:2])
    @test_throws ArgumentError RecenteredTEOS10SeawaterPolynomial(θ₀, [34.7, -40, 35.1], Z₀)

    @testset "with_float_type" begin
        eos = RecenteredTEOS10EquationOfState(Float64, θ₀, Sᴬ₀, Z₀)
        @test SeawaterPolynomials.with_float_type(Float64, eos).seawater_polynomial === eos.seawater_polynomial

        # Changing the float type re-centers the polynomial about the converted reference state
        eos₃₂ = SeawaterPolynomials.with_float_type(Float32, eos)
        direct = RecenteredTEOS10EquationOfState(Float32, θ₀, Sᴬ₀, Z₀)
        @test eos₃₂ isa RecenteredTEOS10EquationOfState{Float32}
        @test eos₃₂.seawater_polynomial.coefficients == direct.seawater_polynomial.coefficients
        @test eos₃₂.seawater_polynomial.reference_temperature == Float32.(θ₀)

        eos₆₄ = SeawaterPolynomials.with_float_type(Float64, eos₃₂)
        @test eos₆₄ isa RecenteredTEOS10EquationOfState{Float64}
        @test eos₆₄.seawater_polynomial.reference_temperature == Float32.(θ₀)
        @test eos₆₄.seawater_polynomial.reference_salinity == Float32.(Sᴬ₀)
    end

    @testset "Float64 equivalence with TEOS10EquationOfState [$name, $Nz levels]" for
        (name, sample) in (("deep", deep_ocean), ("global", global_ocean)),
        (Nz, temperature_shift, salinity_shift) in ((20, 0, 0), (1, 0, 0), (7, 5, -1))

        errors = recentered_float64_errors(2000, Nz; temperature_shift, salinity_shift, sample...)

        # The re-centered polynomial is an algebraic identity
        @test errors.density_error < 1e-14
        @test errors.float64_density_difference < 1e-11
        @test errors.thermal_error < 1e-13
        @test errors.haline_error < 1e-13

        # The sensitivities of `TEOS10EquationOfState` are separate polynomials, whose
        # coefficients are tabulated to 11 digits, rather than derivatives of the density
        @test errors.tabulated_thermal_difference < 1e-8
        @test errors.tabulated_haline_difference < 1e-8
    end

    @testset "Float32 accuracy [$name]" for (name, sample) in (("deep", deep_ocean), ("global", global_ocean))
        errors = recentered_float32_errors(100_000, 20; sample...)

        @test errors.contrast_error < 1e-4
        @test errors.density_error < 1e-6
        @test errors.thermal_error < 1e-6
        @test errors.haline_error < 1e-6

        # ... while Float32 `ρ′` is two orders of magnitude less accurate
        @test errors.teos10_contrast_error > 100 * errors.contrast_error
        @test errors.teos10_density_error > 100 * errors.density_error
    end

    @testset "Kernel safety" begin
        float32_eos = RecenteredTEOS10EquationOfState(Float32, θ₀, Sᴬ₀, Z₀)
        polynomial = float32_eos.seawater_polynomial

        # The storage can be any array, for example the device arrays of a GPU kernel
        with_views = RecenteredTEOS10SeawaterPolynomial(view(polynomial.coefficients, :, :),
                                                        view(polynomial.reference_temperature, :),
                                                        view(polynomial.reference_salinity, :),
                                                        view(polynomial.reference_scaled_salinity, :),
                                                        view(polynomial.reference_geopotential_height, :))

        view_eos = BoussinesqEquationOfState(with_views, float32_eos.reference_density)
        @test view_eos isa RecenteredTEOS10EquationOfState{Float32}

        for eos in (float32_eos, view_eos),
            f in (SeawaterPolynomials.ρ″,
                  SeawaterPolynomials.thermal_sensitivity,
                  SeawaterPolynomials.haline_sensitivity,
                  SeawaterPolynomials.thermal_expansion,
                  SeawaterPolynomials.haline_contraction)

            arguments = (2.3f0, 34.9f0, 0.5f0, 2, eos)
            @test (@inferred f(arguments...)) isa Float32
            @test f(arguments...) == f(2.3f0, 34.9f0, 0.5f0, 2, float32_eos)
            @test allocations(f, arguments...) == 0
            @test !computes_in_float64(f, arguments...)
        end

        float64_eos = RecenteredTEOS10EquationOfState(Float64, θ₀, Sᴬ₀, Z₀)
        @test (@inferred SeawaterPolynomials.ρ″(2.3, 34.9, 0.5, 2, float64_eos)) isa Float64
        @test computes_in_float64(SeawaterPolynomials.ρ″, 2.3, 34.9, 0.5, 2, float64_eos)
    end
end

@testset "Adapt" begin
    @testset "Equations of state without arrays [$FT]" for FT in (Float64, Float32)
        equations_of_state = [TEOS10EquationOfState(FT),
                              TEOS10EquationOfState(FT; reference_density=1026),
                              RoquetEquationOfState(FT, :Linear),
                              RoquetEquationOfState(FT, :SecondOrder)]

        for eos in equations_of_state, to in (ViewAdaptor(), Array)
            @test (@inferred Adapt.adapt(to, eos)) === eos
        end
    end

    @testset "Re-centered TEOS-10 equation of state [$FT]" for FT in (Float64, Float32)
        eos = RecenteredTEOS10EquationOfState(FT, [1, 2, 10.3], [34.7, 34.8, 35.1], [-4000, -2000, -100];
                                              reference_density = 1026)

        polynomial = eos.seawater_polynomial
        adapted_eos = @inferred Adapt.adapt(ViewAdaptor(), eos)
        adapted_polynomial = adapted_eos.seawater_polynomial

        @test adapted_eos isa RecenteredTEOS10EquationOfState{FT}
        @test adapted_eos.reference_density === eos.reference_density
        @test adapted_polynomial isa RecenteredTEOS10SeawaterPolynomial{FT, <:SubArray{FT, 2}, <:SubArray{FT, 1}}
        @test adapted_polynomial === @inferred Adapt.adapt(ViewAdaptor(), polynomial)

        for name in fieldnames(RecenteredTEOS10SeawaterPolynomial)
            @test parent(getfield(adapted_polynomial, name)) === getfield(polynomial, name)
        end

        for f in (SeawaterPolynomials.ρ″,
                  SeawaterPolynomials.thermal_sensitivity,
                  SeawaterPolynomials.haline_sensitivity,
                  SeawaterPolynomials.thermal_expansion,
                  SeawaterPolynomials.haline_contraction)

            arguments = (FT(2.3), FT(34.9), FT(0.5), 2)
            @test (@inferred f(arguments..., adapted_eos)) === f(arguments..., eos)
            @test allocations(f, arguments..., adapted_eos) == 0
        end

        # Adapting to the array type that is already held changes nothing
        @test Adapt.adapt(Array, eos).seawater_polynomial.coefficients === polynomial.coefficients
    end
end

@testset "show" begin
    show_polynomial_string = repr(RoquetSeawaterPolynomial(:SecondOrder))
    R₀₁₀ = 0.182e-1
    R₁₀₀ = 8.078e-1
    R₀₂₀ = 4.937e-3
    R₀₁₁ = 2.4677e-5
    R₂₀₀ = 1.115e-4
    R₁₀₁ = 8.241e-6
    R₁₁₀ = 2.446e-3
    test_polynomial_string =
        "ρ' = $(eval(R₁₀₀)) Sᴬ + $(eval(R₀₁₀)) θ - $(eval(R₀₂₀)) θ² - $(eval(R₀₁₁)) θ Z - $(eval(R₂₀₀)) Sᴬ² - $(eval(R₁₀₁)) Sᴬ Z - $(eval(R₁₁₀)) Sᴬ θ"
    @test show_polynomial_string == test_polynomial_string
end

@testset "TEOS-10 temperature conversions vs GibbsSeaWater" begin
    pinned_points = [
      # (Sᴬ,   T,      p,    label)
        (35.0, 10.0,    0.0, "mid Atlantic surface"),
        (34.5, 20.0,  100.0, "equatorial Pacific"),
        (34.9,  2.0, 4000.0, "NE Atlantic deep"),
        (33.0, -1.0, 1500.0, "Southern Ocean"),
        ( 8.0,  5.0,    0.0, "Baltic Sea"),
        (35.0, 25.0,    0.0, "Caribbean"),
    ]

    @testset "pinned points: $label" for (Sᴬ, T, p, label) in pinned_points
        θ = GibbsSeaWater.gsw_ct_from_t(Sᴬ, T, p)
        @test θ_from_θᴾ(Sᴬ, T)    ≈ GibbsSeaWater.gsw_ct_from_pt(Sᴬ, T)    rtol=1e-12
        @test θᴾ_from_T(Sᴬ, T, p) ≈ GibbsSeaWater.gsw_pt0_from_t(Sᴬ, T, p) rtol=1e-12
        @test θ_from_T(Sᴬ, T, p)  ≈ GibbsSeaWater.gsw_ct_from_t(Sᴬ, T, p)  rtol=1e-12
        @test θᴾ_from_θ(Sᴬ, θ)    ≈ GibbsSeaWater.gsw_pt_from_ct(Sᴬ, θ)    rtol=1e-12
    end

    @testset "random sweep" begin
        Random.seed!(20260429)
        for _ in 1:200
            Sᴬ = 30 + 10 * rand()
            θᴾ = -2 + 32 * rand()
            T  = -2 + 32 * rand()
            p  = 6000 * rand()
            θ  = GibbsSeaWater.gsw_ct_from_pt(Sᴬ, θᴾ)

            @test θ_from_θᴾ(Sᴬ, θᴾ)   ≈ GibbsSeaWater.gsw_ct_from_pt(Sᴬ, θᴾ)   rtol=1e-12
            @test θᴾ_from_T(Sᴬ, T, p) ≈ GibbsSeaWater.gsw_pt0_from_t(Sᴬ, T, p) rtol=1e-12
            @test θ_from_T(Sᴬ, T, p)  ≈ GibbsSeaWater.gsw_ct_from_t(Sᴬ, T, p)  rtol=1e-12
            @test θᴾ_from_θ(Sᴬ, θ)    ≈ GibbsSeaWater.gsw_pt_from_ct(Sᴬ, θ)    rtol=1e-12
        end
    end
end

@testset "TEOS-10 freezing temperature" begin
    function gsw_freezing_derivatives(Sᴬ, p, saturation_fraction)
        salinity_derivative, pressure_derivative = Ref{Float64}(), Ref{Float64}()
        GibbsSeaWater.gsw_ct_freezing_first_derivatives_poly(Sᴬ, p, saturation_fraction, salinity_derivative, pressure_derivative)
        return salinity_derivative[], pressure_derivative[] * 1e4 # K/Pa → K/dbar
    end

    function central_difference(f, x, h)
        return (f(x + h) - f(x - h)) / 2h
    end

    pinned_points = [
      # (Sᴬ,   p,      label)
        (35.0,    0.0, "standard ocean surface"),
        (34.5,  500.0, "ice shelf base"),
        (34.7, 2000.0, "deep grounding line"),
        ( 8.0,    0.0, "Baltic Sea"),
        ( 0.0,    0.0, "fresh water"),
    ]

    @testset "pinned points: $label" for (Sᴬ, p, label) in pinned_points
        for saturation_fraction in (0, 0.5, 1)
            @test θᶠʳ(Sᴬ, p, saturation_fraction) ≈ GibbsSeaWater.gsw_ct_freezing_poly(Sᴬ, p, saturation_fraction) rtol=1e-12
        end
        @test θᶠʳ(Sᴬ, p) == θᶠʳ(Sᴬ, p, 1)
    end

    @testset "random sweep" begin
        Random.seed!(20260929)
        for _ in 1:200
            Sᴬ = 1 + 41 * rand()
            p  = 3000 * rand()
            saturation_fraction = rand()

            @test θᶠʳ(Sᴬ, p, saturation_fraction) ≈ GibbsSeaWater.gsw_ct_freezing_poly(Sᴬ, p, saturation_fraction) rtol=1e-12

            # GSW-C's salinity derivative has the wrong sign on one dissolved-air term, so it is only used air-free
            expected_salinity_derivative, expected_pressure_derivative = gsw_freezing_derivatives(Sᴬ, p, 0.0)
            @test ∂Sᴬ_θᶠʳ(Sᴬ, p, 0) ≈ expected_salinity_derivative rtol=1e-12
            @test ∂p_θᶠʳ(Sᴬ, p) ≈ expected_pressure_derivative rtol=1e-12

            expected_salinity_derivative = central_difference(S -> θᶠʳ(S, p, saturation_fraction), Sᴬ, 1e-3)
            expected_pressure_derivative = central_difference(p′ -> θᶠʳ(Sᴬ, p′, saturation_fraction), p, 1e-1)
            @test ∂Sᴬ_θᶠʳ(Sᴬ, p, saturation_fraction) ≈ expected_salinity_derivative rtol=1e-8
            @test ∂p_θᶠʳ(Sᴬ, p) ≈ expected_pressure_derivative rtol=1e-8
        end
    end

    @testset "Float32" begin
        θ = θᶠʳ(34.5f0, 500f0)
        @test θ isa Float32
        @test θ ≈ GibbsSeaWater.gsw_ct_freezing_poly(34.5, 500.0, 1.0) rtol=1e-6
        @test ∂Sᴬ_θᶠʳ(34.5f0, 500f0) isa Float32
        @test ∂p_θᶠʳ(34.5f0, 500f0) isa Float32
        @test θᶠʳ(35, 0) isa Float64
    end
end

@testset "with_float_type" begin
    for (FT, FT2) in zip((Float32, Float64), (Float64, Float32))
        eos = TEOS10EquationOfState(FT)
        @test eltype(eos) == FT

        @show FT2
        eos = SeawaterPolynomials.with_float_type(FT2, eos)
        @test eltype(eos) == FT2

        for coefficient_set in (:Linear,
                                :Cabbeling,
                                :CabbelingThermobaricity,
                                :Freezing,
                                :SecondOrder,
                                :SimplestRealistic)

            eos = RoquetEquationOfState(FT, coefficient_set)
            @test eltype(eos) == FT

            eos = SeawaterPolynomials.with_float_type(FT2, eos)
            @test eltype(eos) == FT2
        end
    end
end
