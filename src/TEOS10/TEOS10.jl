module TEOS10

export
    TEOS10SeawaterPolynomial,
    TEOS10EquationOfState,
    RecenteredTEOS10SeawaterPolynomial,
    RecenteredTEOS10EquationOfState,
    θ_from_θᴾ,
    θ_from_T,
    θᴾ_from_T,
    θᴾ_from_θ,
    θᶠʳ,
    ∂Sᴬ_θᶠʳ,
    ∂p_θᶠʳ

using SeawaterPolynomials: AbstractSeawaterPolynomial, BoussinesqEquationOfState

import Adapt
import SeawaterPolynomials: ρ, ρ′, ρ″, thermal_sensitivity, haline_sensitivity, with_float_type

include("density_computation.jl")
include("recentered_teos10_polynomial.jl")
include("temperature_conversions.jl")
include("freezing_temperature.jl")

end # module
