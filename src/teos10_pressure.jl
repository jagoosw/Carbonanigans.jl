#####
##### The TEOS-10 conversion from height to sea pressure implemented in this file has been translated into Julia
##### from `gsw_p_from_z`, `gsw_enthalpy_sso_0` and `gsw_specvol_sso_0` in
##### https://github.com/TEOS-10/GSW-C/blob/master/gsw_oceanographic_toolbox.c, with the constants from
##### https://github.com/TEOS-10/GSW-C/blob/master/gsw_internal_const.h
#####
##### Note: the dynamic height anomaly and the sea surface geopotential (the last two arguments of `gsw_p_from_z`)
##### are taken to be zero, i.e. the column is the standard ocean (Sᴬ = 35.16504 g/kg, Θ = 0 °C) with its surface at
##### z = 0.
#####
##### Note: the GSW licence below permits redistribution "without modification"; check that a translation is
##### acceptable before committing or sharing this file. Calling the unmodified C library through GibbsSeaWater.jl
##### (`GibbsSeaWater.gsw_p_from_z(z, lat)`) is the alternative.
#####
##### Licence for the use of the Gibbs SeaWater (GSW) Oceanographic Toolbox
#####
##### Copyright (c) 2011, SCOR/IAPSO WG127 (Scientific Committee on Oceanic Research/
##### International Association for the Physical Sciences of the Oceans, Working Group 127).
#####
##### All rights reserved.
#####
##### Redistribution and use, in source and binary forms, without modification, is permitted
##### provided that the following conditions are met:
#####
##### • Redistributions of source code must retain the above copyright notice, this list
#####   of conditions and the following disclaimer.
#####
##### • Redistributions in binary form must reproduce the above copyright notice, this
#####   list of conditions and the following disclaimer in the documentation and/or other
#####   materials provided with the distribution.
#####
##### • Neither the name of SCOR/IAPSO WG127 nor the names of its contributors may be used
#####   to endorse or promote products derived from this software without specific prior
#####   written permission.
#####
##### THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY
##### EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES
##### OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT
##### SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT,
##### INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED
##### TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR
##### BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
##### CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN
##### ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH
##### DAMAGE.
#####
##### The software is available from http://www.TEOS-10.org
#####

#####
##### Constants (gsw_internal_const.h)
#####

const db2pa = 1e4     # Pa dbar⁻¹
const γᵍ    = 2.26e-7 # m⁻¹, the vertical gradient of gravity

#####
##### Gravity at the sea surface
#####

const g₀ = 9.780327   # m s⁻²
const g₁ = 5.2792e-3
const g₂ = 2.32e-5

@inline surface_gravity(sin²φ::FT) where FT = FT(g₀) * (1 + (FT(g₁) + FT(g₂) * sin²φ) * sin²φ)

#####
##### Specific volume of the standard ocean, `gsw_specvol_sso_0`
#####

const V₀ =  9.726613854843870e-4
const V₁ = -4.505913211160929e-5
const V₂ =  7.130728965927127e-6
const V₃ = -6.657179479768312e-7
const V₄ = -2.994054447232880e-8
const V₅ = -1.2647261286e-8
const V₆ =  1.9613503930e-9

"""
    specific_volume_sso_0(p)

Return the specific volume of the standard ocean (Sᴬ = 35.16504 g/kg, Θ = 0 °C) at sea pressure `p`.

# Inputs
- `p`: sea pressure (absolute pressure - 10.1325 dbar) [dbar]

# Output
- specific volume [m³/kg]

# References
- `gsw_specvol_sso_0` in GSW-C, https://github.com/TEOS-10/GSW-C
"""
@inline function specific_volume_sso_0(p::FT) where FT
    z = p / FT(db2pa)
    return (((((FT(V₆) * z + FT(V₅)) * z + FT(V₄)) * z + FT(V₃)) * z + FT(V₂)) * z + FT(V₁)) * z + FT(V₀)
end

#####
##### Dynamic enthalpy of the standard ocean, `gsw_enthalpy_sso_0`
#####

const H₁ =  9.726613854843870e-4
const H₂ = -2.252956605630465e-5
const H₃ =  2.376909655387404e-6
const H₄ = -1.664294869986011e-7
const H₅ = -5.988108894465758e-9
const H₆ = -2.10787688100e-9
const H₇ =  2.80192913290e-10

"""
    dynamic_enthalpy_sso_0(p)

Return the dynamic enthalpy of the standard ocean (Sᴬ = 35.16504 g/kg, Θ = 0 °C) at sea pressure `p`.

# Inputs
- `p`: sea pressure (absolute pressure - 10.1325 dbar) [dbar]

# Output
- dynamic enthalpy [J/kg]

# References
- `gsw_enthalpy_sso_0` in GSW-C, https://github.com/TEOS-10/GSW-C
"""
@inline function dynamic_enthalpy_sso_0(p::FT) where FT
    z = p / FT(db2pa)
    h = ((((((FT(H₇) * z + FT(H₆)) * z + FT(H₅)) * z + FT(H₄)) * z + FT(H₃)) * z + FT(H₂)) * z + FT(H₁)) * z
    return h * FT(db2pa) * FT(db2pa)
end

#####
##### First estimate of pressure, from Saunders (1981) as in `gsw_p_from_z`
#####

const C₀ = 5.92e-3
const C₁ = 5.25e-3
const C₂ = 8.84e-6

@inline first_pressure_estimate(z, φ) =
    _first_pressure_estimate(z, sind(φ)^2)

@inline function _first_pressure_estimate(z::FT, sin²φ::FT) where FT
    c = FT(C₁) * sin²φ + FT(C₀)
    return - 2z / ((1 - c) + √((1 - c)^2 + FT(C₂) * z))
end

#####
##### Sea pressure from height, `gsw_p_from_z(z, lat, 0, 0)`
#####

"""
    sea_pressure(z, φ)

Return the sea pressure at height `z` and latitude `φ` in a standard ocean column (zero dynamic height anomaly
and sea surface geopotential), from the first estimate of Saunders (1981) refined by one modified Newton step on
`dynamic_enthalpy_sso_0(p) + g (z - γᵍ z² / 2) = 0`.

# Inputs
- `z`: height, negative below the sea surface [m]
- `φ`: latitude [°N]

# Output
- `p`: sea pressure (absolute pressure - 10.1325 dbar) [dbar]; divide by 10 for bar

# References
- `gsw_p_from_z` in GSW-C, https://github.com/TEOS-10/GSW-C
"""
@inline function sea_pressure(z::FT, φ::FT) where FT
    sin²φ = sind(φ)^2
    g = surface_gravity(sin²φ)

    p₀ = _first_pressure_estimate(z, sin²φ)

    f = dynamic_enthalpy_sso_0(p₀) + g * (z - FT(γᵍ) * z^2 / 2)

    p = p₀ - f / (FT(db2pa) * specific_volume_sso_0(p₀))
    p = p₀ - f / (FT(db2pa) * specific_volume_sso_0((p + p₀) / 2))

    return p
end

#####
##### In-situ temperature from potential temperature, from the polynomial `gsw_pt0_from_t` starts from
#####

const θ₀₀₁ =  8.65483913395442e-6
const θ₁₀₁ = -1.41636299744881e-6
const θ₀₀₂ = -7.38286467135737e-9
const θ₀₁₁ = -8.38241357039698e-6
const θ₁₁₁ =  2.83933368585534e-8
const θ₀₂₁ =  1.77803965218656e-8
const θ₀₁₂ =  1.71155619208233e-10

@inline potential_temperature_difference(s, t, p::FT) where FT =
    p * (FT(θ₀₀₁) + s * FT(θ₁₀₁) + p * FT(θ₀₀₂) + t * (FT(θ₀₁₁) + s * FT(θ₁₁₁) + t * FT(θ₀₂₁) + p * FT(θ₀₁₂)))

"""
    in_situ_temperature(Sᴬ, θ, p)

Return the in-situ temperature of water of Absolute Salinity `Sᴬ` and potential temperature `θ` (referenced to
the sea surface) at sea pressure `p`, by inverting the polynomial that `gsw_pt0_from_t` takes as its first
estimate, `θ = t + potential_temperature_difference(s, t, p)`, with two fixed-point steps from `t = θ`.

# Inputs
- `Sᴬ`: Absolute Salinity [g/kg]
- `θ`: potential temperature [°C]
- `p`: sea pressure [dbar]

# Output
- `t`: in-situ temperature [°C]

# References
- `gsw_pt0_from_t` in GSW-C, https://github.com/TEOS-10/GSW-C
"""
@inline function in_situ_temperature(Sᴬ, θ, p::FT) where FT
    s = Sᴬ * FT(35 / 35.16504)
    t = θ - potential_temperature_difference(s, θ, p)

    return θ - potential_temperature_difference(s, t, p)
end
