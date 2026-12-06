"""
    stray_radiation_corrected_temperature(p::Pyrometer, Tmeasured::Number, source_intensity::Number)

Correct the measured temperature for a single-channel brightness pyrometer when the external 
background radiation (`source_intensity`) is provided directly as an integrated signal.

The baseline surface emissivity is automatically retrieved from the pyrometer instance. 
The system geometry is assumed to be an enclosure (`EnclosureGeometry`), meaning multiple mutual 
reflections are neglected, yielding a simple effective reflectivity of `r_eff = 1 - ϵ_surf`.
"""
function stray_radiation_corrected_temperature(p::Pyrometer, Tmeasured::Number, 
                                                    ϵ_surf::Number,
                                                    source_intensity::Number) 

        measured_signal = signal(p, Tmeasured , ϵ_surf)         
        r_eff   = one(ϵ_surf) - ϵ_surf
        reflected_signal = r_eff * source_intensity
        pure_signal = _extract_signals(p , measured_signal , reflected_signal)
        return p(pure_signal , ϵ_surf)
    end

"""
    stray_radiation_corrected_temperature(p::Pyrometer, Tmeasured::Number, 
                                                    ϵ_surf::AbstractSpectralQuantity,
                                                    source_intensity::Union{Number, IsothermalSpectralQuantity})

Surface emissivity can be temperature-dependent , external radiation must be provided as an isothermal quantity 
"""
function stray_radiation_corrected_temperature(p::Pyrometer, Tmeasured::Number, 
                                                    ϵ_surf::AbstractSpectralQuantity,
                                                    source_intensity::Union{Number, IsothermalSpectralQuantity}) 

        measured_signal = signal(p, Tmeasured , ϵ_surf)         
        r_eff   = SpectralReflectivity(ϵ_surf)
        reflected_signal = r_eff * source_intensity
        pure_signal = fix_temperature(_extract_signals(p , measured_signal , reflected_signal) , Tmeasured)
        return p(pure_signal , ϵ_surf) #
    end

function stray_radiation_corrected_temperature(p::Pyrometer,
                                                Tmeasured::Number,
                                                ϵ_surf::AbstractSpectralQuantity,
                                                source_intensity::IsothermalSpectralQuantity)
    measured_signal = signal(p, Tmeasured, ϵ_surf)
    reflected_signal = SpectralReflectivity(ϵ_surf) * source_intensity
    pure_signal = fix_temperature(
        _extract_signals(p, measured_signal, reflected_signal), Tmeasured)
    return p(pure_signal, ϵ_surf)
end

function _spectral_band_stray_temperature(p::SpectralBandPyrometer,
                                          Tmeasured::Number,
                                          ϵ_surf::AbstractSpectralQuantity,
                                          source_intensity;
                                          T_starting::Number=Tmeasured,
                                          segbuf=nothing,
                                          rtol=sqrt(eps(Float64)),
                                          kwargs...)
    measured_signal = signal(p, Tmeasured, ϵ_surf)

    halley_residual = function (temperature)
        integrated = first(quadgk(p.λ[1], p.λ[2]; segbuf=segbuf, rtol=rtol) do wavelength
            emissivity, emissivity_d1, emissivity_d2 =
                Planck.eval_Dₜ(ϵ_surf, wavelength, temperature)
            source = source_intensity(wavelength)
            blackbody, blackbody_d1, blackbody_d2 =
                Planck.Dₜibb(wavelength, temperature)

            signal = emissivity * blackbody + (one(emissivity) - emissivity) * source
            signal_d1 = emissivity_d1 * (blackbody - source) + emissivity * blackbody_d1
            signal_d2 = emissivity_d2 * (blackbody - source) +
                        2 * emissivity_d1 * blackbody_d1 + emissivity * blackbody_d2
            return SVector(signal, signal_d1, signal_d2)
        end)

        residual = integrated[1] - measured_signal
        return (residual, residual / integrated[2], integrated[2] / integrated[3])
    end

    return Roots.find_zero(halley_residual, T_starting, Roots.Halley(); kwargs...)
end

function stray_radiation_corrected_temperature(p::SpectralBandPyrometer,
                                                Tmeasured::Number,
                                                ϵ_surf::AbstractSpectralQuantity,
                                                source_intensity::IsothermalSpectralQuantity;
                                                kwargs...)
    return _spectral_band_stray_temperature(p, Tmeasured, ϵ_surf, source_intensity; kwargs...)
end

function stray_radiation_corrected_temperature(p::SpectralBandPyrometer,
                                                Tmeasured::Number,
                                                ϵ_surf::AbstractSpectralQuantity,
                                                source_intensity::AbstractDiscreteQuantity;
                                                kwargs...)
    return _spectral_band_stray_temperature(p, Tmeasured, ϵ_surf, source_intensity; kwargs...)
end

function stray_radiation_corrected_temperature(::SpectralBandPyrometer,
                                                ::Number,
                                                ::AbstractSpectralQuantity,
                                                ::Number;
                                                kwargs...)
    throw(ArgumentError(
        "A band-integrated source intensity cannot be combined exactly with wavelength-dependent surface emissivity; provide the source spectrum as IsothermalSpectralQuantity or AbstractDiscreteQuantity."))
end

function stray_radiation_corrected_temperature(::SpectralBandPyrometer,
                                                ::Number,
                                                ::AbstractDiscreteQuantity,
                                                ::Number;
                                                kwargs...)
    throw(ArgumentError(
        "A band-integrated source intensity cannot be combined exactly with wavelength-dependent surface emissivity; provide the source spectrum as IsothermalSpectralQuantity or AbstractDiscreteQuantity."))
end

function stray_radiation_corrected_temperature(p::SpectralBandPyrometer,
                                                Tmeasured::Number,
                                                ϵ_surf::AbstractSpectralQuantity,
                                                incident_radiation_function::AbstractSpectralQuantity,
                                                radiation_temperature::Number;
                                                kwargs...)
    source_intensity = fix_temperature(incident_radiation_function, radiation_temperature)
    return _spectral_band_stray_temperature(p, Tmeasured, ϵ_surf, source_intensity; kwargs...)
end


"""
    stray_radiation_corrected_temperature(p::RatioPyrometer, Tmeasured::Number, 
                                                    source_intensity::NTuple{2 , T}) where T <: Number

Correct the measured temperature for a dual-channel ratio pyrometer when the external 
background radiation signals for both channels are directly provided as a tuple (`source_intensity`).

The baseline surface emissivities for both channels are automatically retrieved from the pyrometer instance. 
The system geometry is assumed to be an enclosure (`EnclosureGeometry`), meaning multiple mutual 
reflections are neglected, yielding independent channel reflectivities `r_eff = 1 - e_surf`. 
Returns the true temperature resolved from the corrected signal ratio.
"""
_ratio_planck_derivatives(p::TwoWavelengthRatioPyrometer, channel, temperature) =
    Planck.Dₜibb(p.λ[channel], temperature)

function _ratio_planck_derivatives(p::TwoBandsRatioPyrometer, channel, temperature)
    band = p.λ[channel]
    return Planck.Dₜband_power(temperature; λₗ=band[1], λᵣ=band[2])
end

function _ratio_stray_temperature(p::RatioPyrometer,
                                  Tmeasured::Number,
                                  ϵ_surf::NTuple{2},
                                  source_signals::NTuple{2};
                                  T_starting::Number=Tmeasured,
                                  kwargs...)
    measured_signals = signal(p, Tmeasured, ϵ_surf)
    measured_ratio = measured_signals[1] / measured_signals[2]
    reflected1 = (one(ϵ_surf[1]) - ϵ_surf[1]) * source_signals[1]
    reflected2 = (one(ϵ_surf[2]) - ϵ_surf[2]) * source_signals[2]

    halley_residual = function (temperature)
        bb1, dbb1, ddbb1 = _ratio_planck_derivatives(p, 1, temperature)
        bb2, dbb2, ddbb2 = _ratio_planck_derivatives(p, 2, temperature)

                            f = ϵ_surf[1] * bb1 + reflected1 -
                                measured_ratio * (ϵ_surf[2] * bb2 + reflected2)
                            df = ϵ_surf[1] * dbb1 - measured_ratio * ϵ_surf[2] * dbb2
                            ddf = ϵ_surf[1] * ddbb1 - measured_ratio * ϵ_surf[2] * ddbb2
                            return (f, f / df, df / ddf)
                        end

    return Roots.find_zero(halley_residual, T_starting, Roots.Halley(); kwargs...)
end

function stray_radiation_corrected_temperature(p::RatioPyrometer,
                                                Tmeasured::Number,
                                                ϵ_surf::NTuple{2},
                                                source_intensity::NTuple{2, <:Number};
                                                kwargs...)
    return _ratio_stray_temperature(p, Tmeasured, ϵ_surf, source_intensity; kwargs...)
end

function stray_radiation_corrected_temperature(p::RatioPyrometer,
                                                Tmeasured::Number,
                                                ϵ_surf::NTuple{2},
                                                source_intensity::Union{AbstractDiscreteQuantity, IsothermalSpectralQuantity};
                                                kwargs...)
    source_signals = integrate(p, source_intensity; kwargs...)
    return _ratio_stray_temperature(p, Tmeasured, ϵ_surf, source_signals; kwargs...)
end

function stray_radiation_corrected_temperature(p::RatioPyrometer,
                                                Tmeasured::Number,
                                                ϵ_surf::NTuple{2, T},
                                                incident_radiation_function::AbstractSpectralQuantity,
                                                radiation_temperature::Number;
                                                kwargs...) where {T <: Number}
    source_signals = integrate(p, radiation_temperature, incident_radiation_function; kwargs...)
    return _ratio_stray_temperature(p, Tmeasured, ϵ_surf, source_signals; kwargs...)
end
"""
    stray_radiation_corrected_temperature(p::AbstractPyrometer, 
                                        Tmeasured::Number, 
                                        source_intensity
                                        ) where T<:Number

Takes emissivity from the pyrometer 
"""
stray_radiation_corrected_temperature(p::AbstractPyrometer, 
                                        Tmeasured::Number, 
                                        source_intensity
                                        )  = stray_radiation_corrected_temperature(p, Tmeasured,  
                                                get_emissivity(p) ,
                                                source_intensity
                                            )

"""
    stray_radiation_corrected_temperature(p::AbstractPyrometer, 
                                        Tmeasured::Number, 
                                        ϵ_surf::Union{T, NTuple{2, T}} ,
                                        source_intensity::AbstractContinuousOrDiscreteQuantity 
                                        ) where T<:Number

when the surface emissivity is a `Number` external radiation can be integrated 
"""
_surface_emissivity_at(ϵ::Number, λ, T) = ϵ
_surface_emissivity_at(ϵ::AbstractDiscreteQuantity, λ, T) = ϵ(λ)
_surface_emissivity_at(ϵ::AbstractSpectralQuantity, λ, T) = ϵ(λ, T)

function _reflected_spectral_intensity(source::Union{AbstractDiscreteQuantity, IsothermalSpectralQuantity},
                                       ϵ_surf, Tmeasured::Number)
    return IsothermalSpectralQuantity(λ -> begin
                                            incident = source(λ)
                                            reflected_fraction = one(incident) - _surface_emissivity_at(ϵ_surf, λ, Tmeasured)
                                            reflected_fraction * incident
                                        end)
end

function _reflected_signals(p::RatioPyrometer, Tmeasured::Number, ϵ_surf::NTuple{2}, source;
                            segbuf=nothing, rtol=sqrt(eps(Float64)))
    return ntuple(2) do channel
        λ = p.λ[channel]
        reflected_spectrum = IsothermalSpectralQuantity(λ_value ->
            (one(source(λ_value)) - ϵ_surf[channel]) * source(λ_value))
        if λ isa Tuple
            integrate(λ[1], λ[2], reflected_spectrum; segbuf=segbuf, rtol=rtol)
        else
            reflected_spectrum(λ)
        end
    end
end

function _correct_from_spectral_intensity(p::AbstractPyrometer, Tmeasured::Number,
                                           ϵ_surf, source;
                                           segbuf=nothing, rtol=sqrt(eps(Float64)))
    measured_signals = signal(p, Tmeasured, ϵ_surf)
    return _correct_from_measured_signals(p, measured_signals, Tmeasured, ϵ_surf, source;
                                          segbuf=segbuf, rtol=rtol)
end

function _correct_from_measured_signals(p::AbstractPyrometer, measured_signals, Tmeasured::Number,
                                        ϵ_surf, source;
                                        segbuf=nothing, rtol=sqrt(eps(Float64)))
    reflected_signals = if p isa RatioPyrometer && ϵ_surf isa NTuple{2}
                            _reflected_signals(p, Tmeasured, ϵ_surf, source; segbuf=segbuf, rtol=rtol)
                        else
                            reflected_spectrum = _reflected_spectral_intensity(source, ϵ_surf, Tmeasured)
                            integrate(p, reflected_spectrum; segbuf=segbuf, rtol=rtol)
                        end
    pure_signals = _subtract_signals(p, measured_signals, reflected_signals)
    return p(pure_signals, ϵ_surf)
end

function stray_radiation_corrected_temperature(p::RatioPyrometer,
                                        measured_signals::NTuple{2, <:Number},
                                        ϵ_surf::NTuple{2},
                                        source_intensity::Union{AbstractDiscreteQuantity, IsothermalSpectralQuantity};
                                        segbuf=nothing, rtol=sqrt(eps(Float64)))
    Tmeasured = p(measured_signals, ϵ_surf)
    return _correct_from_measured_signals(p, measured_signals, Tmeasured, ϵ_surf, source_intensity;
                                          segbuf=segbuf, rtol=rtol)
end

function stray_radiation_corrected_temperature(p::AbstractPyrometer,
                                        Tmeasured::Number,
                                        ϵ_surf::Union{Number, NTuple{2}, AbstractContinuousOrDiscreteQuantity},
                                        source_intensity::Union{AbstractDiscreteQuantity, IsothermalSpectralQuantity};
                                        segbuf=nothing, rtol=sqrt(eps(Float64)))
    return _correct_from_spectral_intensity(p, Tmeasured, ϵ_surf, source_intensity;
                                            segbuf=segbuf, rtol=rtol)
end
"""
    stray_radiation_corrected_temperature(p::AbstractPyrometer, 
        Tmeasured::Number, 
        ϵ_surf::Union{T , NTuple{2,T}},
        incident_radiation_function::AbstractSpectralQuantity ,  
        radiation_temperature::Number ; 
        segbuf=nothing, rtol=sqrt(eps(Float64)) ) where {T <: Number}

Correct the measured temperature when the external background source emits a known temperature-dependent 
intensity profile (which is not required to be an ideal blackbody spectrum).

"""
function stray_radiation_corrected_temperature(p::AbstractPyrometer, 
                                                Tmeasured::Number, 
                                                ϵ_surf::Union{T, NTuple{2,T}, AbstractContinuousOrDiscreteQuantity},
                                                incident_radiation_function::AbstractSpectralQuantity ,  
                                                radiation_temperature::Number ; 
                                                segbuf=nothing, rtol=sqrt(eps(Float64)) ) where {T <: Number}
        
        incident_spectrum = fix_temperature(incident_radiation_function, radiation_temperature)
        return _correct_from_spectral_intensity(p, Tmeasured, ϵ_surf, incident_spectrum;
                            segbuf=segbuf, rtol=rtol)
    end  




@inline function _extract_signals(::Pyrometer, measured, reflected)
    return measured - reflected
end

@inline function _extract_signals(::RatioPyrometer, measured::NTuple{2}, reflected::NTuple{2})
    m1, m2 = measured
    r1, r2 = reflected
    return (m1 - r1) / (m2 - r2)
end

@inline _subtract_signals(::Pyrometer, measured::Number, reflected::Number) = measured - reflected
@inline _subtract_signals(::RatioPyrometer, measured::NTuple{2}, reflected::NTuple{2}) =
    (measured[1] - reflected[1], measured[2] - reflected[2])
    