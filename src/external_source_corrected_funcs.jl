  


"""
    external_source_corrected_temperature(p::AbstractPyrometer, 
                                Tmeasured::Number, 
                                ϵ_surf::Union{IsothermalSpectralQuantity ,  Number},
                                Tsource::Number , 
                                ϵ_src::Union{IsothermalSpectralQuantity ,  Number}  , 
                                ::EnclosureGeometry)

Computes the true surface temperature of an object by isolating and removing parasitic reflected 
radiation originating from an external heated source (e.g., furnace walls, refractory lining) 
within the pyrometer's spectral operating range.
```
"""
function external_source_corrected_temperature(p::AbstractPyrometer, 
                                Tmeasured::Number, 
                                ϵ_surf::Union{Number, AbstractContinuousOrDiscreteQuantity},
                                Tsource::Number , 
                                ϵ_src::Union{Number, AbstractSpectralQuantity}  , 
                                ::EnclosureGeometry)
    source_spectrum = fix_temperature(ϵ_src * PlanckEmitter(), Tsource)
    return _correct_from_spectral_intensity(p, Tmeasured, ϵ_surf, source_spectrum)
end

function external_source_corrected_temperature(p::Pyrometer,
                                Tmeasured::Number,
                                ϵ_surf::Union{Number, AbstractContinuousOrDiscreteQuantity},
                                Tsource::Number,
                                ϵ_src::AbstractDiscreteQuantity,
                                ::EnclosureGeometry)
    source_emissivity = IsothermalSpectralQuantity(λ -> ϵ_src(λ))
    source_spectrum = fix_temperature(source_emissivity * PlanckEmitter(), Tsource)
    return _correct_from_spectral_intensity(p, Tmeasured, ϵ_surf, source_spectrum)
end

function external_source_corrected_temperature(p::RatioPyrometer,
                                measured_signals::NTuple{2, <:Number},
                                ϵ_surf::NTuple{2},
                                Tsource::Number,
                                ϵ_src::Union{Number, AbstractSpectralQuantity},
                                ::EnclosureGeometry)
    source_spectrum = fix_temperature(ϵ_src * PlanckEmitter(), Tsource)
    Tmeasured = p(measured_signals, ϵ_surf)
    return _correct_from_measured_signals(p, measured_signals, Tmeasured, ϵ_surf, source_spectrum)
end

function external_source_corrected_temperature(p::Pyrometer,
                                Tmeasured::Number,
                                ϵ_surf::Union{Number, AbstractContinuousOrDiscreteQuantity},
                                Tsource::Number,
                                ϵ_src::Union{Number, AbstractContinuousOrDiscreteQuantity},
                                geometry::ViewFactorGeometry)

    surface_emissivity = if ϵ_surf isa AbstractDiscreteQuantity
                            IsothermalSpectralQuantity(λ -> ϵ_surf(λ))
                        else
                            ϵ_surf
                        end
    source_emissivity = if ϵ_src isa AbstractDiscreteQuantity
                                IsothermalSpectralQuantity(λ -> ϵ_src(λ))
                            else
                                ϵ_src
                            end
            effective_emissivity = EffectiveEmissivityQuantity(
                surface_emissivity, source_emissivity, Tsource, geometry)
            measured_signal = signal(p, Tmeasured, ϵ_surf)
    return p(measured_signal, effective_emissivity)
end

"""
    external_source_corrected_temperature(p::Pyrometer, Tmeasured::Number, 
                    Tsource::Number ,
                    ϵ_src::Union{Number , AbstractSpectralQuantity}  , 
                    geometry::AbstractRadiationGeometry=EnclosureGeometry())

A convenience forwarding method that extracts the baseline emissivity automatically from the pyrometer (`get_emissivity(p)`) and applies the universal multi-reflection stray radiation correction.

# Arguments
- `p::Pyrometer`: The target single-channel pyrometer instance.
- `Tmeasured::Number`: The raw, uncorrected temperature reading (in Kelvin).
- `Tsource::Number`: The temperature of the parasitic external background source (in Kelvin).
- `ϵ_src::Union{Number, AbstractSpectralQuantity}`: The background source emissivity (constant or functional).
- `geometry::AbstractRadiationGeometry`: Geometric parameter configuration layout (defaults to `EnclosureGeometry()`).
"""
external_source_corrected_temperature(p::Pyrometer, Tmeasured::Number, 
                    Tsource::Number ,
                    ϵ_src::Union{Number, AbstractContinuousOrDiscreteQuantity} = 1.0, 
                    geometry::AbstractRadiationGeometry=EnclosureGeometry()) = external_source_corrected_temperature(p , 
                                                                                            Tmeasured , get_emissivity(p) , 
                                                                                            Tsource , ϵ_src , geometry)

