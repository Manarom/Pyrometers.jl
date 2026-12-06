
"""
    integral_emissivity(p::AbstractPyrometer , ϵ::AbstractContinuousOrDiscreteQuantity , Tref::Number)

Evaluate the integral emissivity within the pyrometer's working range using external spectral emissivity
provided as discrete or continuous `ϵ` 
    
**`λ` vector must be sorted in ascending order**
# Arguments
`p` - pyrometer object 
`ϵ` - emissivity data
`Tref` - reference temperature
# Returns tuple of single or two numbers depending on pyrometer's type 
E.g.  for [`SpectralBandPyrometer`](@ref) `ϵ_int` is computed as:
`ϵ_int = ∫ϵ(λ)ibb(λ , Tref)dλ / ∫ibb(λ , Tref)dλ`
"""
integral_emissivity(p::AbstractPyrometer , ϵ::AbstractContinuousOrDiscreteQuantity , Tref::Number) = error(" Not specified for p $(typeof(p))")
integral_emissivity(p::Union{SpectralBandPyrometer , TwoBandsRatioPyrometer} ,  
     ϵ::AbstractContinuousOrDiscreteQuantity , Tref::Number) = _pyrometer_band_averaged(p.λ[1] , p.λ[2] , ϵ , Tref)

integral_emissivity(p::Union{SingleWavelengthPyrometer, TwoWavelengthRatioPyrometer} ,   ϵ::AbstractContinuousOrDiscreteQuantity , T_ref::Number) = get_single_wavelength_value(Tuple(p.λ) , T_ref , ϵ)

_pyrometer_band_averaged(λ1::Number , λ2::Number ,   ϵ::AbstractContinuousOrDiscreteQuantity , Tref) = _pyrometer_band_averaged((λ1,) , (λ2,) ,   ϵ , Tref)
function _pyrometer_band_averaged(λ1::NTuple{N}, λ2::NTuple{N} ,   ϵ::AbstractDiscreteQuantity , Tref) where N
    ntuple(N) do i
        ( _l , _e ) = subrange_view(λ1[i] , λ2[i] ,  ϵ)
        return Planck.planck_averaged(_e , _l , Tref)
    end
end

function _pyrometer_band_averaged(λ1::NTuple{N}, λ2::NTuple{N}  , ϵ_func::AbstractSpectralQuantity , Tref) where N
    ntuple(N) do i
        l , r = λ1[i] , λ2[i]
        (emin , emax) = ϵ_func(l) , ϵ_func(r)
        ϵ_baseline = (emin + emax) / 2 # the idea is to exclude the average value 
        irem, _ = quadgk(λ -> (ϵ_func(λ , Tref) - ϵ_baseline) * Planck.ibb(λ, Tref), l, r)
        denom = Planck.band_power(Tref , λₗ = l, λᵣ = r )
        return (ϵ_baseline * denom + irem)/denom
    end
end


    """
    set_emissivity!(p::Pyrometer,em_value)

Setter for spectral emissivity
"""
set_emissivity!(p::Pyrometer , em_value::Number) = (p.ϵ[] = em_value)
set_emissivity!(p::Pyrometer , em_value::NTuple{1}) = (p.ϵ[] = em_value[1])
"""
    set_emissivity!(p::RatioPyrometer , em_value::Number)

For spectral ratio pyrometer  `em_value` is the e-slope (emissivities ratio)
"""
set_emissivity!(p::RatioPyrometer , em_value::Number) = begin 
    p.ϵ1[]  = em_value * p.ϵ2[] 
end
"""
    set_emissivity!(p::RatioPyrometer{N , T} , em_value::NTuple{2 , D}) where {D <: Number , N , T}

If emissivity is provided as a tuple it is considered as two emissivities at two spectral ranges of 
ratio pyrometer
"""
set_emissivity!(p::RatioPyrometer{N , T} , em_value::NTuple{2 , D}) where {D <: Number , N , T} = begin 
    p.ϵ1[]  = T(em_value[1])
    p.ϵ2[]  = T(em_value[2]) 
end
"""
    set_emissivity!(p::AbstractPyrometer,  ϵ::AbstractContinuousOrDiscreteQuantity , Tref::Number)

Setting the emissivity from external data `ϵ`

# Arguments
`λ` - wavelength , 
`ϵ` - spectral emissivity 
"""
function set_emissivity!(p::AbstractPyrometer,  ϵ::AbstractContinuousOrDiscreteQuantity , Tref::Number)
    e_int = integral_emissivity(p , ϵ , Tref)
    set_emissivity!(p , e_int)
end


    """
    fit_ϵ(p::AbstractPyrometer , Tmeasured::Number , Treal::Number)

Finds the emissivity or e_slope 
# Arguments :

`p` - pyrometer object
`Treal` - real temperature of the surface, Kelvins
`Tmeasured` - temperature measured by the pyrometer, Kelvins
"""
function fit_ϵ(p::AbstractPyrometer , Tmeasured::Number , Treal::Number)
         return _get_epsilon_equivalent(p) * signal(p , Tmeasured)/signal(p , Treal)
    end
fit_ϵ!(p::AbstractPyrometer , Tmeasured::Number , Treal::Number) = set_emissivity!(p , fit_ϵ(p , Tmeasured , Treal))
