using Pyrometers , PlanckFunctions
using ForwardDiff , Zygote , QuadGK , ADTypes , DataInterpolations
using StaticArrays
using Test
using Optim , NLSolversBase

const pl_fun = PlanckFunctions.ibb
const ratio_fun = PlanckFunctions.spectral_ratio
eps_ratio_fun(e , l1 , l2 , T) = e(l1 , T)/e(l2 , T)

@testset "Pyrometers.jl" begin
    p_vector = Pyrometers.produce_pyrometers() # creating all default pyrometers vector
    p_new = Pyrometers.Pyrometer([1.1; 2.1] , type=:test  , ϵ=0.99) # creating narrow-band pyrometer
    p_new2 = Pyrometers.Pyrometer( 18.0  , type=:test , ϵ=0.99) # creating narrow-band pyrometer
    push!(p_vector,p_new)
    push!(p_vector,p_new2)

    N = length(p_vector)
    Treal = 1235.0 # this is the real temperature of the surface
    Tmeasured = fill(1075.0 , N) #input data, all pyrometers "measure" the same temperature
    Pyrometers.fit_ϵ!(p_vector , 1235.0 , Tmeasured) # fitting the emissivity of each pyrometer

    Tmeasured_calc = Vector{Float64}(undef,N) #
    for (i , p) in enumerate(p_vector)
        @show p
        if Pyrometers.is_spectral_band(p)
            Imeas = PlanckFunctions.band_power(Treal, λₗ=p.λ[1] , λᵣ=p.λ[2] )*p.ϵ[]
        else
            Imeas = PlanckFunctions.ibb(p.λ[1],Treal)*p.ϵ[]
        end
        Tmeasured_calc[i] = p(Imeas)
        @test Tmeasured_calc[i] ≈ Treal  
    end


    l = 0.1:1e-3:10
    a_fun(l) =  0.2 + 0.1*sin(l)
    a =a_fun.(l) 
    l_left = 2.3
    l_right = 4.5
    Treal = 1236.67

    a_analyt(l , t) =  0.5 + sin(l)*1e-4*t + 1e-6*t^2
    d_a_analyt(l , t) = sin(l)*1e-3 + 2e-6*t
    d2_a_analyt(l , t) = 2e-6

    # various formats of emissivity dependent on wavelengh and temperature
    eps_tabular = Pyrometers.TabularQuantity(l , a) # tabular quantity
    eps_isothermal = Pyrometers.IsothermalSpectralQuantity(a_fun) # isothermal quantity 
    eps_analyt = Pyrometers.AnalyticalSpectralQuantity(a_analyt , d_a_analyt , d2_a_analyt) # analytic quantity 
    eps_fdiffed = Pyrometers.GenericDifferentiableSpectralQuantity(a_analyt) # differentiable quantity 

    (l_v , a_v) = Pyrometers.subrange_view(l_left , l_right , eps_tabular)

    # simulated measured signals for spectral band pyrometers 
    imeasure_tuple = ( Pyrometers.Planck.planck_weighted(a_v , l_v  , Treal) , 
                       Pyrometers.Planck.planck_weighted(eps_isothermal , l_left , l_right , Treal), # the same as for the other 
                       first(quadgk(l->eps_analyt(l , Treal)*pl_fun(l , Treal) , l_left , l_right)), 
                       first(quadgk(l->eps_fdiffed(l , Treal)*pl_fun(l , Treal) , l_left , l_right))
                    )

    pyr_band = Pyrometers.SpectralBandPyrometer(l_left , l_right)

    l_single = (l_left + l_right)/2
    pyr_single = Pyrometers.SingleWavelengthPyrometer(l_single)

    i_singl_tup = ( eps_isothermal(l_single , Treal) * pl_fun(l_single , Treal) , 
                    eps_isothermal(l_single , Treal) * pl_fun(l_single , Treal),
                    eps_analyt(l_single , Treal) * pl_fun(l_single , Treal) , 
                    eps_fdiffed(l_single , Treal) * pl_fun(l_single , Treal) 
                    )

    eps_tuple = (eps_tabular , eps_isothermal , eps_analyt , eps_fdiffed)
    for (e , i , i_s) in zip( eps_tuple , imeasure_tuple , i_singl_tup   )
        println("Band  and single-wavelength on $(nameof(typeof(e)))")
        @test Pyrometers.measure(pyr_band , i , e) ≈ Treal
        @test Pyrometers.signal(pyr_band , Treal  , e) ≈ i
        @test Pyrometers.measure(pyr_single , i_s , e) ≈ Treal
        @test Pyrometers.signal(pyr_single , Treal  , e) ≈ i_s
    end

    #ratio pyrometer 
    band1 = (2.0 , 3.0)
    band2 = (4.0 , 5.0)
    l_1 , l_2 = sum(band1)/2 , sum(band2)/2 
    p_band_ratio = Pyrometers.TwoBandsRatioPyrometer(band1 , band2)
    pyr_single_ratio = Pyrometers.TwoWavelengthRatioPyrometer(l_1 , l_2)
    ((l_v1 , l_v2) ,  (a_v1 , a_v2)) = Pyrometers.subrange_view(band1 , band2 , eps_tabular)

    measured_band_ratio = (Pyrometers.Planck.planck_weighted_ratio(a_v1 , l_v1 , a_v2 , l_v2 , Treal ) , 
                        Pyrometers.Planck.planck_weighted_ratio(eps_isothermal , band1 , band2 , Treal ) ,
                        Pyrometers.Planck.planck_weighted_ratio(eps_analyt , band1 , band2 , Treal ),
                        Pyrometers.Planck.planck_weighted_ratio(eps_fdiffed , band1 , band2 , Treal ))     
    measured_single_ratio = [ 
        ratio_fun(l_1 , l_2 , Treal) * a_fun(l_1)/a_fun(l_2),
        ratio_fun(l_1 , l_2 , Treal) * eps_ratio_fun(eps_isothermal , l_1 , l_2 , Treal),
        ratio_fun(l_1 , l_2 , Treal) * eps_ratio_fun(eps_analyt , l_1 , l_2 , Treal),
        ratio_fun(l_1 , l_2 , Treal) * eps_ratio_fun(eps_fdiffed , l_1 , l_2 , Treal),
    ]               
    for (e , i , i_s) in zip( eps_tuple , measured_band_ratio , measured_single_ratio   )
        println(" Ratio and band-ratio pyrometers on $(nameof(typeof(e)))")
        @test Pyrometers.measure(p_band_ratio , i , e) ≈ Treal
        @test Pyrometers.ratio_signal(p_band_ratio , Treal, e) ≈ i 
        @test Pyrometers.measure(pyr_single_ratio , i_s , e) ≈ Treal
        @test Pyrometers.ratio_signal(pyr_single_ratio , Treal , e) ≈ i_s
    end
    # testing the convetr temperature function 
    eps_test = Pyrometers.AnalyticalSpectralQuantity((l , t)-> l + t + t^2  , 
                            (l , t)-> 1 + 2t  , 
                            (l , t)-> 2 )
    
    pyrs = (pyr_band , pyr_single , p_band_ratio , pyr_single_ratio)

    i_test = [ first(quadgk(l->eps_analyt(l , Treal)*pl_fun(l , Treal) , l_left , l_right)),
                    eps_analyt(l_single , Treal) * pl_fun(l_single , Treal) ,
                    Pyrometers.Planck.planck_weighted_ratio(eps_analyt , band1 , band2 , Treal ), 
                    ratio_fun(l_1 , l_2 , Treal) * eps_ratio_fun(eps_analyt , l_1 , l_2 , Treal)
                ]

    t_test  = [ p(i , eps_test)  for (p,i) in zip(pyrs , i_test)]
    for (p,t) in zip(pyrs , t_test)
        @test Pyrometers.convert_temperature(p , t , eps_test , eps_analyt) ≈ Treal
    end

    #testing stray radiation exclution 
    println("Testing stray radiaion correction")
    # planck function integrator within pyrometer's spectral range 
    b_i = Pyrometers.Planck.∫ₗ(Pyrometers.Planck.ibb , 2.0 , 3.0)
    
    T_true = 1200.0  # true temperature of the surface 
    T_src  = 1500.0  # furnace temperature 
    ϵ_src  = 0.85    # furnace emissivity 
    ϵ_surf = 0.7     # surface emissivity 
    i_f(e) = e * b_i(T_true) + (1 - e)* ϵ_src * b_i(T_src)
    p = Pyrometers.SpectralBandPyrometer(2.0,3.0, ϵ=ϵ_surf) 

    print("Enclosure geometry ,  fixed emissivity and input signal...")
        geom_enc = Pyrometers.EnclosureGeometry()
        #e_eff = Pyrometers.effective_emissivity(geom_enc, ϵ_surf, ϵ_src)
        #@test e_eff == ϵ_surf
        T_measured = p(i_f(ϵ_surf))
        T_recovered= Pyrometers.external_source_corrected_temperature(p, T_measured, T_src , ϵ_src , geom_enc)
        @test T_recovered ≈ T_true
    println("ok")

   
    print("Fixed surface emissivity incident radiation is provided as a function of wavelength...")
        ϵ_surf = p.ϵ[]
        bb = Pyrometers.PlanckEmitter()
        i_incident = Pyrometers.fix_temperature(bb , 1500.0)
        
        i_full = ϵ_surf * bb + (1 - ϵ_surf) * i_incident 
        i_full_iso = Pyrometers.fix_temperature(i_full , T_true)
        I_total = Pyrometers.integrate(p , i_full_iso)
        T_meas = p(I_total) # measured temperature including stray radiation impact
        # the insident radiation is provided as irradiance 
        T_corrected = Pyrometers.stray_radiation_corrected_temperature(p, T_meas, i_incident) #applying correction 

        @test T_corrected ≈ T_true
    println("ok")


    print("Both semissivities are isothermal...")
        ϵ_surf = IsothermalSpectralQuantity(l-> 0.6 + l/20)
        ϵ_wall = IsothermalSpectralQuantity(l-> 0.9 - l/20)
        Tsource = 1500.0
        Ttrue = 987.5
        bb = Pyrometers.PlanckEmitter()

        i_incident = Pyrometers.fix_temperature(bb , Tsource)

        refl = Pyrometers.SpectralReflectivity(ϵ_surf)

        p = Pyrometers.SpectralBandPyrometer(2.0 , 3.0)

        @test ϵ_surf(2.0) ≈ 1.0 - refl(2.0)

        i_full = ϵ_surf * bb + refl * ϵ_wall * i_incident # spectral algebra usage

        es , ew = ϵ_surf(2.5) , ϵ_wall(2.5)
        i_test = es * PlanckFunctions.ibb(2.5 , Ttrue) + (1 - es) * ew * PlanckFunctions.ibb(2.5 , Tsource)

        i_full_iso = Pyrometers.fix_temperature(i_full , Ttrue)

        @test i_full_iso(2.5) ≈ i_test
        
        I_total = Pyrometers.integrate(p , i_full_iso)

        T_meas = p(I_total , ϵ_surf) # measured temperature including stray radiation impact
        # the insident radiation is provided as irradiance 
        geom = Pyrometers.EnclosureGeometry()
        T_corrected = Pyrometers.external_source_corrected_temperature(p, T_meas, ϵ_surf , Tsource, ϵ_wall , geom) #applying correction 

        @test T_corrected ≈ Ttrue
    println("ok")
    # ϵ_obj_spec = Pyrometers.AnalyticalSpectralQuantity((λ, t) -> 0.7 - 0.00005 * t , (λ, t) -> - 0.00005   , (λ, t) -> 0.0 )
end

@testset "stray radiation correction coverage" begin
    true_temperature = 1200.0
    source_temperature = 1500.0
    wavelengths = collect(2.0:0.01:3.0)
    source = Pyrometers.TabularQuantity(
        wavelengths,
        PlanckFunctions.ibb.(wavelengths, source_temperature),
    )

    band_pyrometer = Pyrometers.SpectralBandPyrometer(2.0, 3.0, ϵ=0.7)
    surface_emissivity = 0.7
    measured_signal = surface_emissivity * PlanckFunctions.band_power(
        true_temperature; λₗ=2.0, λᵣ=3.0,
    ) + (1 - surface_emissivity) * Pyrometers.integrate(band_pyrometer, source)
    measured_temperature = band_pyrometer(measured_signal, surface_emissivity)
    corrected_temperature = Pyrometers.stray_radiation_corrected_temperature(
        band_pyrometer, measured_temperature, surface_emissivity, source,
    )
    @test corrected_temperature ≈ true_temperature atol=0.01

    temperature_dependent_emissivity = Pyrometers.AnalyticalSpectralQuantity(
        (λ, temperature) -> 0.55 + 1e-4 * temperature,
        (λ, temperature) -> 1e-4,
        (λ, temperature) -> 0.0,
    )
    source_profile = Pyrometers.PlanckEmitter()
    fixed_source = Pyrometers.fix_temperature(source_profile, source_temperature)
    reflected_spectrum = Pyrometers.IsothermalSpectralQuantity(
        λ -> (1 - temperature_dependent_emissivity(λ, true_temperature)) * fixed_source(λ),
    )
    measured_with_temperature_dependent_emissivity =
        Pyrometers.signal(band_pyrometer, true_temperature, temperature_dependent_emissivity) +
        Pyrometers.integrate(band_pyrometer, reflected_spectrum)
    measured_with_temperature_dependent_emissivity = band_pyrometer(
        measured_with_temperature_dependent_emissivity, temperature_dependent_emissivity,
    )
    @test Pyrometers.stray_radiation_corrected_temperature(
        band_pyrometer, measured_with_temperature_dependent_emissivity,
        temperature_dependent_emissivity, fixed_source,
    ) ≈ true_temperature atol=1e-8
    @test Pyrometers.stray_radiation_corrected_temperature(
        band_pyrometer, measured_with_temperature_dependent_emissivity,
        temperature_dependent_emissivity, source_profile, source_temperature,
    ) ≈ true_temperature atol=1e-8
    @test_throws ArgumentError Pyrometers.stray_radiation_corrected_temperature(
        band_pyrometer, measured_temperature, Pyrometers.IsothermalSpectralQuantity(λ -> 0.7), 100.0,
    )

    ratio_pyrometer = Pyrometers.TwoWavelengthRatioPyrometer(2.0, 3.0)
    channel_emissivities = (0.8, 0.65)
    channel_signals = ntuple(2) do channel
        λ = ratio_pyrometer.λ[channel]
        channel_emissivities[channel] * PlanckFunctions.ibb(λ, true_temperature) +
            (1 - channel_emissivities[channel]) * source(λ)
    end
    @test Pyrometers.stray_radiation_corrected_temperature(
        ratio_pyrometer, channel_signals, channel_emissivities, source,
    ) ≈ true_temperature atol=1e-8

    ratio_measured_temperature = ratio_pyrometer(channel_signals, channel_emissivities)
    source_channel_signals = ntuple(i -> source(ratio_pyrometer.λ[i]), 2)
    isothermal_source = Pyrometers.IsothermalSpectralQuantity(
        λ -> PlanckFunctions.ibb(λ, source_temperature),
    )
    @test Pyrometers.stray_radiation_corrected_temperature(
        ratio_pyrometer, ratio_measured_temperature,
        channel_emissivities, source_channel_signals,
    ) ≈ true_temperature atol=1e-8
    @test Pyrometers.stray_radiation_corrected_temperature(
        ratio_pyrometer, ratio_measured_temperature,
        channel_emissivities, isothermal_source,
    ) ≈ true_temperature atol=1e-8
    @test Pyrometers.stray_radiation_corrected_temperature(
        ratio_pyrometer, ratio_measured_temperature,
        channel_emissivities, source,
    ) ≈ true_temperature atol=1e-8
    @test Pyrometers.stray_radiation_corrected_temperature(
        ratio_pyrometer, ratio_measured_temperature,
        channel_emissivities, Pyrometers.PlanckEmitter(), source_temperature,
    ) ≈ true_temperature atol=1e-8

    ratio_bands = ((2.0, 2.5), (3.0, 3.5))
    band_ratio_pyrometer = Pyrometers.TwoBandsRatioPyrometer(
        ratio_bands[1], ratio_bands[2],
    )
    band_source_values = ntuple(i -> PlanckFunctions.band_power(
        source_temperature; λₗ=ratio_bands[i][1], λᵣ=ratio_bands[i][2],
    ), 2)
    band_emissivities = (0.8, 0.65)
    band_measured_signals = ntuple(i ->
        band_emissivities[i] * PlanckFunctions.band_power(
            true_temperature; λₗ=ratio_bands[i][1], λᵣ=ratio_bands[i][2],
        ) + (1 - band_emissivities[i]) * band_source_values[i], 2)
    band_measured_temperature = band_ratio_pyrometer(band_measured_signals, band_emissivities)
    band_wavelengths = collect(1.5:0.005:4.0)
    band_source = Pyrometers.TabularQuantity(
        band_wavelengths,
        PlanckFunctions.ibb.(band_wavelengths, source_temperature),
    )
    band_isothermal_source = Pyrometers.IsothermalSpectralQuantity(
        λ -> PlanckFunctions.ibb(λ, source_temperature),
    )
    @test Pyrometers.stray_radiation_corrected_temperature(
        band_ratio_pyrometer, band_measured_temperature,
        band_emissivities, band_source_values,
    ) ≈ true_temperature atol=1e-7
    @test Pyrometers.stray_radiation_corrected_temperature(
        band_ratio_pyrometer, band_measured_temperature,
        band_emissivities, band_isothermal_source,
    ) ≈ true_temperature atol=1e-7
    @test Pyrometers.stray_radiation_corrected_temperature(
        band_ratio_pyrometer, band_measured_temperature,
        band_emissivities, band_source,
    ) ≈ true_temperature atol=1e-7
    @test Pyrometers.stray_radiation_corrected_temperature(
        band_ratio_pyrometer, band_measured_temperature,
        band_emissivities, Pyrometers.PlanckEmitter(), source_temperature,
    ) ≈ true_temperature atol=1e-7

    source_emissivity = 0.85
    hot_channel_signals = ntuple(2) do channel
        λ = ratio_pyrometer.λ[channel]
        channel_emissivities[channel] * PlanckFunctions.ibb(λ, true_temperature) +
            (1 - channel_emissivities[channel]) * source_emissivity *
            PlanckFunctions.ibb(λ, source_temperature)
    end
    @test Pyrometers.external_source_corrected_temperature(
        ratio_pyrometer, hot_channel_signals, channel_emissivities,
        source_temperature, source_emissivity, Pyrometers.EnclosureGeometry(),
    ) ≈ true_temperature atol=1e-8

    view_geometry = Pyrometers.ViewFactorGeometry(0.35)
    effective_emissivity = Pyrometers.EffectiveEmissivityQuantity(
        surface_emissivity, source_emissivity, source_temperature, view_geometry,
    )
    view_signal = Pyrometers.signal(band_pyrometer, true_temperature, effective_emissivity)
    view_measured_temperature = band_pyrometer(view_signal, surface_emissivity)
    @test Pyrometers.external_source_corrected_temperature(
        band_pyrometer, view_measured_temperature, surface_emissivity,
        source_temperature, source_emissivity, view_geometry,
    ) ≈ true_temperature atol=1e-8

    tabular_surface_emissivity = Pyrometers.TabularQuantity(
        wavelengths, 0.6 .+ 0.02 .* wavelengths,
    )
    tabular_effective_emissivity = Pyrometers.EffectiveEmissivityQuantity(
        Pyrometers.IsothermalSpectralQuantity(λ -> tabular_surface_emissivity(λ)),
        source_emissivity,
        source_temperature,
        view_geometry,
    )
    tabular_view_signal = Pyrometers.signal(
        band_pyrometer, true_temperature, tabular_effective_emissivity,
    )
    tabular_view_temperature = band_pyrometer(tabular_view_signal, tabular_surface_emissivity)
    @test Pyrometers.external_source_corrected_temperature(
        band_pyrometer, tabular_view_temperature, tabular_surface_emissivity,
        source_temperature, source_emissivity, view_geometry,
    ) ≈ true_temperature atol=1e-8

    tabular_wall_emissivity = Pyrometers.TabularQuantity(
        wavelengths, 0.85 .- 0.01 .* wavelengths,
    )
    enclosure_wall_spectrum = Pyrometers.IsothermalSpectralQuantity(
        λ -> tabular_wall_emissivity(λ) * PlanckFunctions.ibb(λ, source_temperature),
    )
    enclosure_signal = surface_emissivity * PlanckFunctions.band_power(
        true_temperature; λₗ=2.0, λᵣ=3.0,
    ) + (1 - surface_emissivity) * Pyrometers.integrate(band_pyrometer, enclosure_wall_spectrum)
    enclosure_temperature = band_pyrometer(enclosure_signal, surface_emissivity)
    @test Pyrometers.external_source_corrected_temperature(
        band_pyrometer, enclosure_temperature, surface_emissivity,
        source_temperature, tabular_wall_emissivity, Pyrometers.EnclosureGeometry(),
    ) ≈ true_temperature atol=1e-8
    @test Pyrometers.external_source_corrected_temperature(
        band_pyrometer, enclosure_temperature, source_temperature,
        tabular_wall_emissivity, Pyrometers.EnclosureGeometry(),
    ) ≈ true_temperature atol=1e-8

    view_wall_emissivity = Pyrometers.IsothermalSpectralQuantity(
        λ -> tabular_wall_emissivity(λ),
    )
    tabular_wall_effective_emissivity = Pyrometers.EffectiveEmissivityQuantity(
        surface_emissivity, view_wall_emissivity, source_temperature, view_geometry,
    )
    tabular_wall_view_signal = Pyrometers.signal(
        band_pyrometer, true_temperature, tabular_wall_effective_emissivity,
    )
    tabular_wall_view_temperature = band_pyrometer(
        tabular_wall_view_signal, surface_emissivity,
    )
    @test Pyrometers.external_source_corrected_temperature(
        band_pyrometer, tabular_wall_view_temperature, surface_emissivity,
        source_temperature, tabular_wall_emissivity, view_geometry,
    ) ≈ true_temperature atol=1e-8
end

@testset "Bernstein emissivity quantities" begin
    wavelength_min = 1.0
    wavelength_max = 5.0
    wavelength = 2.4
    temperature = 1250.0
    quantities = (
        Pyrometers.constant_emissivity(0.55; λ_min=wavelength_min, λ_max=wavelength_max),
        Pyrometers.linear_emissivity(0.2, 0.8; λ_min=wavelength_min, λ_max=wavelength_max),
        Pyrometers.quadratic_emissivity(0.2, 0.5, 0.8; λ_min=wavelength_min, λ_max=wavelength_max),
        Pyrometers.cubic_emissivity(0.2, 0.4, 0.6, 0.8; λ_min=wavelength_min, λ_max=wavelength_max),
    )

    for quantity in quantities
        @test quantity isa Pyrometers.AnalyticalSpectralQuantity
        value, first_temperature_derivative, second_temperature_derivative =
            PlanckFunctions.eval_Dₜ(quantity, wavelength, temperature)
        @test 0.0 <= value <= 1.0
        @test iszero(first_temperature_derivative)
        @test iszero(second_temperature_derivative)

    end

    step = 1e-4
    for quantity in quantities[3:4]
        value = quantity(wavelength, temperature)
        first_wavelength_derivative =
            Pyrometers.emissivity_wavelength_derivative(quantity, wavelength)
        second_wavelength_derivative =
            Pyrometers.emissivity_wavelength_second_derivative(quantity, wavelength)
        @test first_wavelength_derivative ≈
            (quantity(wavelength + step, temperature) - quantity(wavelength - step, temperature)) / (2step) atol=1e-7
        @test second_wavelength_derivative ≈
            (quantity(wavelength + step, temperature) - 2value + quantity(wavelength - step, temperature)) / step^2 atol=1e-5
    end

    @test_throws ArgumentError Pyrometers.bernstein_emissivity((0.2, 0.3, 0.4, 0.5, 0.6))
    @test_throws ArgumentError Pyrometers.constant_emissivity(1.1)
    @test_throws ArgumentError Pyrometers.linear_emissivity(0.2, 0.8; λ_min=5.0, λ_max=1.0)
end

@testset "Multiwavelength pyrometer from Bernstein emissivity" begin
    wavelengths = collect(range(1.0, 5.0; length=9))
    initial_temperature = 1100.0
    initial_emissivity = Pyrometers.cubic_emissivity(
        0.25, 0.4, 0.7, 0.9; λ_min=first(wavelengths), λ_max=last(wavelengths),
    )

    pyrometer = Pyrometers.MultiWavelengthPyrometer(
        wavelengths, initial_emissivity; T_starting=initial_temperature,
    )
    fitted_profile = Pyrometers.emissivity_poly(pyrometer.mwp)

    @test fitted_profile isa Pyrometers.ScaledPolynomials.ScaledPolynomial
    @test fitted_profile.(wavelengths) ≈ initial_emissivity.(wavelengths, initial_temperature)
    @test pyrometer.mwp.x[end] == initial_temperature
end

@testset "regression and wavelength validation" begin
        p_tabular = Pyrometers.SpectralBandPyrometer(2.0, 3.0)
        tabular_ϵ = Pyrometers.TabularQuantity([2.0, 2.5, 3.0], [0.5, 0.6, 0.7])
        @test Pyrometers.set_emissivity!(p_tabular, tabular_ϵ, 1200.0) isa Float64

        @test_throws ArgumentError Pyrometers.SpectralBandPyrometer(-2.0, 3.0)
        @test_throws ArgumentError Pyrometers.TwoWavelengthRatioPyrometer(3.0, 2.0)
        @test_throws ArgumentError Pyrometers.TabularQuantity([3.0, 2.0, 2.5], [0.5, 0.6, 0.7])

        @test Pyrometers.fit_ϵ_wavelength!(Pyrometers.Pyrometer(18.0), 1100, 1200) isa AbstractVector
    end

@testset "LM step refreshes residuals for current iterate" begin
    λ = SVector(1.0, 1.5, 2.0, 2.5, 3.0)
    T_true = 1200.0
    measured = 0.6 .* PlanckFunctions.ibb.(λ, T_true)
    point = Pyrometers.MWPPoint(measured, λ, SVector(0.6, 0.6), 1000.0)
    x = MVector(0.5, 0.5, 1000.0)
    lower_bounds = SVector(0.1, 0.1, 20.0)
    upper_bounds = SVector(1.0, 1.0, 10000.0)

    Pyrometers.lm_step(x, point, lower_bounds, upper_bounds, 0.01)
    trial = copy(x)
    trial[1] = 0.9
    trial[end] = 1800.0
    Pyrometers.disc(trial, point)

    step_after_trial = Pyrometers.lm_step(x, point, lower_bounds, upper_bounds, 0.01)
    Pyrometers.residual!(point, x)
    step_with_current_residual = Pyrometers.lm_step(x, point, lower_bounds, upper_bounds, 0.01)

    @test step_after_trial ≈ step_with_current_residual
end

@testset "LM step respects active bounds" begin
    λ = SVector(1.0, 1.5, 2.0, 2.5, 3.0)
    temperature = 1200.0
    lower_bounds = SVector(0.1, 20.0)
    upper_bounds = SVector(1.0, 10000.0)

    lower_emissivity = 0.1
    lower_measurement = 1.5 .* lower_emissivity .* PlanckFunctions.ibb.(λ, temperature)
    lower_point = Pyrometers.MWPPoint(lower_measurement, λ, SVector(lower_emissivity), temperature)
    lower_x = MVector(lower_emissivity, temperature)
    lower_step = Pyrometers.lm_step(lower_x, lower_point, lower_bounds, upper_bounds, 1000.0)
    @test lower_step[1] < 0

    lower_outward_measurement = 0.5 .* lower_emissivity .* PlanckFunctions.ibb.(λ, temperature)
    lower_outward_point = Pyrometers.MWPPoint(lower_outward_measurement, λ, SVector(lower_emissivity), temperature)
    lower_outward_step = Pyrometers.lm_step(lower_x, lower_outward_point, lower_bounds, upper_bounds, 1000.0)
    @test isapprox(lower_outward_step[1], 0.0; atol=1e-12)

    upper_emissivity = 1.0
    upper_measurement = 0.5 .* upper_emissivity .* PlanckFunctions.ibb.(λ, temperature)
    upper_point = Pyrometers.MWPPoint(upper_measurement, λ, SVector(upper_emissivity), temperature)
    upper_x = MVector(upper_emissivity, temperature)
    upper_step = Pyrometers.lm_step(upper_x, upper_point, lower_bounds, upper_bounds, 1000.0)
    @test upper_step[1] > 0

    upper_outward_measurement = 1.5 .* upper_emissivity .* PlanckFunctions.ibb.(λ, temperature)
    upper_outward_point = Pyrometers.MWPPoint(upper_outward_measurement, λ, SVector(upper_emissivity), temperature)
    upper_outward_step = Pyrometers.lm_step(upper_x, upper_outward_point, lower_bounds, upper_bounds, 1000.0)
    @test isapprox(upper_outward_step[1], 0.0; atol=1e-12)
end

@testset "bounded LM converges from a distant start" begin
    λ = SVector(1.0, 1.4, 1.8, 2.2, 2.6, 3.0, 3.4, 3.8)
    true_temperature = 1350.0
    true_emissivity = 0.62 .+ 0.08 .* ((λ .- minimum(λ)) ./ (maximum(λ) - minimum(λ)))
    measured = true_emissivity .* PlanckFunctions.ibb.(λ, true_temperature)
    point = Pyrometers.MWPPoint(measured, λ, SVector(0.5, 0.5), 900.0)

    fitted_temperature = Pyrometers.fit_T!(point; e_starting=0.5, T_starting=900.0)

    @test fitted_temperature ≈ true_temperature atol=1e-4
end

@testset "measure supports all pyrometer types" begin
    wavelength_grid = collect(0.1:0.01:6.0)
    true_temperature = 1200.0
    tabular_radiance = Pyrometers.TabularQuantity(
        wavelength_grid,
        PlanckFunctions.ibb.(wavelength_grid, true_temperature),
    )
    planck_emitter = Pyrometers.PlanckEmitter()
    wavelengths = SVector(1.0, 1.5, 2.0, 2.5, 3.0)
    multiwavelength = Pyrometers.MultiWavelengthPyrometer(
        wavelengths;
        e_starting=(1.0,),
        T_starting=1000.0,
        i_measured=PlanckFunctions.ibb.(wavelengths, true_temperature),
    )
    pyrometers = (
        Pyrometers.SingleWavelengthPyrometer(1.0),
        Pyrometers.SpectralBandPyrometer(1.0, 2.0),
        Pyrometers.TwoWavelengthRatioPyrometer(1.0, 2.0),
        Pyrometers.TwoBandsRatioPyrometer((1.0, 2.0), (3.0, 5.0)),
        multiwavelength,
    )

    for pyrometer in pyrometers
        @test Pyrometers.measure(pyrometer, tabular_radiance) ≈ true_temperature atol=1e-4
        @test Pyrometers.measure(pyrometer, planck_emitter, true_temperature) ≈ true_temperature atol=1e-4
    end

    ratio_pyrometer = Pyrometers.TwoWavelengthRatioPyrometer(1.0, 2.0)
    channel_emissivities = (0.8, 0.4)
    ratio_signal = PlanckFunctions.spectral_ratio(1.0, 2.0, true_temperature) *
                   (channel_emissivities[1] / channel_emissivities[2])
    channel_signals = (
        channel_emissivities[1] * PlanckFunctions.ibb(1.0, true_temperature),
        channel_emissivities[2] * PlanckFunctions.ibb(2.0, true_temperature),
    )

    @test Pyrometers.measure(ratio_pyrometer, ratio_signal, channel_emissivities) ≈ true_temperature atol=1e-4
    @test Pyrometers.measure(ratio_pyrometer, channel_signals, channel_emissivities) ≈ true_temperature atol=1e-4
end

