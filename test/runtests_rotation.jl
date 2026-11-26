using IMAS
using Test

function rotation_sample()
    samp = joinpath(dirname(dirname(pathof(IMAS.IMASdd))), "sample")
    dd = IMAS.json2imas(joinpath(samp, "omas_sample.json"); show_warnings=false)
    dd.global_time = 0.0
    return dd
end

@testset "rotation: flux normalization" begin
    dd = rotation_sample()
    cp1d = dd.core_profiles.profiles_1d[]
    eqt1d = dd.equilibrium.time_slice[].profiles_1d
    # COCOS 11 stores the total poloidal flux: q = dΦ_tor/dψ_Wb, i.e. q = (1/2π) dΦ_tor/dψ_rad
    @test IMAS.gradient(eqt1d.psi, eqt1d.phi)[end÷2] ≈ eqt1d.q[end÷2] rtol = 1E-2
    @test IMAS.poloidal_flux_per_radian(cp1d) ≈ cp1d.grid.psi ./ (2π)
end

@testset "rotation: diamagnetic frequency" begin
    # synthetic profiles with p linear in ψ: ω_* = (1 / (Z e n)) dp/dψ_rad exactly
    dd = IMAS.dd()
    resize!(dd.core_profiles.profiles_1d, 1)
    cp1d = dd.core_profiles.profiles_1d[1]
    cp1d.time = 0.0
    dd.global_time = 0.0
    rho = collect(range(0.0, 1.0, 21))
    cp1d.grid.rho_tor_norm = rho
    cp1d.grid.psi = 2π .* (1.0 .+ 0.3 .* rho)  # ψ_rad = 1 + 0.3 ρ
    resize!(cp1d.ion, 1)
    ion = cp1d.ion[1]
    IMAS.ion_element!(ion, :C)
    ion.z_ion = 6.0
    n = 1E18
    ion.density_thermal = fill(n, length(rho))
    T = 2000.0 .- 1500.0 .* rho  # eV
    ion.temperature = T
    dp_dpsi = IMAS.mks.e * n * (-1500.0 / 0.3)
    @test IMAS.diamagnetic_rotation_frequency(cp1d, ion; rho_correction=0.0) ≈ fill(dp_dpsi / (6.0 * IMAS.mks.e * n), length(rho))
    @test IMAS.thermal_rotation_frequency(cp1d, ion; rho_correction=0.0) ≈ fill(-1500.0 / 0.3 / 6.0, length(rho))
    # the taper only acts inside rho_correction
    ωt = IMAS.diamagnetic_rotation_frequency(cp1d, ion; rho_correction=0.2)
    @test ωt[1] == 0.0
    @test ωt[end] ≈ dp_dpsi / (6.0 * IMAS.mks.e * n)
end

@testset "rotation: poloidal flow coefficient" begin
    @test IMAS.poloidal_flow_coefficient(0.0, 0.3) ≈ 1.17
    @test IMAS.poloidal_flow_coefficient(1E4, 0.3) ≈ -2.1 rtol = 1E-3
end

@testset "rotation: species round trip" begin
    dd = rotation_sample()
    cp1d = dd.core_profiles.profiles_1d[]
    eqt = dd.equilibrium.time_slice[]
    ωE = cp1d.rotation_frequency_tor_sonic
    @test any(!iszero, ωE)
    for poloidal_flow in (:none, :analytic)
        Ωs = [IMAS.sonic2ωtor(cp1d, ion; poloidal_flow, eqt) for ion in cp1d.ion]
        # main ion and carbon rotate differently with :none (different diamagnetic frequencies)
        poloidal_flow == :none && @test !(Ωs[1] ≈ Ωs[2])
        for (k, ion) in enumerate(cp1d.ion)
            ion.rotation_frequency_tor = Ωs[k]
        end
        # any species can be used as the reference to recover ω_E
        for k in eachindex(cp1d.ion)
            @test IMAS.ωtor2sonic(cp1d; ind=k, poloidal_flow, eqt) ≈ ωE
        end
        for ion in cp1d.ion
            empty!(ion, :rotation_frequency_tor)
        end
    end
    # :analytic: the main ion gets the k_i f ω_T term, impurities are locked to its parallel flow
    im = IMAS.main_ion_index(cp1d)
    @test cp1d.ion[im].label == "D"
    Δi = IMAS.rotation_frequency_offset(cp1d, cp1d.ion[im]; poloidal_flow=:analytic, eqt)
    Δz = IMAS.rotation_frequency_offset(cp1d, cp1d.ion[2]; poloidal_flow=:analytic, eqt)
    @test maximum(abs.(Δz .- Δi)) < 0.1 * maximum(abs.(Δi))
    @test_throws AssertionError IMAS.rotation_frequency_offset(cp1d, cp1d.ion[1]; poloidal_flow=:analytic)
    @test_throws ErrorException IMAS.rotation_frequency_offset(cp1d, cp1d.ion[1]; poloidal_flow=:bogus)
end

@testset "rotation: angular momentum and ∂/∂t source" begin
    dd = rotation_sample()
    cp1d = dd.core_profiles.profiles_1d[]
    eqt = dd.equilibrium.time_slice[]
    L = IMAS.toroidal_angular_momentum_density(cp1d, eqt)
    # rigid rotation part: Σ m n ⟨R²⟩ ω_E, corrected by the species diamagnetic offsets
    eqt1d = eqt.profiles_1d
    R2 = IMAS.interp1d(eqt1d.rho_tor_norm, eqt1d.gm8 .^ 2).(cp1d.grid.rho_tor_norm)
    L_rigid = sum(ion.element[1].a * IMAS.mks.m_p .* ion.density_thermal for ion in cp1d.ion) .* R2 .* cp1d.rotation_frequency_tor_sonic
    L_dia = sum(ion.element[1].a * IMAS.mks.m_p .* ion.density_thermal .* IMAS.rotation_frequency_offset(cp1d, ion) for ion in cp1d.ion) .* R2
    @test L ≈ L_rigid .+ L_dia

    # spin-up between time levels is a sink in the momentum equation, with units of a torque density
    Δt = 0.1
    cp1d_old = deepcopy(cp1d)
    cp1d_old.rotation_frequency_tor_sonic = 0.5 .* cp1d.rotation_frequency_tor_sonic
    IMAS.time_derivative_source!(dd, cp1d_old, Δt)
    source = dd.core_sources.source[findfirst(s -> s.identifier.name == "∂/∂t", dd.core_sources.source)]
    expected = -(L .- IMAS.toroidal_angular_momentum_density(cp1d_old, eqt; psi=IMAS.poloidal_flux_per_radian(cp1d))) ./ Δt
    @test source.profiles_1d[].momentum_tor ≈ expected

    # the angular momentum follows the poloidal flow model of the ion rotations
    La = IMAS.toroidal_angular_momentum_density(cp1d, eqt; poloidal_flow=:analytic)
    @test !(La ≈ L)
    IMAS.time_derivative_source!(dd, cp1d_old, Δt; poloidal_flow=:analytic)
    expected = -(La .- IMAS.toroidal_angular_momentum_density(cp1d_old, eqt; poloidal_flow=:analytic, psi=IMAS.poloidal_flux_per_radian(cp1d))) ./ Δt
    @test source.profiles_1d[].momentum_tor ≈ expected
end

@testset "rotation: radial force balance against the 2D field" begin
    # independent of `poloidal_flux_per_radian`: with a purely toroidal flow Ω of one species, the radial force balance on the
    # outboard midplane is E_R = (dp/dR) / (Z e n) - Ω R B_Z, and ω_E = -dΦ/dψ = E_R / (-R B_Z) since dψ/dR = -R B_Z (ψ per radian)
    dd = rotation_sample()
    cp1d = dd.core_profiles.profiles_1d[]
    eqt = dd.equilibrium.time_slice[]
    eqt1d = eqt.profiles_1d
    rho = cp1d.grid.rho_tor_norm
    _, _, PSI = IMAS.ψ_interpolant(eqt.profiles_2d)

    # Ampère's law on a contour just inside the last closed flux surface pins the normalization of the poloidal field
    RA, ZA = eqt.global_quantities.magnetic_axis.r, eqt.global_quantities.magnetic_axis.z
    sr = RA .+ 0.98 .* (eqt.boundary.outline.r .- RA)
    sz = ZA .+ 0.98 .* (eqt.boundary.outline.z .- ZA)
    (sr[1] == sr[end] && sz[1] == sz[end]) || (push!(sr, sr[1]); push!(sz, sz[1]))
    Br, Bz = IMAS.Br_Bz(PSI, sr, sz)
    circulation = sum(0.5 .* (Br[1:end-1] .+ Br[2:end]) .* diff(sr) .+ 0.5 .* (Bz[1:end-1] .+ Bz[2:end]) .* diff(sz))
    # (R, φ, Z) is right handed: a contour that is counter-clockwise in the (R, Z) plane circulates around -φ
    orientation = sign(sum(sr[1:end-1] .* sz[2:end] .- sr[2:end] .* sz[1:end-1]))
    @test -orientation * circulation / IMAS.mks.μ_0 ≈ eqt.global_quantities.ip rtol = 0.1

    Rout = IMAS.interp1d(eqt1d.rho_tor_norm, eqt1d.r_outboard).(rho)
    _, BZ = IMAS.Br_Bz(PSI, Rout, fill(ZA, length(Rout)))
    inside = findall(r -> 0.3 <= r <= 0.9, rho)
    for (ind, ion) in enumerate(cp1d.ion)
        Ω = sign(eqt.global_quantities.ip) .* 5E4 .* (1.0 .- rho .^ 2)
        ion.rotation_frequency_tor = Ω
        p = ion.density_thermal .* ion.temperature .* IMAS.mks.e
        ER = IMAS.gradient(Rout, p) ./ (ion.z_ion .* IMAS.mks.e .* ion.density_thermal) .- Ω .* Rout .* BZ
        ωE = ER ./ (-Rout .* BZ)
        ωE_imas = IMAS.ωtor2sonic(cp1d; ind, rho_correction=0.0)
        # compare the diamagnetic offsets, which carry the 2π and the sign
        @test (ωE_imas.-Ω)[inside] ≈ (ωE.-Ω)[inside] rtol = 0.05
        empty!(ion, :rotation_frequency_tor)
    end
end
