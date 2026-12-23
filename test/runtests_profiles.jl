using IMAS
using Test

@testset "ion thermal pressure" begin
    dd = IMAS.dd()
    resize!(dd.core_profiles.profiles_1d, 1)
    cp1d = dd.core_profiles.profiles_1d[1]
    cp1d.time = 0.0
    dd.global_time = 0.0
    rho = collect(range(0.0, 1.0, 11))
    cp1d.grid.rho_tor_norm = rho
    T = 1000.0 .* (1.0 .- 0.5 .* rho)
    n = 1E19 .* (1.0 .- 0.5 .* rho .^ 2)
    cp1d.electrons.temperature = T
    cp1d.electrons.density_thermal = 4.0 .* n
    resize!(cp1d.ion, 4)
    for ion in cp1d.ion
        ion.temperature = T
    end
    # 1: total density stored, thermal density derived from it (state left by quasi-neutrality on an ion without fast density)
    cp1d.ion[1].density = 2.0 .* n
    # 2: thermal density stored
    cp1d.ion[2].density_thermal = 0.1 .* n
    # 3: total and fast densities stored, thermal density is their difference
    cp1d.ion[3].density = 1.0 .* n
    cp1d.ion[3].density_fast = 0.25 .* n
    # 4: only a fast density: no thermal pressure
    cp1d.ion[4].density_fast = 0.5 .* n

    @test !IMAS.hasdata(cp1d.ion[1], :density_thermal)
    @test cp1d.ion[1].density_thermal == 2.0 .* n
    expected = IMAS.mks.e .* T .* n .* (2.0 + 0.1 + 0.75)
    @test IMAS.pressure_thermal(cp1d.ion) ≈ expected
    @test cp1d.pressure_ion_total ≈ expected
    @test cp1d.pressure_thermal ≈ expected .+ IMAS.mks.e .* T .* 4.0 .* n
    # the sum over ions equals the sum of the per-ion pressures
    @test IMAS.pressure_thermal(cp1d.ion) ≈ sum(IMAS.pressure_thermal(ion) for ion in cp1d.ion[1:3])
end

@testset "Hmode_profiles width is the full pedestal width" begin
    # the `width` argument is the full width of the pedestal (same definition as the EPED width):
    # the profile takes the pedestal value at 1 - width, and the tanh is centered at 1 - width / 2
    n = 2001
    x = collect(range(0.0, 1.0, n))
    edge, ped, core = 0.1, 1.0, 5.0
    for width in (0.03, 0.05, 0.08)
        profile = IMAS.Hmode_profiles(edge, ped, core, n, 1.5, 1.5, width)
        @test profile[end] ≈ edge
        @test IMAS.interp1d(x, profile)(1.0 - width) ≈ ped rtol = 1E-3
        @test IMAS.pedestal_finder(profile, x).width ≈ width rtol = 1E-2
    end
end

@testset "blend_core_edge_Hmode imposes the pedestal height at rho_height" begin
    n = 201
    rho = collect(range(0.0, 1.0, n))
    profile = IMAS.Hmode_profiles(0.1, 1.0, 5.0, n, 1.5, 1.5, 0.08)
    ped_height, ped_width = 2.0, 0.04
    # default: height at rho = 0.9
    blended = IMAS.blend_core_edge_Hmode(profile, rho, ped_height, ped_width, 0.75, 0.85)
    @test IMAS.interp1d(rho, blended)(0.9) ≈ ped_height
    # height at the top of the pedestal
    rho_height = 1.0 - ped_width
    blended = IMAS.blend_core_edge_Hmode(profile, rho, ped_height, ped_width, 0.75, 0.85; rho_height)
    @test IMAS.interp1d(rho, blended)(rho_height) ≈ ped_height
    @test IMAS.interp1d(rho, blended)(0.9) > ped_height
    @test blended[end] < profile[end] * 1.5 # the separatrix value moves with the scaling, but stays small
end
