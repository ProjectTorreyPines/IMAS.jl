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

@testset "H-mode blend keeps the separatrix value" begin
    rho = collect(range(0.0, 1.0, 201))
    for edge in (80.0, 110.0), ped in (500.0, 800.0), width in (0.04, 0.06, 0.08), core in (1500.0, 3000.0), method in (:shift, :scale)
        profile = @. edge + core * (1.0 - rho^2)^1.2
        blended = IMAS.blend_core_edge_Hmode(profile, rho, ped, width, 0.8, 0.85; method)
        @test blended[end] ≈ edge
        @test IMAS.interp1d(rho, blended)(0.9) ≈ ped
        @test all(isfinite, blended) && all(>(0.0), blended)
        @test all(<=(1e-8 * ped), diff(blended[rho.>=0.85]))
    end

    # pedestal height below the separatrix value: still finite and matched at rho=0.9
    profile = @. 110.0 + 1500.0 * (1.0 - rho^2)^1.2
    blended = IMAS.blend_core_edge_Hmode(profile, rho, 90.0, 0.06, 0.8, 0.85)
    @test all(isfinite, blended)
    @test IMAS.interp1d(rho, blended)(0.9) ≈ 90.0
end
