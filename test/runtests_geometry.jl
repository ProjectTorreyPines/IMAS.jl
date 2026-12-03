using IMAS
using Test

@testset "curvature" begin
    t = range(0, 2π; length=101)
    pr = 1.0 .+ 0.5 .* cos.(t)
    pz = 0.5 .* sin.(t)
    pr[end] = pr[1]
    pz[end] = pz[1]
    @test IMAS.is_closed_polygon(pr, pz)
    c = IMAS.curvature(pr, pz)
    @test all(c .> 0)                                  # same sign everywhere, including both endpoints
    @test maximum(c) - minimum(c) < 1e-10               # constant on a uniformly sampled circle
    co = IMAS.curvature(pr[1:50], pz[1:50])             # open polyline: interior values unchanged
    @test co[2:end-1] ≈ c[2:49]
end

@testset "intersection crossing order" begin
    # one long segment of path 1 crosses a zigzag path 2 three times; the zigzag is listed in the opposite direction
    l1x = [0.0, 10.0]
    l1y = [0.0, 0.0]
    l2x = [8.0, 7.0, 5.0, 3.0, 2.0]
    l2y = [1.0, -1.0, 1.0, -1.0, 1.0]
    res = IMAS.intersection(l1x, l1y, l2x, l2y)
    @test length(res.crossings) == 4
    @test issorted([c[1] for c in res.crossings])                  # along path 1
    @test [ix[1] for ix in res.indexes] == [1, 1, 1, 1]
    @test [ix[2] for ix in res.indexes] == [4, 3, 2, 1]
    # reversing path 1 reverses the crossing order
    rev = IMAS.intersection(reverse(l1x), reverse(l1y), l2x, l2y)
    @test [c[1] for c in rev.crossings] == reverse([c[1] for c in res.crossings])
end

@testset "toroidal_intersection with an open path" begin
    # open path from (3, -1) to (3, 1) whose middle section lies at R = 2: the chord between its ends lies at R = 3
    r = [3.0, 2.0, 2.0, 3.0]
    z = [-1.0, -0.5, 0.5, 1.0]
    # ray launched radially inward from R = 5 at z = 0
    px, py, pz = 5.0, 0.0, 0.0
    # closed (default): the last point is joined to the first, and the ray stops on that segment at R = 3
    @test IMAS.toroidal_intersection(r, z, px, py, pz, 0.0, 0.0) ≈ 2.0
    # open: the ray reaches the path itself, at R = 2
    @test IMAS.toroidal_intersection(r, z, px, py, pz, 0.0, 0.0; closed=false) ≈ 3.0
    vx, vy, vz = IMAS.pol_tor_angles_2_vector(0.0, 0.0)
    @test IMAS.toroidal_intersection(r, z, px, py, pz, vx, vy, vz; closed=false) ≈ 3.0
    # with a toroidal angle the ray still ends on the path
    t = IMAS.toroidal_intersection(r, z, px, py, pz, 0.0, 0.3; closed=false)
    beam = IMAS.pencil_beam([px, py, pz], 0.0, 0.3, [t])
    @test beam.r[end] ≈ 2.0
    @test beam.z[end] ≈ 0.0 atol = 1e-12
    # a polygon whose last point repeats the first is the same wall either way
    rc = [r; r[1]]
    zc = [z; z[1]]
    @test IMAS.toroidal_intersection(rc, zc, px, py, pz, 0.0, 0.0) ≈ 2.0
    @test IMAS.toroidal_intersection(rc, zc, px, py, pz, 0.0, 0.0; closed=false) ≈ 2.0
end
