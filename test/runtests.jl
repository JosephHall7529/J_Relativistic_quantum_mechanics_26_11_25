using Test
include(joinpath(@__DIR__, "..", "src", "BoxLab.jl"))
using .BoxLab

@test energy(2,6) ≈ π^2/18
@test energy(1,π; relativistic=true) ≈ sqrt(2)-1
@test_throws ArgumentError state(1,6,0.5,0,0)
for L in (2., 30.), n in 2:6, relativistic in (true,false)
    xs = range(0,L; length=501)
    T = 2π/(energy(n,L; relativistic)-energy(1,L; relativistic))
    ρ(t,w=0.4) = density(xs,n,L,w,0.7,t; relativistic)
    @test sum(ρ(T/3))*step(xs) ≈ 1
    @test first(ρ(0)) == last(ρ(0)) == 0
    @test ρ(T) ≈ ρ(0)
    @test ρ(T/3,1) ≈ ρ(0,1)
end

include(joinpath(@__DIR__, "..", "src", "PacketLab.jl"))
using .PacketLab
@testset "Free Gaussian packet" begin
    grid = range(-48,48; length=1201)
    for (p0, σ, t) in ((1.5,2.,0.), (-2.,1.,10.), (0.,4.,5.))
        s = packet(grid,t; p0, σ)
        r = packet(grid,t; p0, σ, relativistic=true)
        @test maximum(abs.(s.ρ .- gaussian_density.(grid,t; p0, σ))) < 1e-7
        @test abs(r.speed) < 1
        @test isapprox(s.speed,p0; atol=1e-12)
        for a in (s,r)
            @test isapprox(sum(a.ρ)*step(grid),1; atol=1e-6)
            @test isapprox(sum(grid .* a.ρ)*step(grid),a.centre; atol=1e-5)
        end
        if t == 0
            @test s.ψ ≈ r.ψ
        end
    end
end
