using Test, LinearAlgebra
include(joinpath(@__DIR__,"..","src","Solvers","SpatialPauli.jl"))
using .SpatialPauli: Grid, Problem, solve, observables, initial_state, dense_reference, state_error
@testset "Spatial Pauli solver" begin
    g=Grid(); p=Problem(transverse=false)
    a=observables(g,solve(g,p).state)
    @test a.norm ≈ 1 atol=1e-10
    @test a.P ≈ .5 atol=1e-10
    @test a.zu ≈ .375 atol=1e-5
    @test a.zd ≈ -.375 atol=1e-5
    @test a.purity ≈ (1+exp(-.125^2-1))/2 atol=1e-8
    @test a.purity ≈ observables(g,solve(g,Problem(transverse=false,drift=0.)).state).purity atol=1e-10
    @test observables(g,solve(g,Problem(g=0.)).state).purity ≈ 1 atol=1e-10
    @test observables(g,solve(g,Problem()).state).purity ≈ .65594728845523 atol=1e-10
    @test observables(g,solve(g,Problem(g=0.,bias=0.)).state).purity ≈ 1 atol=1e-10
    @test observables(g,solve(g,Problem(t=0.,drift=0.)).state).norm ≈ 1 atol=1e-10
    @test_throws ArgumentError Grid(7,8)
    @test_throws ArgumentError solve(g,Problem(p=1.1))
    @test_throws ArgumentError solve(g,Problem();steps=0)
    @test_throws ArgumentError solve(g,Problem();method=:unknown)
    gg=Grid(8,8); p=Problem(); ref=dense_reference(gg,p)
    for (method,order) in ((:lie,1),(:strang,2),(:yoshida,4))
        a=solve(gg,p;steps=8,method); b=solve(gg,p;steps=16,method)
        ea=state_error(a.state,ref); eb=state_error(b.state,ref)
        @test log2(ea/eb) ≈ order atol=.15
        @test observables(gg,b.state).norm ≈ 1 atol=1e-10
    end
    p=Problem(); s=solve(g,p;steps=128,method=:yoshida)
    @test abs(s.magnet_energy-SpatialPauli.energy(g,p,initial_state(g,p))) < 1e-9
end
