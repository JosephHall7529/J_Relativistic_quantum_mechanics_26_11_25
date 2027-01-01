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

include(joinpath(@__DIR__, "..", "src", "BarrierLab.jl"))
using .BarrierLab
@testset "Square barrier" begin
    @test_throws ArgumentError scatter_state(0,1,2)
    @test scatter_state(0.5,1,2).T ≈ sech(2)^2
    @test scatter_state(1,1,2).T ≈ 1/3
    @test scatter_state(1+π^2/8,1,2).T ≈ 1
    @test scatter_state(1,0,2).T ≈ 1
    @test scatter_state(1,2,0).T ≈ 1
    for E in (0.1, 0.5, 1-1e-9, 1., 1+1e-9, 3.)
        beam = scatter_state(E,1,2)
        @test beam.T + beam.R ≈ 1
        for x in (-1.,0.,1.,2.,3.)
            h = 1e-6
            slope = (beam.ψ(x+h)-beam.ψ(x-h))/(2h)
            @test isapprox(imag(conj(beam.ψ(x))*slope),sqrt(2*E)*beam.T; atol=1e-6)
        end
    end
end

include(joinpath(@__DIR__, "..", "src", "CollisionLab.jl"))
using .CollisionLab
@testset "Packet scattering" begin
    grid = -95.9375:0.125:95.9375
    for t in (0., 14., 28.)
        frame = collision_frame(grid,t)
        @test isapprox(sum(frame.mass),1; atol=1e-6)
        @test isapprox(frame.transmission,0.54913591245; atol=1e-8)
        if t == 28
            @test abs(frame.mass[3]-frame.transmission) < 1e-4
        end
        flight = collision_frame(grid,t; V=0.)
        @test maximum(abs.(flight.ρ .- gaussian_density.(grid .+ 20,t; p0=1.5,σ=3.))) < 1e-8
    end
end

include(joinpath(@__DIR__, "..", "src", "DoubleLab.jl"))
using .DoubleLab
@testset "Double barrier" begin
    @test pair_transmission(1.483,2.,1.,1.) > 0.9999
    @test pair_transmission(1.483,2.,1.,0.) ≈ scatter_state(1.483^2/2,2.,2.).T
    for (gap,peak,right) in ((1.,.268188,.418050),(1.75,.036558,.029058))
        data = double_run(; gap)
        @test maximum(abs.(sum(data.ρ; dims=1).*step(data.x) .- 1)) < 1e-9
        @test abs(maximum(data.well)-peak) < 1e-5
        @test abs(last(data.right)-right) < 1e-5
    end
end

@testset "Potential editor" begin
    mktemp() do path, io
        println(io,"x,V,p,sigma")
        for j in 1:320
            z = -8+(j-0.5)/16
            v = (0 <= z < 1 || 2 <= z < 3) ? 2 : 0
            println(io,"$z,$v,1.483,4")
        end
        flush(io)
        data = replay_csv(path)
        @test data.ρ ≈ double_run().ρ
        @test all(0 .<= data.well .<= 1)
    end
    @test_throws ArgumentError potential_run(x -> NaN)
end

include(joinpath(@__DIR__, "..", "src", "SpectrumLab.jl"))
using .SpectrumLab
@testset "Original oscillator exercises" begin
    grid = -21.96875:0.0625:25.96875
    modes = solve_states(grid,harmonic_oscillator)
    @test modes.number == 12
    @test GenerateHermite(3)[3](2.) == 14.
    for n in 0:11
        @test abs(modes.energies[n+1]-(n+0.5)) < 0.04
        c = project_states(modes,oscillator_state(n,grid))
        @test abs(c[n+1]) > 0.999
    end
    well = solve_states(grid, x -> abs(x-2)<3 ? -2. : 0.)
    @test count(<(0),well.energies)==4
end

@testset "Oscillator superpositions" begin
    grid = -10.:0.025:10.
    basis = oscillator_basis(grid)
    c = project_states(basis,oscillator_state(0,grid .+ 2) .* cis.(grid))
    @test sum(abs2,c) > 0.999999
    @test evolve_states(basis,c,2π).ψ ≈ -evolve_states(basis,c,0).ψ
    @test isapprox(sum(grid .* evolve_states(basis,c,π/2).ρ)*step(grid),1; atol=1e-5)
end

include(joinpath(@__DIR__,"..","src","ExchangeLab.jl"))
using .ExchangeLab
@testset "Exchange symmetry" begin
    xs=range(0,6;length=201)
    for kind in (:distinguishable,:boson,:fermion)
        @test sum(pair_density(xs,1,2,6;kind))*step(xs)^2 ≈ 1
    end
    @test_throws ArgumentError pair_state(1,2,1,1,6;kind=:fermion)
    @test pair_state(1,1,1,2,6;kind=:fermion)==0
    A=ComplexF64[1 im; 2 3]
    for s in (-1,1)
        B=exchange_project(A,s)
        @test transpose(B) ≈ s*B
        @test sum(abs2,B) ≈ 1
    end
    @test_throws ArgumentError exchange_project(ones(2,2),-1)
end

@testset "Conditional and coupled spin" begin
    xs=range(0,6;length=201)
    for kind in (:distinguishable,:boson,:fermion)
        @test sum(conditional_density(xs,2.1,1,2,6;kind))*step(xs) ≈ 1
        @test sum(marginal_density(pair_density(xs,1,2,6;kind);dx=step(xs)))*step(xs) ≈ 1
    end
    @test conditional_density(xs,0,1,2,6) === nothing
    @test conditional_density(xs,2.1,1,2,6;kind=:fermion)[71] ≈ 0 atol=1e-14
    for S in 0:1,M in -S:S
        @test sum(abs2,spin_state(S,M)) ≈ 1
        u=spin_pair_state(1.,2.,1,2,6;S,M)
        v=spin_pair_state(2.,1.,1,2,6;S,M)
        @test u ≈ -v[[1,3,2,4]]
    end
    @test_throws ArgumentError spin_pair_state(1,2,1,1,6;S=1,M=0)
end

include(joinpath(@__DIR__,"..","src","NuclearLab.jl"))
using .NuclearLab
@testset "Nuclear laboratory" begin
    for sign in (-1,1),g in (-2.,0.,2.)
        a=interacting_pair(;sign,g,K=4,N=40)
        @test sum(a.rho)*(6/40)^2 ≈ 1
        @test a.psi ≈ sign*transpose(a.psi)
        g==0 && @test a.energy ≈ (sign==1 ? 2 : 5)*pi^2/72
    end
    @test slater_state([1.,2.,3.],[1,2,3],6.) ≈ -slater_state([2.,1.,3.],[1,2,3],6.)
    @test allowed_channel(0,1,0) && !allowed_channel(0,1,1)
    @test deuteron_well(V=1.) === nothing
    @test deuteron_well().binding > 0
    @test sum(x.capacity for x in shell_levels(Nmax=2))==20
end

include(joinpath(@__DIR__,"..","src","TensorLab.jl"))
using .TensorLab
@testset "Tensor coupling" begin
    a=coupled_deuteron(Vt=0.,N=200)
    b=coupled_deuteron(Vt=-20.,N=200)
    @test a.bound && b.bound
    @test a.observables.PD < 1e-12
    @test b.observables.PD > 0
    @test b.E < a.E
    @test b.observables.norm ≈ 1
    @test b.observables.PS+b.observables.PD ≈ 1
end

include(joinpath(@__DIR__,"..","src","InverseLab.jl"))
using .InverseLab
@testset "Inverse problem" begin
    @test halton(1,2)==0.5
    @test halton(2,2)==0.25
    @test dominates((0.1,0.2),(0.1,0.3))
    @test !dominates((0.1,0.3),(0.2,0.2))
    @test length(pareto_front([(f=(0.1,0.2),),(f=(0.2,0.3),)]))==1
end

include(joinpath(@__DIR__,"..","src","PhysicsInformedLab.jl"))
using .PhysicsInformedLab
@testset "Physics-informed constraint" begin
    a=constrained_depth((-20.,1.5,1.5);N=100)
    @test !isnothing(a.solution)
    @test abs(a.solution.s.E+2.224566)<1e-5
    @test a.solution.G[1]<0
end

include(joinpath(@__DIR__,"..","src","ScatteringLab.jl"))
using .ScatteringLab
@testset "Scattering foundations" begin
    @test coulomb_angle(0.,1.,1.)≈pi
    @test abs(coulomb_trajectory(1.,1.,1.).energy-1)<1e-4
    @test swave_cross_section(.2,0.,2.)≈0 atol=1e-12
    @test isapprox(swave_cross_section(.0001,36.,2.),4pi*scattering_length(36.,2.)^2;rtol=1e-5)
end

include(joinpath(@__DIR__,"..","src","GeigerMarsdenLab.jl"))
using .GeigerMarsdenLab
@test sum(detector_events(1000))==1000
@test sum(expected_bins(1000))≈1000
@test angular_fit([30.,60.,90.],sind.([15.,30.,45.]).^(-4)).n≈4

include(joinpath(@__DIR__,"..","src","DiffractionLab.jl"))
using .DiffractionLab
@test electron_wavelength(54.)≈.166895 atol=.00001
@test grating_intensity(diffraction_angle(54.,.215),54.,.215,12)≈1
@test diffraction_angle(1.,.215)===nothing


# Additional FFTW-based tests. Activate environments/pauli to include these.
if Base.find_package("FFTW") !== nothing
    include(joinpath(@__DIR__,"pauli.jl"))
else
    @info "Pauli tests skipped (FFTW missing); run with --project=environments/pauli"
end
