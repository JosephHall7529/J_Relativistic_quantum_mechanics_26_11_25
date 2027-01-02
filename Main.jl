include(joinpath(@__DIR__, "src", "BoxLab.jl"))
using .BoxLab

L, n, w, phase = 6.0, 2, 0.5, 0.0
gap = energy(n,L) - energy(1,L)
t = π/gap
xs = range(0, L; length=1001)
schrodinger = density(xs, n,L,w,phase,t)
relativistic = density(xs, n,L,w,phase,t; relativistic=true)
for (name, ρ) in (("Schrödinger", schrodinger), ("Relativistic", relativistic))
    println(name, "   norm = ", sum(ρ)*step(xs), "   ⟨x⟩ = ", sum(xs .* ρ)*step(xs))
end

# Experiment 02. Change these three values and re-evaluate this section.
include(joinpath(@__DIR__, "src", "PacketLab.jl"))
using .PacketLab
packet_x = range(-48,48; length=1201)
packet_t, momentum, spread = 8.0, 1.5, 2.0
free = packet(packet_x,packet_t; p0=momentum, σ=spread)
positive = packet(packet_x,packet_t; p0=momentum, σ=spread, relativistic=true)
for result in (free, positive)
    println("⟨v⟩ = ", result.speed, "   ⟨x⟩ = ", result.centre)
end

# Experiment 03. Compare evanescent, threshold and resonant solutions.
include(joinpath(@__DIR__, "src", "BarrierLab.jl"))
using .BarrierLab
height, thickness = 1.0, 2.0
barrier_x = range(-6, thickness+6; length=1001)
for energy_in in (0.5, height, height + π^2/(2*thickness^2))
    beam = scatter_state(energy_in, height, thickness)
    println("E = ", energy_in, "   R = ", beam.R, "   T = ", beam.T)
end
barrier_density = abs2.(scatter_state(0.5, height, thickness).ψ.(barrier_x))

# Experiment 02A combines the incident packet with the states from 03.
# Run the BarrierLab include above first when evaluating sections separately.
include(joinpath(@__DIR__, "src", "CollisionLab.jl"))
using .CollisionLab
collision_x = -95.9375:0.125:95.9375
collision_t = 28.0
snapshot = collision_frame(collision_x, collision_t)
println("Left / inside / right = ", snapshot.mass, "   predicted T = ", snapshot.transmission)

# Experiment 02C. Evaluate the BarrierLab include first.
include(joinpath(@__DIR__, "src", "DoubleLab.jl"))
using .DoubleLab
for separation in (1.,1.75)
    run_data = double_run(; gap=separation)
    println("Gap = ", separation, "   peak occupancy = ", maximum(run_data.well),
            "   right at t = 36: ", last(run_data.right))
end

# Experiment 04. Compare the original notebook's analytic and numerical states.
include(joinpath(@__DIR__, "src", "SpectrumLab.jl"))
using .SpectrumLab
state_grid = -21.96875:0.0625:25.96875
oscillator = solve_states(state_grid, harmonic_oscillator)
ground = oscillator_state(0, state_grid)
println("First four oscillator energies = ", oscillator.energies[1:4])
println("Ground-state overlap² = ", abs2(first(project_states(oscillator,ground))))

# Experiment 05. Project a displaced Gaussian onto the 15 Hermite modes.
motion_grid = -10.:0.025:10.
basis15 = oscillator_basis(motion_grid)
initial_packet = oscillator_state(0,motion_grid .+ 2) .* cis.(motion_grid)
motion_coeffs = project_states(basis15,initial_packet)
quarter_cycle = evolve_states(basis15,motion_coeffs,π/2)
println("Quarter-cycle mean position = ", sum(motion_grid .* quarter_cycle.ρ)*step(motion_grid))

# Experiment 06. Joint configuration-space density; evaluate in VSCodium.
include(joinpath(@__DIR__, "src", "ExchangeLab.jl"))
using .ExchangeLab
exchange_grid=range(0,6;length=201)
for kind in (:distinguishable,:boson,:fermion)
    rho=pair_density(exchange_grid,1,2,6;kind)
    println(kind," norm = ",sum(rho)*step(exchange_grid)^2)
end

# 06B–C: conditional probability and coupled spin; run after 06.
conditional=conditional_density(exchange_grid,2.1,1,2,6;kind=:fermion)
println("Conditional norm = ",sum(conditional)*step(exchange_grid))
println("Singlet spin vector = ",spin_state(0,0))
println("Triplet spin vector = ",spin_state(1,0))

# 06D–07B: nuclear laboratory
include(joinpath(@__DIR__,"src","NuclearLab.jl"))
using .NuclearLab
for sign in (-1,1), g in (-4.,0.,4.)
    result=interacting_pair(;sign,g)
    println((sign,g,result.energy,result.separation))
end
println(slater_state([1.,2.,3.],[1,2,3],6.))
println(allowed_channel(0,1,0))
println(deuteron_well().binding)
println(shell_levels()[1:8])

# 07C: coupled radial deuteron; evaluate after NuclearLab.
include(joinpath(@__DIR__,"src","TensorLab.jl"))
using .TensorLab
for Vt in (0.,-10.,-20.,-30.)
    s=coupled_deuteron(;Vt)
    println((Vt,s.E,s.observables))
end
# AV18 = read_av18("path/to/ArgonneWF.csv")

# 07D: deterministic multi-objective scan; evaluate after TensorLab.
include(joinpath(@__DIR__,"src","InverseLab.jl"))
using .InverseLab
inverse_scan=scan_potentials()
println(length(inverse_scan.pareto)," fine nondominated candidates")
# write_scan(joinpath(@__DIR__,"data","generated","inverse_scan_local.csv"),inverse_scan.pareto)

# 07E: physics-informed optimisation; evaluate after TensorLab.
include(joinpath(@__DIR__,"src","PhysicsInformedLab.jl"))
using .PhysicsInformedLab
constraint_benchmark=benchmark_constraint()
for (method,result) in constraint_benchmark
    println((method,result.calls,length(result.rows),result.elapsed))
end

# 08: scattering foundations
include(joinpath(@__DIR__,"src","ScatteringLab.jl"))
using .ScatteringLab
println(coulomb_angle(1.,1.,1.))
println(scattering_length(36.,2.))
println(swave_cross_section(0.2,36.,2.))

# 08.3 Historical experiment
include(joinpath(@__DIR__,"src","GeigerMarsdenLab.jl"))
using .GeigerMarsdenLab
println(detector_events(2000))
println(expected_bins(2000))

# 08.4 Electron diffraction
include(joinpath(@__DIR__,"src","DiffractionLab.jl"))
using .DiffractionLab
println(electron_wavelength(54.))
println(diffraction_angle(54.,.215))

# %% 08.6 Stern–Gerlach (SI units)
include("src/SternGerlachLab.jl")
println(SternGerlachLab.beam(1000.,500.,.035,.05,30e-6))
println(SternGerlachLab.sequence(pi/2,0.))

# %% 08.7 Compton scattering (keV, radians)
include("src/ComptonLab.jl")
println(ComptonLab.scatter(100.,pi/2))

# %% Spin-position entanglement (SI units)
include("src/SpinPositionLab.jl")
println(SpinPositionLab.state(.1,10e-6,50e-6,1e-6,.5))


# %% 08.6.9 Spatial Pauli propagation (dimensionless, Julia FFTW)
# Run with: julia --project=environments/pauli Main.jl
# Or execute only this cell from an environment containing FFTW.
if Base.find_package("FFTW") !== nothing
    include(joinpath(@__DIR__,"src","Solvers","SpatialPauli.jl"))
    pauli_grid=SpatialPauli.Grid(64,16.)
    pauli_solution=SpatialPauli.solve(pauli_grid,SpatialPauli.Problem();steps=128,method=:strang)
    pauli_observables=SpatialPauli.observables(pauli_grid,pauli_solution.state)
    println((purity=pauli_observables.purity,norm=pauli_observables.norm,edge=pauli_observables.edge))
else
    println("Spatial Pauli lab skipped: activate environments/pauli and instantiate FFTW.")
end
