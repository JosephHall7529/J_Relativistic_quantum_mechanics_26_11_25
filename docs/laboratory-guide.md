# Quantum mechanics laboratory

## 01 · Particle in a box

Download the repository and open [index.HTML](../index.HTML) in a browser. Everything runs locally.

Press Play or drag the time slider to 0.50 Tₛ. With the default equal mixture of modes 1 and 2, the Schrödinger density is now the mirror image of its initial shape. The relativistic density lags behind. Increase L to 40 and repeat. At lower momenta the two energy laws approach one another.

- Time spans three Schrödinger beat periods. One period plays in six seconds. Changing a state parameter returns time to zero.
- Set the second mode weight to 0% or 100% to isolate a stationary density.
- The period labels refer to the energy gap even when only one mode is populated.

### Julia

Use Julia 1.10 or later. Run `Main.jl` (from the repository root) in VSCodium to compare mean positions after half a Schrödinger period. Inspect xs, schrodinger and relativistic in the workspace. Run test/runtests.jl to check the model. This early chapter only needs the standard library. The spatial Pauli solver uses the separate FFTW environment.

The Julia module evolves complex amplitudes. The independent browser implementation evaluates the interference term analytically.

### Model

In natural units ℏ = m = c = 1, use normalised Dirichlet sine modes on [0,L] with momenta of magnitude nπ/L. The two Hamiltonians have eigenvalues p²/2 and √(1+p²)−1. The latter is the spectral square root built from the Dirichlet Laplacian, with rest energy removed. This is a spinless positive-energy comparison. It does not impose Dirac boundary conditions or model pair creation.

## 02 · Wave packet scattering

Open [the packet scattering chapter](../textbook/chapters/02-wave-packets/packet.html). The first view pauses at the collision. Press ↺ and Play for the full trajectory. Drag vertically on the map to inspect a time slice. The dashed curve shows how the packet would move freely.

- **Double resonance** starts with two identical barriers (V = 2, a = 1) separated by 1. Select *Barrier close-up* and drag down the time map to inspect the density building up and leaking away. The pink trace measures probability in the gap alone. Inside includes the two barriers as well.
- **Detuned** changes only the separation to 1.75. Compare the peak gap probability and the transmission spectrum. Return the gap slider to zero to switch off the second barrier.
- **Split beam** sends about 55% through the barrier. Compare the late right-hand probability with the prediction.
- **Tunnelling** isolates transmission from energies below the barrier to within 0.001 percentage points of incident probability.
- **Resonance** sets the central momentum for perfect transmission. Why does the packet still reflect? Reduce σ and compare.
- **Free flight** removes the potential. The colours still mark the three integration regions.

### Two barriers

The packet evolves with a Crank–Nicolson finite-difference solver on [−96,96], with zero exterior values, Δx = 1/16, Δt = 0.025 and snapshots every 0.15 through t = 36. The separate continuous stationary spectrum uses T₂ = |t²/(1 − r² exp(2ikL))|² for gap L and face-referenced amplitudes. Repeated reflections reinforce each other when the round-trip phase is a multiple of 2π. The resonance is a leaking quasi-bound state. A narrow resonance can transmit nearly all of a monochromatic beam yet only a fraction of a packet.

For a convergence exercise run the final section of Main.jl. Compare double_run() with double_run(dx=1/32, dt=0.0125, steps=2880, stride=12). Check the gap peak and the probability on the right at t = 36. This finite-time measurement need not equal asymptotic transmission. Run node test/double.js to check the JavaScript solver.

### Single barrier

The browser sums positive momenta in steps of 0.025 through 4 with the stationary solutions from Experiment 03. The incident momentum amplitude is proportional to exp[−σ²(k−p₀)²]. The position view crops the integration grid. At finite times left and right probabilities include any incident or delayed components. The forecast sums transmission weighted by momentum probabilities, independently of time.

Run Main.jl through the final section or include BarrierLab.jl before CollisionLab.jl. Try halving dk in collision_frame to check convergence. Run node test/collision.js to check the browser calculation against free evolution, normalisation and late transmission.

## 02B · Free Gaussian packet

Open [the free packet chapter](../textbook/chapters/02-wave-packets/free.html) or follow the relativistic comparison link in Experiment 02. Press Play to compare the motion of two identical initial packets. Change the sliders while paused to compare at fixed time.

1. Choose p₀ = 0 and σ = 1. Predict which packet will be wider at t = 10.
2. Set p₀ = 1.5 and σ = 2. Compare the displayed relativistic mean velocity with the group velocity at p₀. Why are they slightly different?
3. Reverse p₀. The densities should reflect about x = 0.

In VSCodium evaluate the second section of Main.jl. Compare free.ρ and positive.ρ on packet_x. Try changing the dispersion and its derivative together in src/PacketLab.jl. The browser uses its own implementation in packet.js.

The Fourier sum is periodic in space with period 2π/Δp. Keep the packet and its tails well inside one period when extending the time or momentum ranges. Increase modes to enlarge the period. Width and centre readouts describe free-space moments, independent of the visible plot range.

Run test/runtests.jl in Julia and `node test/packet.js` for the browser calculation. Both compare with the exact free Schrödinger density.

## 02D · Interactive potential editor

Open [the potential editor](../textbook/chapters/04-potentials/editor.html) or choose **Draw a potential** in Experiment 02. Shared code is loaded from the textbook assets folder.

Start with Pair and select Zoom to drawing. Drag the time map to t = 18.75. Erase the second barrier, then alternate Undo and Redo to compare the two densities at the same time. Try Clear to draw a new landscape. Brush width is in position units. Edits change a static potential and replay the experiment from launch.

The editor always measures Right at x ≥ 12, whereas the packet page measures it from the far face of the second barrier (x = 3 for Pair). This lets you compare drawings using a fixed detector boundary. The two pages give the same Pair density, but different finite-time regional probabilities. The region spans −8 ≤ x < 12. The plotted dashed energy is the kinetic energy at the central momentum.

Export CSV writes the 320 cell centres, V, p and sigma. After evaluating Main.jl, use the saved path in VSCodium.

```julia
data = replay_csv("potential.csv")
i = argmin(abs.(data.t .- 18.75))
density_at_time = data.ρ[:,i]
region_probability = data.well[i]
# Alternatively supply a function directly.
hill = potential_run(x -> 1.25 * exp(-(x-2)^2/8))
```

The Julia density uses the full grid. The browser averages adjacent cells for display. Run `node test/editor.js` for drawing, CSV, probability and density regression checks.

## 03 · Quantum tunnelling

Open [the barrier chapter](../textbook/chapters/03-tunnelling/barrier.html). The model uses a stationary Schrödinger beam, so the plotted density is relative to the incident density and can exceed one. The bar shows fractions of incident current. Both exterior regions have zero potential.

Try the three presets at height V = 1 and width a = 2.

| Energy | Prediction | Transmission |
| --- | --- | --- |
| 0.5 | Evanescent solution | sech²(2) ≈ 7.07% |
| 1 | Linear solution at threshold | 1/3 |
| 1 + π²/8 | First resonance | 100% |

**Exercise.** In VSCodium evaluate section 03 of Main.jl. Use the complex amplitudes from src/BarrierLab.jl to verify that the transmitted current is constant. Then double the width. Predict the first resonance from E = V + π²/(2a²) and check it against the spectrum. For a connection to Experiment 02, consider how a momentum distribution would sample many points on this curve.

Run test/runtests.jl and `node test/barrier.js` to check the threshold limit, resonances and current conservation. The direct hyperbolic functions are intended for the displayed parameter range. Extremely wide or high barriers may overflow.

## 04 · Eigenstates and harmonic oscillator

Open [the stationary-state laboratory](../textbook/chapters/04-potentials/editor.html#states) from the laboratory home page. Start in oscillator mode and move n from 0 to 3. Count the nodes before switching to density. Vary ω and compare the numerical energies with Eₙ = (n+½)ω. The gold dashed curve is the Hermite solution. Its sign fixes the arbitrary sign of the numerical eigenvector for display.

**Load square well** replaces the drawing above (Undo restores it). Four levels lie below zero. Try narrowing the well with the eraser. For arbitrary drawings select **My drawing**. The first 12 levels are shown, so deeper wells may have additional bound states. Positive levels in the finite calculation do not establish confinement. Check shallow levels by moving the numerical boundaries outwards.

After running Main.jl, use the exported drawing on the full evolution grid in Julia.

```julia
drawing = replay_csv("potential.csv")
levels = solve_states(drawing.x, drawing.potential; max_states=12)
ψ = levels.array[1, :]
energies = levels.energies
# Compare with the shorter browser domain on the same cell centres.
keep = findall(z -> -22 < z < 26, drawing.x)
short = solve_states(state_grid, drawing.potential[keep])
```

The browser uses Sturm counts and inverse iteration. Julia uses LinearAlgebra.eigen on a SymTridiagonal matrix. Both solve the same nonrelativistic 1D stencil with ℏ = m = 1. Run `node test/spectrum.js` for residuals, orthogonality, Hermite overlaps and bound-level counts. The Julia tests are in test/runtests.jl.

### Original code and adaptations

- [Relativistic_Quantum_Mechanics — Eigenstates](https://github.com/JosephHall7529/Relativistic_Quantum_Mechanics/blob/e5672276c997b85a7f100fb3f622a416595ea035/src/eigenstates.jl) and [single-particle operators](https://github.com/JosephHall7529/Relativistic_Quantum_Mechanics/blob/e5672276c997b85a7f100fb3f622a416595ea035/src/particle_system/single_particle.jl) supply the data fields, three-point kinetic operator, state-first array and grid normalisation. The adapted constructor counts rows instead of all elements.
- [Relativistic wave mechanics Pluto notebook](https://github.com/JosephHall7529/Relativistic_Quantum_Mechanics/blob/e5672276c997b85a7f100fb3f622a416595ea035/pluto/notebooks/Relativistic_Wave_Mechanics.jl) supplies the oscillator, slider_plot layout and projection exercise. The lab uses a relative include path and the standard library. The physical index n starts at zero and maps to Julia row n+1.
- [Nuclear_Physics — NuclearPhysics.ipynb](https://github.com/JosephHall7529/Nuclear_Physics/blob/ea88245a9fd020a34c1c1f06fb1b81bf6866d592/_notebooks/NuclearPhysics.ipynb) supplies GenerateHermite and the Gaussian-times-polynomial solution. In the adapted recurrence the multiplier uses the current degree ni−2 instead of the requested array length. The normalisation uses n! 2ⁿ for Hermite[n+1]. The check H₂(2) = 14 catches the recurrence error.

## 05 · Oscillator dynamics

Open [the oscillator evolution chapter](../textbook/chapters/05-oscillator/evolution.html). This completes the 15-mode Gaussian projection exercise from the original Pluto notebook using the corrected Nuclear_Physics Hermite functions from Experiment 04. We use exact oscillator energies in units ℏ = m = ω = 1.

Press Play. Compare the mean with the classical prediction x₀ cos(t) + p₀ sin(t). Increase both launch parameters and check the retained probability. The plotted state is normalised after truncation. Try Breathing pair and compare t = 0 and T/4. The widths differ even though the level probabilities stay fixed.

In VSCodium evaluate Experiment 04 followed by 05 in Main.jl. Change the final time in evolve_states to 2π and compare the complex wavefunction with its initial projection. Run node test/evolution.js for the equivalent browser calculations.


## 08.6.9 · Julia-first spatial Pauli laboratory

Open [the spatial Pauli laboratory](../textbook/experiments/stern_gerlach/pauli.html) from the textbook contents. It reads a checked-in, Julia-generated dataset; JavaScript only displays it. The previous JavaScript solver is retained for independent cross-checks. The field is a local current-free vector field independent of y; the wavefunction is two-dimensional.

From the repository root (Julia 1.10 tested):

```sh
julia --project=environments/pauli -e 'using Pkg; Pkg.instantiate()'
julia --project=environments/pauli test/pauli.jl
julia --project=environments/pauli scripts/simulations/pauli_data.jl
node test/pauli.js
node test/pauli-crosscheck.js
node test/pauli-display.js
```

- [Solver](../src/Solvers/SpatialPauli.jl): FFTW planned transforms, local exact Pauli exponential, Lie/Strang/Yoshida splitting, dense matrix-exponential reference for a small grid.
- [Study](../scripts/convergence/pauli_convergence.jl): time refinement, spatial sampling refinement, domain refinement, norm, energy, runtime, edge probability.
- [Generator](../scripts/simulations/pauli_data.jl): 66 precomputed one-at-a-time parameter cases (two field models), convergence results and version metadata. No browser interpolation. Arbitrary joint parameter settings can be evaluated directly in Julia; see the lab page.
- [Environment](../environments/pauli/Project.toml) and [manifest](../environments/pauli/Manifest.toml) isolate the FFTW dependency from the earlier labs.

The splitting tests against the small-grid matrix exponential establish convergence of the discretised Hamiltonian, not an exact continuum solution. The production study uses numerical fine references. Norm preservation is necessary but does not measure state accuracy. Published references: [Strang (1968)](https://doi.org/10.1137/0705041), [Yoshida (1990)](https://doi.org/10.1016/0375-9601(90)90092-3). Crank–Nicolson and Krylov comparisons remain future work.
