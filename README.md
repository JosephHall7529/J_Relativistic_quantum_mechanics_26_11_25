# Quantum mechanics laboratory

## 01 · Particle in a box

Download the repository and open **index.html** in a browser. Everything runs locally.

Press Play or drag the time slider to 0.50 Tₛ. With the default equal mixture of modes 1 and 2, the Schrödinger density is now the mirror image of its initial shape. The relativistic density lags behind. Increase L to 40 and repeat. At lower momenta the two energy laws approach one another.

- Time spans three Schrödinger beat periods. One period plays in six seconds. Changing a state parameter returns time to zero.
- Set the second mode weight to 0% or 100% to isolate a stationary density.
- The period labels refer to the energy gap even when only one mode is populated.

### Julia

Use Julia 1.10 or later. Run Main.jl in VSCodium to compare mean positions after half a Schrödinger period. Inspect xs, schrodinger and relativistic in the workspace. Run test/runtests.jl to check the model. Only the standard library is required.

The Julia module evolves complex amplitudes. The independent browser implementation evaluates the interference term analytically.

### Model

In natural units ℏ = m = c = 1, use normalised Dirichlet sine modes on [0,L] with momenta of magnitude nπ/L. The two Hamiltonians have eigenvalues p²/2 and √(1+p²)−1. The latter is the spectral square root built from the Dirichlet Laplacian, with rest energy removed. This is a spinless positive-energy comparison. It does not impose Dirac boundary conditions or model pair creation.

## 02 · Free Gaussian packet

Open **packet.html** beside packet.js or follow the link from Experiment 01. Press Play to compare the motion of two identical initial packets. Change the sliders while paused to compare at fixed time.

1. Choose p₀ = 0 and σ = 1. Predict which packet will be wider at t = 10.
2. Set p₀ = 1.5 and σ = 2. Compare the displayed relativistic mean velocity with the group velocity at p₀. Why are they slightly different?
3. Reverse p₀. The densities should reflect about x = 0.

In VSCodium evaluate the second section of Main.jl. Compare free.ρ and positive.ρ on packet_x. Try changing the dispersion and its derivative together in src/PacketLab.jl. The browser uses its own implementation in packet.js.

The Fourier sum is periodic in space with period 2π/Δp. Keep the packet and its tails well inside one period when extending the time or momentum ranges. Increase modes to enlarge the period. Width and centre readouts describe free-space moments, independent of the visible plot range.

Run test/runtests.jl in Julia and `node test/packet.js` for the browser calculation. Both compare with the exact free Schrödinger density.

## 03 · Quantum tunnelling

Open **barrier.html** with barrier.js alongside it. The model uses a stationary Schrödinger beam, so the plotted density is relative to the incident density and can exceed one. The bar shows fractions of incident current. Both exterior regions have zero potential.

Try the three presets at height V = 1 and width a = 2.

| Energy | Prediction | Transmission |
| --- | --- | --- |
| 0.5 | Evanescent solution | sech²(2) ≈ 7.07% |
| 1 | Linear solution at threshold | 1/3 |
| 1 + π²/8 | First resonance | 100% |

**Exercise.** In VSCodium evaluate section 03 of Main.jl. Use the complex amplitudes from src/BarrierLab.jl to verify that the transmitted current is constant. Then double the width. Predict the first resonance from E = V + π²/(2a²) and check it against the spectrum. For a connection to Experiment 02, consider how a momentum distribution would sample many points on this curve.

Run test/runtests.jl and `node test/barrier.js` to check the threshold limit, resonances and current conservation. The direct hyperbolic functions are intended for the displayed parameter range. Extremely wide or high barriers may overflow.
