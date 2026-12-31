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
