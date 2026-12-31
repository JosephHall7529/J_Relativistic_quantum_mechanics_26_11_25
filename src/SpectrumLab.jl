module SpectrumLab
using LinearAlgebra
export Eigenstates, solve_states, GenerateHermite, oscillator_state, harmonic_oscillator, project_states

# Adapted from Relativistic_Quantum_Mechanics/src/eigenstates.jl.
# One row per state. Count rows rather than all matrix elements.
struct Eigenstates
    energies::Vector{Float64}
    array::Matrix{Float64}
    number::Int
    extent::Float64
    N::Int
    type::String
end

harmonic_oscillator(x, ω=1.) = 0.5 .* ω^2 .* x.^2

# Nuclear_Physics, NuclearPhysics.ipynb. Hermite[n+1] is H_n.
function GenerateHermite(count)
    count >= 1 || throw(ArgumentError("Expected a positive count"))
    Hermite = Function[x -> 1]
    count == 1 && return Hermite
    push!(Hermite, x -> 2*x)
    for ni in 3:count
        push!(Hermite, x -> 2*x*Hermite[ni-1](x) - 2*(ni-2)*Hermite[ni-2](x))
    end
    Hermite
end

function oscillator_state(n, x, ω=1.)
    n >= 0 && ω > 0 || throw(ArgumentError("Invalid oscillator parameters"))
    H = GenerateHermite(n+1)[end]
    (ω/π)^0.25 / sqrt(factorial(n)*2.0^n) .* exp.(-ω .* x.^2 ./ 2) .* H.(sqrt(ω).*x)
end

# SingleParticle1D finite differences, in units ħ = m = 1.
function solve_states(x::AbstractRange, potential; max_states=12)
    dx = Float64(step(x))
    N = length(x)
    dx > 0 && 1 <= max_states <= N || throw(ArgumentError("Invalid grid or state count"))
    V = potential isa AbstractVector ? Float64.(potential) : Float64.(potential.(x))
    length(V)==N && all(isfinite,V) || throw(ArgumentError("Invalid potential"))
    H = SymTridiagonal(V .+ 1/dx^2,fill(-0.5/dx^2,N-1))
    values, vectors = eigen(H,1:max_states)
    array = permutedims(vectors) ./ sqrt(dx)
    Eigenstates(values,array,size(array,1),N*dx,N,"SingleParticle1D")
end

# Projection from the Pluto superposition exercise, including quadrature weight.
project_states(states::Eigenstates, ψ) = (states.extent/states.N) .* (states.array * ψ)

export oscillator_basis, evolve_states
function oscillator_basis(x; count=15)
    1 <= count <= 20 || throw(ArgumentError("Choose 1 to 20 levels"))
    array = reduce(vcat, [permutedims(oscillator_state(n,x)) for n in 0:count-1])
    Eigenstates(collect(0.5:1:count),array,count,length(x)*step(x),length(x),"SingleParticle1D")
end

"""Evolve the normalised projection in a real eigenbasis, with ħ = 1."""
function evolve_states(states::Eigenstates, coeffs, t)
    length(coeffs)==states.number || throw(DimensionMismatch("One coefficient per level"))
    kept = sum(abs2,coeffs)
    kept > 0 || throw(ArgumentError("Empty projection"))
    phases = cis.(-t .* states.energies)
    ψ = transpose(states.array) * (coeffs .* phases ./ sqrt(kept))
    (; ψ, ρ=abs2.(ψ), kept)
end
end
