# Quantum mechanics laboratory

Open **[index.HTML](index.HTML)** in your browser after cloning or downloading the repository. It leads directly to the [interactive textbook contents](textbook/index.html), which links to the simulations, numerical experiments and figures. The textbook works locally without a web server.

## Repository structure

```text
index.HTML              Browser entry point (opens the textbook)
Main.jl                 Julia experiment entry point
README.md               This quick-start guide
textbook/
  index.html            Main textbook contents
  chapters/             Numbered topic folders (01–08)
  experiments/          Historical and numerical experiment pages
  assets/css/           Shared visual styles
  assets/js/            Shared browser models and display utilities
data/
  generated/            Computed numerical datasets
  historical/          Transcribed source data and provenance
src/                     Julia physics and solvers
scripts/
  simulations/          Reproducible dataset generation
  convergence/          Numerical convergence studies
environments/pauli/     Pinned FFTW environment
test/                    Julia and JavaScript regression tests
docs/                    Detailed laboratory guide and references
```

## Numerical workflow (Julia 1.10+)

From the repository root:

```sh
julia --project=environments/pauli -e 'using Pkg; Pkg.instantiate()'
julia --project=environments/pauli test/runtests.jl
julia --project=environments/pauli Main.jl
```

Generate new spatial Pauli data with:

```sh
julia --project=environments/pauli scripts/simulations/pauli_data.jl
```

The generator writes to `data/generated/pauli-data.js`. It is consumed by the textbook without network requests. The Julia solvers remain the primary computational implementation; inherited browser models are retained for interactive demonstrations and regression checks.

Run the complete browser-model, display and link checks with Node.js:

```sh
for f in test/*.js; do node "$f" || exit 1; done
```

## Documentation

- [Laboratory guide and exercises](docs/laboratory-guide.md)
- [Editorial guidelines](docs/editorial-guidelines.md)
- [Physical reference scales](docs/scale-references.md)
- [Spatial Pauli and convergence laboratory](textbook/experiments/stern_gerlach/pauli.html)

Add new chapters to the appropriate numbered topic folder and link from `textbook/index.html`. Keep chapter-specific display code beside its page, shared JS/CSS under `textbook/assets/`, generated results under `data/generated/`, and historical inputs with their metadata under `data/historical/`. Keep numerical methods in `src/`, reproducible entry scripts in `scripts/`, and tests in `test/`.
