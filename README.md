# Ribosome structural analysis in Julia

[![CI](https://github.com/eganeganegan/RibosomeAnalysis.jl/actions/workflows/ci.yml/badge.svg)](https://github.com/eganeganegan/RibosomeAnalysis.jl/actions/workflows/ci.yml)
[![codecov](https://codecov.io/gh/eganeganegan/RibosomeAnalysis.jl/graph/badge.svg)](https://codecov.io/gh/eganeganegan/RibosomeAnalysis.jl)
[![Documentation](https://github.com/eganeganegan/RibosomeAnalysis.jl/actions/workflows/documentation.yml/badge.svg)](https://eganeganegan.github.io/RibosomeAnalysis.jl/stable/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![DOI](https://zenodo.org/badge/1412475607.svg)](https://doi.org/10.5281/zenodo.23345983)


This repository is a Julia package and command-line toolkit for reproducible
analysis of ribosomal structures, antibiotic binding sites, structural
correspondence, geometric interactions, and molecular-dynamics trajectories.
It is intended for bacterial 30S/50S work, but its core geometry is not tied to
one organism or ribosomal state.

The package deliberately keeps distinct concepts separate. A distance cutoff
defines a geometric contact, not a hydrogen bond, favorable interaction,
binding affinity, binding free energy, or antibiotic efficacy. Functional-state
labels come from user metadata; they are not inferred from coordinates.

## Install

Use Julia 1.10 or newer:

```julia
using Pkg
Pkg.add("RibosomeAnalysis")
```

For development from a source checkout:

```bash
git clone --branch develop https://github.com/eganeganegan/RibosomeAnalysis.jl.git
cd RibosomeAnalysis.jl
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. -e 'using Pkg; Pkg.test()'
```

Load the API:

```julia
using RibosomeAnalysis
fixture = joinpath(pkgdir(RibosomeAnalysis), "test", "fixtures", "synthetic.pdb")
structure = load_structure(fixture)
ligand = select_ligand(structure; residue_name="PAR", chain_id="L",
                       residue_number=100)
site = identify_binding_site(structure, ligand; cutoff=5.0)
contacts = atomic_contacts(structure, ligand; cutoff=4.0)
site_sasa = residue_sasa(structure; atom_indices=unique(vcat(site.residue_atom_indices...)))
ligand_exposure = ligand_accessibility(structure, ligand)
```

Use mmCIF for ribosomes when possible. Both author and label chain/residue
identifiers are retained. Explicit ligand identifiers should be taken from the
input file; no residue code is assumed to be universal.

## Command-line workflows

```bash
julia --project=. scripts/analyze_structure.jl \
  --structure structure.cif --output results/structure-run

julia --project=. scripts/analyze_binding_site.jl \
  --structure structure.cif --ligand ACTUAL_CCD_CODE \
  --ligand-chain L --ligand-residue 123 --cutoff 5.0 \
  --probe-radius 1.4 --sphere-points 960 \
  --output results/site-run

julia --project=. scripts/compare_structures.jl \
  --reference state1.cif --target state2.cif \
  --output results/comparison-run

julia --project=. scripts/compare_functional_centers.jl \
  --reference state1.cif --reference-chain AA \
  --target state2.cif --target-chain BA \
  --landmark decoding_center --output results/center-run

julia --project=. scripts/analyze_trajectory.jl \
  --topology system.pdb --trajectory simulation.xtc \
  --selection "all" --output results/trajectory-run

julia --project=. scripts/compare_state_ensembles.jl \
  --input per-frame-metric.csv --metric "minimum ligand distance" \
  --unit angstrom --output results/state-ensemble-run
```

Every workflow creates `metadata.json`, `summary.json`, and `tables/`,
`figures/`, `structures/`, and `logs/` directories. Existing output directories
are not silently overwritten.

## Implemented scope

- PDB and mmCIF parsing through BioStructures.jl, including multiple models,
  hetero atoms, alternate locations, occupancies, B factors, and mmCIF
  author/label identifiers.
- RNA, protein, chain, residue, ligand, and coordinate selections.
- Bacterial, eukaryotic cytosolic and mitochondrial ribosome component
  identification from mmCIF annotations. Rfam-guided mapping to *E. coli*
  rrnB positions and atom and residue selections around functional landmarks.
- Explicit and metadata-assisted antibiotic identification with user CSV maps.
- KD-tree binding sites and atom contacts at arbitrary Angstrom cutoffs.
- Deterministic Shrake–Rupley atom/residue SASA, ligand solvent exposure, and
  two-group interface burial with explicit radii and sampling parameters.
- Explicit-topology hydrogen-bond geometry, explicit-group ionic/aromatic
  geometry, and candidate metal-mediated geometry.
- Sequence-aware residue matching, explicit chain maps, Kabsch fitting, RMSD,
  correspondence-aware contact changes, local geometry descriptors, and
  state-comparison tables.
- In-memory trajectory RMSD/RMSF, contact persistence, distances, PCA,
  per-residue RMSF, group displacement, deterministic clustering, and
  representative-frame selection.
- Optional XTC/TRR/DCD/PDB-trajectory loading and one-frame-at-a-time streaming
  through PythonCall and MDAnalysis, including preserved unit cells.
- Opt-in minimum-image distances and contact persistence for orthorhombic and
  reduced triclinic periodic cells.
- Autocorrelation, effective sample size, deterministic bootstrap and moving
  block-bootstrap intervals, equal-weight independent-replica state summaries,
  and pairwise state differences without frame-level pseudoreplication.
- Residue-level trajectory contact fingerprints with contact fractions and
  minimum-distance summaries.
- Optional CairoMakie PNG/SVG/PDF plots for trajectories, contacts, distances,
  clustering, binding-site comparisons, state metrics, and replica-aware state
  uncertainty and residue SASA, plus PyMOL/ChimeraX selection exports.

See the [stable documentation](https://eganeganegan.github.io/RibosomeAnalysis.jl/stable/),
[development documentation](https://eganeganegan.github.io/RibosomeAnalysis.jl/dev/),
[methodology](docs/src/methodology.md), [validation](docs/src/validation.md), and
[known limitations](docs/src/validation.md#functionality-requiring-further-validation)
before interpreting results.

## Validation

The validation suite includes independently generated MDAnalysis reference
values, a checked-in Biopython Shrake–Rupley SASA reference, and optional
integration checks against [public RCSB PDB entries](validation/README.md).
Public structures are downloaded separately and verified by SHA-256, so core tests
remain offline and lightweight:

```bash
julia --project=. validation/download_public_structures.jl validation/data
julia --project=. validation/validate_public_structures.jl validation/data
```

The full 4V7U workflow exercises a 284,525-atom antibiotic-bound bacterial
ribosome. See [validation/README.md](validation/README.md) for provenance,
independent MDAnalysis reproduction, and expected results.

The scheduled validation workflow also generates deterministic XTC, TRR, and
DCD trajectories, verifies format-specific coordinate tolerances and streaming,
and compares periodic distances independently with GROMACS.

## Repository map

`src/` contains the public API; `scripts/` contains reproducible CLI workflows;
`examples/` contains runnable controlled examples; `test/fixtures/` contains a
synthetic, non-biological structure; `benchmarks/` contains executable
benchmarks; and `docs/` contains scientific and operational documentation.

## Citation and provenance

No biological result or benchmark is bundled as a scientific claim. Analyses
record absolute input paths, SHA-256 checksums, Julia/package versions,
parameters, timestamps, selection definitions, and random seeds. Users remain
responsible for citing primary structures, simulations, BioStructures.jl,
MDAnalysis (if used), and the relevant experimental literature.
