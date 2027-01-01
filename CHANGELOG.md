# Changelog

## Unreleased (0.6.0)

### Added

- Compare two rRNA copies by *E. coli* rrnB position with
  `match_rrna_positions`. The result reports base agreement, mapping
  status and coordinate availability for each position.
- Compare rRNA functional centers after global, local and anchor fits with
  `compare_functional_centers`. Report coverage, common atom counts,
  center RMSD and per-residue displacements.
- Compare residue contacts in functional centers with
  `compare_functional_center_contacts`. Report conserved, gained, lost
  and unresolved contacts with both minimum distances.
- Compare functional centers from the command line, export fit, residue,
  atom and contact tables, and plot mapped contacts beside displacements.

### Fixed

- Restrict comparisons to one model per input. For multi-model structures,
  specify the model IDs when matching or fitting. Binding-site comparisons
  use the selected ligand models.
- Return a dense 3 × N coordinate matrix for all selections, including
  single atoms, to avoid compiling a new matrix type for each atom count.

## 0.5.0 - 2026-12-29

### Added

- Identify bacterial, eukaryotic cytosolic and mitochondrial ribosome
  components from mmCIF annotations.
- Map bacterial rRNA positions to *E. coli* rrnB numbering and select residues
  around the decoding center, peptidyl transferase center and macrolide
  binding site in a specific rRNA copy.
- Select a coordinate model with `--model` in the binding-site CLI.

### Fixed

- Load all coordinate models from PDB and mmCIF files. Binding sites and
  atomic contacts now stay within the selected ligand's model.
- Exclude hydrogens on both sides of binding-site distance calculations
  by default. Previous versions could report shorter distances or extra
  residues for ligands with explicit hydrogens.

## 0.4.0 - 2026-10-23

- Add deterministic Shrake–Rupley solvent-accessible surface area (SASA) for
  atoms and residues with explicit radii, probe radius, sampling density, and
  hydrogen handling.
- Add ligand solvent exposure, buried SASA fractions, and two-group interface
  burial with explicit geometric interpretation boundaries.
- Add binding-site CLI SASA tables, provenance parameters, summary values, and
  an optional residue-SASA figure.
- Cross-validate per-atom and total SASA against Biopython 1.88 on the
  controlled fixture to floating-point precision.
- Add analytic single-sphere and overlapping-sphere tests, controlled examples,
  documentation, and performance smoke benchmarks.

This release adds APIs and output tables without intentionally breaking the
v0.3.0 API. SASA and burial are geometric solvent-exposure measures; they are
not pocket volumes, binding affinities, free energies, or efficacy estimates.

## 0.3.0 - 2026-10-17

- Add residue-level trajectory contact fingerprints with per-residue contact
  fractions and minimum-distance summaries.
- Add replica-aware state-ensemble summaries that preserve within-trajectory
  correlation and weight independent replicas equally.
- Add deterministic pairwise target-minus-reference state differences with
  bootstrap intervals when both states have at least two replicas.
- Add a state-ensemble comparison CLI, controlled example, machine-readable
  tables, provenance, and CairoMakie uncertainty figures.
- Validate bootstrap options and non-finite inputs more strictly.

This release adds APIs and output tables without removing the v0.2.0 API. It
does not infer functional states or estimate antibiotic affinity or efficacy.

## 0.2.0 - 2026-10-13

- Reject unknown, duplicated, missing, and malformed command-line options with
  concise user-facing errors and exit status 2.
- Exercise complete structure, binding-site, and comparison CLI workflows in
  the offline test suite.
- Expand regression coverage for optional extensions, unit-cell input forms,
  modified RNA classification, metal-mediated candidates, and reproducible
  output metadata.
- Make residue correspondence chemically conservative by validating explicit
  chain maps, separating RNA from protein identities, and requiring exact names
  for unrecognized residues.
- Compare binding-site contacts through sequence-derived polymer
  correspondence, with separately labeled exact-identifier matching for ions,
  solvent, and other non-polymers.
- Add per-residue RMSF, inter-group minimum-distance series, aligned group
  centroid displacement, stricter trajectory validation, and zero-variance PCA
  handling.
- Add distance-distribution, cluster-population, binding-site-comparison, and
  state-metric figures through the optional CairoMakie extension.
- Expand state-comparison tables, add explicit CLI chain maps, and include a
  controlled functional-state comparison example.

## 0.1.0 - 2026-10-09

- Initial Julia package and command-line workflows for ribosome structure,
  binding-site, interaction, structural-comparison, and trajectory analysis.
- Offline unit, integration, regression, precision, and error-handling tests.
- Independent MDAnalysis RMSD, RMSF, distance, and real-structure contact
  references.
- Per-frame orthorhombic and triclinic unit-cell preservation, minimum-image
  distances, and periodic contact persistence.
- Callback-based one-frame-at-a-time XTC/TRR/DCD processing, cross-validated
  against MDAnalysis 2.10.0 and GROMACS.
- Checksum-pinned public-data validation using RCSB PDB entries 1J7T and 4V7U.
- Reproducible JSON/CSV outputs, scientific plots, and PyMOL/ChimeraX exports.
