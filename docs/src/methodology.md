# Scientific methodology

## Distances and contacts

For ligand atoms `L`, cutoff `r`, and residue `i`, the binding site is

`B(L,r) = { i : min(distance(atom in i, atom in L)) <= r }`.

The minimum uses heavy atoms by default. The software supports 3, 4, 5, and 8 Å
as useful reporting thresholds, but none is a universal chemical definition.
Contact persistence is the fraction of sampled frames satisfying the chosen
cutoff. It is not a probability of binding.

## Interaction geometry

Atomic contacts need coordinates only. Hydrogen bonds require explicit hydrogen
coordinates and an explicit covalent bond list, then apply donor–acceptor
distance and D–H–A angle thresholds. Protonation, tautomer state, water
competition, and interaction energy remain unresolved. Ionic and aromatic
analysis accepts explicit chemical groups rather than guessing them from atom
names. Metal-mediated results are candidate geometries, not coordination bonds.

## Alignment and RMSD

Needleman–Wunsch sequence alignment establishes candidate residue
correspondence within one-to-one, polymer-compatible chain pairs. Known
residues use their one-letter identity; unrecognized or modified residues match
only when their residue names agree. Matching backbone atom names are fitted
with a proper-rotation Kabsch solution. The reported RMSD is

`sqrt(sum(||R x_i + t - y_i||^2) / N)`.

Coverage and unmatched residues accompany each fit. Equal residue numbers are
never the sole basis for correspondence. Identical chain IDs are an automatic
convenience, not evidence of homology. Cross-species homology and modified
residue equivalence need external biological validation.

## Geometry and solvent accessibility

Centroid, radius of gyration, axis-aligned extent, pairwise-distance summaries,
and local contact density describe selected coordinates. These are not an
experimentally validated pocket volume, affinity, or free energy.

Solvent-accessible surface area (SASA) uses deterministic Shrake–Rupley point
sampling on each probe-inflated atomic sphere. The default water-like probe
radius is 1.4 Å and the default resolution is 960 golden-spiral points per
atom. Element-based van der Waals radii follow the Bondi/Mantina values used by
Biopython's Shrake–Rupley implementation. Unknown elements are rejected unless
the caller supplies a radius. Absolute residue SASA is the sum of its atomic
areas. Ligand burial compares isolated-ligand SASA with ligand SASA in the
selected structural context.

SASA depends on atom completeness, alternate-location/model selection,
hydrogen convention, atomic radii, probe radius, and sampling density. It is a
geometric solvent-exposure measure, not a pocket volume, binding affinity,
free-energy estimate, or experimental solvent-occupancy measurement.

## Dynamics and statistics

RMSD frames are aligned before measurement. RMSF uses the aligned ensemble
mean. PCA is singular-value decomposition of mean-centered Cartesian features;
components are mathematical variance directions and receive no automatic
physical interpretation.

Per-residue RMSF is the root mean square of the aligned atom-level RMSF values
mapped to each residue. Group centroid displacement is evaluated after the
requested alignment and minimum group distance is the minimum atom-pair
distance in each frame. These observables depend on the atom selection and
alignment reference; none alone identifies ligand dissociation or affinity.

Periodic distances convert a Cartesian displacement to lattice coordinates and
search the 27 translations surrounding the nearest lattice-coordinate image.
This matches minimum-image distances for orthorhombic and reduced triclinic MD
cells. Periodic contact persistence applies that distance independently to each
atom pair and frame. Periodic handling is never enabled implicitly. Molecular
unwrapping is topology dependent and remains the caller's responsibility before
alignment-based observables.

Ordinary bootstrap intervals assume independent observations. Moving-block
bootstrap intervals retain within-block time correlation. Effective sample size
uses the positive initial autocorrelation sequence. Replica comparisons first
reduce each independent replica to a summary, preventing frames from being
misrepresented as independent simulations.

State-comparison tables preserve caller-supplied biological metadata alongside
geometric descriptors. The package does not infer organism, translation state,
or functional state from coordinate differences.

## Physical units

All stored structure and trajectory distances are Angstrom. MDAnalysis reports
positions in Angstrom under its standard conversion behavior. Array input
declared as nanometers is multiplied by 10. Times are picoseconds. Every figure
labels units explicitly. Stored unit-cell vectors receive the same length-unit
conversion as coordinates.
