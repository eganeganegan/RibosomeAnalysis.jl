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

## Ribosome identification and reference numbering

The mmCIF reader joins `_struct_asym` with `_entity_poly` and `_entity`.
Each model and author/label chain pair is handled independently. The
classifier uses the polymer type and deposited names for rRNA, transfer
RNA, messenger RNA and ribosomal proteins. The following table lists
recognized rRNAs by subunit. The symbols are the values of `kind`.

| Ribosome | Small subunit | Large subunit |
|:--|:--|:--|
| Bacterial | `:rRNA_16S` | `:rRNA_23S`, `:rRNA_5S` |
| Eukaryotic cytosolic | `:rRNA_18S` | `:rRNA_5_8S`, `:rRNA_5S`, `:rRNA_25S`, `:rRNA_26S` or `:rRNA_28S` |
| Mammalian mitochondrial | `:rRNA_12S` | `:rRNA_mt16S` |
| Yeast mitochondrial | `:rRNA_15S` | `:rRNA_21S` |

An explicit mitochondrial or large-subunit label identifies mitochondrial
16S. For a bare 16S label, the classifier looks for other polymers in the
same model. Mitochondrial rRNAs such as 12S, mitochondrial protein symbols
or 28S/39S ribosomal proteins provide `:context` evidence. If the same
model also contains bacterial 23S or 30S/50S protein annotations, a bare
16S label remains unresolved. With neither signal, the default is bacterial
16S. An isolated mitochondrial 16S chain with a generic name can therefore
be misclassified.

Protein assignments use subunit names and S/L designations, including
40S/60S, mitochondrial symbols such as `uL2m` and `mS22`, and the
RACK1/ASC1 aliases. For a symbol followed by a parenthetical alias, the
leading symbol determines the subunit. The original description is retained.
A translation factor remains an other protein.

Without a specific RNA annotation, the fallback compares distinct,
non-overlapping 12-base words with the three reference sequences. It requires
at least 60 bases, at least four matching words and matches covering at
least 15% of the complete 12-base blocks. The query may be at most 1.3 times
the reference length. A unique candidate receives `:sequence` evidence.
The sequence screen uses bacterial references and is skipped in a
mitochondrial model. These screening thresholds are heuristic. Unannotated
short RNA, tRNA, mRNA and protein chains may remain unresolved. The procedure does not
infer tRNA site occupancy or a translation state.

The reference is [GenBank J01695.2](https://www.ncbi.nlm.nih.gov/nuccore/J01695.2),
the *E. coli* rrnB operon. The bundled FASTA uses the annotated 1-based
intervals 1268–2809 (16S), 3250–6153 (23S) and 6246–6365 (5S), with T
converted to U. Numbering starts at 1 within each mature rRNA. The mapping
uses the canonical polymer sequence and label sequence positions when
available. Otherwise it aligns the observed residues in author-number and
insertion-code order. The latter cannot distinguish unmodeled bases from
sequence deletions. Unknown bases are represented by N.

For the bundled sequences, the mapper uses the curated RNA secondary
structure models [RF00177](https://rfam.org/family/RF00177) for bacterial
16S, [RF02541](https://rfam.org/family/RF02541) for bacterial 23S and
[RF00001](https://rfam.org/family/RF00001) for 5S. Infernal 1.1.5
`cmalign` aligns the complete sequences to each covariance model. The
model scores nucleotide identity and paired positions in the Rfam seed
alignment. The resulting correspondence describes shared model columns.
It does not establish a 3D superposition.

The mapper counts consensus columns in the Stockholm `RF` annotation
from 1, including deletions. It skips insertions (`.`) and local-end
emissions (`~`) when counting model positions. These columns still advance
each sequence's own index wherever a nucleotide is present. An rrnB base
in either type of column receives `:insertion` because the model supplies
no shared position. Query gaps beyond the first or last query base are
reported as `:outside_coverage`. The same rule applies when a user supplies
an alignment produced by `rfam_alignment`.

For an exact rrnB sequence or a sequence without a bundled alignment,
global alignment scores a match +2, mismatch −1 and gap −2 per base.
The mapper follows every optimal predecessor and reports a position only
when all optimal paths agree. A unique alignment can still be biologically
wrong, particularly in divergent regions. Check local conservation and
structure before using a correspondence in a cross-species analysis.

The landmark table uses three [decoding-center](https://pmc.ncbi.nlm.nih.gov/articles/PMC4974054/)
positions (G530, A1492, A1493), three [peptidyl transferase center](https://pmc.ncbi.nlm.nih.gov/articles/PMC19869/)
positions (A2451, U2506, U2585), and two [macrolide-site](https://pmc.ncbi.nlm.nih.gov/articles/PMC538896/)
positions in the exit tunnel (A2058, A2059). These are selected nucleotide
anchors. A complete tunnel path requires additional geometric analysis.

For a functional center, the distance of a residue is the minimum
Euclidean distance between any of its eligible atoms and any eligible
atom of the mapped anchors. The search uses a KD-tree and includes the
cutoff boundary. Both sets use heavy atoms by default. The search is
restricted to the anchor model and includes all nearby chains, including
non-polymers. The anchor residues are excluded by default. The result
retains author residue keys and label chain IDs so that residues sharing
author identifiers remain distinct. A missing or ambiguous anchor stops
the selection to avoid comparing neighborhoods defined by different anchors.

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

### Functional center fits

Each selected rRNA copy maps independently to rrnB. The comparison pairs
observed positions by rrnB number, including substitutions. Each position
contributes the requested atom names present in both copies, by default
P, C4', C3' and O3'. For a repeated atom name the highest occupancy wins,
with the first atom retained on ties. The heavy-atom cutoff defines center
membership independently of the names used for fitting.

| Scope | Atoms used to fit the target to the reference |
|:--|:--|
| `:global` | All paired atoms in the selected rRNA copies |
| `:local` | Paired atoms in residues inside both centers, including anchors |
| `:anchors` | Paired atoms of the mapped landmarks |

Each fit reports RMSD on its own fitting atoms and on the same local atom
set. Per-residue displacements are RMS distances over the paired atoms of
that residue after the indicated transform. No additional residue fit is
applied. Fewer than three atom pairs or a cross-covariance rank below two
leave the transform and distances missing. Review the fit status and atom
counts before comparing results.

Coverage counts positions inside both centers with at least one paired atom,
divided by the larger selected rRNA residue count. Unmapped neighbors on
that copy count toward the denominator. Other polymers, ligands, ions and
waters remain available in the center selections but do not contribute to
the fit. A lower local RMSD can reflect the choice of fitting atoms alone.

### Contact changes

Each neighborhood includes the anchors and all selected residues in the
specified model. For every pair of distinct residues, the contact distance
is the shortest distance between their heavy atoms, including atoms outside
the selection radius. All deposited alternate locations participate.
Sequential and covalently linked residues are eligible. No superposition
is needed for these within-structure distances.

A pair enters the comparison once if both residues belong to the same
neighborhood and meet the contact cutoff in at least one input. The
corresponding distance in the other input is measured even if a residue
has moved outside its neighborhood. Distances exactly at the cutoff count.

| Change | Criterion |
|:--|:--|
| `:conserved` | A residue contact is observed in both structures. The closest atom names may differ. |
| `:gained` | Only the target has a contact and the change can be checked. |
| `:lost` | Only the reference has a contact and the change can be checked. |
| `:unresolved` | A partner or the atoms needed to assess the change are unavailable. |

For gains and losses, at least one contacting atom pair must have both
names present on the corresponding residues in the other structure.
The `reason` field distinguishes missing counterparts, residues with no
heavy atoms and unavailable atom names. This check cannot guarantee atom
completeness or chemical equivalence. Distance differences are target
minus reference in Å. A geometric contact alone does not establish a bond.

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
