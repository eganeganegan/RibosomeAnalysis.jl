# Validation status

Passing unit tests are evidence about implementation behavior, not a claim of
complete scientific validation.

## Unit-tested functionality

- BioStructures parsing of a controlled PDB fixture; preservation of atom,
  residue, chain, model, occupancy, B-factor, element, and hetero fields.
- Exact synthetic KD-tree contact inclusion and monotonic cutoff behavior.
- Kabsch recovery of a known rotation/translation and near-zero fitted RMSD.
- Conservative residue correspondence for missing, duplicated, and
  polymer-incompatible chain mappings and unrecognized residue identities.
- Component identification across models and label chains, including shared
  author IDs, insertion codes, substitutions, gaps and ambiguous alignments.
- Functional center selection with exact cutoff boundaries, duplicated chain
  IDs, multiple models, missing anchors and optional hydrogen inclusion.
- Functional center comparisons under rigid transformations, a known 1 Å
  displacement, missing atoms, cutoff changes and collinear anchors.
- Functional center contacts at the cutoff, reversed comparisons, incomplete
  atom sets and explicit protein and ligand residue maps.
- Centroid, radius of gyration, extent, contact density, and pairwise counts for
  analytic coordinate sets.
- Shrake–Rupley SASA for an isolated sphere and two analytically overlapping
  equal spheres, residue aggregation, ligand burial, and interface burial.
- Explicit-hydrogen 180° D–H–A geometry.
- Nanometer-to-Angstrom conversion (factor 10).
- RMSD invariance to rigid rotation/translation, RMSF non-negativity, contact
  persistence, atom-pair and group-minimum distance series, aligned group
  displacement, residue RMSF, PCA shapes and zero-variance handling, and
  deterministic clustering.
- Correspondence-aware binding-site contact changes, annotated state summaries,
  and static distance, cluster, binding-site, and state-metric figures.
- Residue-level trajectory contact fractions, equal-weight replica summaries,
  deterministic state-level bootstrap intervals, and pairwise state
  differences with explicit single-replica limitations.
- Autocorrelation normalization, effective sample-size bounds, bootstrap and
  moving-block-bootstrap behavior, and replica-level summaries.
- Immutable result-directory behavior and machine-readable exports.

## Cross-validated functionality

Structure parsing is delegated to BioStructures.jl 4.9.0, whose current API is
used directly. Atom counts are checked independently through the BioStructures
API in the public-data validation suite.

Biopython 1.88 independently calculated Shrake–Rupley SASA for every atom in
the 14-atom controlled fixture using the same 1.4 Å probe, 960 sphere points,
and element radii. Per-atom values and the 548.7260452198121 Å² total agree with
the Julia implementation to floating-point precision. The checked-in reference
records the fixture SHA-256, Biopython/NumPy versions, and calculation settings.

MDAnalysis 2.10.0 independently reproduced RMSD, aligned RMSF, and distance
values for a deterministic analytic trajectory. The maximum observed difference
from the Julia implementation was below `5e-8` Å. The checked-in reference also
uses MDAnalysis to analyze the official PDB-format RCSB 1J7T entry. At a 5 Å
cutoff, MDAnalysis and this package both report:

- 356 paromomycin–environment atom-pair contacts;
- 88 contacting non-ligand atoms;
- 18 contacting residues; and
- a minimum distance of approximately 2.51381 Å.

Deterministic five-frame trajectories are written as XTC, TRR, and DCD with
MDAnalysis 2.10.0, then read through the optional PythonCall integration. The
suite checks coordinate precision at format-appropriate tolerances, picosecond
times, atom-selection ordering, frame slicing, callback streaming, unit-cell
preservation, empty selections, invalid slices, and topology/trajectory atom
count mismatches. Periodic atom-pair distances are calculated independently by
GROMACS and agree within 0.012 Å, a tolerance chosen to include XTC's lossy
coordinate precision.

An end-to-end run on the compressed mmCIF RCSB 4V7U entry loaded 284,525 atoms
in 104 author chains, selected ERY at author chain BA/residue 3136, and produced
the standard metadata, summary, contact table, and visualization selections.
At 5 Å it reported 283 atom-pair contacts, 96 contacting atoms, and 12 contacting
residues. The input SHA-256 checksums and exact acquisition URLs are recorded in
`validation/public_structures.toml`; the data are downloaded separately rather
than bundled.

### Ribosome identification and numbering

The public-data suite checks the deposited polymer identities in 4V7U,
[4V6F](https://www.rcsb.org/structure/4V6F) and
[7K00](https://www.rcsb.org/structure/7K00). In 4V7U it identifies six rRNA
chains and 98 ribosomal protein chains. In 4V6F it identifies six rRNA
chains, 100 ribosomal protein chains, six tRNAs and two mRNAs. For both
*T. thermophilus* copies, the eight landmarks agree with the deposited
author numbering. For example, 23S A2451 maps to label positions 2461 and
2464 in the two copies. In 7K00 the mapper distinguishes an unobserved
16S residue, an unknown canonical base at 23S position 1915 and modified
2MA at position 2503.

The Rfam alignment check reproduces the bundled mappings with Infernal
1.1.5 for all 15 rRNA chains across the three deposits. The table compares
the default mapping with global sequence alignment for 4V6F. The final
column counts positions that were ambiguous under sequence alignment and
now have a query sequence position.

| Chain | RNA | Assigned by Rfam | Ambiguous by sequence | Newly assigned |
|:--|:--|--:|--:|--:|
| BA | 16S | 1493 / 1542 | 291 | 260 |
| CA | 16S | 1492 / 1542 | 296 | 264 |
| AA | 23S | 2831 / 2904 | 603 | 569 |
| DA | 23S | 2834 / 2904 | 594 | 567 |
| AB | 5S | 116 / 120 | 33 | 32 |
| DB | 5S | 116 / 120 | 33 | 32 |

The [RNA 3D Hub correspondence service](https://www.bgsu.edu/research/rna/APIs.html)
provides a second Rfam-based comparison using observed 7K00 and 4V6F
residues. The check resolves author IDs, names and insertion codes to label
positions before comparison. All 8,554 shared consensus assignments agree.
For each 23S copy, the service also assigns positions 1205, 2794 and 2797.
The full-sequence model puts those rrnB bases in insertion columns and the
mapper leaves them unassigned. Both methods use Rfam, so agreement measures
reproducibility across inputs and does not independently validate 3D equivalence.

### Functional center selections

For both copies in [4V7U](https://www.rcsb.org/structure/4V7U) and
[4V6F](https://www.rcsb.org/structure/4V6F), the validation suite
independently selects the deposited anchors by author number and label
chain. It computes distances from every heavy atom to every anchor atom
directly. All 12 selections agree on the anchor atoms, neighboring
residues, complete residue atom sets, contacting atoms and per-residue
minimum distances. The two copies have disjoint selections for each center.

Counts below give neighboring residues / contacting atoms at 5 Å, with
the anchor residues excluded. The chain pairs are author IDs for 16S / 23S.

| Deposit | Chains | Decoding center | Peptidyl transferase center | Macrolide site |
|:--|:--|--:|--:|--:|
| 4V7U | AA / BA | 14 / 99 | 21 / 140 | 18 / 99 |
| 4V7U | CA / DA | 11 / 103 | 20 / 145 | 21 / 83 |
| 4V6F | BA / AA | 23 / 155 | 27 / 151 | 17 / 82 |
| 4V6F | CA / DA | 27 / 169 | 33 / 167 | 20 / 82 |

For the 4V6F decoding centers BA and CA, the public suite also enumerates
all unordered residue pairs directly and checks the contact search and
minimum distances. At a 5 Å neighborhood radius and 4 Å contact cutoff,
19 contacts are conserved, two gained and two lost. Another 98 observations
are unresolved without additional residue correspondence.

In 4V7U, erythromycin (BA 3136, label WJ) lies 2.525 Å from the nearest
macrolide-site anchor in chain BA. Both A2058 and A2059 lie within 5 Å
of the drug. Five additional 23S residues satisfy both distance criteria
for the drug and the anchors (G2057, A2062, A2503, G2505 and C2611).
The DA selection contains no erythromycin.

In 4V6F, each decoding center includes mRNA positions 49–51 and tRNA
positions 34–37. These belong to chains B1 and BB for 16S chain BA, and
chains C1 and CB for 16S chain CA.

### Eukaryotic and mitochondrial component identification

The public suite checks the author and label chain IDs, rRNA types and
subunits for every RNA chain in four deposits. It also checks the number
of ribosomal protein chains assigned to each subunit and the identities
of the remaining protein chains. Counts include all observed copies.

| Deposit | rRNAs (small / large) | Small proteins | Large proteins | tRNAs | Other proteins |
|:--|:--|--:|--:|--:|--:|
| [4V6X](https://www.rcsb.org/structure/4V6X), human 80S | 18S / 28S, 5.8S, 5S | 33 | 49 | 1 | 2 |
| [4V88](https://www.rcsb.org/structure/4V88), yeast 80S, two copies | 18S / 25S, 5.8S, 5S per copy | 66 | 86 | 0 | 2 |
| [3J9M](https://www.rcsb.org/structure/3J9M), human mitochondria | 12S / 16S | 30 | 50 | 2 | 1 |
| [5MRC](https://www.rcsb.org/structure/5MRC), yeast mitochondria | 15S / 21S | 34 | 39 | 1 | 2 |

In 3J9M, the 16S chain A receives `:rRNA_mt16S` with `:context` evidence.
The checks confirm that bacterial landmark searches return no rows for
these four structures. The comparison uses deposited polymer annotations
and does not test identification from coordinates alone.

### Independent 3D comparison in a third species

The [Bacillus subtilis 3J9W deposit](https://www.rcsb.org/structure/3J9W)
is outside the bundled alignments. We ran `rfam_alignment` with the local
models on all three canonical RNA sequences. Independently,
[US-align](https://github.com/pylelab/USalign) superposed each 7K00 chain
on its 3J9W counterpart using one C3′ coordinate per modeled residue.
The input traces use consecutive indices and a single artificial base
identity. US-align receives no sequence or Rfam correspondence. The script
restores the deposited label indices after alignment and verifies the
7K00 reference offsets against rrnB.

| RNA | 3J9W author / label chain | US-align pairs | C3′ RMSD (Å) | Rfam agreement on shared positions |
|:--|:--|--:|--:|--:|
| 16S | AA / A | 1508 | 1.94 | 1432 / 1485 |
| 23S | BA / GA | 2716 | 1.71 | 2595 / 2689 |
| 5S | BB / HA | 112 | 1.37 | 112 / 112 |

Shared positions have an assignment from both methods. On the smaller
set of 3,516 positions assigned by all three methods, Rfam agrees with
US-align at 3,456 positions and global sequence alignment at 3,329.
The two alignments agree on all eight functional landmarks. For example,
16S A1492 maps to label position 1502 and 23S A2058 maps to 2087.

The 147 differences include a run at 23S positions 1445–1480. Near a
16S insertion, rrnB positions 184 and 185 map to 190 and 191 by Rfam
and 183 and 184 by US-align. A single rigid fit can favor a different
register in a flexible or divergent region. The comparison measures
agreement with a coordinate-based alignment. Local inspection is needed
to establish equivalence at disputed sites. The
[validation script](https://github.com/eganeganegan/RibosomeAnalysis.jl/blob/main/validation/validate_rrna_3d.jl)
prints each disagreement with both label positions.

## Functionality requiring further validation

- A curated, versioned chemical-component database broader than the initial
  candidate mapping.
- Hydrogen-bond assignments against a protonation/topology-aware reference.
- Ionic/aromatic/metal candidates against quantum-chemical or curated
  interaction annotations.
- Topology-aware molecular unwrapping and reconstruction before RMSD/RMSF.
- Production-scale XTC/TRR/DCD validation on a public ribosome trajectory;
  current production-format tests are deterministic small systems designed to
  isolate I/O, unit, slicing, streaming, unit-cell, and PBC conventions.
- Biological chain assignment and sequence correspondence across divergent
  species, paralogous chains, and chemically equivalent modified residues with
  different component identifiers.
- Functional-state assignment from coordinates; state metadata remains
  explicitly user supplied.
- Production-scale SASA validation across experimentally determined ribosome
  structures, alternate-location policies, missing atoms, protonation states,
  and force-field-specific radius classifiers. Pocket volume and solvent
  occupancy are not implemented.
- Time-lagged dimensionality reduction (not implemented).
- Interactive molecular rendering (exports are provided instead).
- Independent reproduction of publication figures from a real public ribosome
  dataset. Real-structure tables and selections are covered by the public-data
  suite; figure comparison remains qualitative.

## Experimental or exploratory methods

Cartesian PCA, deterministic Lloyd clustering, aromatic ring orientation, and
metal-mediated geometry are exploratory. They require domain-specific feature
selection, convergence checks, sensitivity analysis, and external validation.

## Interpretation boundaries

A geometric contact indicates proximity. A hydrogen-bond geometry indicates
compatibility with user-supplied topology. Interaction persistence indicates
cutoff occupancy over sampled frames. Structural stability describes limited
coordinate observables. None alone establishes affinity, binding free energy,
causality, clinical efficacy, or resistance mechanism.
