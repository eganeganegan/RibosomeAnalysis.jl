# Usage

## Structure selection

Selections use explicit Julia arguments rather than an undocumented expression
language:

```julia
select_chains(structure, ["A", "B"]; model_id=1)
select_residues(structure; chain_id="A", numbers=1490:1500, names=["A", "G"])
rna_atoms(structure)
protein_atoms(structure)
ligand_atoms(structure)
select_atoms(structure, atom -> atom.element == "MG")
```

Residue identity includes model, chain, residue number, insertion code, and
residue name. Alternate locations remain separate atoms. This prevents silent
chain merging or renumbering.

## Ribosome components and reference positions

Use an annotated mmCIF file to identify the polymers in each model. The
following example uses [4V6F](https://www.rcsb.org/structure/4V6F), available
through the [public validation download](validation.md).

```julia
using RibosomeAnalysis
structure = load_structure("validation/data/4V6F.cif.gz")
components = identify_ribosome_components(structure; model_id=1)
for component in components
    println((component.author_chain_id, component.label_chain_id,
             component.kind, component.subunit, component.evidence))
end

for component in components
    component.kind == :rRNA_16S || continue
    display(map_rrna_positions(component; positions=[530, 1492, 1493]))
end
display(ribosome_landmarks(structure))
```

Each component has atom indices into the original structure. Component
identification also works on annotated eukaryotic and mitochondrial mmCIF
files. For example, the human mitochondrial ribosome in
[3J9M](https://www.rcsb.org/structure/3J9M) has two rRNA chains.

```julia
mito = load_structure("validation/data/3J9M.cif.gz")
for c in identify_ribosome_components(mito)
    c.kind in (:rRNA_12S, :rRNA_mt16S) || continue
    println((c.author_chain_id, c.kind, c.subunit, c.evidence))
end
```

Chain AA is small-subunit 12S. Chain A is large-subunit mitochondrial 16S.
Its deposit says only “16S rRNA”, so the classifier uses the other chains
in the model and reports `:context`. See the [classification rules](methodology.md)
for supported annotations and ambiguous cases.

### Bacterial reference numbering

The rrnB mapper accepts 16S, 23S and 5S reference kinds. Mitochondrial
16S has its own kind and is excluded from bacterial landmark searches.
In 4V6F, the two 16S copies use author chains BA and CA. Both use author number 1492 for
the decoding-center adenine. Their label sequence positions are 1466 and
1465, respectively. Use both chain identifiers when looking up a residue.

The mapper returns one row per requested *E. coli* reference position.
The default selects an alignment by the entire RNA sequence, independent
of the chain name and author numbering. The bundled alignments cover
the rRNA sequences in 4V6F, 4V7U and 7K00. Exact rrnB matches and other
sequences use global sequence alignment. Check `mapping_source` for
`:rfam`, `:sequence` or `:curated`. The `rfam_position` column gives the
1-based model consensus position when available.

```julia
small = only(c for c in components if c.author_chain_id == "BA")
display(map_rrna_positions(small; positions=[184, 185], alignment=:rfam))
```

These positions map to author residues 186E and 186F. Use `alignment=:rfam`
to require a bundled alignment or `alignment=:sequence` to compare the
global sequence result.

For a new species, install [Infernal](https://eddylab.org/infernal/) and
save the uncompressed [bacterial 16S model](https://rfam.org/family/RF00177/cm)
locally. Use RF02541 for bacterial 23S or RF00001 for 5S. The model and
executable are only needed to generate new alignments.

```julia
bacillus = load_structure("validation/data/3J9W.cif.gz")
ssu = only(c for c in identify_ribosome_components(bacillus) if c.kind == :rRNA_16S)
alignment = rfam_alignment(ssu, "RF00177.cm")
display(map_rrna_positions(ssu; positions=[530, 1492, 1493], alignment))
```

For this *B. subtilis* chain, the three positions map to label indices
539, 1502 and 1503. See the [3D comparison](validation.md) for the
agreement and differences across the full chains.

To use a curated pairwise alignment, pass
`alignment=RrnaAlignment(aligned_rrnB, aligned_query)` with uppercase RNA
and hyphens for gaps. Both rows must recover the complete input sequences
when gaps are removed. The mapper uses the supplied column correspondence.

The status describes the result for each position.

| Status | Meaning |
|:--|:--|
| `:match` | Aligned canonical bases agree and coordinates are present. |
| `:substitution` | The aligned bases differ and coordinates are present. |
| `:unknown_base` | The deposited position has coordinates but its canonical base is unknown. |
| `:unobserved` | The deposited sequence includes the position but coordinates are absent. |
| `:gap` | The alignment has no query base at this reference position. |
| `:ambiguous` | Optimal alignments disagree on the assignment. |
| `:insertion` | The reference base lies outside the Rfam consensus columns. |
| `:outside_coverage` | The reference column lies beyond the query's aligned span. |

For an observed residue, check the deposited `residue_name` as well as the
canonical base. For example, 7K00 contains modified 2MA at 23S position
2503. For an unassigned position, the mapper leaves the residue
identifier missing. The [methodology](methodology.md) explains the sequence
and annotation assumptions.

### Comparing two rRNA copies

Compare the two 16S components in 4V6F at the same rrnB positions.

```julia
first_ssu = only(c for c in components if c.author_chain_id == "BA")
second_ssu = only(c for c in components if c.author_chain_id == "CA")
pairs = match_rrna_positions(first_ssu, second_ssu; positions=[1, 184, 185, 1492])
display(pairs[:, [:ecoli_position, :reference_label_seq_id, :target_label_seq_id,
                  :correspondence, :both_observed]])
```

At rrnB position 1492 the label sequence IDs are 1466 and 1465. Both copies
have coordinates and the bases match. Position 1 is unmapped. Inspect
`reference_status` and `target_status` to see why a position was excluded.
These columns describe each copy relative to rrnB. The `correspondence`
column compares the two copies directly. An identical substitution in both
copies therefore counts as a match.

Use `both_observed` to find positions with coordinates on both sides.
Check atom availability and modified residue names before fitting.
To use different mappings for the two copies, supply `reference_alignment`
and `target_alignment` with the same options as `map_rrna_positions`.

### Functional center selections

Select one rRNA copy by author chain. In 4V6F, the 16S chains are BA and
CA, paired with 23S chains AA and DA respectively.

```julia
first_copy = select_functional_center(structure, :decoding_center; chain_id="BA")
second_copy = select_functional_center(structure, :decoding_center; chain_id="CA")
display(first_copy.anchors)
display(first_copy.residues)
println(size(first_copy.residues, 1), " and ", size(second_copy.residues, 1))
xyz = coordinates(structure, first_copy.contacting_atom_indices)
```

The default 5 Å cutoff selects 23 and 27 neighboring residues, respectively.
Use `label_chain_id` and `model_id` to disambiguate repeated author IDs.
The selection requires every anchor to have coordinates. If the chain is
unique, you can omit its ID. The same `alignment` options as
`map_rrna_positions` apply to the chosen copy.

For the 23S chain, use `:peptidyl_transferase_center` or
`:exit_tunnel_macrolide_site`. In [4V7U](https://www.rcsb.org/structure/4V7U),
compare the neighbors of A2058 and A2059 with the erythromycin binding site.

```julia
bound = load_structure("validation/data/4V7U.cif.gz")
site = select_functional_center(bound, :exit_tunnel_macrolide_site;
                                chain_id="BA", cutoff=5.0)
drug = select_ligand(bound; chain_id="BA", residue_name="ERY", residue_number=3136)
contacts = identify_binding_site(bound, drug; cutoff=5.0)
shared = intersect(site.residues.residue_key, contacts.residue_keys)
println([(k.name, k.number) for k in shared])
```

This returns G2057, A2062, A2503, G2505 and C2611. Set
`include_anchors=true` to include A2058 and A2059 in the selection.
`site.atom_indices` contains complete selected residues, while
`site.contacting_atom_indices` contains the individual atoms inside the
cutoff. The search includes waters, ions and ligands in the same model.

### Comparing functional centers

Compare the two decoding centers in the 4V6F structure loaded above.

```julia
comparison = compare_functional_centers(structure, structure, :decoding_center;
    reference_chain="BA", target_chain="CA", cutoff=5.0)
display(comparison.fits[:, [:scope, :status, :fit_atoms, :center_rmsd_angstrom]])
display(comparison.residues[comparison.residues.is_anchor, :])
```

The 5 Å neighborhoods contain 12 and 11 residues of the selected 16S copies,
including the three anchors. Eleven positions contribute 44 shared backbone
atoms. Their RMSD is 0.684 Å after the global fit, 0.663 Å after the local
fit and 0.758 Å after the anchor fit. See [Alignment and RMSD](methodology.md#Alignment-and-RMSD)
for the fit definitions.

Use `reference_model_id`, `target_model_id`, `reference_label_chain_id` and
`target_label_chain_id` to distinguish repeated copies. Pass separate
structures to compare deposits. The membership columns are `false` for
observed positions outside the cutoff and `missing` for positions without
an assigned, observed residue. Inspect the mapping statuses before
interpreting a difference.

Run the worked example after downloading the public structures.

```bash
julia --project=. examples/functional_center_comparison.jl validation/data/4V6F.cif.gz
```

### Comparing functional center contacts

Use the same two 4V6F copies to compare contacts. The 5 Å cutoff selects
the neighborhoods. The 4 Å cutoff defines a contact between two residues.

```julia
network = compare_functional_center_contacts(structure, structure, :decoding_center;
    reference_chain="BA", target_chain="CA", cutoff=5.0, contact_cutoff=4.0)
display(network.counts)
changes = filter(row -> row.change in (:gained, :lost), network.contacts)
display(changes)
pair = first(eachrow(changes))
display(network.residues[[pair.residue_1, pair.residue_2], :])
```

From BA to CA, the contact between rrnB positions 517 and 529 is lost.
Its minimum heavy-atom distance increases from 3.115 Å to 4.372 Å.
The 517 and 532 contact is gained. Its distance decreases from 4.625 Å
to 3.436 Å. These labels describe the direction of comparison only.

The `residues` table gives the original heavy-atom indices, residue types,
model and chain identities, membership and rrnB mapping statuses. To compare
a ligand, protein residue or other neighbor outside the mapped rRNA, supply
a one-to-one `residue_map`. Use pairs of the form
`(residue_key, label_chain_id)` from each center's `residues` table.
For example, given two independently verified ligand rows `a` and `b`, pass
`residue_map=Dict((a.residue_key, a.label_chain_id) => (b.residue_key, b.label_chain_id))`.
The map cannot override a mapped rrnB position.

Review `:unresolved` rows separately. Without an explicit pairing, the same
unmapped neighbor may contribute separate observations in both structures.
See [Contact changes](methodology.md#Contact-changes) for classification rules.

### Functional center command line

Run the following command from the repository root after downloading 4V6F.
The same path can be used twice to compare copies in one file.

```bash
julia --project=. scripts/compare_functional_centers.jl \
  --reference validation/data/4V6F.cif.gz --reference-chain BA \
  --target validation/data/4V6F.cif.gz --target-chain CA \
  --landmark decoding_center --cutoff 5 --contact-cutoff 4 \
  --figure png --fit global --output results/4V6F-decoding
```

Omit `--figure` for tables alone. Install [CairoMakie](installation.md#Optional-plotting)
for `png`, `svg` or `pdf`. The contact map shows only pairs with two rrnB
positions. Each pair appears once below the diagonal. Labels use the
E. coli rrnB base and position. The bars show RMS displacements for
positions in either center. NA indicates an unavailable displacement. Use `--fit global`, `local` or
`anchors` to change the bars. All fits are saved regardless of the figure.

Other landmarks are `peptidyl_transferase_center` and `exit_tunnel_macrolide_site`.
Use `--reference-label-chain`, `--target-label-chain`, `--reference-model`
and `--target-model` to resolve ambiguous copies. Select `--alignment auto`,
`sequence` or `rfam` for both inputs. To change the fitting atoms, pass
a comma-separated list such as `--atom-names "P,C4'"`. Contacts still use
all heavy atoms.

| File in `tables/` | Contents |
|:--|:--|
| `fits.csv` | Fit status, atom counts, RMSDs, rotation and translation for each fit |
| `residues.csv` | rrnB mapping, neighborhood membership and displacements for all positions |
| `atom_pairs.csv` | Original 1-based atom indices paired by rrnB position |
| `contact_residues.csv` | Contact endpoint IDs, residue identifiers and space-separated heavy-atom indices |
| `contacts.csv` | Unordered pairs, classifications, reasons and minimum distances in Å |

Join `residue_1` and `residue_2` in the contacts table to `id` in the
endpoint table. Blank measurements indicate missing values. To supply
`--residue-map pairs.csv`, make one row per verified additional match.
Use the `reference_` and `target_` columns ending in `model_id`, `chain_id`,
`number`, `insertion_code`, `name` and `label_chain_id` from the endpoint table.
Leave absent insertion codes blank. Exclude automatically mapped rRNA rows.

## Ligands and sites

Use explicit selection when possible:

```julia
ligand = select_ligand(structure; residue_name="PAR", chain_id="L",
                       residue_number=100, model_id=1)
sites = Dict(r => identify_binding_site(structure, ligand; cutoff=r)
             for r in (3.0, 4.0, 5.0, 8.0))
```

`PAR` is only an example from the controlled fixture. Read the actual component
identifier from the structure. Metadata-assisted identification returns only
hetero residues in its mapping and never classifies every nonstandard residue
as an antibiotic. Supply mappings as CSV with `residue_name,name,class`.

When the same ligand occurs in several models, specify `model_id` in
`select_ligand` or pass `--model 2` to `scripts/analyze_binding_site.jl`
to analyze model 2. Both contact searches stay within the ligand's model.

By default, `identify_binding_site` and `atomic_contacts` exclude hydrogens
on both sides of each distance calculation. To include explicit hydrogens,
use `include_hydrogen=true` for the site and `heavy_atoms_only=false` for
atomic contacts. The site's `residue_atom_indices` always retain complete
residues, including any hydrogens.

## Solvent accessibility and burial

Calculate absolute atom- or residue-level solvent-accessible surface area
(SASA) with an explicit structural context:

```julia
site_atoms = unique(vcat(site.residue_atom_indices...))
model_atoms = findall(atom -> atom.model_id == ligand.model_id, structure.atoms)
atoms = atomic_sasa(structure; atom_indices=site_atoms,
                    context_indices=model_atoms, probe_radius=1.4,
                    sphere_points=960)
residues = residue_sasa(structure; atom_indices=site_atoms,
                        context_indices=model_atoms)
exposure = ligand_accessibility(structure, ligand)
interface = interface_buried_surface_area(structure, ligand.atom_indices,
                                          site_atoms)
plot_residue_sasa(residues, "site-sasa.svg")
```

Targets must be part of the context that occludes them. A context may contain
only one structural model. Hydrogens are excluded by default, and unknown
elements require an explicit `radii` override. Compare results only when atom
completeness, alternate-location handling, radii, probe radius, and sampling
density are consistent.

The binding-site CLI writes `binding_site_atomic_sasa.csv` and
`binding_site_residue_sasa.csv`, adds ligand exposed/buried SASA to its summary,
and records `--probe-radius` and `--sphere-points` in provenance metadata.
These quantities measure geometric solvent occlusion, not pocket volume,
binding affinity, free energy, or efficacy.

## Alignment

```julia
fit = align_structures(reference, target;
                       chain_map=Dict("author_chain_A" => "author_chain_B"))
```

For a multi-model input, specify the model on that side in both
`match_residues` and `align_structures`. For example, compare two models
of the same structure with
`align_structures(structure, structure; reference_model_id=1, target_model_id=2)`.
The CLI accepts `--reference-model 1 --target-model 2`. Binding-site
comparisons use each ligand's model automatically. Atom indices refer to the
original input. Coverage and unmatched residues refer to the selected models.
A mapped author chain that contains several polymer label chains is ambiguous.
Select a single polymer copy before fitting it.

Residues are globally sequence-aligned inside paired chains; only chemically
compatible matches are retained. Explicit chain maps must be one-to-one and
cannot pair RNA with protein. Without a map, identical chain IDs are paired
only when their polymer types agree. Unrecognized or modified residues match
only when their residue names agree. Protein N/CA/C and RNA P/C4'/C3'/O3' atoms
are fitted by default. Use `atom_names` or explicit residue pairs for a local
binding-site fit. Review unmatched residues and coverage before using the RMSD.

The structure-comparison CLI accepts explicit chain pairs as a comma-separated
`reference:target` map:

```bash
julia --project=. scripts/compare_structures.jl \
  --reference state1.cif --target state2.cif \
  --chain-map A:B,C:D --output results/comparison-run
```

`compare_binding_sites` uses the same sequence-derived polymer correspondence
for its contact-change table. Non-polymers are paired only by complete matching
residue identifiers and are labeled `exact_identifier` rather than `sequence`.

## Trajectory arrays

Coordinates have shape `3 × atoms × frames`. Internal length units are Angstrom
and times are picoseconds:

```julia
trajectory = TrajectoryData(array; times_ps=times, input_unit=:nanometer)
rmsd_values = trajectory_rmsd(trajectory; align_indices=backbone,
                              measure_indices=binding_site)
rmsf_values = trajectory_rmsf(trajectory; align_indices=backbone)
persistence = contact_persistence(trajectory, ligand_indices, site_indices;
                                  cutoff=4.0)
minimum_distances = minimum_distance_series(trajectory, ligand_indices,
                                            site_indices)
ligand_displacement = group_centroid_displacement(
    trajectory, ligand_indices; align_indices=backbone)
per_residue = residue_rmsf(structure, trajectory; align_indices=backbone)
fingerprint = residue_contact_persistence(
    structure, trajectory, ligand_indices;
    partner_indices=site_indices, cutoff=4.0)
```

Nanometers are multiplied by exactly 10. Align before interpreting RMSF unless
whole-body motion is intentionally part of the observable.

`group_centroid_displacement` is measured after fitting the selected alignment
atoms. It is a coordinate observable, not evidence of ligand dissociation or a
binding free-energy estimate. `residue_rmsf` groups atom RMSF values by the
trajectory-to-structure atom-index mapping and reports their root mean square.

When a loaded trajectory supplies unit-cell vectors, periodic observables are
explicitly enabled rather than silently assumed:

```julia
distances = distance_series(trajectory, ligand_atom, site_atom; periodic=true)
persistence = contact_persistence(trajectory, ligand_indices, site_indices;
                                  cutoff=4.0, periodic=true)
```

Both calls fail if `periodic=true` and unit-cell data are unavailable. Cell
columns are lattice vectors in Angstrom. The minimum-image implementation
checks neighboring lattice translations and supports orthorhombic and reduced
triclinic MD cells. It does not reconstruct molecules split across boundaries;
perform topology-aware unwrapping before RMSD/RMSF when required.

For trajectories too large to hold in memory, process independent frame copies
with a callback:

```julia
foreach_trajectory_frame("system.tpr", "trajectory.xtc";
                         selection="nucleic or resname ERY") do frame
    # frame.coordinates is 3 × selected_atoms in Angstrom
    # frame.unit_cell is either a 3 × 3 matrix or nothing
end
```

## Command-line validation

The command-line workflows reject unknown and duplicate options before an
analysis starts. Required options, numeric ligand residue identifiers, and
distance cutoffs are validated with concise error messages. Invalid user input
exits with status code 2 and does not emit an internal Julia stack trace.

## Outputs

`prepare_results` refuses an existing directory unless `overwrite=true` is
explicit. CLI workflows do not expose overwrite, encouraging immutable runs.
Tables are CSV; metadata and summaries are JSON; figures have physical units.

## State comparisons and figures

State labels, organism, subunit, experimental method, resolution, antibiotic,
and translation state are user annotations. They are never inferred from
coordinates:

```julia
states = compare_states([(structure, ligand, state_metadata)]; cutoff=5.0)
plot_state_metric(states, :radius_of_gyration_angstrom, "state-rg.svg")
plot_binding_site_comparison(comparison, "site-comparison.pdf")
plot_distance_distribution(minimum_distances, "distances.png")
plot_cluster_populations(clustering.labels, "clusters.svg")
```

The plotting calls require CairoMakie. Missing state metrics are omitted rather
than imputed.

## Replica-aware state ensembles

Use one row per sampled frame with explicit state and independent-replica
labels. Frames remain available for moving-block uncertainty estimation, but
each replica is reduced to one estimate before states are compared:

```julia
observations = DataFrame(
    state=["A", "A", "B", "B"],
    replica=["r1", "r2", "r1", "r2"],
    value=[2.1, 2.3, 2.8, 2.9],
)
analysis = compare_state_ensembles(observations; iterations=2000, seed=1)
plot_state_ensemble(analysis.states, "state-comparison.svg";
                    ylabel="Minimum ligand distance (Å)")
```

`analysis.replicas` contains within-replica estimates and moving-block
intervals. `analysis.states` gives equally weighted replica summaries.
`analysis.differences` reports target-minus-reference differences. A
state-level interval is intentionally missing when fewer than two independent
replicas are available; additional frames from one trajectory do not replace
independent replication.

Rows must be chronological within each replica when no time column is supplied.
Pass `time=:time_ps` to sort each replica explicitly before moving-block
resampling. The CLI automatically uses `time_ps` when that column is present,
or accepts another name through `--time-column`.

The command-line equivalent consumes a CSV with `state`, `replica`, and
`value` columns by default:

```bash
julia --project=. scripts/compare_state_ensembles.jl \
  --input per-frame-metric.csv --metric "minimum ligand distance" \
  --unit angstrom --output results/state-ensemble-run
```

Column names, confidence level, bootstrap iterations, seed, and block length
are configurable. State labels remain user annotations. Differences in these
geometric metrics do not establish binding affinity or antibiotic efficacy.
