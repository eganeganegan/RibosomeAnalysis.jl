using RibosomeAnalysis

# Pass the path to the checksum-verified 4V6F mmCIF file.
path =
    isempty(ARGS) ? joinpath(@__DIR__, "..", "validation", "data", "4V6F.cif.gz") :
    only(ARGS)
structure = load_structure(path)
comparison = compare_functional_centers(
    structure,
    structure,
    :decoding_center;
    reference_chain = "BA",
    target_chain = "CA",
    cutoff = 5.0,
)
display(comparison.fits[:, [:scope, :status, :fit_atoms, :center_rmsd_angstrom]])
println("Center residue coverage = ", comparison.correspondence_coverage)

rows = comparison.residues
nearby =
    coalesce.(rows.reference_in_center, false) .| coalesce.(rows.target_in_center, false)
display(
    rows[
        nearby,
        [
            :ecoli_position,
            :reference_in_center,
            :target_in_center,
            :matched_atoms,
            :global_displacement_angstrom,
            :local_displacement_angstrom,
            :anchors_displacement_angstrom,
        ],
    ],
)

network = compare_functional_center_contacts(
    structure,
    structure,
    :decoding_center;
    reference_chain = "BA",
    target_chain = "CA",
    cutoff = 5.0,
    contact_cutoff = 4.0,
)
println(network.counts)
changes = filter(row -> row.change in (:gained, :lost), network.contacts)
display(
    changes[
        :,
        [
            :ecoli_position_1,
            :ecoli_position_2,
            :change,
            :reference_distance_angstrom,
            :target_distance_angstrom,
        ],
    ],
)
