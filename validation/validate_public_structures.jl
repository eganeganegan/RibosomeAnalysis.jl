using BioStructures
using RibosomeAnalysis
using SHA
using TOML
using Test

function file_sha256(path)
    bytes2hex(open(SHA.sha256, path))
end

function verified_path(data_directory, manifest, key)
    record = manifest["structures"][key]
    path = joinpath(data_directory, record["filename"])
    isfile(path) ||
        error("missing validation input $path; run download_public_structures.jl first")
    file_sha256(path) == record["sha256"] || error("checksum mismatch for $path")
    path
end

function brute_force_contact_count(structure, ligand; cutoff = 5.0)
    ligand_set = Set(ligand.atom_indices)
    count = 0
    minimum_distance = Inf
    for (index, atom) in enumerate(structure.atoms)
        index in ligand_set && continue
        uppercase(atom.element) == "H" && continue
        for ligand_index in ligand.atom_indices
            ligand_atom = structure.atoms[ligand_index]
            uppercase(ligand_atom.element) == "H" && continue
            distance = sqrt(sum(abs2, atom.position - ligand_atom.position))
            minimum_distance = min(minimum_distance, distance)
            count += distance <= cutoff
        end
    end
    count, minimum_distance
end

function check_functional_center(structure, landmark, chain, label, positions, expected)
    center = select_functional_center(structure, landmark; chain_id = chain, cutoff = 5.0)
    @test center.anchors.ecoli_position == collect(positions)
    @test center.anchors.author_residue_number == collect(positions)
    @test all(==(label), center.anchors.label_chain_id)
    # Use deposited author numbers and label chains directly, without the
    # sequence mapper or the KD-tree, to check all atom and residue selections.
    atoms = structure.atoms
    anchors = findall(atoms) do a
        a.model_id == 1 &&
            a.author_chain_id == chain &&
            a.label_chain_id == label &&
            a.residue_number in positions &&
            a.insertion_code == ' ' &&
            a.element != "H"
    end
    @test center.anchor_atom_indices == anchors
    distances = Dict{Int,Float64}()
    for (i, atom) in enumerate(atoms)
        (atom.model_id != 1 || atom.element == "H" || i in anchors) && continue
        nearest = Inf
        for j in anchors
            nearest = min(nearest, sum(abs2, atom.position - atoms[j].position))
        end
        nearest <= 25.0 && (distances[i] = sqrt(nearest))
    end
    @test center.contacting_atom_indices == sort!(collect(keys(distances)))
    @test (size(center.residues, 1), length(center.contacting_atom_indices)) == expected
    identity_of(a) = (RibosomeAnalysis.residue_key(a), a.label_chain_id)
    selected = Set(identity_of(atoms[i]) for i in keys(distances))
    @test Set(zip(center.residues.residue_key, center.residues.label_chain_id)) == selected
    @test center.atom_indices == findall(a -> identity_of(a) in selected, atoms)
    for row in eachrow(center.residues)
        @test all(
            i -> identity_of(atoms[i]) == (row.residue_key, row.label_chain_id),
            row.atom_indices,
        )
        @test row.contacting_atom_indices ==
              filter(i -> haskey(distances, i), row.atom_indices)
        @test row.minimum_distance_angstrom ≈
              minimum(distances[i] for i in row.contacting_atom_indices) atol = 1e-12
    end
    center
end

function validate_centers(structure, copies)
    sites = NTuple{3,FunctionalCenter}[]
    for (small, small_label, large, large_label, counts) in copies
        decoding = check_functional_center(
            structure,
            :decoding_center,
            small,
            small_label,
            (530, 1492, 1493),
            counts[1],
        )
        ptc = check_functional_center(
            structure,
            :peptidyl_transferase_center,
            large,
            large_label,
            (2451, 2506, 2585),
            counts[2],
        )
        macrolide = check_functional_center(
            structure,
            :exit_tunnel_macrolide_site,
            large,
            large_label,
            (2058, 2059),
            counts[3],
        )
        push!(sites, (decoding, ptc, macrolide))
    end
    for (first_copy, second_copy) in zip(sites...)
        @test isempty(intersect(first_copy.atom_indices, second_copy.atom_indices))
    end
    sites
end

function validate_eukaryotic_components(directory, manifest)
    # Expected author/label chain pairs from the RCSB polymer entity lists.
    for (id, small, large, rnas, other) in (
        (
            "4V6X",
            33,
            49,
            (
                ("B2", "JA", :rRNA_18S, :small),
                ("A5", "IC", :rRNA_28S, :large),
                ("A7", "JC", :rRNA_5S, :large),
                ("A8", "KC", :rRNA_5_8S, :large),
                ("BC", "KA", :tRNA, :unassigned),
            ),
            ["Ah", "Az"],
        ),
        (
            "4V88",
            66,
            86,
            (
                ("A2", "A", :rRNA_18S, :small),
                ("A6", "BC", :rRNA_18S, :small),
                ("A1", "JA", :rRNA_25S, :large),
                ("A5", "KD", :rRNA_25S, :large),
                ("A3", "KA", :rRNA_5S, :large),
                ("A7", "LD", :rRNA_5S, :large),
                ("A4", "LA", :rRNA_5_8S, :large),
                ("A8", "MD", :rRNA_5_8S, :large),
            ),
            ["Ah", "Ch"],
        ),
        (
            "3J9M",
            30,
            50,
            (
                ("AA", "CB", :rRNA_12S, :small),
                ("A", "A", :rRNA_mt16S, :large),
                ("B", "B", :tRNA, :unassigned),
                ("u", "BB", :tRNA, :unassigned),
            ),
            ["t"],
        ),
        (
            "5MRC",
            34,
            39,
            (
                ("aa", "WB", :rRNA_15S, :small),
                ("A", "A", :rRNA_21S, :large),
                ("bb", "XB", :tRNA, :unassigned),
            ),
            ["cc", "dd"],
        ),
    )
        @testset "RCSB $id component identification" begin
            structure = load_structure(verified_path(directory, manifest, id * "_cif"))
            components = identify_ribosome_components(structure)
            proteins = filter(c -> c.kind == :ribosomal_protein, components)
            @test count(c -> c.subunit == :small, proteins) == small
            @test count(c -> c.subunit == :large, proteins) == large
            @test length(components) == small + large + length(rnas) + length(other)
            @test sort([
                c.author_chain_id for c in components if c.kind == :other_protein
            ]) == other
            for (author, label, kind, subunit) in rnas
                component = only(c for c in components if c.author_chain_id == author)
                @test component.label_chain_id == label
                @test component.kind == kind
                @test component.subunit == subunit
                @test component.evidence == (kind == :rRNA_mt16S ? :context : :annotation)
                @test component.sequence_source == :mmcif
                if kind == :rRNA_mt16S
                    @test_throws ArgumentError map_rrna_positions(component)
                end
            end
            @test isempty(ribosome_landmarks(structure).landmark)
        end
    end
end

function validate_rrna_correspondence(components)
    first_copy = only(c for c in components if c.author_chain_id == "BA")
    second_copy = only(c for c in components if c.author_chain_id == "CA")
    rows = match_rrna_positions(first_copy, second_copy; positions = [1, 184, 185, 1492])
    @test rows.correspondence[1] == :unmapped
    @test rows.reference_status[1] == :outside_coverage
    @test rows.reference_insertion_code[2:3] == ['E', 'F']
    @test rows.target_insertion_code[2:3] == ['E', 'F']
    @test rows.reference_label_seq_id[4] == 1466
    @test rows.target_label_seq_id[4] == 1465
    @test rows.reference_author_residue_number[4] ==
          rows.target_author_residue_number[4] ==
          1492
    @test rows.correspondence[4] == :match
    @test rows.both_observed[4]
end

function validate_center_contacts(structure)
    result = compare_functional_center_contacts(
        structure,
        structure,
        :decoding_center;
        reference_chain = "BA",
        target_chain = "CA",
    )
    @test result.counts == (conserved = 19, gained = 2, lost = 2, unresolved = 98)
    rows = result.contacts
    changed = filter(r -> r.change in (:lost, :gained), rows)
    @test collect(
        zip(changed.ecoli_position_1, changed.ecoli_position_2, changed.change),
    ) == [(517, 529, :lost), (517, 532, :gained), (518, 1492, :lost), (519, 1492, :gained)]

    # Enumerate all pairs directly, independently of the contact search tree.
    residues = result.residues
    expected = Set{Tuple{Int,Int}}()
    for (groups, selected, distances) in (
        (
            residues.reference_atoms,
            residues.reference_in_center,
            rows.reference_distance_angstrom,
        ),
        (residues.target_atoms, residues.target_in_center, rows.target_distance_angstrom),
    )
        function distance(i, j)
            minimum(
                (
                    sqrt(
                        sum(
                            abs2,
                            structure.atoms[p].position - structure.atoms[q].position,
                        ),
                    ) for p in groups[i], q in groups[j]
                );
                init = Inf,
            )
        end
        for i in eachindex(groups), j = i+1:length(groups)
            selected[i] === true &&
                selected[j] === true &&
                distance(i, j) <= 4.0 &&
                push!(expected, (i, j))
        end
        for (i, j, d) in zip(rows.residue_1, rows.residue_2, distances)
            actual = distance(i, j)
            @test isfinite(actual) ? d ≈ actual : ismissing(d)
        end
    end
    @test collect(zip(rows.residue_1, rows.residue_2)) == sort!(collect(expected))
end

function main(arguments = ARGS)
    data_directory =
        isempty(arguments) ? joinpath(@__DIR__, "data") : abspath(first(arguments))
    manifest = TOML.parsefile(joinpath(@__DIR__, "public_structures.toml"))
    one_j7t_path = verified_path(data_directory, manifest, "1J7T_cif")
    four_v7u_path = verified_path(data_directory, manifest, "4V7U_cif")

    @testset "RCSB 1J7T" begin
        structure = load_structure(one_j7t_path; identifier = "1J7T")
        raw = BioStructures.read(
            one_j7t_path,
            BioStructures.MMCIFFormat;
            remove_disorder = false,
            read_std_atoms = true,
            read_het_atoms = true,
            gzip = true,
        )
        @test length(BioStructures.collectatoms(raw; expand_disordered = true)) == 1036
        @test length(structure.atoms) == 1036
        ligand = select_ligand(
            structure;
            residue_name = "PAR",
            chain_id = "A",
            residue_number = 45,
        )
        site = identify_binding_site(structure, ligand; cutoff = 5.0)
        contacts = atomic_contacts(structure, ligand; cutoff = 5.0)
        brute_count, brute_minimum = brute_force_contact_count(structure, ligand)
        @test length(ligand.atom_indices) == 42
        @test length(contacts) == brute_count == 356
        @test length(site.contacting_atom_indices) == 88
        @test length(site.residue_keys) == 18
        @test minimum(contact.distance_angstrom for contact in contacts) ≈ brute_minimum atol =
            1e-12
        @test brute_minimum ≈ 2.513807072947321 atol = 1e-9
    end

    @testset "RCSB 4V7U" begin
        structure = load_structure(four_v7u_path; identifier = "4V7U")
        summary = structure_summary(structure)
        @test summary["atoms"] == 284525
        @test summary["residues"] == 22506
        @test summary["chains"] == 104
        components = identify_ribosome_components(structure)
        @test count(c -> c.kind == :ribosomal_protein, components) == 98
        @test count(c -> c.kind == :rRNA_16S, components) == 2
        @test count(c -> c.kind == :rRNA_23S, components) == 2
        @test count(c -> c.kind == :rRNA_5S, components) == 2
        @test all(c -> c.evidence == :annotation, components)
        @test all(
            c -> all(i -> structure.atoms[i].residue_name != "ERY", c.atom_indices),
            components,
        )
        ligand = select_ligand(
            structure;
            residue_name = "ERY",
            chain_id = "BA",
            residue_number = 3136,
        )
        site = identify_binding_site(structure, ligand; cutoff = 5.0)
        contacts = atomic_contacts(structure, ligand; cutoff = 5.0)
        @test length(ligand.atom_indices) == 51
        @test length(contacts) == 283
        @test length(site.contacting_atom_indices) == 96
        @test length(site.residue_keys) == 12
        @test minimum(contact.distance_angstrom for contact in contacts) ≈ 2.525122967302783 atol =
            1e-9
        copies = validate_centers(
            structure,
            (
                ("AA", "A", "BA", "V", ((14, 99), (21, 140), (18, 99))),
                ("CA", "AB", "DA", "VB", ((11, 103), (20, 145), (21, 83))),
            ),
        )
        macrolide = copies[1][3]
        drug = only(r for r in eachrow(macrolide.residues) if r.residue_key.name == "ERY")
        @test drug.label_chain_id == "WJ"
        @test drug.atom_indices == ligand.atom_indices
        @test drug.minimum_distance_angstrom ≈ 2.525122967302783 atol = 1e-9
        @test all(k -> k.name != "ERY", copies[2][3].residues.residue_key)
        shared = intersect(macrolide.residues.residue_key, site.residue_keys)
        @test [(k.name, k.number) for k in shared] == [("G", 2057), ("A", 2062), ("A", 2503), ("G", 2505), ("C", 2611)]
        @test all(
            i -> any(k -> k.chain_id == "BA" && k.number == i, site.residue_keys),
            (2058, 2059),
        )
    end

    @testset "RCSB 4V6F cross-species numbering" begin
        structure = load_structure(verified_path(data_directory, manifest, "4V6F_cif"))
        components = identify_ribosome_components(structure)
        validate_rrna_correspondence(components)
        validate_center_contacts(structure)
        comparison = compare_functional_centers(
            structure,
            structure,
            :decoding_center;
            reference_chain = "BA",
            target_chain = "CA",
        )
        @test comparison.matched_residues == 11
        @test comparison.correspondence_coverage ≈ 11 / 12
        @test comparison.matched_atoms == 44
        @test comparison.fits.fit_atoms == [5967, 44, 12]
        # Independent NumPy SVD on the same atom pairs, in global, local and anchor order.
        @test comparison.fits.center_rmsd_angstrom ≈
              [0.6844330254, 0.6632646094, 0.7584149025] atol = 1e-8
        @test count(c -> c.kind == :ribosomal_protein, components) == 100
        @test count(c -> c.kind == :tRNA, components) == 6
        @test count(c -> c.kind == :mRNA, components) == 2
        @test count(c -> c.kind == :rRNA_5S, components) == 2
        landmarks = ribosome_landmarks(structure)
        @test size(landmarks, 1) == 16
        @test all(==(:match), landmarks.status)
        @test all(==(:rfam), landmarks.mapping_source)
        @test landmarks.author_residue_number == landmarks.ecoli_position
        copies = validate_centers(
            structure,
            (
                ("BA", "EA", "AA", "A", ((23, 155), (27, 151), (17, 82))),
                ("CA", "DB", "DA", "CC", ((27, 169), (33, 167), (20, 82))),
            ),
        )
        for (centers, mrna, trna) in zip(copies, ("B1", "C1"), ("BB", "CB"))
            residues = centers[1].residues.residue_key
            @test [k.number for k in residues if k.chain_id == mrna] == [49, 50, 51]
            @test [k.number for k in residues if k.chain_id == trna] == [34, 35, 36, 37]
        end
        for (chain, assigned, ambiguous, resolved) in (
            ("BA", 1493, 291, 260),
            ("CA", 1492, 296, 264),
            ("AA", 2831, 603, 569),
            ("DA", 2834, 594, 567),
            ("AB", 116, 33, 32),
            ("DB", 116, 33, 32),
        )
            component = only(c for c in components if c.author_chain_id == chain)
            mapped = map_rrna_positions(component)
            sequence = map_rrna_positions(component; alignment = :sequence)
            @test count(!ismissing, mapped.sequence_position) == assigned
            @test count(==(:ambiguous), sequence.status) == ambiguous
            @test count(
                (sequence.status .== :ambiguous) .& .!ismissing.(mapped.sequence_position),
            ) == resolved
            if component.kind == :rRNA_16S
                @test mapped.author_residue_number[184:185] == [186, 186]
                @test mapped.insertion_code[184:185] == ['E', 'F']
                @test mapped.status[1] == :outside_coverage
            elseif component.kind == :rRNA_23S
                @test all(==(:insertion), mapped.status[[1205, 2794, 2797]])
                @test all(ismissing, mapped.author_residue_number[[1205, 2794, 2797]])
            end
        end
        for (chain, label, position) in
            (("BA", "EA", 1466), ("CA", "DB", 1465), ("AA", "A", 2461), ("DA", "CC", 2464))
            ref = chain in ("BA", "CA") ? 1492 : 2451
            row = only(
                r for r in eachrow(landmarks) if
                r.author_chain_id == chain && r.ecoli_position == ref
            )
            @test row.label_chain_id == label
            @test row.label_seq_id == position
            @test row.residue_name == "A"
        end
    end

    @testset "RCSB 3J9W held-out rRNA sequences" begin
        structure = load_structure(verified_path(data_directory, manifest, "3J9W_cif"))
        components = identify_ribosome_components(structure)
        for (kind, author, label, n) in (
            (:rRNA_16S, "AA", "A", 1555),
            (:rRNA_23S, "BA", "GA", 2928),
            (:rRNA_5S, "BB", "HA", 119),
        )
            component = only(c for c in components if c.kind == kind)
            @test component.evidence == :annotation
            @test component.author_chain_id == author
            @test component.label_chain_id == label
            @test length(component.sequence) == n
            @test all(
                ==(:sequence),
                map_rrna_positions(component; positions = 1).mapping_source,
            )
        end
    end

    validate_eukaryotic_components(data_directory, manifest)

    @testset "RCSB 7K00 modified and unobserved residues" begin
        structure = load_structure(verified_path(data_directory, manifest, "7K00_cif"))
        components = identify_ribosome_components(structure)
        @test count(c -> c.kind == :ribosomal_protein, components) == 49
        @test count(c -> c.kind == :tRNA, components) == 3
        @test count(c -> c.kind == :mRNA, components) == 1
        @test count(c -> c.kind == :rRNA_5S, components) == 1
        small = only(c for c in components if c.kind == :rRNA_16S)
        large = only(c for c in components if c.kind == :rRNA_23S)
        @test only(map_rrna_positions(small; positions = 1).status) == :unobserved
        positions = map_rrna_positions(large; positions = [1915, 2503])
        @test positions.status == [:unknown_base, :match]
        @test positions.residue_name == ["3TD", "2MA"]
        @test positions.author_residue_number == [1915, 2503]
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && main()
