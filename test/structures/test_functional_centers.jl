@testset "Functional center selections" begin
    sequence = ecoli_rrna_reference(:rRNA_16S)
    polymer = (
        entity_id = "1",
        description = "16S ribosomal RNA",
        polymer_type = "polyribonucleotide",
        sequence = sequence,
    )
    metadata = StructureMetadata(
        "test",
        "",
        :mmcif,
        "test",
        Dict("polymers_by_label" => Dict("X" => polymer, "Y" => polymer)),
    )
    atoms = AtomRecord[]
    function add_atom(model, label, pos, x; element = "C", name = string(sequence[pos]))
        push!(
            atoms,
            AtomRecord(
                length(atoms) + 1,
                element,
                name,
                "R",
                "R",
                label,
                pos + 100,
                pos + 100,
                pos,
                pos == 530 ? 'B' : ' ',
                ' ',
                model,
                1.0,
                0.0,
                element,
                false,
                [x, 0, 0],
            ),
        )
    end
    for (model, label, offset) in ((1, "X", 0), (1, "Y", 100), (2, "X", 0))
        add_atom(model, label, 530, offset)
        add_atom(model, label, 1492, offset + 20)
        add_atom(model, label, 1493, offset + 40)
    end
    add_atom(1, "X", 531, 5)
    add_atom(1, "X", 531, 9; element = "P")
    add_atom(1, "X", 532, 3; element = "H")
    add_atom(1, "X", 533, 45.1)
    add_atom(1, "X", 1493, 42; element = "H")
    add_atom(1, "Y", 531, 99)
    structure = StructureData(atoms, metadata)
    center = :decoding_center
    @test_throws ArgumentError select_functional_center(structure, center)
    @test_throws ArgumentError select_functional_center(
        structure,
        center;
        model_id = 1,
        chain_id = "R",
    )
    @test_throws ArgumentError select_functional_center(
        structure,
        center;
        label_chain_id = "X",
    )
    @test_throws ArgumentError select_functional_center(
        structure,
        :exit_tunnel_macrolide_site,
    )
    @test_throws ArgumentError select_functional_center(structure, :bad_center)
    for value in (0, -1, NaN, Inf)
        @test_throws ArgumentError select_functional_center(
            structure,
            center;
            cutoff = value,
        )
    end
    selection =
        select_functional_center(structure, center; model_id = 1, label_chain_id = "X")
    @test selection.anchors.ecoli_position == [530, 1492, 1493]
    @test selection.anchors.author_residue_number == [630, 1592, 1593]
    @test selection.anchors.insertion_code[1] == 'B'
    @test selection.anchor_atom_indices == [1, 2, 3]
    @test selection.residues.label_seq_id == [531]
    @test selection.residues.minimum_distance_angstrom == [5.0]
    @test selection.atom_indices == [10, 11]
    @test selection.contacting_atom_indices == [10]
    @test selection.residues.atom_indices == [[10, 11]]
    @test selection.residues.contacting_atom_indices == [[10]]
    @test isempty(select_functional_center(structure, center; model_id = 2).atom_indices)
    @test select_functional_center(structure, center; label_chain_id = "Y").atom_indices ==
          [15]
    all_atoms = select_functional_center(
        structure,
        center;
        model_id = 1,
        label_chain_id = "X",
        include_hydrogen = true,
        include_anchors = true,
    )
    @test all_atoms.anchor_atom_indices == [1, 2, 3, 14]
    @test all_atoms.contacting_atom_indices == [1, 2, 3, 10, 12, 13, 14]
    @test all_atoms.residues.minimum_distance_angstrom[1] == 0
    @test isempty(
        select_functional_center(
            structure,
            center;
            model_id = 1,
            label_chain_id = "X",
            cutoff = 4.9,
        ).atom_indices,
    )
    incomplete = StructureData(atoms[2:end], metadata)
    @test_throws ArgumentError select_functional_center(
        incomplete,
        center;
        model_id = 1,
        label_chain_id = "X",
    )
end
