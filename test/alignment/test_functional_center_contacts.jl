@testset "Functional center residue contacts" begin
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
    function fixture(model; extras = false, partial = false)
        atoms = AtomRecord[]
        function add(
            pos,
            x;
            label = model == 1 ? "X" : "Y",
            name = "P",
            element = "P",
            res = string(sequence[pos]),
            chain = "R",
            hetero = false,
        )
            push!(
                atoms,
                AtomRecord(
                    length(atoms) + 1,
                    name,
                    res,
                    chain,
                    chain,
                    label,
                    pos + model * 100,
                    pos + model * 100,
                    pos,
                    ' ',
                    ' ',
                    model,
                    1.0,
                    0.0,
                    element,
                    hetero,
                    [x, 0.0, 0.0],
                ),
            )
        end
        add(530, 0)
        add(1492, 20)
        add(1493, 40)
        add(531, model == 1 ? 4 : 6; name = partial ? "O2" : "P")
        add(532, model == 1 ? 26 : 24)
        add(533, model == 1 ? 44 : 43)
        model == 1 && add(534, 38)
        add(533, 44.5; name = "O2", element = "O")
        add(531, 0.5; name = "H", element = "H")
        if extras
            add(
                1,
                -3;
                label = "L$model",
                name = "C1",
                element = "C",
                res = "PAR",
                chain = "L",
                hetero = true,
            )
            add(
                2,
                17;
                label = "B$model",
                name = "CA",
                element = "C",
                res = "ALA",
                chain = "B",
            )
        end
        StructureData(atoms, metadata)
    end
    ref = fixture(1)
    target = fixture(2)
    center = :decoding_center
    compare(a, b; kwargs...) = compare_functional_center_contacts(a, b, center; kwargs...)
    result = compare(ref, target)
    @test result.counts == (conserved = 1, gained = 1, lost = 1, unresolved = 1)
    rows = result.contacts
    @test all(rows.residue_1 .< rows.residue_2)
    @test allunique(zip(rows.residue_1, rows.residue_2))
    @test rows.ecoli_position_1 == [530, 532, 533, 534]
    @test rows.ecoli_position_2 == [531, 1492, 1493, 1493]
    @test rows.change == [:lost, :gained, :conserved, :unresolved]
    @test rows.reference_distance_angstrom == [4.0, 6.0, 4.0, 2.0]
    @test isequal(rows.target_distance_angstrom, [6.0, 4.0, 3.0, missing])
    @test isequal(rows.distance_change_angstrom, [2.0, -2.0, -1.0, missing])
    @test rows.reason[4] == :missing_counterpart
    @test result.residues.target_status[rows.residue_1[4]] == :unobserved
    @test !result.residues.target_in_center[rows.residue_2[1]]
    @test ismissing(result.residues.target_in_center[rows.residue_1[4]])
    @test compare(target, ref).contacts.change == [:gained, :lost, :conserved, :unresolved]
    @test compare(ref, ref).counts == (conserved = 3, gained = 0, lost = 0, unresolved = 0)
    @test compare(ref, target; contact_cutoff = 6.0).counts.conserved == 3
    @test isempty(compare(ref, target; contact_cutoff = 0.1).contacts)
    @test compare(ref, fixture(2; partial = true)).contacts.reason[1] == :missing_atom_names
    @test compare(ref, fixture(2; partial = true)).counts.lost == 0
    hydrogen_only = StructureData(
        filter(a -> a.label_residue_number != 531 || a.element == "H", target.atoms),
        metadata,
    )
    @test compare(ref, hydrogen_only).contacts.reason[1] == :no_heavy_atoms
    @test compare(ref, target; cutoff = 3.0).counts ==
          (conserved = 1, gained = 0, lost = 0, unresolved = 1)
    for cutoff in (0.0, -1.0, Inf, NaN)
        @test_throws ArgumentError compare(ref, target; contact_cutoff = cutoff)
    end

    both = StructureData(vcat(ref.atoms, target.atoms), metadata)
    @test_throws ArgumentError compare(both, both)
    @test compare(both, both; reference_model_id = 1, target_model_id = 2).counts ==
          result.counts
    @test compare(
        both,
        both;
        reference_label_chain_id = "X",
        target_label_chain_id = "Y",
    ).counts == result.counts

    a, b = fixture(1; extras = true), fixture(2; extras = true)
    ligand(m) = (ResidueKey(m, "L", 100 * m + 1, ' ', "PAR"), "L$m")
    protein(m) = (ResidueKey(m, "B", 100 * m + 2, ' ', "ALA"), "B$m")
    explicit = Dict(ligand(1) => ligand(2), protein(1) => protein(2))
    @test compare(a, b).counts.unresolved == 5
    paired = compare(a, b; residue_map = explicit)
    @test paired.counts == (conserved = 3, gained = 1, lost = 1, unresolved = 1)
    @test Set(paired.residues.reference_type[paired.residues.correspondence.==:explicit]) ==
          Set([:protein, :ligand])
    @test_throws ArgumentError compare(
        a,
        b;
        residue_map = Dict(ligand(1) => ligand(2), protein(1) => ligand(2)),
    )
    @test_throws ArgumentError compare(a, b; residue_map = Dict(ligand(1) => ligand(1)))
    @test_throws ArgumentError compare(a, b; residue_map = Dict("L" => "L"))
    anchor = first(paired.residues.reference_id)
    @test_throws ArgumentError compare(a, b; residue_map = Dict(anchor => ligand(2)))
end
