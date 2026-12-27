@testset "Ribosome component identification" begin
    ref = ecoli_rrna_reference(:rRNA_5S)
    @test length(ref) == 120
    @test length(ecoli_rrna_reference(:rRNA_16S)) == 1542
    @test length(ecoli_rrna_reference(:rRNA_23S)) == 2904
    @test_throws ArgumentError ecoli_rrna_reference(:tRNA)
    @test ecoli_rrna_reference(:rRNA_16S)[1492:1493] == "AA"
    @test ecoli_rrna_reference(:rRNA_23S)[2058:2059] == "AA"

    fixture = joinpath(@__DIR__, "..", "fixtures", "synthetic.pdb")
    structure = load_structure(fixture)
    components = identify_ribosome_components(structure)
    @test [c.kind for c in components] == [:unknown_rna, :other_protein]
    @test isempty(identify_ribosome_components(structure; model_id = 2))
    @test isempty(ribosome_landmarks(structure).landmark)
    @test isempty(ribosome_landmarks(structure).status)
    @test_throws ArgumentError map_rrna_positions(first(components))
    @test RibosomeAnalysis._rna_kind("", ref) == (:rRNA_5S, :sequence)
    @test RibosomeAnalysis._rna_kind("", repeat("A", 76)) == (:unknown_rna, :unresolved)
    @test RibosomeAnalysis._rna_kind("phenylalanine specific transfer RNA", "") ==
          (:tRNA, :annotation)
    @test RibosomeAnalysis._rna_kind("messenger RNA", "") == (:mRNA, :annotation)
    @test RibosomeAnalysis._protein_kind("ribosome recycling factor")[1] == :other_protein
    @test RibosomeAnalysis._protein_kind("30S ribosomal protein S12")[2] == :small
    @test RibosomeAnalysis._protein_kind("50S ribosomal protein L4")[2] == :large
end

@testset "Eukaryotic and mitochondrial annotations" begin
    for (name, kind, subunit) in (
        ("18S RIBOSOMAL RNA", :rRNA_18S, :small),
        ("5.8S rRNA", :rRNA_5_8S, :large),
        ("25S rRNA", :rRNA_25S, :large),
        ("26S ribosomal RNA", :rRNA_26S, :large),
        ("28S rRNA", :rRNA_28S, :large),
        ("12S rRNA", :rRNA_12S, :small),
        ("15S ribosomal RNA", :rRNA_15S, :small),
        ("21S ribosomal RNA", :rRNA_21S, :large),
        ("mitochondrial 16S rRNA", :rRNA_mt16S, :large),
        ("mt16S ribosomal RNA", :rRNA_mt16S, :large),
        ("39S large subunit 16S rRNA", :rRNA_mt16S, :large),
        ("30S small subunit 16S rRNA", :rRNA_16S, :small),
    )
        @test RibosomeAnalysis._rna_kind(name, "") == (kind, :annotation)
        @test RibosomeAnalysis._rna_subunit(kind) == subunit
    end
    @test RibosomeAnalysis._rna_kind("mt-tRNAVal", "") == (:tRNA, :annotation)
    @test RibosomeAnalysis._rna_kind("mt-mRNA", "") == (:mRNA, :annotation)
    @test RibosomeAnalysis._rna_kind("16S rRNA", ""; context = :mixed) ==
          (:unknown_rna, :unresolved)
    @test RibosomeAnalysis._rna_kind("16S rRNA", ""; context = :mitochondrial) ==
          (:rRNA_mt16S, :context)
    @test RibosomeAnalysis._rna_kind("16S and 23S rRNA", "") == (:unknown_rna, :unresolved)
    @test RibosomeAnalysis._rna_kind("5.8S rRNA", ecoli_rrna_reference(:rRNA_5S))[1] ==
          :rRNA_5_8S
    @test RibosomeAnalysis._rna_kind(
        "",
        ecoli_rrna_reference(:rRNA_16S);
        context = :mitochondrial,
    ) == (:unknown_rna, :unresolved)
    for (name, subunit) in (
        ("40S ribosomal protein SA", :small),
        ("60S acidic ribosomal protein P0", :large),
        ("Ribosomal protein P1 alpha", :large),
        ("eS7", :small),
        ("uL2m", :large),
        ("bS6m", :small),
        ("mL65 (mS30)", :large),
        ("mS22", :small),
        ("MRPL1", :large),
        ("MRPS2", :small),
        ("28S mitochondrial ribosomal protein S7", :small),
        ("39S mitochondrial ribosomal protein L1", :large),
        (
            "Guanine nucleotide-binding protein subunit beta-like protein (ASC1, RACK1)",
            :small,
        ),
        ("Guanine nucleotide-binding protein subunit beta-2-like 1", :small),
    )
        @test RibosomeAnalysis._protein_kind(name) ==
              (:ribosomal_protein, subunit, :annotation)
    end
    @test RibosomeAnalysis._protein_kind("Elongation factor 2")[1] == :other_protein
    @test RibosomeAnalysis._protein_kind("Unknown protein/protein extension")[1] ==
          :other_protein
    @test RibosomeAnalysis._protein_kind("40S ribosomal protein L1")[2] == :unassigned
    @test_throws ArgumentError ecoli_rrna_reference(:rRNA_mt16S)

    # Context must not leak between models sharing the same label chain.
    groups = Dict(
        (1, "A", "A") => [1],
        (1, "B", "B") => [2],
        (2, "A", "A") => [3],
        (3, "B", "B") => [4],
        (3, "C", "C") => [5],
        (4, "D", "D") => [6],
    )
    polymers = Dict(
        "A" => (description = "16S rRNA", polymer_type = "polyribonucleotide"),
        "B" => (description = "12S rRNA", polymer_type = "polyribonucleotide"),
        "C" => (description = "23S rRNA", polymer_type = "polyribonucleotide"),
        "D" => (description = "uL2m", polymer_type = "polypeptide(L)"),
    )
    @test RibosomeAnalysis._rrna_contexts(groups, polymers) ==
          Dict(1 => :mitochondrial, 3 => :mixed, 4 => :mitochondrial)
end

@testset "Polymer copies, missing coordinates and reference numbering" begin
    ref = ecoli_rrna_reference(:rRNA_5S)
    query = ref[1:49] * "U" * ref[51:60] * "X" * ref[62:end]
    cif = Dict(
        "_entity.id" => ["1", "2"],
        "_entity.pdbx_description" => ["5S ribosomal RNA", "MAGNESIUM ION"],
        "_entity_poly.entity_id" => ["1"],
        "_entity_poly.type" => ["polyribonucleotide"],
        "_entity_poly.pdbx_seq_one_letter_code_can" =>
            [query[1:60] * "\n" * query[61:end]],
        "_struct_asym.id" => ["A", "B", "C"],
        "_struct_asym.entity_id" => ["1", "1", "2"],
    )
    polymers = RibosomeAnalysis._mmcif_polymers(cif)
    @test Set(keys(polymers)) == Set(["A", "B"])
    atoms = AtomRecord[]
    for (model, label) in ((1, "A"), (1, "B"), (2, "A"))
        for i in (1, 50, 61, 120)
            name = i == 61 ? "PSU" : string(query[i])
            push!(
                atoms,
                AtomRecord(
                    length(atoms) + 1,
                    "P",
                    name,
                    "R",
                    "R",
                    label,
                    i + 100,
                    i + 100,
                    i,
                    i == 50 ? 'B' : ' ',
                    ' ',
                    model,
                    1.0,
                    0.0,
                    "P",
                    false,
                    [0, 0, 0],
                ),
            )
        end
    end
    push!(
        atoms,
        AtomRecord(
            13,
            "MG",
            "MG",
            "R",
            "R",
            "C",
            700,
            700,
            missing,
            ' ',
            ' ',
            1,
            1.0,
            0.0,
            "MG",
            true,
            [0, 0, 0],
        ),
    )
    meta =
        StructureMetadata("test", "", :mmcif, "test", Dict("polymers_by_label" => polymers))
    structure = StructureData(atoms, meta)
    components = identify_ribosome_components(structure)
    @test length(components) == 3
    @test length(identify_ribosome_components(structure; model_id = 1)) == 2
    @test all(
        c -> c.kind == :rRNA_5S && c.subunit == :large && length(c.atom_indices) == 4,
        components,
    )
    @test [c.label_chain_id for c in components] == ["A", "B", "A"]
    mapped = map_rrna_positions(first(components); positions = [50, 1, 2, 61])
    @test mapped.ecoli_position == [50, 1, 2, 61]
    @test mapped.status == [:substitution, :match, :unobserved, :unknown_base]
    @test isequal(mapped.author_residue_number, [150, 101, missing, 161])
    @test mapped.insertion_code[1] == 'B'
    @test mapped.residue_name[4] == "PSU"
    @test mapped.label_seq_id[3] == 2
    @test all(==(:sequence), mapped.mapping_source)
    @test all(ismissing, mapped.rfam_position)
    component = first(components)
    @test_throws ArgumentError map_rrna_positions(component; alignment = :rfam)
    @test_throws ArgumentError map_rrna_positions(component; alignment = :invalid)
    @test_throws ArgumentError RrnaAlignment("AC", "A")
    @test_throws ArgumentError RrnaAlignment("AC", "AT")
    @test_throws ArgumentError map_rrna_positions(
        component;
        alignment = RrnaAlignment(ref, ref),
    )
    @test_throws ArgumentError map_rrna_positions(
        component;
        alignment = RrnaAlignment(component.sequence, component.sequence),
    )
    curated = RrnaAlignment(
        ref[1:49] * "-" * ref[50:end],
        component.sequence[1:50] * "-" * component.sequence[51:end],
    )
    custom =
        map_rrna_positions(component; positions = [49, 50, 51, 61], alignment = curated)
    @test all(==(:curated), custom.mapping_source)
    @test isequal(custom.sequence_position, [49, missing, 51, 61])
    @test custom.status == [:unobserved, :gap, :unobserved, :unknown_base]
    @test custom.residue_name[4] == "PSU"
    @test isempty(map_rrna_positions(first(components); positions = Int[]).status)
    @test_throws ArgumentError map_rrna_positions(first(components); positions = 121)
    @test RibosomeAnalysis._rrna_positions("AGGCU", "AGCU") == [1, -2, -2, 3, 4]
    @test RibosomeAnalysis._rrna_positions("ACGU", "ACU") == [1, 2, 0, 3]
    @test RibosomeAnalysis._rrna_positions("ACGU", "ACAGU") == [1, 2, 4, 5]
end

@testset "Rfam consensus columns and sequence identity" begin
    for (kind, expected) in ((:rRNA_16S, 1533), (:rRNA_23S, 2925), (:rRNA_5S, 120))
        reference = ecoli_rrna_reference(kind)
        for (sequence, alignment) in RibosomeAnalysis._BUNDLED_ALIGNMENTS[kind]
            positions, columns =
                RibosomeAnalysis._aligned_positions(alignment, reference, sequence)
            @test count(c -> !(c in ".~"), alignment.rf) == expected
            @test allunique(skipmissing(columns))
            @test issorted(collect(skipmissing(columns)))
            @test allunique(filter(x -> x isa Int, positions))
            @test issorted(filter(x -> x isa Int, positions))
            @test all(
                i -> ismissing(columns[i]) == (positions[i] == :insertion),
                eachindex(positions),
            )
        end
    end
    ref = ecoli_rrna_reference(:rRNA_5S)
    identity_map, _, _ = RibosomeAnalysis._rrna_mapping(:rRNA_5S, ref, ref, :auto)
    @test identity_map[120] == 120
    query = only(
        s for s in keys(RibosomeAnalysis._BUNDLED_ALIGNMENTS[:rRNA_5S]) if length(s) == 122
    )
    component = RibosomeComponent(
        1,
        "renumbered",
        "X",
        missing,
        "",
        :rRNA_5S,
        :large,
        :annotation,
        Int[],
        query,
        fill(missing, length(query)),
        :mmcif,
    )
    table = map_rrna_positions(component; positions = [120, 3, 1, 3])
    @test table.status == [:insertion, :unobserved, :insertion, :unobserved]
    @test isequal(table.sequence_position, [missing, 5, missing, 5])
    @test isequal(table.rfam_position, [missing, 1, missing, 1])
    @test all(==(:rfam), table.mapping_source)
    @test all(ismissing, table.author_residue_number)
    @test all(
        ==(:sequence),
        map_rrna_positions(component; alignment = :sequence).mapping_source,
    )
    @test_throws ArgumentError map_rrna_positions(
        component;
        alignment = RrnaAlignment(ref, ref),
    )
end
