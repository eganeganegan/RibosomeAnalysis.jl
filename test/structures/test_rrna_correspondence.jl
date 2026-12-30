@testset "rRNA correspondence by rrnB position" begin
    ref = ecoli_rrna_reference(:rRNA_5S)
    function copy_rna(seq, model; kind = :rRNA_5S)
        keys = Union{Missing,ResidueKey}[
            ResidueKey(model, "R", 100 * model + i, i == 1 ? 'A' : ' ', string(base))
            for (i, base) in enumerate(seq)
        ]
        RibosomeComponent(
            model,
            "R",
            "X$model",
            missing,
            "",
            kind,
            :large,
            :annotation,
            Int[],
            seq,
            keys,
            :mmcif,
        )
    end
    left = copy_rna("A" * ref[2:end], 1)
    right = copy_rna("AAN" * ref[4:end], 2)
    right.residues[4] = missing
    rows = match_rrna_positions(
        left,
        right;
        positions = [4, 1, 2, 3, 1],
        reference_alignment = RrnaAlignment(ref, left.sequence),
        target_alignment = RrnaAlignment(ref, right.sequence),
    )
    @test rows.ecoli_position == [4, 1, 2, 3, 1]
    @test rows.correspondence == [:match, :match, :substitution, :unknown_base, :match]
    @test rows.both_observed == [false, true, true, true, true]
    @test rows.reference_status[2] == rows.target_status[2] == :substitution
    @test rows.target_status[1] == :unobserved
    @test ismissing(rows.target_author_residue_number[1])
    @test rows.reference_model_id[2] == 1
    @test rows.target_model_id[2] == 2
    @test rows.reference_label_chain_id[2] == "X1"
    @test rows.target_label_chain_id[2] == "X2"
    @test rows.target_author_residue_number[2] == 201
    @test rows.target_insertion_code[2] == 'A'
    @test all(==(:curated), rows.target_mapping_source)

    exact = copy_rna(ref, 1)
    deletion = copy_rna(ref[2:end], 2)
    gap = match_rrna_positions(
        exact,
        deletion;
        positions = 1,
        target_alignment = RrnaAlignment(ref, "-" * deletion.sequence),
    )
    @test only(gap.target_status) == :gap
    @test only(gap.correspondence) == :unmapped
    @test only(gap.reference_mapping_source) == :sequence
    @test !only(gap.both_observed)
    @test size(match_rrna_positions(exact, exact), 1) == length(ref)
    @test isempty(match_rrna_positions(exact, exact; positions = Int[]))
    @test_throws ArgumentError match_rrna_positions(exact, exact; positions = 0)
    @test_throws ArgumentError match_rrna_positions(
        exact,
        copy_rna(ref, 2; kind = :rRNA_16S),
    )
    repeat_start = first(findfirst("GG", ref))
    shorter = copy_rna(ref[1:repeat_start-1] * ref[repeat_start+1:end], 2)
    ambiguous = match_rrna_positions(
        exact,
        shorter;
        positions = repeat_start,
        alignment = :sequence,
    )
    @test only(ambiguous.target_status) == :ambiguous
    @test only(ambiguous.correspondence) == :unmapped
end
