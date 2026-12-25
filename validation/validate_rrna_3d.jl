using Printf
include("validate_rrna_alignments.jl")

# Export one backbone coordinate per observed residue. Keep the label indices
# outside the PDB so that US-align sees neither the numbering nor the bases.
function write_backbone(path, structure, component)
    sites = Dict{Int,RibosomeAnalysis.AtomRecord}()
    for index in component.atom_indices
        atom = structure.atoms[index]
        atom.name == "C3'" || continue
        label = atom.label_residue_number
        ismissing(label) && error("Missing label sequence position")
        haskey(sites, label) && error("Duplicate C3' at label $label")
        sites[label] = atom
    end
    labels = sort!(collect(keys(sites)))
    open(path, "w") do io
        for (i, label) in enumerate(labels)
            x, y, z = sites[label].position
            @printf(
                io,
                "ATOM  %5d  C3'   A A%4d    %8.3f%8.3f%8.3f  1.00  0.00           C\n",
                i,
                i,
                x,
                y,
                z
            )
        end
        println(io, "END")
    end
    labels
end

function structural_pairs(usalign, reference, target)
    mktempdir() do directory
        a, b = joinpath(directory, "reference.pdb"), joinpath(directory, "target.pdb")
        ref_labels = write_backbone(a, reference...)
        target_labels = write_backbone(b, target...)
        output = read(`$usalign $a $b -mol RNA -fast -outfmt 0`, String)
        lines = split(output, '\n')
        start = findfirst(contains("denotes residue pairs"), lines)
        isnothing(start) && error("Missing US-align correspondence")
        left, markers, right = lines[start+1:start+3]
        length(left) == length(right) == length(markers) || error("Invalid US-align output")
        pairs = Dict{Int,Int}()
        i = j = 0
        for (x, marker, y) in zip(left, markers, right)
            i += x != '-'
            j += y != '-'
            if x != '-' && y != '-'
                marker in ":." || error("Invalid US-align pair")
                pairs[ref_labels[i]] = target_labels[j]
            end
        end
        (i, j) == (length(ref_labels), length(target_labels)) ||
            error("Missing coordinates")
        println(only(filter(contains("Aligned length="), lines)))
        println("C3' counts ", i, " ", j)
        pairs
    end
end

function compare_mappings(pairs, query, alignment, expected)
    mapped = map_rrna_positions(query; alignment)
    baseline = map_rrna_positions(query; alignment = :sequence)
    @test all(==(:rfam), mapped.mapping_source)
    @test all(==(:sequence), map_rrna_positions(query; positions = 1).mapping_source)
    shared = sort!([i for i in keys(pairs) if !ismissing(mapped.label_seq_id[i])])
    conflicts = [i for i in shared if pairs[i] != mapped.label_seq_id[i]]
    common = [i for i in shared if !ismissing(baseline.label_seq_id[i])]
    @test length(pairs) == expected.pairs
    @test length(shared) == expected.shared
    @test length(conflicts) == expected.conflicts
    @test length(common) == expected.common
    @test count(i -> pairs[i] == baseline.label_seq_id[i], common) ==
          expected.sequence_agree
    @test count(i -> pairs[i] == mapped.label_seq_id[i], common) == expected.rfam_agree
    for (i, label) in expected.landmarks
        @test pairs[i] == label
        @test isequal(mapped.label_seq_id[i], label)
    end
    println("Rfam agreement ", length(shared) - length(conflicts), "/", length(shared))
    println("Disagreements (rrnB, US-align, Rfam)")
    for i in conflicts
        println(i, '\t', pairs[i], '\t', mapped.label_seq_id[i])
    end
end

function validate_3d(directory, cmalign, usalign)
    manifest = TOML.parsefile(joinpath(@__DIR__, "public_structures.toml"))
    records = TOML.parsefile(joinpath(@__DIR__, "rrna_alignments.toml"))
    ecoli, bacillus = [
        load_structure(verified_path(directory, manifest, id * "_cif")) for
        id in ("7K00", "3J9W")
    ]
    reference = identify_ribosome_components(ecoli)
    target = identify_ribosome_components(bacillus)
    # Expected results for the pinned structures, models and US-align revision.
    checks = (
        (
            "RF00177",
            (
                pairs = 1508,
                shared = 1485,
                conflicts = 53,
                common = 1239,
                sequence_agree = 1198,
                rfam_agree = 1228,
                landmarks = (530 => 539, 1492 => 1502, 1493 => 1503),
            ),
        ),
        (
            "RF02541",
            (
                pairs = 2716,
                shared = 2689,
                conflicts = 94,
                common = 2184,
                sequence_agree = 2038,
                rfam_agree = 2135,
                landmarks = (
                    2058 => 2087,
                    2059 => 2088,
                    2451 => 2480,
                    2506 => 2535,
                    2585 => 2614,
                ),
            ),
        ),
        (
            "RF00001",
            (
                pairs = 112,
                shared = 112,
                conflicts = 0,
                common = 93,
                sequence_agree = 93,
                rfam_agree = 93,
                landmarks = (),
            ),
        ),
    )
    for (family, expected) in checks
        record = records[family]
        kind = Symbol(record["kind"])
        ref = only(c for c in reference if c.kind == kind)
        query = only(c for c in target if c.kind == kind)
        model = verified_input(
            joinpath(directory, family * ".cm"),
            "https://rfam.org/family/$family/cm",
            record["model_sha256"],
        )
        @testset "$family 7K00 to 3J9W" begin
            check_7k00_numbering(ref)
            pairs = structural_pairs(usalign, (ecoli, ref), (bacillus, query))
            alignment = rfam_alignment(query, model; cmalign)
            compare_mappings(pairs, query, alignment, expected)
        end
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && validate_3d(ARGS...)
