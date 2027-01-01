module CompareCentersCLI
include(joinpath(@__DIR__, "..", "..", "scripts", "compare_functional_centers.jl"))
end

@testset "Functional center CLI and exports" begin
    mktempdir() do dir
        file = joinpath(dir, "center.cif")
        output = joinpath(dir, "report")
        write(
            file,
            """
 data_center
 _entity.id 1
 _entity.pdbx_description '16S ribosomal RNA'
 _entity_poly.entity_id 1
 _entity_poly.type polyribonucleotide
 _entity_poly.pdbx_seq_one_letter_code_can
 ;$(ecoli_rrna_reference(:rRNA_16S))
 ;
 _struct_asym.id X
 _struct_asym.entity_id 1
 loop_
 _atom_site.group_PDB
 _atom_site.id
 _atom_site.type_symbol
 _atom_site.label_atom_id
 _atom_site.label_alt_id
 _atom_site.label_comp_id
 _atom_site.label_asym_id
 _atom_site.label_entity_id
 _atom_site.label_seq_id
 _atom_site.pdbx_PDB_ins_code
 _atom_site.Cartn_x
 _atom_site.Cartn_y
 _atom_site.Cartn_z
 _atom_site.occupancy
 _atom_site.B_iso_or_equiv
 _atom_site.auth_seq_id
 _atom_site.auth_comp_id
 _atom_site.auth_asym_id
 _atom_site.auth_atom_id
 _atom_site.pdbx_PDB_model_num
 ATOM 1 P P . G X 1 530 ? 0 0 0 1 0 530 G R P 1
 ATOM 2 P P . A X 1 1492 ? 3 0 0 1 0 1492 A R P 1
 ATOM 3 P P . A X 1 1493 ? 0 3 0 1 0 1493 A R P 1
 HETATM 4 C C1 . PAR Z 2 . ? 0 0 2 1 0 10 PAR L C1 1
 """,
        )
        args = [
            "--reference",
            file,
            "--target",
            file,
            "--landmark",
            "decoding_center",
            "--reference-chain",
            "R",
            "--target-label-chain",
            "X",
            "--target-model",
            "1",
            "--output",
            output,
        ]
        @test_throws ArgumentError CompareCentersCLI.main(vcat(args, ["--figure", "bad"]))
        @test_throws ArgumentError CompareCentersCLI.main(
            vcat(args, ["--contact-cutoff", "-1"]),
        )
        @test !ispath(output)
        mapfile = joinpath(dir, "mapping.csv")
        write(
            mapfile,
            "reference_model_id,reference_chain_id,reference_number,reference_insertion_code,reference_name,reference_label_chain_id,target_model_id,target_chain_id,target_number,target_insertion_code,target_name,target_label_chain_id\n1,L,10,,PAR,Z,1,L,10,,PAR,Z\n",
        )
        CompareCentersCLI.main(
            vcat(args, ["--residue-map", mapfile, "--figure", "png", "--fit", "local"]),
        )
        table(name) = CSV.read(joinpath(output, "tables", name * ".csv"), DataFrame)
        @test table("fits").scope == ["global", "local", "anchors"]
        @test all(<(1e-10), table("fits").center_rmsd_angstrom)
        @test table("residues").is_anchor[530]
        pairs = table("atom_pairs")
        atoms = load_structure(file).atoms
        @test pairs.reference_index == pairs.target_index
        @test [atoms[i].author_residue_number for i in pairs.reference_index] ==
              pairs.ecoli_position ==
              [530, 1492, 1493]
        @test table("contact_residues").target_label_chain_id == ["X", "X", "X", "Z"]
        @test table("contacts").change == fill("conserved", 5)
        @test filesize(joinpath(output, "figures", "comparison.png")) > 0
        metadata =
            RibosomeAnalysis.JSON3.read(read(joinpath(output, "metadata.json"), String))
        @test length(metadata.inputs) == 3
        @test metadata.parameters.target.label_chain == "X"
        summary =
            RibosomeAnalysis.JSON3.read(read(joinpath(output, "summary.json"), String))
        @test summary.contacts.conserved == 5
        @test_throws ArgumentError CompareCentersCLI.main(args)
    end
end
