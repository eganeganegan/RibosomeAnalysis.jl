@testset "Ligands and binding sites" begin
    structure = load_structure(joinpath(@__DIR__, "..", "fixtures", "synthetic.pdb"))
    candidates = identify_ligands(structure)
    @test length(candidates) == 1
    @test candidates[1].residue_name == "PAR"
    ligand =
        select_ligand(structure; residue_name = "PAR", chain_id = "L", residue_number = 100)
    @test ligand.identification == :explicit
    site3 = identify_binding_site(structure, ligand; cutoff = 3.0)
    site5 = identify_binding_site(structure, ligand; cutoff = 5.0)
    @test length(site3.residue_keys) <= length(site5.residue_keys)
    @test any(k -> k.chain_id == "A", site5.residue_keys)
    @test !any(k -> k.chain_id == "L", site5.residue_keys)
    @test binding_site_summary(structure, site5)["rna_residues"] == 1
    @test_throws ArgumentError identify_binding_site(structure, ligand; cutoff = -1)
    mktempdir() do directory
        mapping_path = joinpath(directory, "ligands.csv")
        write(mapping_path, "residue_name,name,class\nPAR,paromomycin,aminoglycoside\n")
        @test load_ligand_mapping(mapping_path)["PAR"]["class"] == "aminoglycoside"
    end
end

@testset "Ligand contacts within a single model" begin
    fixture = joinpath(@__DIR__, "..", "fixtures", "models.pdb")
    structure = load_structure(fixture)
    @test_throws ArgumentError select_ligand(structure; residue_name = "PAR")
    for model_id in (1, 2)
        ligand = select_ligand(structure; residue_name = "PAR", model_id)
        distance = 2.0 + model_id
        site = identify_binding_site(structure, ligand; cutoff = distance)
        contacts = atomic_contacts(structure, ligand; cutoff = distance)
        @test length(site.residue_keys) == length(contacts) == 1
        @test all(key -> key.model_id == model_id, site.residue_keys)
        @test collect(values(site.minimum_distances)) == [distance]
        @test [c.distance_angstrom for c in contacts] == [distance]
        @test site.contacting_atom_indices == [c.structure_atom_index for c in contacts]
        @test length(only(site.residue_atom_indices)) == 2

        cutoff = distance - 1
        @test isempty(identify_binding_site(structure, ligand; cutoff).residue_keys)
        @test isempty(atomic_contacts(structure, ligand; cutoff))
        site = identify_binding_site(structure, ligand; cutoff, include_hydrogen = true)
        contacts = atomic_contacts(structure, ligand; cutoff, heavy_atoms_only = false)
        @test [c.distance_angstrom for c in contacts] == [distance - 2, cutoff, cutoff]
        @test collect(values(site.minimum_distances)) == [distance - 2]
        @test site.contacting_atom_indices == only(site.residue_atom_indices)
    end
end

@testset "Ligand without heavy atoms" begin
    fixture = joinpath(@__DIR__, "..", "fixtures", "models.pdb")
    raw = load_structure(fixture)
    atoms = filter(a -> a.model_id == 1 && a.element != "C", raw.atoms)
    structure = StructureData(atoms, raw.metadata)
    ligand = select_ligand(structure; residue_name = "PAR")
    @test isempty(identify_binding_site(structure, ligand).residue_keys)
    @test isempty(atomic_contacts(structure, ligand))
    @test length(atomic_contacts(structure, ligand; heavy_atoms_only = false)) == 2
end
