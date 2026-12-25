using RibosomeAnalysis

path = joinpath(@__DIR__, "..", "test", "fixtures", "synthetic.pdb")
structure = load_structure(path)
ligand =
    select_ligand(structure; residue_name = "PAR", chain_id = "L", residue_number = 100)
site = identify_binding_site(structure, ligand; cutoff = 5.0)
site_atoms = unique(vcat(site.residue_atom_indices...))
model_atoms = findall(atom -> atom.model_id == ligand.model_id, structure.atoms)
residues = residue_sasa(structure; atom_indices = site_atoms, context_indices = model_atoms)
exposure = ligand_accessibility(structure, ligand)

display(residues)
display(exposure)
println("Controlled fixture only; SASA burial is not an affinity or efficacy estimate.")
