function _ligand_contact_indices(structure, ligand, include_hydrogen)
    include_hydrogen && return ligand.atom_indices
    filter(i -> uppercase(structure.atoms[i].element) != "H", ligand.atom_indices)
end

function _contact_distances(structure, indices, cutoff, include_hydrogen; model_id)
    distances = Dict{Int,Float64}()
    isempty(indices) && return distances
    tree = KDTree(coordinates(structure, indices))
    for (i, atom) in enumerate(structure.atoms)
        atom.model_id != model_id && continue
        !include_hydrogen && uppercase(atom.element) == "H" && continue
        hits = inrange(tree, atom.position, Float64(cutoff))
        isempty(hits) && continue
        distances[i] = minimum(
            norm(atom.position - structure.atoms[indices[j]].position) for j in hits
        )
    end
    distances
end

function identify_binding_site(
    structure::StructureData,
    ligand::Ligand;
    cutoff::Real = 5.0,
    include_hydrogen::Bool = false,
    include_ligand::Bool = false,
)
    cutoff > 0 || throw(ArgumentError("cutoff must be positive"))
    ligand_set = Set(ligand.atom_indices)
    indices = _ligand_contact_indices(structure, ligand, include_hydrogen)
    distances = _contact_distances(
        structure,
        indices,
        cutoff,
        include_hydrogen;
        model_id = ligand.model_id,
    )
    residues = residue_records(structure)
    keys = ResidueKey[]
    residue_atoms = Vector{Int}[]
    contacting_atoms = Int[]
    minimum_distances = Dict{ResidueKey,Float64}()
    for residue in residues
        (!include_ligand && any(in(ligand_set), residue.atom_indices)) && continue
        local_contacts = filter(i -> haskey(distances, i), residue.atom_indices)
        if !isempty(local_contacts)
            push!(keys, residue.key)
            push!(residue_atoms, copy(residue.atom_indices))
            append!(contacting_atoms, local_contacts)
            minimum_distances[residue.key] = minimum(distances[i] for i in local_contacts)
        end
    end
    BindingSite(
        ligand,
        Float64(cutoff),
        keys,
        residue_atoms,
        sort!(unique(contacting_atoms)),
        minimum_distances,
    )
end

function binding_site_summary(structure::StructureData, site::BindingSite)
    types = Dict(r.key => r.molecule_type for r in residue_records(structure))
    chains = countmap(k.chain_id for k in site.residue_keys)
    Dict{String,Any}(
        "ligand" => site.ligand.identifier,
        "cutoff_angstrom" => site.cutoff_angstrom,
        "contacting_residues" => length(site.residue_keys),
        "contacting_atoms" => length(site.contacting_atom_indices),
        "rna_residues" => count(k -> get(types, k, :other) === :rna, site.residue_keys),
        "protein_residues" =>
            count(k -> get(types, k, :other) === :protein, site.residue_keys),
        "chain_contributions" => Dict(string(k) => v for (k, v) in chains),
        "minimum_distance_angstrom" =>
            isempty(site.minimum_distances) ? nothing :
            minimum(values(site.minimum_distances)),
    )
end

"""Export a site as a PyMOL or ChimeraX residue-selection expression."""
function export_selection(site::BindingSite, path::AbstractString; format::Symbol = :pymol)
    isempty(site.residue_keys) &&
        throw(ArgumentError("cannot export an empty binding site"))
    expressions = if format === :pymol
        [
            "(chain $(k.chain_id) and resi $(k.number)$(k.insertion_code == ' ' ? "" : k.insertion_code))"
            for k in site.residue_keys
        ]
    elseif format === :chimerax
        [
            "/$(k.chain_id):$(k.number)$(k.insertion_code == ' ' ? "" : k.insertion_code)"
            for k in site.residue_keys
        ]
    else
        throw(ArgumentError("format must be :pymol or :chimerax"))
    end
    ispath(path) && throw(ArgumentError("selection output already exists: $path"))
    open(path, "w") do io
        if format === :pymol
            println(io, "select binding_site, ", join(expressions, " or "))
        else
            println(io, "select ", join(expressions, " "))
        end
    end
    path
end
