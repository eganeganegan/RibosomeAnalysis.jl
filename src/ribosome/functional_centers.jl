"""
    FunctionalCenter

A geometric selection around one set of mapped rRNA landmarks. `anchors` is
the reference mapping table for one chain copy. `anchor_atom_indices` are
the atoms used to measure distances. `residues` has one row per selected
residue, with its `residue_key`, `label_chain_id`, `label_seq_id`, minimum
distance in Å, complete `atom_indices` and in-range `contacting_atom_indices`.
The two index vectors on the selection itself are the sorted unions of the
corresponding residue columns. All indices refer to the input structure.
"""
struct FunctionalCenter
    landmark::Symbol
    cutoff_angstrom::Float64
    anchors::DataFrame
    anchor_atom_indices::Vector{Int}
    residues::DataFrame
    atom_indices::Vector{Int}
    contacting_atom_indices::Vector{Int}
end

function _center_residues(structure, distances, excluded)
    # An author chain may contain multiple deposited polymers or ligands.
    # Include the label chain when grouping atoms into complete residues.
    identity_of(i) = (residue_key(structure.atoms[i]), structure.atoms[i].label_chain_id)
    selected = Set(identity_of(i) for i in keys(distances))
    setdiff!(selected, excluded)
    groups = Dict(id => Int[] for id in selected)
    for i in eachindex(structure.atoms)
        id = identity_of(i)
        haskey(groups, id) && push!(groups[id], i)
    end
    rows = DataFrame(
        residue_key = ResidueKey[],
        label_chain_id = String[],
        label_seq_id = Union{Missing,Int}[],
        minimum_distance_angstrom = Float64[],
        atom_indices = Vector{Int}[],
        contacting_atom_indices = Vector{Int}[],
    )
    for (key, label) in sort!(collect(selected))
        indices = groups[(key, label)]
        contacts = filter(i -> haskey(distances, i), indices)
        push!(
            rows,
            (
                key,
                label,
                structure.atoms[first(indices)].label_residue_number,
                minimum(distances[i] for i in contacts),
                indices,
                contacts,
            ),
        )
    end
    rows
end

"""
    select_functional_center(structure, landmark; chain_id=nothing, label_chain_id=nothing,
                             model_id=nothing, cutoff=5.0, alignment=:auto,
                             include_anchors=false, include_hydrogen=false)

Select the residues within `cutoff` Å of any mapped anchor atom for one
`:decoding_center`, `:peptidyl_transferase_center` or `:exit_tunnel_macrolide_site`.
Use the rRNA author `chain_id`, label chain ID and/or model ID to identify a
unique copy. The mapping accepts the same alignment options as
`map_rrna_positions`. Every anchor must have coordinates.

The search includes all residue types in that model, including ligands.
By default it excludes the anchor residues and uses heavy atoms on both
sides of the distance calculation. Complete selected residues retain all
their atoms. Set `include_anchors=true` to include the mapped residues too.
"""
function select_functional_center(
    structure::StructureData,
    landmark::Symbol;
    chain_id::Union{Nothing,AbstractString} = nothing,
    label_chain_id::Union{Nothing,AbstractString} = nothing,
    model_id::Union{Nothing,Int} = nothing,
    cutoff::Real = 5.0,
    alignment = :auto,
    include_anchors::Bool = false,
    include_hydrogen::Bool = false,
)
    component =
        _center_component(structure, landmark, cutoff, chain_id, label_chain_id, model_id)
    positions = _RIBOSOME_LANDMARKS[landmark].positions
    anchors = map_rrna_positions(component; positions, alignment)
    _select_center(
        structure,
        component,
        landmark,
        anchors,
        cutoff,
        include_anchors,
        include_hydrogen,
    )
end

function _center_component(structure, landmark, cutoff, chain_id, label_chain_id, model_id)
    haskey(_RIBOSOME_LANDMARKS, landmark) || throw(
        ArgumentError(
            "Unknown landmark $landmark. Choose from $(keys(_RIBOSOME_LANDMARKS))",
        ),
    )
    isfinite(cutoff) && cutoff > 0 ||
        throw(ArgumentError("cutoff must be finite and positive"))
    spec = _RIBOSOME_LANDMARKS[landmark]
    copies = filter(identify_ribosome_components(structure; model_id)) do c
        c.kind == spec.kind &&
            (isnothing(chain_id) || c.author_chain_id == chain_id) &&
            (isnothing(label_chain_id) || c.label_chain_id == label_chain_id)
    end
    isempty(copies) &&
        throw(ArgumentError("No $(spec.kind) copy matches the supplied identifiers"))
    length(copies) == 1 || throw(
        ArgumentError(
            "Multiple $(spec.kind) copies match. Specify chain_id, label_chain_id or model_id.",
        ),
    )
    only(copies)
end

function _select_center(
    structure,
    component,
    landmark,
    anchors,
    cutoff,
    include_anchors,
    include_hydrogen,
)
    for row in eachrow(anchors)
        ismissing(row.author_residue_number) && throw(
            ArgumentError(
                "Cannot select $landmark: rrnB position $(row.ecoli_position) is $(row.status)",
            ),
        )
    end
    anchor_keys = Set(component.residues[i] for i in anchors.sequence_position)
    source = filter(component.atom_indices) do i
        atom = structure.atoms[i]
        residue_key(atom) in anchor_keys &&
            (include_hydrogen || uppercase(atom.element) != "H")
    end
    all(key -> any(i -> residue_key(structure.atoms[i]) == key, source), anchor_keys) ||
        throw(ArgumentError("An anchor residue has no eligible atoms"))
    distances = _contact_distances(
        structure,
        source,
        cutoff,
        include_hydrogen;
        model_id = component.model_id,
    )
    excluded =
        include_anchors ? [] : [(key, component.label_chain_id) for key in anchor_keys]
    rows = _center_residues(structure, distances, excluded)
    FunctionalCenter(
        landmark,
        Float64(cutoff),
        anchors,
        source,
        rows,
        sort!(reduce(vcat, rows.atom_indices; init = Int[])),
        sort!(reduce(vcat, rows.contacting_atom_indices; init = Int[])),
    )
end
