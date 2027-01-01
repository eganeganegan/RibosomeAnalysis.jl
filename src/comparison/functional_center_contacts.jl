# An author residue key can occur in several label chains in one model.
const _CenterID = Tuple{ResidueKey,String}
_center_id(atom) = (residue_key(atom), atom.label_chain_id)

function _contact_side(structure, landmark, cutoff, chain, label, model, alignment, extra)
    (; component, mapping, center) =
        _mapped_center(structure, landmark, cutoff, chain, label, model, alignment)
    selected = Set((r.residue_key, r.label_chain_id) for r in eachrow(center.residues))
    mapped = Union{Missing,_CenterID}[]
    for i in mapping.sequence_position
        key = ismissing(i) ? missing : component.residues[i]
        push!(mapped, ismissing(key) ? missing : (key, component.label_chain_id))
    end
    # Keep coordinates outside the cutoff to distinguish motion from missing data.
    mapped_ids = Set(skipmissing(mapped))
    wanted = union(selected, mapped_ids, extra)
    groups = Dict{_CenterID,Vector{Int}}()
    for (i, atom) in enumerate(structure.atoms)
        atom.model_id == component.model_id || continue
        id = _center_id(atom)
        id in wanted && push!(get!(groups, id, Int[]), i)
    end
    for id in extra
        haskey(groups, id) || throw(ArgumentError("Unknown residue in selected model: $id"))
        id in mapped_ids && throw(ArgumentError("Cannot override an rrnB assignment: $id"))
    end
    (; structure, center, selected, mapped, mapping, groups)
end

function _contact_endpoint(side, id)
    ismissing(id) && return (missing, missing, Int[])
    indices = side.groups[id]
    atoms = side.structure.atoms
    kind = _molecule_type(atoms, indices)
    heavy = filter(i -> uppercase(atoms[i].element) != "H", indices)
    (kind, id in side.selected, heavy)
end

function _contact_residues(left, right, residue_map)
    rows = DataFrame(
        id = Int[],
        ecoli_position = Union{Missing,Int}[],
        correspondence = Symbol[],
        reference_status = Union{Missing,Symbol}[],
        target_status = Union{Missing,Symbol}[],
        reference_id = Union{Missing,_CenterID}[],
        target_id = Union{Missing,_CenterID}[],
        reference_type = Union{Missing,Symbol}[],
        target_type = Union{Missing,Symbol}[],
        reference_in_center = Union{Missing,Bool}[],
        target_in_center = Union{Missing,Bool}[],
        reference_atoms = Vector{Int}[],
        target_atoms = Vector{Int}[],
    )
    remaining_left = copy(left.selected)
    remaining_right = copy(right.selected)
    function add(a, b, pos, source)
        a in left.selected || b in right.selected || return
        kind_a, in_a, atoms_a = _contact_endpoint(left, a)
        kind_b, in_b, atoms_b = _contact_endpoint(right, b)
        status_a = ismissing(pos) ? missing : left.mapping.status[pos]
        status_b = ismissing(pos) ? missing : right.mapping.status[pos]
        push!(
            rows,
            (
                nrow(rows) + 1,
                pos,
                source,
                status_a,
                status_b,
                a,
                b,
                kind_a,
                kind_b,
                in_a,
                in_b,
                atoms_a,
                atoms_b,
            ),
        )
        delete!(remaining_left, a)
        delete!(remaining_right, b)
    end
    for i in eachindex(left.mapped)
        add(left.mapped[i], right.mapped[i], i, :rrnB)
    end
    for a in sort!(collect(keys(residue_map)))
        add(a, residue_map[a], missing, :explicit)
    end
    for a in sort!(collect(remaining_left))
        add(a, missing, missing, :unpaired)
    end
    for b in sort!(collect(remaining_right))
        add(missing, b, missing, :unpaired)
    end
    rows
end

# Enumerate each unordered residue pair once even if several atom pairs touch.
function _center_edges(structure, groups, membership, cutoff)
    owners = Int[]
    indices = Int[]
    for i in eachindex(groups)
        membership[i] === true || continue
        append!(indices, groups[i])
        append!(owners, fill(i, length(groups[i])))
    end
    edges = Set{Tuple{Int,Int}}()
    isempty(indices) && return edges
    xyz = coordinates(structure, indices)
    tree = KDTree(xyz)
    for (i, point) in enumerate(eachcol(xyz))
        for j in inrange(tree, point, cutoff)
            owners[i] < owners[j] && push!(edges, (owners[i], owners[j]))
        end
    end
    edges
end

function _pair_distance(atoms, a, b)
    (isempty(a) || isempty(b)) && return missing
    minimum(norm(atoms[i].position - atoms[j].position) for i in a for j in b)
end

# A changed contact needs a contacting atom pair whose names can be checked
# on the other side. Missing atoms alone must not create gains or losses.
function _supported_change(atoms, a, b, other, c, d, cutoff)
    names_c = Set(other[i].name for i in c)
    names_d = Set(other[j].name for j in d)
    any(
        atoms[i].name in names_c &&
            atoms[j].name in names_d &&
            norm(atoms[i].position - atoms[j].position) <= cutoff for i in a for j in b
    )
end

function _center_contact_table(reference, target, residues, cutoff)
    left, right = residues.reference_atoms, residues.target_atoms
    edges = _center_edges(reference, left, residues.reference_in_center, cutoff)
    union!(edges, _center_edges(target, right, residues.target_in_center, cutoff))
    rows = DataFrame(
        residue_1 = Int[],
        residue_2 = Int[],
        ecoli_position_1 = Union{Missing,Int}[],
        ecoli_position_2 = Union{Missing,Int}[],
        change = Symbol[],
        reason = Symbol[],
        reference_distance_angstrom = Union{Missing,Float64}[],
        target_distance_angstrom = Union{Missing,Float64}[],
        distance_change_angstrom = Union{Missing,Float64}[],
    )
    a, b = reference.atoms, target.atoms
    for (i, j) in sort!(collect(edges))
        x = _pair_distance(a, left[i], left[j])
        y = _pair_distance(b, right[i], right[j])
        change, reason = if ismissing(x) || ismissing(y)
            absent =
                ismissing(residues.reference_id[i]) ||
                ismissing(residues.target_id[i]) ||
                ismissing(residues.reference_id[j]) ||
                ismissing(residues.target_id[j])
            (:unresolved, absent ? :missing_counterpart : :no_heavy_atoms)
        elseif x <= cutoff && y <= cutoff
            (:conserved, :observed)
        elseif x <= cutoff &&
               _supported_change(a, left[i], left[j], b, right[i], right[j], cutoff)
            (:lost, :observed)
        elseif y <= cutoff &&
               _supported_change(b, right[i], right[j], a, left[i], left[j], cutoff)
            (:gained, :observed)
        else
            (:unresolved, :missing_atom_names)
        end
        push!(
            rows,
            (
                i,
                j,
                residues.ecoli_position[i],
                residues.ecoli_position[j],
                change,
                reason,
                x,
                y,
                y - x,
            ),
        )
    end
    rows
end

"""
    compare_functional_center_contacts(reference, target, landmark;
        cutoff=5.0, contact_cutoff=4.0, residue_map=Dict(), ...)

Compare unordered heavy-atom residue contacts in two functional centers.
Use the chain, label, model and alignment keywords of [`compare_functional_centers`](@ref).
`cutoff` selects the neighborhoods including anchors. A pair enters the table
if both residues are in one neighborhood and their minimum distance is at
most `contact_cutoff` Å there. Measure its distance on both sides even if
a counterpart lies outside the other neighborhood.

Pair the selected rRNA copies by rrnB position. For other residues supply
a one-to-one `residue_map` from reference to target `(ResidueKey, label_chain_id)`
tuples. Unpaired contacts stay unresolved. A gain or loss requires an
observed contacting atom pair with both names present on the opposite side.

Return `contacts`, a `residues` lookup indexed by the two endpoint IDs,
`counts`, both selections and the contact cutoff. Distances are in Å and
changes are target minus reference. Adjacent and covalently linked residues
are included. These are geometric contacts.
"""
function compare_functional_center_contacts(
    reference::StructureData,
    target::StructureData,
    landmark::Symbol;
    reference_chain = nothing,
    target_chain = nothing,
    reference_label_chain_id = nothing,
    target_label_chain_id = nothing,
    reference_model_id = nothing,
    target_model_id = nothing,
    cutoff::Real = 5.0,
    contact_cutoff::Real = 4.0,
    alignment = :auto,
    reference_alignment = alignment,
    target_alignment = alignment,
    residue_map::AbstractDict = Dict{_CenterID,_CenterID}(),
)
    radius = Float64(contact_cutoff)
    isfinite(radius) && radius > 0 ||
        throw(ArgumentError("contact_cutoff must be finite and positive"))
    all(
        id -> id isa _CenterID,
        Iterators.flatten((keys(residue_map), values(residue_map))),
    ) || throw(ArgumentError("Expected (ResidueKey, label_chain_id) tuples"))
    allunique(values(residue_map)) || throw(ArgumentError("residue_map must be one-to-one"))
    left = _contact_side(
        reference,
        landmark,
        cutoff,
        reference_chain,
        reference_label_chain_id,
        reference_model_id,
        reference_alignment,
        keys(residue_map),
    )
    right = _contact_side(
        target,
        landmark,
        cutoff,
        target_chain,
        target_label_chain_id,
        target_model_id,
        target_alignment,
        values(residue_map),
    )
    residues = _contact_residues(left, right, residue_map)
    contacts = _center_contact_table(reference, target, residues, radius)
    counts = (;
        conserved = count(==(:conserved), contacts.change),
        gained = count(==(:gained), contacts.change),
        lost = count(==(:lost), contacts.change),
        unresolved = count(==(:unresolved), contacts.change),
    )
    (;
        contacts,
        residues,
        counts,
        reference_center = left.center,
        target_center = right.center,
        contact_cutoff_angstrom = radius,
    )
end
