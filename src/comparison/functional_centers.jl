function _mapped_center(structure, landmark, cutoff, chain, label, model, alignment)
    component = _center_component(structure, landmark, cutoff, chain, label, model)
    mapping = map_rrna_positions(component; alignment)
    positions = _RIBOSOME_LANDMARKS[landmark].positions
    anchors = mapping[collect(positions), :]
    center = _select_center(structure, component, landmark, anchors, cutoff, true, false)

    (; component, mapping, center)
end

function _center_copy(structure, landmark, cutoff, chain, label, model, alignment)
    (; component, mapping, center) =
        _mapped_center(structure, landmark, cutoff, chain, label, model, alignment)
    # Preserve original indices and restrict the fit to the selected polymer copy.
    groups = Dict{ResidueKey,Vector{Int}}()
    for i in component.atom_indices
        push!(get!(groups, residue_key(structure.atoms[i]), Int[]), i)
    end
    selected = Set(
        row.residue_key for row in eachrow(center.residues) if
        row.label_chain_id == component.label_chain_id && haskey(groups, row.residue_key)
    )
    atoms = Dict(
        key => _atom_by_name(structure, ResidueRecord(key, indices, :rna)) for
        (key, indices) in groups
    )
    keys_by_position =
        [ismissing(i) ? missing : component.residues[i] for i in mapping.sequence_position]
    in_center = Union{Missing,Bool}[
        ismissing(k) ? missing : k in selected for k in keys_by_position
    ]
    (; center, mapping, atoms, keys_by_position, in_center, count = length(selected))
end

function _center_fit(reference, target, ranges, mask, center_indices)
    indices = collect(Iterators.flatten(ranges[mask]))
    n = length(indices)
    left = reference[:, indices]
    right = target[:, indices]
    displacement = Vector{Union{Missing,Float64}}(missing, length(ranges))
    unavailable = (
        fit_atoms = n,
        fit_rmsd_angstrom = missing,
        center_rmsd_angstrom = missing,
        rotation = missing,
        translation = missing,
    )
    if n < 3
        return (; status = :insufficient_atoms, unavailable...), displacement
    end
    covariance = (left .- mean(left; dims = 2)) * (right .- mean(right; dims = 2))'
    if rank(covariance) < 2
        return (; status = :degenerate, unavailable...), displacement
    end
    rotation, translation, fit_rmsd = kabsch(left, right)
    fitted = apply_transform(target, rotation, translation)
    center_rmsd =
        isempty(center_indices) ? missing :
        rmsd(reference[:, center_indices], fitted[:, center_indices])
    for (i, r) in enumerate(ranges)
        isempty(r) && continue
        displacement[i] = rmsd(view(reference, :, r), view(fitted, :, r))
    end
    (;
        status = :ok,
        fit_atoms = n,
        fit_rmsd_angstrom = fit_rmsd,
        center_rmsd_angstrom = center_rmsd,
        rotation,
        translation,
    ),
    displacement
end

"""
    compare_functional_centers(reference, target, landmark; reference_chain=nothing,
        target_chain=nothing, cutoff=5.0, alignment=:auto, atom_names=("P", "C4'", "C3'", "O3'"))

Compare one rRNA copy per structure at shared rrnB positions. Use
`reference_label_chain_id`, `target_label_chain_id`, `reference_model_id` and
`target_model_id` to resolve ambiguous copies. Each side can override
`alignment` with `reference_alignment` or `target_alignment`.

Return a named tuple with both center selections (including anchors), a
`residues` table and a `fits` table. The global, local and anchor fits use
the full mapped rRNA copy, its shared neighborhood and its landmarks,
respectively. All three measure center RMSD on the same shared atoms.
Displacements are per-residue RMS distances after each fit, in Å.
Indices refer to the original inputs. Unavailable fits have missing metrics.

`matched_residues` counts shared center positions with a common requested
atom. `correspondence_coverage` divides this count by the larger of the two
selected rRNA residue counts, including unmapped neighbors. Other chains
and ligands remain in the selections but do not enter the fits or coverage.
"""
function compare_functional_centers(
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
    alignment = :auto,
    reference_alignment = alignment,
    target_alignment = alignment,
    atom_names = ("P", "C4'", "C3'", "O3'"),
)
    names =
        atom_names isa AbstractString ? [String(atom_names)] :
        unique(string.(collect(atom_names)))
    (isempty(names) || any(isempty, names)) &&
        throw(ArgumentError("Provide at least one atom name"))
    left = _center_copy(
        reference,
        landmark,
        cutoff,
        reference_chain,
        reference_label_chain_id,
        reference_model_id,
        reference_alignment,
    )
    right = _center_copy(
        target,
        landmark,
        cutoff,
        target_chain,
        target_label_chain_id,
        target_model_id,
        target_alignment,
    )
    residues = _paired_rrna_table(left.mapping, right.mapping)
    residues.reference_in_center = left.in_center
    residues.target_in_center = right.in_center
    residues.is_anchor =
        in.(residues.ecoli_position, Ref(_RIBOSOME_LANDMARKS[landmark].positions))
    shared = coalesce.(left.in_center, false) .& coalesce.(right.in_center, false)

    # Each range addresses the same rrnB position in the two coordinate matrices.
    ref_indices, target_indices = Int[], Int[]
    ranges = UnitRange{Int}[]
    for i in eachindex(residues.ecoli_position)
        start = length(ref_indices) + 1
        if residues.both_observed[i]
            a = left.atoms[left.keys_by_position[i]]
            b = right.atoms[right.keys_by_position[i]]
            for name in names
                haskey(a, name) && haskey(b, name) || continue
                push!(ref_indices, a[name])
                push!(target_indices, b[name])
            end
        end
        push!(ranges, start:length(ref_indices))
    end
    residues.reference_atom_indices = [ref_indices[r] for r in ranges]
    residues.target_atom_indices = [target_indices[r] for r in ranges]
    residues.matched_atoms = length.(ranges)
    ref_xyz = coordinates(reference, ref_indices)
    target_xyz = coordinates(target, target_indices)
    center_indices = collect(Iterators.flatten(ranges[shared]))
    fits = DataFrame()
    for (scope, mask) in (
        (:global, residues.both_observed),
        (:local, shared),
        (:anchors, residues.is_anchor),
    )
        fit, distances = _center_fit(ref_xyz, target_xyz, ranges, mask, center_indices)
        push!(fits, (; scope, fit...); cols = :union, promote = true)
        residues[!, Symbol(scope, "_displacement_angstrom")] = distances
    end
    matched_residues = count(shared .& (residues.matched_atoms .> 0))
    (;
        reference_center = left.center,
        target_center = right.center,
        residues,
        fits,
        matched_atoms = length(center_indices),
        matched_residues,
        reference_residues = left.count,
        target_residues = right.count,
        correspondence_coverage = matched_residues / max(left.count, right.count),
    )
end
