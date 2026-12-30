const RESIDUE_SYMBOL = Dict(
    "ALA" => 'A',
    "ARG" => 'R',
    "ASN" => 'N',
    "ASP" => 'D',
    "CYS" => 'C',
    "GLN" => 'Q',
    "GLU" => 'E',
    "GLY" => 'G',
    "HIS" => 'H',
    "ILE" => 'I',
    "LEU" => 'L',
    "LYS" => 'K',
    "MET" => 'M',
    "PHE" => 'F',
    "PRO" => 'P',
    "SER" => 'S',
    "THR" => 'T',
    "TRP" => 'W',
    "TYR" => 'Y',
    "VAL" => 'V',
    "A" => 'A',
    "C" => 'C',
    "G" => 'G',
    "U" => 'U',
    "I" => 'I',
)

function kabsch(reference::AbstractMatrix, mobile::AbstractMatrix)
    size(reference) == size(mobile) ||
        throw(DimensionMismatch("coordinate matrices must have equal shape"))
    size(reference, 1) == 3 || throw(DimensionMismatch("coordinates must have shape 3 × N"))
    size(reference, 2) >= 3 ||
        throw(ArgumentError("at least three corresponding atoms are required"))
    reference_center = vec(mean(reference; dims = 2))
    mobile_center = vec(mean(mobile; dims = 2))
    x = mobile .- mobile_center
    y = reference .- reference_center
    decomposition = svd(x * y')
    correction = Diagonal([1.0, 1.0, sign(det(decomposition.V * decomposition.U'))])
    rotation = decomposition.V * correction * decomposition.U'
    translation = reference_center - rotation * mobile_center
    fitted = rotation * mobile .+ translation
    value = sqrt(sum(abs2, fitted - reference) / size(reference, 2))
    rotation, translation, value
end

apply_transform(
    xyz::AbstractMatrix,
    rotation::AbstractMatrix,
    translation::AbstractVector,
) = rotation * xyz .+ translation

function rmsd(reference::AbstractMatrix, target::AbstractMatrix; superimpose::Bool = false)
    size(reference) == size(target) ||
        throw(DimensionMismatch("coordinate matrices must have equal shape"))
    if superimpose
        _, _, value = kabsch(reference, target)
        value
    else
        sqrt(sum(abs2, reference - target) / size(reference, 2))
    end
end

function _alignment_trace(
    a::AbstractVector,
    b::AbstractVector;
    match = 2,
    mismatch = -1,
    gap = -2,
)
    n, m = length(a), length(b)
    # Store all optimal predecessors. The standard fit still takes the first
    # one, while residue numbering can flag equally scoring alternatives.
    previous = [i * gap for i = 0:n]
    current = similar(previous)
    trace = zeros(UInt8, n + 1, m + 1) # bits 1 diagonal, 2 up, 4 left
    trace[2:end, 1] .= 2
    trace[1, 2:end] .= 4
    for j = 1:m
        current[1] = j * gap
        for i = 1:n
            diagonal = previous[i] + (a[i] == b[j] ? match : mismatch)
            up = current[i] + gap
            left = previous[i+1] + gap
            best = max(diagonal, up, left)
            current[i+1] = best
            trace[i+1, j+1] =
                (best == diagonal ? 1 : 0) | (best == up ? 2 : 0) | (best == left ? 4 : 0)
        end
        previous, current = current, previous
    end
    trace
end

function _needleman_wunsch(a::AbstractVector, b::AbstractVector; kwargs...)
    trace = _alignment_trace(a, b; kwargs...)
    pairs = Tuple{Int,Int}[]
    i, j = length(a), length(b)
    while i > 0 || j > 0
        direction = trace[i+1, j+1]
        if direction & 1 != 0
            push!(pairs, (i, j))
            i -= 1
            j -= 1
        elseif direction & 2 != 0
            i -= 1
        else
            j -= 1
        end
    end
    reverse!(pairs)
end

function _comparison_records(structure, model_id, side)
    records = residue_records(structure)
    if isnothing(model_id)
        length(unique(r.key.model_id for r in records)) == 1 ||
            throw(ArgumentError("Expected one $side model. Specify $(side)_model_id."))
    else
        filter!(r -> r.key.model_id == model_id, records)
        isempty(records) && throw(ArgumentError("No $side model $model_id"))
    end
    records
end

_is_polymer(r) = r.molecule_type in (:rna, :protein)

function _polymer_residues(structure, records, chain_id)
    chain = [r for r in records if r.key.chain_id == chain_id && _is_polymer(r)]
    labels = Set(structure.atoms[i].label_chain_id for r in chain for i in r.atom_indices)
    length(labels) <= 1 || throw(
        ArgumentError(
            "Author chain $(repr(chain_id)) contains multiple polymer label chains. Select a single copy before alignment.",
        ),
    )
    chain
end

function _polymer_chain_types(records)
    result = Dict{String,Set{Symbol}}()
    for residue in records
        _is_polymer(residue) || continue
        push!(get!(result, residue.key.chain_id, Set{Symbol}()), residue.molecule_type)
    end
    return result
end

function _residue_alignment_token(residue::ResidueRecord)
    name = uppercase(residue.key.name)
    symbol = get(RESIDUE_SYMBOL, name, 'X')
    identity = symbol == 'X' ? name : string(symbol)
    (residue.molecule_type, identity)
end

function _normalize_chain_map(
    chain_map::AbstractDict,
    reference_types::Dict{String,Set{Symbol}},
    target_types::Dict{String,Set{Symbol}},
)
    mapping = Dict{String,String}()
    used_targets = Set{String}()
    for (raw_reference, raw_target) in chain_map
        reference_chain = string(raw_reference)
        target_chain = string(raw_target)
        haskey(mapping, reference_chain) && throw(
            ArgumentError(
                "chain_map contains reference chain $(repr(reference_chain)) more than once after converting chain IDs to strings",
            ),
        )
        haskey(reference_types, reference_chain) || throw(
            ArgumentError(
                "chain_map reference chain $(repr(reference_chain)) has no RNA or protein residues",
            ),
        )
        haskey(target_types, target_chain) || throw(
            ArgumentError(
                "chain_map target chain $(repr(target_chain)) has no RNA or protein residues",
            ),
        )
        target_chain in used_targets && throw(
            ArgumentError(
                "chain_map must be one-to-one; target chain $(repr(target_chain)) is mapped more than once",
            ),
        )
        if reference_types[reference_chain] != target_types[target_chain]
            reference_label =
                join(sort!(string.(collect(reference_types[reference_chain]))), "/")
            target_label = join(sort!(string.(collect(target_types[target_chain]))), "/")
            throw(
                ArgumentError(
                    "chain_map pairs incompatible polymer types for $(repr(reference_chain)) => $(repr(target_chain)): reference is $reference_label, target is $target_label",
                ),
            )
        end
        mapping[reference_chain] = target_chain
        push!(used_targets, target_chain)
    end
    return mapping
end

"""
    match_residues(reference, target; chain_map=nothing, reference_model_id=nothing,
                   target_model_id=nothing)

Match RNA and protein residues by global sequence alignment within corresponding
chains. With no `chain_map`, identical chain IDs are paired only when their
polymer types agree. An explicit map must refer to existing polymer chains, be
one-to-one, and pair compatible polymer types.

Select one model per input when multiple models are present. A mapped author
chain must identify a single polymer label chain within its model.
Known residues are compared by their one-letter identity. Unrecognized or
modified residues match only when their case-normalized residue names agree.
Return matched residue pairs and the unmatched residue keys from both inputs.
"""
function match_residues(
    reference::StructureData,
    target::StructureData;
    chain_map::Union{Nothing,AbstractDict} = nothing,
    reference_model_id::Union{Nothing,Int} = nothing,
    target_model_id::Union{Nothing,Int} = nothing,
)
    ref_records = _comparison_records(reference, reference_model_id, "reference")
    target_records = _comparison_records(target, target_model_id, "target")
    _match_residues(reference, target, ref_records, target_records, chain_map)
end

function _match_residues(reference, target, ref_records, target_records, chain_map)
    reference_types = _polymer_chain_types(ref_records)
    target_types = _polymer_chain_types(target_records)
    ref_chains = sort!(collect(keys(reference_types)))
    mapping = if isnothing(chain_map)
        Dict(
            chain => chain for chain in ref_chains if
            haskey(target_types, chain) && reference_types[chain] == target_types[chain]
        )
    else
        _normalize_chain_map(chain_map, reference_types, target_types)
    end
    matched = Tuple{ResidueRecord,ResidueRecord}[]
    used_reference = Set{ResidueKey}()
    used_target = Set{ResidueKey}()
    for ref_chain in ref_chains
        haskey(mapping, ref_chain) || continue
        target_chain = mapping[ref_chain]
        a = _polymer_residues(reference, ref_records, ref_chain)
        b = _polymer_residues(target, target_records, target_chain)
        isempty(a) && continue
        isempty(b) && continue
        seq_a = _residue_alignment_token.(a)
        seq_b = _residue_alignment_token.(b)
        for (i, j) in _needleman_wunsch(seq_a, seq_b)
            seq_a[i] == seq_b[j] || continue
            push!(matched, (a[i], b[j]))
            push!(used_reference, a[i].key)
            push!(used_target, b[j].key)
        end
    end
    all_ref = Set(r.key for r in ref_records if _is_polymer(r))
    all_target = Set(r.key for r in target_records if _is_polymer(r))
    matched,
    sort!(collect(setdiff(all_ref, used_reference))),
    sort!(collect(setdiff(all_target, used_target)))
end

function _atom_by_name(structure::StructureData, residue::ResidueRecord)
    result = Dict{String,Int}()
    for i in residue.atom_indices
        name = structure.atoms[i].name
        if !haskey(result, name) ||
           structure.atoms[i].occupancy > structure.atoms[result[name]].occupancy
            result[name] = i
        end
    end
    result
end

function align_structures(
    reference::StructureData,
    target::StructureData;
    chain_map::Union{Nothing,AbstractDict} = nothing,
    atom_names::Union{Nothing,AbstractVector} = nothing,
    residue_pairs = nothing,
    reference_model_id::Union{Nothing,Int} = nothing,
    target_model_id::Union{Nothing,Int} = nothing,
)
    ref_records = _comparison_records(reference, reference_model_id, "reference")
    target_records = _comparison_records(target, target_model_id, "target")
    pairs, unmatched_ref, unmatched_target = if isnothing(residue_pairs)
        _match_residues(reference, target, ref_records, target_records, chain_map)
    else
        explicit = collect(residue_pairs)
        for (a, b) in explicit
            for (structure, r, records) in
                ((reference, a, ref_records), (target, b, target_records))
                r.key.model_id == first(records).key.model_id && all(
                    i -> residue_key(structure.atoms[i]) == r.key,
                    r.atom_indices,
                ) || throw(
                    ArgumentError("Residue pair does not belong to the selected model"),
                )
            end
        end
        (explicit, ResidueKey[], ResidueKey[])
    end
    _fit_residues(
        reference,
        target,
        ref_records,
        target_records,
        pairs,
        unmatched_ref,
        unmatched_target,
        atom_names,
    )
end

function _fit_residues(
    reference,
    target,
    ref_records,
    target_records,
    pairs,
    unmatched_ref,
    unmatched_target,
    atom_names,
)
    ref_indices, target_indices = Int[], Int[]
    for (ref_residue, target_residue) in pairs
        ref_atoms = _atom_by_name(reference, ref_residue)
        target_atoms = _atom_by_name(target, target_residue)
        defaults =
            ref_residue.molecule_type === :rna ? ["P", "C4'", "C3'", "O3'"] :
            ["N", "CA", "C"]
        names_to_use = isnothing(atom_names) ? defaults : string.(atom_names)
        for name in names_to_use
            haskey(ref_atoms, name) && haskey(target_atoms, name) || continue
            push!(ref_indices, ref_atoms[name])
            push!(target_indices, target_atoms[name])
        end
    end
    length(ref_indices) >= 3 || throw(
        ArgumentError(
            "fewer than three corresponding atoms were found; provide a chain or residue correspondence map",
        ),
    )
    rotation, translation, value =
        kabsch(coordinates(reference, ref_indices), coordinates(target, target_indices))
    reference_polymer_count = count(_is_polymer, ref_records)
    target_polymer_count = count(_is_polymer, target_records)
    denominator = max(reference_polymer_count, target_polymer_count)
    coverage = denominator == 0 ? 0.0 : length(pairs) / denominator
    AlignmentResult(
        rotation,
        translation,
        value,
        length(ref_indices),
        coverage,
        collect(zip(ref_indices, target_indices)),
        unmatched_ref,
        unmatched_target,
    )
end
