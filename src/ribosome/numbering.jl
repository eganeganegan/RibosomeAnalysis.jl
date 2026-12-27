# Trace all optimal paths without enumerating alignments. Keep a query
# position only when every optimal path assigns the same position to it.
function _rrna_positions(reference, query)
    trace = _alignment_trace(collect(reference), collect(query))
    n, m = length(reference), length(query)
    mapped = fill(-1, n) # -1 unseen, 0 gap, positive sequence index, -2 ambiguous
    reachable = falses(size(trace))
    reachable[end, end] = true
    for j = m:-1:0, i = n:-1:0
        reachable[i+1, j+1] || continue
        directions = trace[i+1, j+1]
        if directions & 1 != 0
            reachable[i, j] = true
            mapped[i] = mapped[i] in (-1, j) ? j : -2
        end
        if directions & 2 != 0
            reachable[i, j+1] = true
            mapped[i] = mapped[i] in (-1, 0) ? 0 : -2
        end
        directions & 4 != 0 && (reachable[i+1, j] = true)
    end
    mapped
end

function _rrna_mapping(kind, reference, query, alignment)
    if alignment === :auto
        alignment =
            query != reference && haskey(_BUNDLED_ALIGNMENTS[kind], query) ? :rfam :
            :sequence
    end
    if alignment === :sequence
        if reference == query
            return 1:length(reference), fill(missing, length(reference)), :sequence
        end
        positions = _rrna_positions(reference, query)
        mapped =
            Union{Int,Symbol}[j < 0 ? :ambiguous : j == 0 ? :gap : j for j in positions]
        return mapped, fill(missing, length(reference)), :sequence
    end
    if alignment === :rfam
        alignment = get(_BUNDLED_ALIGNMENTS[kind], query, nothing)
        isnothing(alignment) &&
            throw(ArgumentError("No bundled Rfam alignment for this sequence"))
    end
    alignment isa RrnaAlignment ||
        throw(ArgumentError("Expected :auto, :sequence, :rfam or an RrnaAlignment"))
    mapped, columns = _aligned_positions(alignment, reference, query)
    source = isnothing(alignment.rf) ? :curated : :rfam
    mapped, columns, source
end

function _rrna_table()
    DataFrame(
        model_id = Int[],
        author_chain_id = String[],
        label_chain_id = String[],
        kind = Symbol[],
        sequence_source = Symbol[],
        mapping_source = Symbol[],
        rfam_position = Union{Missing,Int}[],
        ecoli_position = Int[],
        ecoli_base = Char[],
        sequence_position = Union{Missing,Int}[],
        label_seq_id = Union{Missing,Int}[],
        query_base = Union{Missing,Char}[],
        author_residue_number = Union{Missing,Int}[],
        insertion_code = Union{Missing,Char}[],
        residue_name = Union{Missing,String}[],
        status = Symbol[],
    )
end

"""
    map_rrna_positions(component; positions=nothing, alignment=:auto)

Map E. coli rrnB positions to a single rRNA component. Return one row per
requested reference position, in the requested order, or the full reference
when omitted. Alignment uses the deposited canonical sequence when available.
The author residue number and insertion code are reported only for modeled
residues. Ambiguous alignment positions and gaps have no assigned residue.
The default uses a bundled Rfam alignment when the query matches a bundled
sequence and differs from rrnB. Other sequences use global sequence alignment.
Use `:rfam` to require a bundled match, `:sequence` for sequence alignment,
or supply an `RrnaAlignment`. The
`mapping_source` column identifies the method. `rfam_position` counts model
consensus columns, excluding insertions. Reference insertions and positions
outside the query's model coverage have no assigned residue.
"""
function map_rrna_positions(
    component::RibosomeComponent;
    positions = nothing,
    alignment = :auto,
)
    reference = ecoli_rrna_reference(component.kind)
    query = component.sequence
    _check_rrna_query(component)
    requested =
        isnothing(positions) ? eachindex(reference) :
        positions isa Integer ? [positions] : collect(positions)
    all(i -> i isa Integer && 1 <= i <= length(reference), requested) || throw(
        ArgumentError("Reference positions must be integers in 1:$(length(reference))"),
    )
    rows = _rrna_table()
    mapping, columns, source = _rrna_mapping(component.kind, reference, query, alignment)
    for i in requested
        assignment = mapping[i]
        j = assignment isa Int ? assignment : missing
        key = ismissing(j) ? missing : component.residues[j]
        base = ismissing(j) ? missing : query[j]
        status = if assignment isa Symbol
            assignment
        elseif ismissing(key)
            :unobserved
        elseif base == 'N'
            :unknown_base
        elseif base == reference[i]
            :match
        else
            :substitution
        end
        push!(
            rows,
            (
                component.model_id,
                component.author_chain_id,
                component.label_chain_id,
                component.kind,
                component.sequence_source,
                source,
                columns[i],
                i,
                reference[i],
                j,
                component.sequence_source == :mmcif ? j : missing,
                base,
                ismissing(key) ? missing : key.number,
                ismissing(key) ? missing : key.insertion_code,
                ismissing(key) ? missing : key.name,
                status,
            ),
        )
    end
    rows
end

"""
    ribosome_landmarks(structure; model_id=nothing, alignment=:auto)

Locate selected rRNA landmarks in each observed 16S and 23S copy using E. coli
rrnB numbering. The result carries the same mapping statuses as
`map_rrna_positions` and a `landmark` column. The exit-tunnel landmarks mark
the macrolide site. They do not trace the full tunnel or establish drug binding.
"""
function ribosome_landmarks(
    structure::StructureData;
    model_id::Union{Nothing,Int} = nothing,
    alignment::Symbol = :auto,
)
    result = _rrna_table()
    result.landmark = Symbol[]
    for component in identify_ribosome_components(structure; model_id)
        if component.kind == :rRNA_16S
            map = map_rrna_positions(component; positions = [530, 1492, 1493], alignment)
            map.landmark = fill(:decoding_center, nrow(map))
        elseif component.kind == :rRNA_23S
            map = map_rrna_positions(
                component;
                positions = [2451, 2506, 2585, 2058, 2059],
                alignment,
            )
            map.landmark = [
                :peptidyl_transferase_center,
                :peptidyl_transferase_center,
                :peptidyl_transferase_center,
                :exit_tunnel_macrolide_site,
                :exit_tunnel_macrolide_site,
            ]
        else
            continue
        end
        append!(result, map)
    end
    result
end
