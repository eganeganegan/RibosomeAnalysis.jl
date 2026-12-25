"""
    RibosomeComponent

One observed polymer instance in a single model. The component retains both chain
namespaces, its deposited description, the classification evidence, and indices
into the original structure. For RNA, sequence positions correspond to entries
in `residues`, with missing entries for bases lacking modeled coordinates.
"""
struct RibosomeComponent
    model_id::Int
    author_chain_id::String
    label_chain_id::String
    entity_id::Union{Missing,String}
    description::String
    kind::Symbol
    subunit::Symbol
    evidence::Symbol
    atom_indices::Vector{Int}
    sequence::String
    residues::Vector{Union{Missing,ResidueKey}}
    sequence_source::Symbol
end

const _RRNA_REFERENCES = let
    references = Dict{Symbol,String}()
    for record in split(
        read(
            joinpath(@__DIR__, "..", "..", "data", "references", "ecoli_rrnB.fasta"),
            String,
        ),
        '>';
        keepempty = false,
    )
        header, sequence = split(record, '\n'; limit = 2)
        references[Symbol("rRNA_" * first(split(header)))] = join(split(sequence))
    end
    references
end

"""
    ecoli_rrna_reference(kind)

Return the 1-based RNA sequence from the E. coli rrnB operon (GenBank J01695.2)
for `:rRNA_16S`, `:rRNA_23S` or `:rRNA_5S`.
"""
function ecoli_rrna_reference(kind::Symbol)
    haskey(_RRNA_REFERENCES, kind) ||
        throw(ArgumentError("Expected :rRNA_16S, :rRNA_23S or :rRNA_5S"))
    _RRNA_REFERENCES[kind]
end

function _rna_kind(description, sequence)
    name = lowercase(description)
    occursin(r"\b(?:trna|transfer\s+rna)\b", name) && return :tRNA, :annotation
    occursin(r"\b(?:mrna|messenger\s+rna)\b", name) && return :mRNA, :annotation
    if occursin(r"\b(?:rrna|ribosomal\s+rna)\b", name)
        hits = [
            kind for (kind, pattern) in
            ((:rRNA_16S, r"\b16s\b"), (:rRNA_23S, r"\b23s\b"), (:rRNA_5S, r"\b5s\b")) if
            occursin(pattern, name)
        ]
        length(hits) == 1 && return only(hits), :annotation
        length(hits) > 1 && return :unknown_rna, :unresolved
    end
    # An unannotated RNA needs several distinct, non-overlapping sequence
    # matches. Length alone cannot distinguish mRNA, tRNA and rRNA fragments.
    length(sequence) >= 60 || return :unknown_rna, :unresolved
    words = Set(
        sequence[i:i+11] for
        i = 1:12:length(sequence)-11 if !occursin('N', sequence[i:i+11])
    )
    candidates = Symbol[]
    for (kind, reference) in _RRNA_REFERENCES
        length(sequence) <= 1.3 * length(reference) || continue
        matches = count(word -> occursin(word, reference), words)
        matches >= max(4, ceil(Int, 0.15 * fld(length(sequence), 12))) &&
            push!(candidates, kind)
    end
    length(candidates) == 1 ? (only(candidates), :sequence) : (:unknown_rna, :unresolved)
end

function _protein_kind(description)
    name = lowercase(description)
    occursin(r"\bribosomal\s+protein\b", name) ||
        return :other_protein, :unassigned, :unresolved
    small = occursin(r"\b(?:30s|small subunit|[ub]?s\d+)\b", name)
    large = occursin(r"\b(?:50s|large subunit|[ub]?l\d+)\b", name)
    subunit = small == large ? :unassigned : small ? :small : :large
    :ribosomal_protein, subunit, :annotation
end

function _rna_sequence(structure, indices, canonical)
    observed = Dict{ResidueKey,Union{Missing,Int}}()
    for i in indices
        atom = structure.atoms[i]
        key = residue_key(atom)
        position = atom.label_residue_number
        isequal(get(observed, key, position), position) ||
            throw(ArgumentError("Conflicting label sequence positions for $key"))
        observed[key] = position
    end
    if !isempty(canonical) && all(!ismissing, values(observed))
        residues = Vector{Union{Missing,ResidueKey}}(missing, length(canonical))
        for (key, position) in observed
            1 <= position <= length(canonical) ||
                throw(ArgumentError("label_seq_id outside canonical polymer sequence"))
            ismissing(residues[position]) || throw(
                ArgumentError("Multiple residues at label sequence position $position"),
            )
            residues[position] = key
        end
        return replace(canonical, 'X' => 'N', 'T' => 'U'), residues, :mmcif
    end
    # With no deposited sequence, retain insertion codes and align only the
    # observed residues. Never use the author number as the sequence offset.
    keys_sorted = sort!(collect(keys(observed)))
    sequence =
        join(key.name in ("A", "C", "G", "U") ? key.name : "N" for key in keys_sorted)
    sequence, Vector{Union{Missing,ResidueKey}}(keys_sorted), :observed
end

"""
    identify_ribosome_components(structure; model_id=nothing)

Identify observed RNA and protein polymers, retaining each model and chain copy.
Kinds include `:rRNA_16S`, `:rRNA_23S`, `:rRNA_5S`, `:tRNA`, `:mRNA` and
`:ribosomal_protein`. Unresolved RNA and other proteins are returned separately.
Evidence is deposited annotation, sequence similarity, or unresolved. The API
does not infer a functional state or assign tRNA binding sites.
"""
function identify_ribosome_components(
    structure::StructureData;
    model_id::Union{Nothing,Int} = nothing,
)
    polymers =
        get(structure.metadata.annotations, "polymers_by_label", Dict{String,NamedTuple}())
    groups = Dict{Tuple{Int,String,String},Vector{Int}}()
    for (i, atom) in enumerate(structure.atoms)
        !isnothing(model_id) && atom.model_id != model_id && continue
        key = (atom.model_id, atom.author_chain_id, atom.label_chain_id)
        push!(get!(groups, key, Int[]), i)
    end
    result = RibosomeComponent[]
    for (model, author, label) in sort!(collect(keys(groups)))
        indices = groups[(model, author, label)]
        polymer = get(polymers, label, nothing)
        if isnothing(polymer)
            !isempty(polymers) && !isempty(label) && continue
            # PDB files may use a single chain for polymer and non-polymer atoms.
            by_residue = Dict{ResidueKey,Vector{Int}}()
            for i in indices
                push!(get!(by_residue, residue_key(structure.atoms[i]), Int[]), i)
            end
            polymer_groups = Dict{Symbol,Vector{Int}}()
            for group in values(by_residue)
                kind = _molecule_type(structure.atoms, group)
                kind in (:rna, :protein) || continue
                structure.atoms[first(group)].residue_name in ("DA", "DC", "DG", "DT") &&
                    continue
                append!(get!(polymer_groups, kind, Int[]), group)
            end
            length(polymer_groups) == 1 || continue
            type, indices = only(polymer_groups)
            sort!(indices)
            entity, name, canonical = missing, "", ""
        else
            type =
                polymer.polymer_type == "polyribonucleotide" ? :rna :
                startswith(polymer.polymer_type, "polypeptide") ? :protein : :other
            type == :other && continue
            entity, name, canonical =
                polymer.entity_id, polymer.description, polymer.sequence
        end
        if type == :rna
            sequence, residues, source = _rna_sequence(structure, indices, canonical)
            kind, evidence = _rna_kind(name, sequence)
            subunit =
                kind == :rRNA_16S ? :small :
                kind in (:rRNA_23S, :rRNA_5S) ? :large : :unassigned
        else
            kind, subunit, evidence = _protein_kind(name)
            sequence, residues, source = canonical,
            Union{Missing,ResidueKey}[],
            isempty(canonical) ? :unavailable : :mmcif
        end
        push!(
            result,
            RibosomeComponent(
                model,
                author,
                label,
                entity,
                name,
                kind,
                subunit,
                evidence,
                indices,
                sequence,
                residues,
                source,
            ),
        )
    end
    result
end
