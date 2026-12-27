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

const _RRNA_KINDS = Dict(
    "5s" => :rRNA_5S,
    "5.8s" => :rRNA_5_8S,
    "12s" => :rRNA_12S,
    "15s" => :rRNA_15S,
    "16s" => :rRNA_16S,
    "18s" => :rRNA_18S,
    "21s" => :rRNA_21S,
    "23s" => :rRNA_23S,
    "25s" => :rRNA_25S,
    "26s" => :rRNA_26S,
    "28s" => :rRNA_28S,
)

const _RRNA_NAME = r"\b(?:rrna|ribosomal\s+rna)\b"
const _MITOCHONDRIAL = r"\b(?:mitochondri\w*|mitoribosom\w*|mt)\b"
const _MITO_PROTEIN = r"^(?:m[sl]\d+|mrp[sl]\d+|[ub][sl]\d+m)\b"

function _annotated_rrna(name, context)
    # Ignore subunit sizes such as 39S in "39S large subunit 16S rRNA".
    sizes = unique(
        m.match for m in eachmatch(r"\b(?:\d+|5\.8)s\b", name) if
        !(m.match in ("30s", "39s", "40s", "50s", "60s"))
    )
    isempty(sizes) && return nothing
    length(sizes) == 1 || return :unknown_rna, :unresolved
    kind = get(_RRNA_KINDS, only(sizes), :unknown_rna)
    kind == :unknown_rna && return :unknown_rna, :unresolved
    if kind == :rRNA_16S
        occursin(_MITOCHONDRIAL, name) && return :rRNA_mt16S, :annotation
        occursin(r"\b(?:39s|large subunit)\b", name) && return :rRNA_mt16S, :annotation
        occursin(r"\b(?:30s|small subunit)\b", name) && return :rRNA_16S, :annotation
        context == :mitochondrial && return :rRNA_mt16S, :context
        context == :mixed && return :unknown_rna, :unresolved
    end
    kind, :annotation
end

function _rna_kind(description, sequence; context = :unknown)
    name = replace(lowercase(description), r"\bmt(?=\d|trna|mrna)" => "mt ")
    occursin(r"\b(?:trna(?:[a-z]{3})?|transfer\s+rna)\b", name) && return :tRNA, :annotation
    occursin(r"\b(?:mrna|messenger\s+rna)\b", name) && return :mRNA, :annotation
    if occursin(_RRNA_NAME, name)
        assignment = _annotated_rrna(name, context)
        isnothing(assignment) || return assignment
    end
    context == :mitochondrial && return :unknown_rna, :unresolved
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

function _rna_subunit(kind)
    kind in (:rRNA_12S, :rRNA_15S, :rRNA_16S, :rRNA_18S) && return :small
    kind in (
        :rRNA_5S,
        :rRNA_5_8S,
        :rRNA_mt16S,
        :rRNA_21S,
        :rRNA_23S,
        :rRNA_25S,
        :rRNA_26S,
        :rRNA_28S,
    ) && return :large
    :unassigned
end

function _protein_kind(description)
    name = lowercase(strip(description))
    # The first symbol is the deposited assignment. Parentheses can contain
    # a historical alias from another subunit, e.g. mL65 (mS30).
    symbol = match(r"^(?:[ubem]|mrp)([sl])\d+[a-z]?\b", name)
    if !isnothing(symbol)
        return :ribosomal_protein, symbol[1] == "s" ? :small : :large, :annotation
    end
    if occursin(
        r"\brack1\b|^asc1$|^guanine nucleotide-binding protein subunit beta-2-like 1$",
        name,
    )
        return :ribosomal_protein, :small, :annotation
    end
    occursin(r"\bribosomal\s+protein\b", name) ||
        return :other_protein, :unassigned, :unresolved
    small = occursin(r"\b(?:28s|30s|40s|small subunit|[ubem]?s(?:\d+[a-z]?|a))\b", name)
    large = occursin(r"\b(?:39s|50s|60s|large subunit|[ubem]?l\d+[a-z]?|p[012])\b", name)
    subunit = small == large ? :unassigned : small ? :small : :large
    :ribosomal_protein, subunit, :annotation
end

# A bare 16S label occurs in both bacterial and mammalian mitochondrial
# deposits. Use other polymers observed in the same model for disambiguation.
function _rrna_contexts(groups, polymers)
    mitochondrial = Set{Int}()
    bacterial = Set{Int}()
    for (model, _, label) in keys(groups)
        haskey(polymers, label) || continue
        polymer = polymers[label]
        name = lowercase(strip(polymer.description))
        if polymer.polymer_type == "polyribonucleotide" && occursin(_RRNA_NAME, name)
            occursin(r"\b(?:12s|15s|21s)\b", name) && push!(mitochondrial, model)
            occursin(r"\b23s\b", name) && push!(bacterial, model)
        elseif startswith(polymer.polymer_type, "polypeptide")
            occursin(_MITO_PROTEIN, name) && push!(mitochondrial, model)
            if occursin(r"\bribosomal\s+protein\b", name)
                occursin(r"\b(?:28s|39s)\b", name) && push!(mitochondrial, model)
                occursin(r"\b(?:30s|50s)\b", name) && push!(bacterial, model)
            end
        end
    end
    Dict(model => (model in bacterial ? :mixed : :mitochondrial) for model in mitochondrial)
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
Identify bacterial, eukaryotic cytosolic and mitochondrial rRNAs, tRNAs, mRNAs
and ribosomal proteins. Mitochondrial large-subunit 16S is `:rRNA_mt16S`,
distinct from bacterial small-subunit `:rRNA_16S`. Unresolved RNA and other
proteins are returned separately. Evidence is `:annotation`, `:context`
from other polymers in the model, `:sequence` or `:unresolved`. The API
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
    contexts = _rrna_contexts(groups, polymers)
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
            kind, evidence =
                _rna_kind(name, sequence; context = get(contexts, model, :unknown))
            subunit = _rna_subunit(kind)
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
