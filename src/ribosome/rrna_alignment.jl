const _RFAM_FAMILIES =
    Dict(:rRNA_16S => "RF00177", :rRNA_23S => "RF02541", :rRNA_5S => "RF00001")

"""
    RrnaAlignment(reference, query)

A pair of aligned RNA strings, in E. coli rrnB and query order. Use `-` for
gaps. The mapper checks that removing the gaps recovers the entire reference
and component sequences. Supply only columns whose correspondence you accept.
"""
struct RrnaAlignment
    reference::String
    query::String
    rf::Union{Nothing,String}

    function RrnaAlignment(reference::AbstractString, query::AbstractString, rf = nothing)
        length(reference) == length(query) ||
            throw(ArgumentError("Unequal alignment lengths"))
        all(in("ACGUN-"), reference) && all(in("ACGUN-"), query) ||
            throw(ArgumentError("Expected aligned RNA strings with A, C, G, U, N or -"))
        isnothing(rf) ||
            (length(rf) == length(reference) && all(in("ACGUNacgun.~"), rf)) ||
            throw(ArgumentError("Invalid Rfam consensus annotation"))
        new(reference, query, rf)
    end
end

_ungapped(row) = replace(row, "-" => "")

function _check_rrna_query(component)
    length(component.sequence) == length(component.residues) ||
        throw(ArgumentError("Inconsistent RNA sequence and residues"))
    all(in("ACGUN"), component.sequence) ||
        throw(ArgumentError("Unsupported RNA sequence alphabet"))
    isempty(component.sequence) && throw(ArgumentError("Cannot map an empty RNA sequence"))
end

# Infernal's Pfam output is non-interleaved Stockholm. RF marks consensus
# columns, including columns where either sequence has a deletion.
function _rfam_alignments(path)
    rows = Dict{String,String}()
    rf = nothing
    for line in eachline(path)
        fields = split(line)
        isempty(fields) && continue
        if length(fields) == 3 && fields[1] == "#=GC" && fields[2] == "RF"
            isnothing(rf) || throw(ArgumentError("Expected non-interleaved Pfam rows"))
            rf = String(last(fields))
        elseif !startswith(line, "#") && line != "//"
            name, sequence = fields
            haskey(rows, name) && throw(ArgumentError("Expected non-interleaved Pfam rows"))
            rows[name] = uppercase(replace(sequence, '.' => '-'))
        end
    end
    isnothing(rf) && throw(ArgumentError("Missing Rfam consensus annotation"))
    reference = rows["rrnB"]
    Dict(_ungapped(row) => RrnaAlignment(reference, row, rf) for row in values(rows))
end

const _BUNDLED_ALIGNMENTS = Dict(
    kind => _rfam_alignments(
        joinpath(@__DIR__, "..", "..", "data", "references", family * ".sto"),
    ) for (kind, family) in _RFAM_FAMILIES
)

"""
    rfam_alignment(component, model_path; cmalign="cmalign")

Align the complete reference and component sequences to a local Rfam covariance
model using Infernal. Use RF00177 for bacterial 16S, RF02541 for bacterial 23S
or RF00001 for 5S. The returned `RrnaAlignment` can be passed to
`map_rrna_positions`. This optional operation requires a local cmalign executable
and an uncompressed model file. It does not download data.
"""
function rfam_alignment(
    component::RibosomeComponent,
    model_path::AbstractString;
    cmalign = "cmalign",
)
    reference = ecoli_rrna_reference(component.kind)
    family = _RFAM_FAMILIES[component.kind]
    _check_rrna_query(component)
    open(model_path) do io
        any(line -> split(line) == ["ACC", family], Iterators.take(eachline(io), 10)) ||
            throw(ArgumentError("Expected Rfam model $family"))
    end
    mktempdir() do directory
        input = joinpath(directory, "sequences.fa")
        output = joinpath(directory, "alignment.sto")
        write(input, ">rrnB\n", reference, "\n>query\n", component.sequence, "\n")
        run(
            pipeline(
                `$cmalign --cpu 1 --outformat Pfam -o $output $model_path $input`;
                stdout = devnull,
            ),
        )
        alignment = _rfam_alignments(output)[component.sequence]
        _ungapped(alignment.reference) == reference ||
            error("Infernal changed the reference sequence")
        alignment
    end
end

function _aligned_positions(alignment, reference, query)
    _ungapped(alignment.reference) == reference ||
        throw(ArgumentError("Alignment reference does not match the rrnB sequence"))
    _ungapped(alignment.query) == query ||
        throw(ArgumentError("Alignment query does not match the component sequence"))
    mapped = fill!(Vector{Union{Int,Symbol}}(undef, length(reference)), :gap)
    columns = fill!(Vector{Union{Missing,Int}}(undef, length(reference)), missing)
    first_query = findfirst(!=('-'), alignment.query)
    last_query = findlast(!=('-'), alignment.query)
    i = j = model_position = 0
    for column in eachindex(alignment.reference)
        # Infernal uses '.' for insertions and '~' for local-end emissions.
        consensus = isnothing(alignment.rf) || !(alignment.rf[column] in ".~")
        model_position += consensus
        present = alignment.query[column] != '-'
        j += present
        alignment.reference[column] == '-' && continue
        i += 1
        if !consensus
            mapped[i] = :insertion
        else
            isnothing(alignment.rf) || (columns[i] = model_position)
            if present
                mapped[i] = j
            elseif !isnothing(alignment.rf) && !(first_query <= column <= last_query)
                mapped[i] = :outside_coverage
            end
        end
    end
    mapped, columns
end
