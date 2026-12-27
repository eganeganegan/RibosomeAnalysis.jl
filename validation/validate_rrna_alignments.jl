using Downloads
include("validate_public_structures.jl")

function verified_input(path, url, checksum)
    isfile(path) || Downloads.download(url, path)
    file_sha256(path) == checksum || error("Checksum mismatch for $path")
    path
end

# RNA 3D Hub uses author identifiers. Resolve every unit against the
# structure before comparing the resulting label sequence positions.
function hub_positions(component, accession)
    positions = Dict{String,Int}()
    for (i, residue) in enumerate(component.residues)
        ismissing(residue) && continue
        id = join(
            (
                accession,
                component.model_id,
                component.author_chain_id,
                residue.name,
                residue.number,
            ),
            "|",
        )
        residue.insertion_code == ' ' || (id *= "|||" * residue.insertion_code)
        haskey(positions, id) && error("Duplicate residue $id")
        positions[id] = i
    end
    positions
end

function check_7k00_numbering(reference)
    rrnb = ecoli_rrna_reference(reference.kind)
    @test length(reference.sequence) == length(rrnb)
    @test findall(i -> reference.sequence[i] != rrnb[i], 1:length(reference.sequence)) ==
          Dict(:rRNA_16S => Int[], :rRNA_23S => [1915], :rRNA_5S => [12])[reference.kind]
end

function compare_hub(path, reference, targets, record)
    ref = hub_positions(reference, "7K00")
    check_7k00_numbering(reference)
    for (copy, target) in enumerate(targets)
        query = hub_positions(target, "4V6F")
        mapped = map_rrna_positions(target; alignment = :rfam)
        shared = Int[]
        insertions = Int[]
        for line in eachline(path)
            fields = split(line, '\t')
            length(fields) == 4 || error("Invalid RNA 3D Hub row")
            i = fields[2] == "NULL" ? nothing : ref[fields[2]]
            j = fields[copy+2] == "NULL" ? nothing : query[fields[copy+2]]
            (isnothing(i) || isnothing(j)) && continue
            push!(shared, i)
            if mapped.status[i] == :insertion
                push!(insertions, i)
            else
                @test isequal(mapped.sequence_position[i], j)
            end
        end
        @test length(shared) == record["shared"][copy]
        @test allunique(shared)
        @test insertions == record["insertions"]
        println(
            target.author_chain_id,
            ": ",
            length(shared) - length(insertions),
            " shared assignments agree, ",
            length(insertions),
            " reference insertions withheld",
        )
    end
end

function validate_alignments(directory, cmalign)
    structures = TOML.parsefile(joinpath(@__DIR__, "public_structures.toml"))
    components = Dict(
        accession => identify_ribosome_components(
            load_structure(verified_path(directory, structures, accession * "_cif")),
        ) for accession in ("7K00", "4V6F", "4V7U")
    )
    for (family, record) in TOML.parsefile(joinpath(@__DIR__, "rrna_alignments.toml"))
        @testset "$family" begin
            kind = Symbol(record["kind"])
            model = verified_input(
                joinpath(directory, family * ".cm"),
                "https://rfam.org/family/$family/cm",
                record["model_sha256"],
            )
            chains = record["chains"]
            ids = join(
                [
                    "7K00%7C1%7C" * chains[1],
                    "4V6F%7C1%7C" * chains[2],
                    "4V6F%7C1%7C" * chains[3],
                ],
                ",",
            )
            hub = verified_input(
                joinpath(directory, lowercase(last(split(record["kind"], '_'))) * ".tsv"),
                "https://rna.bgsu.edu/correspondence/align_chains?chains=column,$ids",
                record["hub_sha256"],
            )
            for group in values(components), component in group
                component.kind == kind || continue
                fresh = rfam_alignment(component, model; cmalign)
                bundled = map_rrna_positions(component; alignment = :rfam)
                regenerated = map_rrna_positions(component; alignment = fresh)
                @test isequal(bundled, regenerated)
            end
            reference =
                only(c for c in components["7K00"] if c.author_chain_id == chains[1])
            targets = [
                only(c for c in components["4V6F"] if c.author_chain_id == chain) for
                chain in chains[2:end]
            ]
            compare_hub(hub, reference, targets, record)
        end
    end
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && validate_alignments(ARGS[1], ARGS[2])
