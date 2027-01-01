include(joinpath(@__DIR__, "common.jl"))
using CSV

function contact_residue_table(rows)
    table = select(rows, Not([:reference_id, :target_id, :reference_atoms, :target_atoms]))
    for side in ("reference", "target")
        ids = rows[!, side*"_id"]
        for field in (:model_id, :chain_id, :number, :insertion_code, :name)
            table[!, side*"_"*string(field)] =
                [ismissing(id) ? missing : getproperty(id[1], field) for id in ids]
        end
        table[!, side*"_label_chain_id"] = [ismissing(id) ? missing : id[2] for id in ids]
        table[!, side*"_atoms"] = [join(indices, " ") for indices in rows[!, side*"_atoms"]]
    end
    table
end

function read_residue_map(path)
    rows = CSV.read(path, DataFrame; types = String)
    function identifier(row, side)
        field(key) = coalesce(row[side*"_"*key], "")
        code = strip(field("insertion_code"))
        length(code) <= 1 || throw(ArgumentError("Expected one insertion code character"))
        key = ResidueKey(
            parse(Int, field("model_id")),
            field("chain_id"),
            parse(Int, field("number")),
            isempty(code) ? ' ' : only(code),
            field("name"),
        )
        (key, field("label_chain_id"))
    end
    mapping = Dict{Tuple{ResidueKey,String},Tuple{ResidueKey,String}}()
    for row in eachrow(rows)
        a = identifier(row, "reference")
        haskey(mapping, a) &&
            throw(ArgumentError("Duplicate reference residue in --residue-map"))
        mapping[a] = identifier(row, "target")
    end
    mapping
end

function write_center_tables(directory, comparison, network)
    fits = select(comparison.fits, Not([:rotation, :translation]))
    for i = 1:3
        fits[!, "translation_$(i)_angstrom"] =
            [ismissing(t) ? missing : t[i] for t in comparison.fits.translation]
        for j = 1:3
            fits[!, "rotation_$(i)$(j)"] =
                [ismissing(r) ? missing : r[i, j] for r in comparison.fits.rotation]
        end
    end
    write_table(directory, "fits.csv", fits)
    residues = comparison.residues
    write_table(
        directory,
        "residues.csv",
        select(residues, Not([:reference_atom_indices, :target_atom_indices])),
    )
    pairs = DataFrame(ecoli_position = Int[], reference_index = Int[], target_index = Int[])
    for row in eachrow(residues)
        for (i, j) in zip(row.reference_atom_indices, row.target_atom_indices)
            push!(pairs, (row.ecoli_position, i, j))
        end
    end
    write_table(directory, "atom_pairs.csv", pairs)
    write_table(directory, "contact_residues.csv", contact_residue_table(network.residues))
    write_table(directory, "contacts.csv", network.contacts)
end

function main(arguments = ARGS)
    options = parse_cli(
        arguments;
        allowed_options = (
            "reference",
            "target",
            "landmark",
            "output",
            "reference-chain",
            "target-chain",
            "reference-label-chain",
            "target-label-chain",
            "reference-model",
            "target-model",
            "cutoff",
            "contact-cutoff",
            "alignment",
            "atom-names",
            "residue-map",
            "figure",
            "fit",
        ),
    )
    reference_path = require_option(options, "reference")
    target_path = require_option(options, "target")
    landmark = Symbol(require_option(options, "landmark"))
    output = require_option(options, "output")
    format = get(options, "figure", "none")
    format in ("none", "png", "pdf", "svg") ||
        throw(ArgumentError("Expected --figure none, png, pdf or svg"))
    fit = Symbol(get(options, "fit", "global"))
    fit in (:global, :local, :anchors) ||
        throw(ArgumentError("Expected --fit global, local or anchors"))
    ispath(output) && throw(ArgumentError("Output path already exists: $output"))
    if format != "none" &&
       isnothing(Base.get_extension(RibosomeAnalysis, :RibosomeAnalysisCairoMakieExt))
        isnothing(Base.find_package("CairoMakie")) &&
            throw(ArgumentError("Install CairoMakie to use --figure"))
        @eval import CairoMakie
    end
    inputs = [reference_path, target_path]
    residue_map = if haskey(options, "residue-map")
        push!(inputs, options["residue-map"])
        read_residue_map(last(inputs))
    else
        Dict()
    end
    atom_names = unique(strip.(split(get(options, "atom-names", "P,C4',C3',O3'"), ',')))
    contact_cutoff = parse_option(options, "contact-cutoff", Float64; default = 4.0)
    selection = (;
        reference_chain = get(options, "reference-chain", nothing),
        target_chain = get(options, "target-chain", nothing),
        reference_label_chain_id = get(options, "reference-label-chain", nothing),
        target_label_chain_id = get(options, "target-label-chain", nothing),
        reference_model_id = parse_option(options, "reference-model", Int),
        target_model_id = parse_option(options, "target-model", Int),
        cutoff = parse_option(options, "cutoff", Float64; default = 5.0),
        alignment = Symbol(get(options, "alignment", "auto")),
    )
    isfile(target_path) ||
        throw(ArgumentError("structure file does not exist: $target_path"))
    reference = load_structure(reference_path)
    target =
        realpath(reference_path) == realpath(target_path) ? reference :
        load_structure(target_path)
    comparison =
        compare_functional_centers(reference, target, landmark; selection..., atom_names)
    network = compare_functional_center_contacts(
        reference,
        target,
        landmark;
        selection...,
        contact_cutoff,
        residue_map,
    )
    directory = prepare_results(output)
    write_center_tables(directory, comparison, network)
    selected_copy(c) = (
        model_id = first(c.anchors.model_id),
        chain = first(c.anchors.author_chain_id),
        label_chain = first(c.anchors.label_chain_id),
        mapping = first(c.anchors.mapping_source),
    )
    write_metadata(
        directory;
        inputs,
        command = join(arguments, " "),
        parameters = (;
            workflow = "functional_center_comparison",
            landmark,
            reference = selected_copy(comparison.reference_center),
            target = selected_copy(comparison.target_center),
            cutoff_angstrom = selection.cutoff,
            alignment = selection.alignment,
            atom_names,
            contact_cutoff_angstrom = contact_cutoff,
            figure = format,
            fit,
        ),
    )
    write_summary(
        directory,
        (;
            landmark,
            comparison.matched_atoms,
            comparison.matched_residues,
            comparison.reference_residues,
            comparison.target_residues,
            comparison.correspondence_coverage,
            center_rmsd_angstrom = Dict(
                row.scope => row.center_rmsd_angstrom for row in eachrow(comparison.fits)
            ),
            contacts = network.counts,
        ),
    )
    if format != "none"
        label(path) = replace(basename(path), r"(?i)\.(mmcif|cif|pdb|ent)(\.gz)?$" => "")
        Base.invokelatest(
            plot_functional_center_comparison,
            comparison,
            network,
            joinpath(directory, "figures", "comparison.$format");
            reference_label = label(reference_path),
            target_label = label(target_path),
            fit,
        )
    end
    println("Wrote functional center comparison to $directory")
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && exit(run_cli(main))
