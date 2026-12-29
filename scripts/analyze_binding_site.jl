include(joinpath(@__DIR__, "common.jl"))

function main(arguments = ARGS)
    options = parse_cli(
        arguments;
        allowed_options = (
            "structure",
            "output",
            "ligand",
            "cutoff",
            "model",
            "ligand-chain",
            "ligand-residue",
            "probe-radius",
            "sphere-points",
        ),
    )
    input = require_option(options, "structure")
    output = require_option(options, "output")
    ligand_name = require_option(options, "ligand")
    cutoff = parse_option(options, "cutoff", Float64; default = 5.0)
    probe_radius = parse_option(options, "probe-radius", Float64; default = 1.4)
    sphere_points = parse_option(options, "sphere-points", Int; default = 960)
    structure = load_structure(input)
    ligand = select_ligand(
        structure;
        residue_name = ligand_name,
        model_id = parse_option(options, "model", Int),
        chain_id = get(options, "ligand-chain", nothing),
        residue_number = parse_option(options, "ligand-residue", Int),
    )
    site = identify_binding_site(structure, ligand; cutoff = cutoff)
    contacts = atomic_contacts(structure, ligand; cutoff = cutoff)
    site_atom_indices =
        isempty(site.residue_atom_indices) ? Int[] :
        unique(vcat(site.residue_atom_indices...))
    isempty(site_atom_indices) &&
        throw(ArgumentError("binding site is empty at the selected cutoff"))
    model_indices = findall(atom -> atom.model_id == ligand.model_id, structure.atoms)
    atom_accessibility = atomic_sasa(
        structure;
        atom_indices = site_atom_indices,
        context_indices = model_indices,
        probe_radius = probe_radius,
        sphere_points = sphere_points,
    )
    residue_accessibility = residue_sasa(
        structure;
        atom_indices = site_atom_indices,
        context_indices = model_indices,
        probe_radius = probe_radius,
        sphere_points = sphere_points,
    )
    ligand_access = ligand_accessibility(
        structure,
        ligand;
        environment_indices = setdiff(model_indices, ligand.atom_indices),
        probe_radius = probe_radius,
        sphere_points = sphere_points,
    )
    directory = prepare_results(output)
    summary =
        merge(binding_site_summary(structure, site), geometry_descriptors(structure, site))
    summary["binding_site_sasa_angstrom2"] = sum(atom_accessibility.sasa_angstrom2)
    summary["ligand_isolated_sasa_angstrom2"] = ligand_access.isolated_sasa_angstrom2
    summary["ligand_exposed_sasa_angstrom2"] = ligand_access.exposed_sasa_angstrom2
    summary["ligand_buried_sasa_angstrom2"] = ligand_access.buried_sasa_angstrom2
    summary["ligand_buried_fraction"] = ligand_access.buried_fraction
    summary["sasa_limitation"] = ligand_access.limitation
    summary["scientific_limitation"] = "contacts are geometric; they do not establish affinity, free energy, or efficacy"
    write_summary(directory, summary)
    write_metadata(
        directory;
        inputs = [input],
        parameters = Dict(
            "workflow" => "binding_site",
            "ligand" => ligand.identifier,
            "model_id" => ligand.model_id,
            "cutoff_angstrom" => cutoff,
            "sasa_probe_radius_angstrom" => probe_radius,
            "sasa_sphere_points" => sphere_points,
        ),
    )
    write_table(directory, "atomic_contacts.csv", contact_dataframe(structure, contacts))
    write_table(directory, "binding_site_atomic_sasa.csv", atom_accessibility)
    write_table(directory, "binding_site_residue_sasa.csv", residue_accessibility)
    export_selection(
        site,
        joinpath(directory, "structures", "binding_site.pml");
        format = :pymol,
    )
    export_selection(
        site,
        joinpath(directory, "structures", "binding_site.cxc");
        format = :chimerax,
    )
    println("Wrote binding-site analysis to $directory")
end

abspath(PROGRAM_FILE) == abspath(@__FILE__) && exit(run_cli(main))
