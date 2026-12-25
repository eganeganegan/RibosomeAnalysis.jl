const DEFAULT_VDW_RADII_ANGSTROM = Dict(
    "H" => 1.20,
    "HE" => 1.40,
    "C" => 1.70,
    "N" => 1.55,
    "O" => 1.52,
    "F" => 1.47,
    "NA" => 2.27,
    "MG" => 1.73,
    "P" => 1.80,
    "S" => 1.80,
    "CL" => 1.75,
    "K" => 2.75,
    "CA" => 2.31,
    "NI" => 1.63,
    "CU" => 1.40,
    "ZN" => 1.39,
    "SE" => 1.90,
    "BR" => 1.85,
    "CD" => 1.58,
    "I" => 1.98,
    "HG" => 1.55,
)

"""Return a copy of the element-based van der Waals radii used for SASA."""
default_vdw_radii() = copy(DEFAULT_VDW_RADII_ANGSTROM)

function _sasa_indices(
    structure::StructureData,
    indices,
    label::AbstractString;
    include_hydrogen::Bool,
)
    values = unique(Int.(collect(indices)))
    isempty(values) && throw(ArgumentError("$label cannot be empty"))
    atom_count = length(structure.atoms)
    all(i -> 1 <= i <= atom_count, values) ||
        throw(ArgumentError("$label contains an atom index outside 1:$atom_count"))
    if !include_hydrogen
        filter!(i -> uppercase(strip(structure.atoms[i].element)) ∉ ("H", "D"), values)
        isempty(values) && throw(ArgumentError("$label contains no non-hydrogen atoms"))
    end
    sort!(values)
end

function _sasa_radii(structure::StructureData, indices, overrides, probe_radius)
    radii = default_vdw_radii()
    for (element, radius) in pairs(overrides)
        value = Float64(radius)
        isfinite(value) && value > 0 || throw(
            ArgumentError(
                "radius for element $(repr(string(element))) must be positive and finite",
            ),
        )
        radii[uppercase(strip(string(element)))] = value
    end
    van_der_waals = Vector{Float64}(undef, length(indices))
    inflated = Vector{Float64}(undef, length(indices))
    for (local_index, atom_index) in enumerate(indices)
        element = uppercase(strip(structure.atoms[atom_index].element))
        element == "D" && (element = "H")
        haskey(radii, element) || throw(
            ArgumentError(
                "no van der Waals radius is available for element $(repr(element)) at atom index $atom_index; supply radii=Dict(\"$element\" => radius_angstrom)",
            ),
        )
        van_der_waals[local_index] = radii[element]
        inflated[local_index] = van_der_waals[local_index] + probe_radius
    end
    (; van_der_waals, inflated)
end

function _golden_spiral_sphere(point_count::Int)
    sphere = Matrix{Float64}(undef, 3, point_count)
    longitude_step = pi * (3 - sqrt(5))
    z_step = 2 / point_count
    longitude = 0.0
    z = 1 - z_step / 2
    for point_index = 1:point_count
        radial = sqrt(max(0.0, 1 - z^2))
        sphere[1, point_index] = cos(longitude) * radial
        sphere[2, point_index] = sin(longitude) * radial
        sphere[3, point_index] = z
        longitude += longitude_step
        z -= z_step
    end
    sphere
end

function _validate_sasa_models(structure::StructureData, indices)
    models = unique(structure.atoms[i].model_id for i in indices)
    length(models) == 1 || throw(
        ArgumentError(
            "SASA context spans multiple structural models ($(join(sort!(models), ", "))); select one model explicitly",
        ),
    )
    first(models)
end

"""
    atomic_sasa(structure; atom_indices=eachindex(structure.atoms),
                context_indices=eachindex(structure.atoms), probe_radius=1.4,
                sphere_points=960, radii=Dict(), include_hydrogen=false)

Calculate per-atom solvent-accessible surface area with the Shrake–Rupley
point-sampling algorithm. Areas are reported in square Angstrom. Target atoms
must be included in `context_indices`, because the context defines every atom
that can occlude their probe-inflated surfaces.

The default radii are element-based van der Waals radii rather than a
residue/atom-name force-field classifier. Unknown elements are rejected unless
an explicit radius override is supplied.
"""
function atomic_sasa(
    structure::StructureData;
    atom_indices = eachindex(structure.atoms),
    context_indices = eachindex(structure.atoms),
    probe_radius::Real = 1.4,
    sphere_points::Integer = 960,
    radii::AbstractDict = Dict{String,Float64}(),
    include_hydrogen::Bool = false,
)
    probe = Float64(probe_radius)
    isfinite(probe) && probe > 0 ||
        throw(ArgumentError("probe_radius must be positive and finite"))
    points = Int(sphere_points)
    points >= 4 || throw(ArgumentError("sphere_points must be at least 4"))
    targets = _sasa_indices(
        structure,
        atom_indices,
        "atom_indices";
        include_hydrogen = include_hydrogen,
    )
    context = _sasa_indices(
        structure,
        context_indices,
        "context_indices";
        include_hydrogen = include_hydrogen,
    )
    target_set = Set(targets)
    context_set = Set(context)
    issubset(target_set, context_set) || throw(
        ArgumentError("every atom_indices entry must also be present in context_indices"),
    )
    _validate_sasa_models(structure, context)

    context_coordinates = coordinates(structure, context)
    radius_values = _sasa_radii(structure, context, radii, probe)
    context_radii = radius_values.inflated
    context_positions = Dict(atom_index => i for (i, atom_index) in enumerate(context))
    context_tree = KDTree(context_coordinates)
    maximum_radius = maximum(context_radii)
    sphere = _golden_spiral_sphere(points)

    accessible_counts = Vector{Int}(undef, length(targets))
    surface_areas = Vector{Float64}(undef, length(targets))
    target_radii = Vector{Float64}(undef, length(targets))
    for (target_position, atom_index) in enumerate(targets)
        context_position = context_positions[atom_index]
        center = view(context_coordinates, :, context_position)
        radius = context_radii[context_position]
        target_radii[target_position] = radius_values.van_der_waals[context_position]
        neighbor_positions = inrange(context_tree, center, radius + maximum_radius)
        filter!(
            j ->
                j != context_position &&
                    sum(abs2, center - view(context_coordinates, :, j)) <
                    (radius + context_radii[j])^2,
            neighbor_positions,
        )

        accessible = 0
        for point_index = 1:points
            surface_point = center + radius * view(sphere, :, point_index)
            occluded = any(neighbor_positions) do neighbor_position
                neighbor_radius = context_radii[neighbor_position]
                sum(
                    abs2,
                    surface_point - view(context_coordinates, :, neighbor_position),
                ) <= neighbor_radius^2
            end
            accessible += !occluded
        end
        accessible_counts[target_position] = accessible
        surface_areas[target_position] = 4pi * radius^2 * accessible / points
    end

    atoms = structure.atoms[targets]
    DataFrame(
        atom_index = targets,
        model_id = [atom.model_id for atom in atoms],
        chain_id = [atom.chain_id for atom in atoms],
        residue_number = [atom.residue_number for atom in atoms],
        insertion_code = [string(atom.insertion_code) for atom in atoms],
        residue_name = [atom.residue_name for atom in atoms],
        atom_name = [atom.name for atom in atoms],
        element = [uppercase(strip(atom.element)) for atom in atoms],
        van_der_waals_radius_angstrom = target_radii,
        accessible_points = accessible_counts,
        sphere_points = fill(points, length(targets)),
        sasa_angstrom2 = surface_areas,
    )
end

"""
    residue_sasa(structure; kwargs...)

Aggregate `atomic_sasa` values by complete residue identity. The returned
surface areas are absolute areas, not relative solvent accessibilities.
"""
function residue_sasa(structure::StructureData; kwargs...)
    atoms = atomic_sasa(structure; kwargs...)
    keys = [:model_id, :chain_id, :residue_number, :insertion_code, :residue_name]
    combine(
        groupby(atoms, keys; sort = false),
        nrow => :atom_count,
        :sasa_angstrom2 => sum => :sasa_angstrom2,
    )
end

"""
    ligand_accessibility(structure, ligand; environment_indices=nothing, kwargs...)

Compare ligand SASA in isolation with ligand SASA in the selected structural
environment. The buried fraction measures geometric solvent occlusion only; it
does not estimate binding affinity or free energy.
"""
function ligand_accessibility(
    structure::StructureData,
    ligand::Ligand;
    environment_indices = nothing,
    kwargs...,
)
    environment = if isnothing(environment_indices)
        [
            i for i in eachindex(structure.atoms) if
            structure.atoms[i].model_id == ligand.model_id && i ∉ ligand.atom_indices
        ]
    else
        Int.(collect(environment_indices))
    end
    ligand_set = Set(ligand.atom_indices)
    any(in(ligand_set), environment) &&
        throw(ArgumentError("environment_indices must not contain ligand atom indices"))
    complex_context = sort!(unique(vcat(ligand.atom_indices, environment)))
    isolated = atomic_sasa(
        structure;
        atom_indices = ligand.atom_indices,
        context_indices = ligand.atom_indices,
        kwargs...,
    )
    exposed = atomic_sasa(
        structure;
        atom_indices = ligand.atom_indices,
        context_indices = complex_context,
        kwargs...,
    )
    isolated_area = sum(isolated.sasa_angstrom2)
    exposed_area = sum(exposed.sasa_angstrom2)
    buried_area = isolated_area - exposed_area
    (
        isolated_sasa_angstrom2 = isolated_area,
        exposed_sasa_angstrom2 = exposed_area,
        buried_sasa_angstrom2 = buried_area,
        buried_fraction = iszero(isolated_area) ? missing : buried_area / isolated_area,
        atom_count = nrow(isolated),
        limitation = "geometric solvent occlusion is not a pocket volume, binding affinity, or free-energy estimate",
    )
end

"""
    interface_buried_surface_area(structure, group_a, group_b; kwargs...)

Calculate SASA lost by each of two disjoint atom groups when they are combined.
`total_buried_sasa_angstrom2` is the sum lost across both partners;
`interface_area_angstrom2` is half that value, a commonly reported convention.
"""
function interface_buried_surface_area(
    structure::StructureData,
    group_a,
    group_b;
    kwargs...,
)
    a = unique(Int.(collect(group_a)))
    b = unique(Int.(collect(group_b)))
    isempty(a) && throw(ArgumentError("group_a cannot be empty"))
    isempty(b) && throw(ArgumentError("group_b cannot be empty"))
    isempty(intersect(a, b)) || throw(ArgumentError("group_a and group_b must be disjoint"))
    complex = sort!(vcat(a, b))
    a_isolated = sum(
        atomic_sasa(
            structure;
            atom_indices = a,
            context_indices = a,
            kwargs...,
        ).sasa_angstrom2,
    )
    b_isolated = sum(
        atomic_sasa(
            structure;
            atom_indices = b,
            context_indices = b,
            kwargs...,
        ).sasa_angstrom2,
    )
    a_complex = sum(
        atomic_sasa(
            structure;
            atom_indices = a,
            context_indices = complex,
            kwargs...,
        ).sasa_angstrom2,
    )
    b_complex = sum(
        atomic_sasa(
            structure;
            atom_indices = b,
            context_indices = complex,
            kwargs...,
        ).sasa_angstrom2,
    )
    a_buried = a_isolated - a_complex
    b_buried = b_isolated - b_complex
    total_buried = a_buried + b_buried
    (
        group_a_isolated_sasa_angstrom2 = a_isolated,
        group_a_complex_sasa_angstrom2 = a_complex,
        group_a_buried_sasa_angstrom2 = a_buried,
        group_b_isolated_sasa_angstrom2 = b_isolated,
        group_b_complex_sasa_angstrom2 = b_complex,
        group_b_buried_sasa_angstrom2 = b_buried,
        total_buried_sasa_angstrom2 = total_buried,
        interface_area_angstrom2 = total_buried / 2,
        limitation = "SASA burial is geometric and depends on radii, probe radius, sampling density, atom completeness, and group definitions",
    )
end
