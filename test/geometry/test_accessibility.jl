function sasa_test_structure(specifications)
    atoms = AtomRecord[]
    for (index, specification) in enumerate(specifications)
        element = specification.element
        residue_number = get(specification, :residue_number, index)
        model_id = get(specification, :model_id, 1)
        push!(
            atoms,
            AtomRecord(
                index,
                get(specification, :name, element),
                get(specification, :residue_name, "TST"),
                get(specification, :chain_id, "A"),
                get(specification, :chain_id, "A"),
                get(specification, :chain_id, "A"),
                residue_number,
                residue_number,
                residue_number,
                ' ',
                ' ',
                model_id,
                1.0,
                0.0,
                element,
                true,
                specification.position,
            ),
        )
    end
    metadata = StructureMetadata("sasa-test", "synthetic", :pdb, "controlled", Dict())
    StructureData(atoms, metadata)
end

@testset "Shrake-Rupley solvent accessibility" begin
    single = sasa_test_structure([(element = "C", position = [0.0, 0.0, 0.0])])
    single_area = atomic_sasa(single; sphere_points = 100)
    expected_full_area = 4pi * (1.70 + 1.40)^2
    @test nrow(single_area) == 1
    @test single_area.accessible_points == [100]
    @test single_area.sasa_angstrom2[1] ≈ expected_full_area atol = 1e-12

    two_atoms = sasa_test_structure([
        (element = "C", position = [0.0, 0.0, 0.0], residue_number = 1),
        (element = "C", position = [4.0, 0.0, 0.0], residue_number = 2),
    ])
    sampled = atomic_sasa(two_atoms; sphere_points = 4000)
    inflated_radius = 1.70 + 1.40
    expected_one_sphere =
        4pi * inflated_radius^2 - 2pi * inflated_radius * (inflated_radius - 4.0 / 2)
    @test sampled.sasa_angstrom2[1] ≈ expected_one_sphere rtol = 0.01
    @test sampled.sasa_angstrom2[2] ≈ expected_one_sphere rtol = 0.01
    @test all(sampled.sasa_angstrom2 .< expected_full_area)

    residues = residue_sasa(two_atoms; sphere_points = 4000)
    @test residues.atom_count == [1, 1]
    @test residues.sasa_angstrom2 ≈ sampled.sasa_angstrom2

    interface = interface_buried_surface_area(two_atoms, [1], [2]; sphere_points = 4000)
    @test interface.group_a_buried_sasa_angstrom2 > 0
    @test interface.group_a_buried_sasa_angstrom2 ≈ interface.group_b_buried_sasa_angstrom2 rtol =
        0.02
    @test interface.interface_area_angstrom2 ≈ interface.total_buried_sasa_angstrom2 / 2

    ligand = Ligand("TST:A:1", "TST", "A", 1, ' ', 1, [1], missing, :explicit, String[])
    accessibility = ligand_accessibility(
        two_atoms,
        ligand;
        environment_indices = [2],
        sphere_points = 4000,
    )
    @test accessibility.isolated_sasa_angstrom2 ≈ expected_full_area atol = 1e-12
    @test accessibility.exposed_sasa_angstrom2 ≈ sampled.sasa_angstrom2[1]
    @test 0 < accessibility.buried_fraction < 1
    @test ligand_accessibility(two_atoms, ligand; sphere_points = 4000) == accessibility

    far_atoms = sasa_test_structure([
        (element = "C", position = [0.0, 0.0, 0.0]),
        (element = "C", position = [20.0, 0.0, 0.0]),
    ])
    @test all(
        atomic_sasa(far_atoms; sphere_points = 100).sasa_angstrom2 .≈ expected_full_area,
    )

    tangent_atoms = sasa_test_structure([
        (element = "C", position = [0.0, 0.0, 0.0]),
        (element = "C", position = [2 * inflated_radius, 0.0, 0.0]),
    ])
    @test all(
        atomic_sasa(tangent_atoms; sphere_points = 100).sasa_angstrom2 .≈
        expected_full_area,
    )
end

@testset "Solvent accessibility validation" begin
    radii = default_vdw_radii()
    radii["C"] = 99.0
    @test default_vdw_radii()["C"] == 1.70

    unknown = sasa_test_structure([(element = "XX", position = [0.0, 0.0, 0.0])])
    @test_throws ArgumentError atomic_sasa(unknown)
    overridden = atomic_sasa(unknown; radii = Dict("xx" => 2.0), sphere_points = 12)
    @test overridden.sasa_angstrom2[1] ≈ 4pi * (2.0 + 1.4)^2

    multi_model = sasa_test_structure([
        (element = "C", position = [0.0, 0.0, 0.0], model_id = 1),
        (element = "C", position = [0.0, 0.0, 0.0], model_id = 2),
    ])
    @test_throws ArgumentError atomic_sasa(multi_model)
    @test_throws ArgumentError atomic_sasa(
        multi_model;
        atom_indices = [1],
        context_indices = [2],
    )

    hydrogen = sasa_test_structure([(element = "H", position = [0.0, 0.0, 0.0])])
    @test_throws ArgumentError atomic_sasa(hydrogen)
    @test nrow(atomic_sasa(hydrogen; include_hydrogen = true, sphere_points = 12)) == 1
    deuterium = sasa_test_structure([(element = "D", position = [0.0, 0.0, 0.0])])
    @test atomic_sasa(
        deuterium;
        include_hydrogen = true,
        sphere_points = 12,
    ).van_der_waals_radius_angstrom == [1.2]

    carbon = sasa_test_structure([(element = "C", position = [0.0, 0.0, 0.0])])
    @test_throws ArgumentError atomic_sasa(carbon; atom_indices = Int[])
    @test_throws ArgumentError atomic_sasa(carbon; atom_indices = [2])
    @test_throws ArgumentError atomic_sasa(
        sasa_test_structure([
            (element = "C", position = [0.0, 0.0, 0.0]),
            (element = "C", position = [5.0, 0.0, 0.0]),
        ]);
        atom_indices = [1],
        context_indices = [2],
    )
    @test_throws ArgumentError atomic_sasa(carbon; probe_radius = 0)
    @test_throws ArgumentError atomic_sasa(carbon; probe_radius = Inf)
    @test_throws ArgumentError atomic_sasa(carbon; sphere_points = 3)
    @test_throws ArgumentError atomic_sasa(carbon; radii = Dict("C" => NaN))
    @test_throws ArgumentError atomic_sasa(carbon; radii = Dict("C" => 0.0))
    carbon_ligand =
        Ligand("TST:A:1", "TST", "A", 1, ' ', 1, [1], missing, :explicit, String[])
    @test_throws ArgumentError ligand_accessibility(
        carbon,
        carbon_ligand;
        environment_indices = [1],
    )
    @test_throws ArgumentError interface_buried_surface_area(carbon, Int[], [1])
    @test_throws ArgumentError interface_buried_surface_area(carbon, [1], Int[])
    @test_throws ArgumentError interface_buried_surface_area(carbon, [1], [1])
end
