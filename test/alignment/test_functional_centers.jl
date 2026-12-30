@testset "Functional center comparisons" begin
    sequence = ecoli_rrna_reference(:rRNA_16S)
    polymer = (
        entity_id = "1",
        description = "16S ribosomal RNA",
        polymer_type = "polyribonucleotide",
        sequence = sequence,
    )
    metadata = StructureMetadata(
        "test",
        "",
        :mmcif,
        "test",
        Dict("polymers_by_label" => Dict("X" => polymer, "Y" => polymer)),
    )
    function copy_atoms(model, label; shift = 0.0, collinear = false)
        atoms = AtomRecord[]
        for (pos, xyz) in (
            (530, [0.0, 0, 0]),
            (1492, [3.0, 0, 0]),
            (1493, collinear ? [6.0, 0, 0] : [0.0, 3, 0]),
            (531, [0.0, 0, 2 + shift]),
            (532, [20.0, 20, 20]),
        )
            x, y, z = xyz
            point = model == 1 ? xyz : [-y + 4, x - 5, z + 6]
            push!(
                atoms,
                AtomRecord(
                    pos,
                    "P",
                    string(sequence[pos]),
                    "R",
                    "R",
                    label,
                    pos + 100 * model,
                    pos + 100 * model,
                    pos,
                    ' ',
                    ' ',
                    model,
                    1.0,
                    0.0,
                    "P",
                    false,
                    point,
                ),
            )
        end
        atoms
    end
    center = :decoding_center
    ref = StructureData(copy_atoms(1, "X"), metadata)
    mobile = StructureData(copy_atoms(2, "Y"), metadata)
    identity_fit = compare_functional_centers(ref, ref, center)
    @test all(<(1e-10), identity_fit.fits.center_rmsd_angstrom)
    fit = compare_functional_centers(ref, mobile, center)
    @test fit.fits.scope == [:global, :local, :anchors]
    @test fit.fits.fit_atoms == [5, 4, 3]
    @test all(==(:ok), fit.fits.status)
    @test all(<(1e-10), fit.fits.center_rmsd_angstrom)
    @test fit.matched_atoms == fit.matched_residues == 4
    @test fit.correspondence_coverage == 1
    @test fit.residues.reference_atom_indices[531] == [4]
    @test fit.residues.target_author_residue_number[531] == 731
    @test ismissing(fit.residues.local_displacement_angstrom[1])

    moved = StructureData(copy_atoms(2, "Y"; shift = 1.0), metadata)
    change = compare_functional_centers(ref, moved, center)
    @test change.residues.anchors_displacement_angstrom[531] ≈ 1
    @test change.fits.center_rmsd_angstrom[3] ≈ 0.5
    @test 0 < change.fits.center_rmsd_angstrom[2] < change.fits.center_rmsd_angstrom[1]
    @test change.fits.fit_rmsd_angstrom[2] ≈ change.fits.center_rmsd_angstrom[2]
    boundary = compare_functional_centers(ref, moved, center; cutoff = 2.0)
    @test boundary.reference_residues == 4
    @test boundary.target_residues == boundary.matched_residues == 3
    @test boundary.correspondence_coverage == 0.75
    @test boundary.residues.reference_in_center[531]
    @test !boundary.residues.target_in_center[531]
    incomplete = StructureData(mobile.atoms[[1, 2, 3, 5]], metadata)
    absent = compare_functional_centers(ref, incomplete, center)
    @test ismissing(absent.residues.target_in_center[531])
    @test ismissing(absent.residues.global_displacement_angstrom[531])
    @test absent.correspondence_coverage == 0.75
    line = StructureData(copy_atoms(1, "X"; collinear = true), metadata)
    degenerate = compare_functional_centers(line, line, center)
    @test degenerate.fits.status == [:ok, :ok, :degenerate]
    @test ismissing(degenerate.fits.center_rmsd_angstrom[3])
    no_atoms = compare_functional_centers(ref, mobile, center; atom_names = ["C4'"])
    @test all(==(:insufficient_atoms), no_atoms.fits.status)
    @test all(ismissing, no_atoms.fits.center_rmsd_angstrom)
    @test no_atoms.correspondence_coverage == 0
    one = StructureData(
        vcat(
            mobile.atoms[1:1],
            [
                AtomRecord(
                    a.serial,
                    "O2",
                    a.residue_name,
                    a.chain_id,
                    a.author_chain_id,
                    a.label_chain_id,
                    a.residue_number,
                    a.author_residue_number,
                    a.label_residue_number,
                    ' ',
                    ' ',
                    a.model_id,
                    1.0,
                    0.0,
                    "O",
                    false,
                    a.position,
                ) for a in mobile.atoms[2:end]
            ],
        ),
        metadata,
    )
    sparse = compare_functional_centers(ref, one, center; atom_names = ["P", "P"])
    @test sparse.matched_atoms == 1
    @test all(==(:insufficient_atoms), sparse.fits.status)
    @test sparse.correspondence_coverage == 0.25
    combined = StructureData(vcat(ref.atoms, mobile.atoms, copy_atoms(1, "Y")), metadata)
    @test_throws ArgumentError compare_functional_centers(
        combined,
        ref,
        center;
        reference_chain = "R",
    )
    scoped = compare_functional_centers(
        combined,
        combined,
        center;
        reference_model_id = 1,
        reference_label_chain_id = "X",
        target_model_id = 2,
    )
    @test scoped.residues.target_atom_indices[531] == [9]
    @test scoped.reference_residues == 4
    @test all(<(1e-10), scoped.fits.center_rmsd_angstrom)
    @test_throws ArgumentError compare_functional_centers(ref, mobile, center; cutoff = Inf)
    @test_throws ArgumentError compare_functional_centers(
        ref,
        mobile,
        center;
        atom_names = String[],
    )
    @test_throws ArgumentError compare_functional_centers(
        ref,
        StructureData(mobile.atoms[2:end], metadata),
        center,
    )
end
