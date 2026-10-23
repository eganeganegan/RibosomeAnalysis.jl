using JSON3
using SHA

@testset "Independent Biopython Shrake-Rupley SASA reference" begin
    reference_path = joinpath(
        @__DIR__,
        "..",
        "..",
        "validation",
        "reference",
        "biopython-1.88-sasa.json",
    )
    fixture = joinpath(@__DIR__, "..", "fixtures", "synthetic.pdb")
    reference = JSON3.read(read(reference_path, String))
    structure = load_structure(fixture)
    calculated = atomic_sasa(
        structure;
        probe_radius = reference.probe_radius_angstrom,
        sphere_points = reference.sphere_points,
    )

    @test bytes2hex(sha256(read(fixture))) == reference.input_sha256
    @test calculated.atom_index == Int.(getproperty.(reference.atoms, :serial_number))
    @test calculated.element == String.(getproperty.(reference.atoms, :element))
    expected = Float64.(getproperty.(reference.atoms, :sasa_angstrom2))
    @test calculated.sasa_angstrom2 ≈ expected atol = 1e-10
    @test sum(calculated.sasa_angstrom2) ≈ reference.total_sasa_angstrom2 atol = 1e-10
end
