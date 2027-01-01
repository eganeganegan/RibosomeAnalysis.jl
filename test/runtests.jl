using Test
using LinearAlgebra
using Statistics
using Random
using SHA
using DataFrames
using CSV
import BioStructures
using RibosomeAnalysis
using CairoMakie

include("structures/test_structures.jl")
include("structures/test_ribosome_components.jl")
include("structures/test_rrna_correspondence.jl")
include("structures/test_functional_centers.jl")
include("binding/test_binding.jl")
include("interactions/test_interactions.jl")
include("geometry/test_geometry.jl")
include("geometry/test_accessibility.jl")
include("alignment/test_alignment.jl")
include("alignment/test_comparison.jl")
include("alignment/test_functional_centers.jl")
include("alignment/test_functional_center_contacts.jl")
include("dynamics/test_dynamics.jl")
include("statistics/test_statistics.jl")
include("io/test_results.jl")
include("validation/test_mdanalysis_reference.jl")
include("validation/test_biopython_sasa_reference.jl")
include("quality/test_quality.jl")
include("visualization/test_plots.jl")
include("cli/test_cli.jl")
include("cli/test_functional_centers.jl")
