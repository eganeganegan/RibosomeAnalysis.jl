"""
RibosomeAnalysis provides reproducible structural, binding-site, interaction,
alignment, trajectory, and statistical analyses for ribosomal systems.

The package reports geometric evidence separately from chemical or functional
interpretation. Optional extensions provide CairoMakie plots and
PythonCall/MDAnalysis trajectory readers.
"""
module RibosomeAnalysis

using LinearAlgebra
using Statistics
using SparseArrays
using Random
using SHA
using Dates
using Printf
using StaticArrays
using NearestNeighbors
using StatsBase
using DataFrames
using CSV
using JSON3
using BioStructures

include("structures/types.jl")
include("io/structures.jl")
include("structures/selections.jl")
include("binding/ligands.jl")
include("binding/sites.jl")
include("interactions/interactions.jl")
include("geometry/descriptors.jl")
include("geometry/accessibility.jl")
include("alignment/alignment.jl")
include("ribosome/components.jl")
include("ribosome/rrna_alignment.jl")
include("ribosome/numbering.jl")
include("ribosome/functional_centers.jl")
include("dynamics/trajectories.jl")
include("statistics/ensemble.jl")
include("visualization/plots.jl")
include("io/results.jl")
include("comparison/comparison.jl")
include("comparison/functional_centers.jl")
include("comparison/functional_center_contacts.jl")
include("api_docs.jl")

export AtomRecord,
    ResidueKey,
    ResidueRecord,
    ChainRecord,
    StructureMetadata,
    StructureData,
    Ligand,
    BindingSite,
    ContactRecord,
    InteractionRecord,
    AlignmentResult,
    TrajectoryData,
    TrajectoryFrame,
    StateMetadata,
    ComparisonResult
export load_structure,
    structure_summary,
    incomplete_information,
    select_atoms,
    select_chains,
    select_residues,
    rna_atoms,
    protein_atoms,
    ligand_atoms,
    coordinates,
    residue_records,
    chain_records
export antibiotic_metadata, load_ligand_mapping, identify_ligands, select_ligand
export identify_binding_site, binding_site_summary, export_selection
export atomic_contacts,
    explicit_hydrogen_bonds,
    ionic_proximities,
    aromatic_interactions,
    metal_mediated_interactions
export centroid,
    radius_of_gyration,
    spatial_extent,
    pairwise_distances,
    local_contact_density,
    geometry_descriptors,
    default_vdw_radii,
    atomic_sasa,
    residue_sasa,
    ligand_accessibility,
    interface_buried_surface_area
export kabsch, apply_transform, rmsd, match_residues, align_structures
export RibosomeComponent,
    RrnaAlignment,
    rfam_alignment,
    identify_ribosome_components,
    ecoli_rrna_reference,
    map_rrna_positions,
    match_rrna_positions,
    ribosome_landmarks,
    FunctionalCenter,
    select_functional_center,
    compare_functional_centers,
    compare_functional_center_contacts
export trajectory_rmsd,
    trajectory_rmsf,
    residue_rmsf,
    contact_persistence,
    residue_contact_persistence,
    distance_series,
    minimum_distance_series,
    group_centroid_displacement,
    minimum_image_displacement,
    periodic_distance,
    trajectory_pca,
    cluster_frames,
    representative_frames,
    load_trajectory,
    foreach_trajectory_frame
export autocorrelation,
    effective_sample_size,
    bootstrap_ci,
    block_bootstrap_ci,
    summarize_samples,
    compare_replicates,
    summarize_state_replicas,
    pairwise_state_differences,
    compare_state_ensembles
export plot_rmsd,
    plot_rmsf,
    plot_contact_heatmap,
    plot_pca,
    plot_distance_distribution,
    plot_cluster_populations,
    plot_binding_site_comparison,
    plot_functional_center_comparison,
    plot_state_metric,
    plot_state_ensemble,
    plot_residue_sasa
export prepare_results, write_metadata, write_table, write_summary
export compare_binding_sites, compare_states

end
