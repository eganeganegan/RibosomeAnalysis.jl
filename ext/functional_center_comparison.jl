function _copy_label(label, center)
    a = first(eachrow(center.anchors))
    "$label $(a.author_chain_id)"
end

function plot_functional_center_comparison(
    comparison,
    network,
    path::AbstractString;
    reference_label = "Reference",
    target_label = "Target",
    fit = :global,
)
    fit in (:global, :local, :anchors) ||
        throw(ArgumentError("Expected :global, :local or :anchors"))
    for side in (:reference_center, :target_center)
        a, b = getproperty(comparison, side), getproperty(network, side)
        a.landmark == b.landmark &&
            a.cutoff_angstrom == b.cutoff_angstrom &&
            isequal(a.anchors, b.anchors) &&
            isequal(a.residues, b.residues) ||
            throw(ArgumentError("Fit and contact selections differ"))
    end
    center = comparison.reference_center
    title = Dict(
        :decoding_center => "Decoding center",
        :peptidyl_transferase_center => "Peptidyl transferase center",
        :exit_tunnel_macrolide_site => "Macrolide binding site",
    )[center.landmark]
    residues = comparison.residues
    positions = findall(
        coalesce.(residues.reference_in_center, false) .|
        coalesce.(residues.target_in_center, false),
    )
    n = length(positions)
    ticks = collect(1:n)
    labels = [string(residues.ecoli_base[i], residues.ecoli_position[i]) for i in positions]
    indices = Dict(residues.ecoli_position[pos] => i for (i, pos) in enumerate(positions))
    states = (:conserved, :gained, :lost, :unresolved)
    colors = [:gray35, "#0072B2", "#D55E00", "#CC79A7"]
    contacts = zeros(Int, n, n)
    for row in eachrow(network.contacts)
        i = get(indices, row.ecoli_position_1, 0)
        j = get(indices, row.ecoli_position_2, 0)
        (i == 0 || j == 0) && continue
        contacts[min(i, j), max(i, j)] = findfirst(==(row.change), states)
    end

    side = max(410, 30n)
    figure = Figure(size = (2side + 215, side + 180), fontsize = 17)
    reference = _copy_label(reference_label, center)
    target = _copy_label(target_label, comparison.target_center)
    if reference == target
        detail(c) =
            " (label $(first(c.anchors.label_chain_id)), model $(first(c.anchors.model_id)))"
        reference *= detail(center)
        target *= detail(comparison.target_center)
    end
    Label(figure[0, 1:2], "$title ($reference vs. $target)"; fontsize = 21, font = :bold)
    shared = (yticks = (ticks, labels), yreversed = true, ygridvisible = false)
    map_axis = Axis(
        figure[1, 1];
        shared...,
        title = "A   Residue contacts (≤ $(network.contact_cutoff_angstrom) Å)",
        titlealign = :left,
        xlabel = "E. coli rrnB position",
        ylabel = "E. coli rrnB position",
        xticks = (ticks, labels),
        xticklabelrotation = pi / 2,
        xgridvisible = false,
        limits = (0.5, n + 0.5, 0.5, n + 0.5),
    )
    heatmap!(
        map_axis,
        ticks,
        ticks,
        contacts;
        colormap = [:white; colors],
        colorrange = (0, 4),
    )
    for boundary = 1.5:(n-0.5)
        lines!(
            map_axis,
            [0.5, boundary, boundary],
            [boundary, boundary, n + 0.5];
            color = :white,
            linewidth = 1,
        )
    end
    lines!(map_axis, [0.5, n + 0.5], [0.5, n + 0.5]; color = :gray70, linewidth = 1)
    keys = [i for i in eachindex(states) if i != 4 || i in contacts]
    Legend(
        figure[1, 1],
        [PolyElement(color = colors[i]) for i in keys],
        [uppercasefirst(string(states[i])) for i in keys];
        halign = :right,
        valign = :top,
        tellwidth = false,
        tellheight = false,
        margin = (0, 10, 0, 10),
        framevisible = false,
        backgroundcolor = :transparent,
    )

    fit_label = fit == :anchors ? "anchor" : string(fit)
    bars = Axis(
        figure[1, 2];
        shared...,
        title = "B   Displacement after $fit_label fit",
        titlealign = :left,
        xlabel = "RMS displacement (Å)",
    )
    distances = residues[!, Symbol(fit, "_displacement_angstrom")][positions]
    valid = findall(!ismissing, distances)
    barplot!(
        bars,
        valid,
        Float64.(distances[valid]);
        direction = :x,
        color = :steelblue,
        width = 0.72,
    )
    for i in findall(ismissing, distances)
        text!(bars, 0, i; text = " NA", align = (:left, :center))
    end
    peak = maximum(skipmissing(distances); init = 0.0)
    limits!(bars, 0, max(0.1, 1.08peak), n + 0.5, 0.5)
    colgap!(figure.layout, 36)
    _save_figure(figure, path)
end
