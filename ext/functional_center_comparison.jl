function _copy_label(label, center)
    a = first(eachrow(center.anchors))
    "$label  /  $(a.author_chain_id)  (label $(a.label_chain_id), model $(a.model_id))"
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
    indices = Dict(pos => i for (i, pos) in enumerate(positions))
    states = fill(:none, n, n)
    shown = 0
    for row in eachrow(network.contacts)
        i = get(indices, row.ecoli_position_1, 0)
        j = get(indices, row.ecoli_position_2, 0)
        (i == 0 || j == 0) && continue
        states[i, j] = states[j, i] = row.change
        shown += 1
    end
    hidden = size(network.contacts, 1) - shown
    distances = residues[!, Symbol(fit, "_displacement_angstrom")][positions]
    peak = maximum(skipmissing(distances); init = 0.0)
    step = max(0.1, round(peak / 4; sigdigits = 1))
    ticks = 0:step:ceil(max(peak, step) / step)*step
    ink, muted, light = "#132D43", "#536C80", "#E8EEF2"
    colors = Dict(
        :none => "#F0F4F7",
        :conserved => "#466986",
        :gained => "#008778",
        :lost => "#D65A30",
        :unresolved => "#C1B7D7",
    )
    cell = clamp(480 / n, 34, 52)
    side = cell * n
    x0, y0 = 106, 224
    bx = max(716, x0 + side + 118)
    bw = 382
    width = bx + bw + 108
    bottom = y0 + side
    height = bottom + 144
    fig = Figure(size = (width, height), figure_padding = 0, backgroundcolor = :white)
    ax = Axis(fig[1, 1], limits = (0, width, 0, height), yreversed = true)
    hidedecorations!(ax)
    hidespines!(ax)
    label(x, y, s; size = 15, color = ink, bold = false, align = :left) = text!(
        ax,
        x,
        y;
        text = string(s),
        fontsize = size,
        color,
        font = bold ? :bold : :regular,
        align = (align, :center),
    )
    rect(x, y, w, h, color) = poly!(ax, Rect2f(x, y, w, h); color, strokewidth = 0)
    rect(42, 31, 5, 64, colors[:gained])
    label(65, 49, title; size = 32, bold = true)
    label(
        65,
        84,
        "$(center.cutoff_angstrom) Å neighborhood   /   $(network.contact_cutoff_angstrom) Å contact cutoff";
        color = muted,
        size = 16,
    )
    label(
        width - 42,
        45,
        "Reference     " * _copy_label(reference_label, center);
        align = :right,
        size = 16,
    )
    label(
        width - 42,
        78,
        "Target     " * _copy_label(target_label, comparison.target_center);
        align = :right,
        size = 16,
    )
    rect(42, 119, width - 84, 1, light)

    label(42, 151, "Residue contacts"; size = 21, bold = true)
    label(42, 177, "E. coli rrnB positions"; color = muted)
    fit_label = fit == :anchors ? "anchor" : string(fit)
    label(bx - 60, 151, "Displacement after $fit_label fit"; size = 21, bold = true)
    label(bx - 60, 177, "RMS distance per residue (Å)"; color = muted)
    for tick in ticks
        x = bx + bw * tick / last(ticks)
        rect(x, y0, 1, side, light)
        label(
            x,
            y0 - 17,
            round(tick; sigdigits = 3);
            size = 13,
            color = muted,
            align = :center,
        )
    end
    cells = Rect2f[]
    fills = String[]
    for (i, pos) in enumerate(positions)
        y = y0 + (i - 0.5) * cell
        anchor = residues.is_anchor[pos]
        label(x0 - 12, y, pos; align = :right, size = 15, bold = anchor)
        label(
            x0 + (i - 0.5) * cell,
            y0 - 17,
            pos;
            align = :center,
            size = 13,
            bold = anchor,
        )
        label(bx - 12, y, pos; align = :right, size = 15, bold = anchor)
        if anchor
            rect(x0 - 60, y - 9, 4, 18, ink)
        end
        for j = 1:n
            push!(
                cells,
                Rect2f(x0 + (j - 1) * cell + 1, y - cell / 2 + 1, cell - 2, cell - 2),
            )
            push!(fills, i == j ? "#D8E2EA" : colors[states[i, j]])
        end
        d = distances[i]
        if ismissing(d)
            label(bx + 9, y, "Unavailable"; color = muted, size = 13)
        else
            w = bw * d / last(ticks)
            rect(bx, y - cell * 0.23, w, cell * 0.46, anchor ? ink : "#5084AE")
            label(bx + w + 9, y, round(d; digits = 3); size = 14, bold = anchor)
        end
    end
    poly!(ax, cells; color = fills, strokewidth = 0)
    for (i, state) in enumerate((:conserved, :gained, :lost, :unresolved))
        x = 44 + (i - 1) * 145
        count_shown = count(==(state), states) ÷ 2
        state == :unresolved && count_shown == 0 && continue
        rect(x, bottom + 22, 15, 15, colors[state])
        label(
            x + 23,
            bottom + 29,
            "$(uppercasefirst(string(state)))  $count_shown";
            size = 14,
        )
    end
    label(
        bx - 60,
        bottom + 29,
        "Shared center    $(comparison.matched_residues) residues    /    $(comparison.matched_atoms) atom pairs";
        size = 15,
        bold = true,
    )
    rect(42, bottom + 60, width - 84, 1, light)
    label(
        42,
        bottom + 86,
        "Bold positions are anchors. Each pair is counted once. $hidden additional contact records lack two rrnB positions and appear only in the table.";
        color = muted,
        size = 14,
    )
    fit_values = [
        ismissing(d) ? "unavailable" : string(round(d; digits = 3), " Å") for
        d in comparison.fits.center_rmsd_angstrom
    ]
    label(
        42,
        bottom + 112,
        "Center RMSD     Global  $(fit_values[1])       Local  $(fit_values[2])       Anchors  $(fit_values[3])";
        size = 15,
        bold = true,
    )
    _save_figure(fig, path)
end
