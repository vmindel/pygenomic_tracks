# Geometry

`pygenomic_tracks.geometry` computes what a track contains (signal steps,
gene parts, link anchors, logo stacks, row assignments) without drawing it.
The matplotlib tracks are built on it; call these functions directly when you
want to inspect a track's computed geometry without creating a figure.

Nothing here takes a matplotlib `Axes`. Where the screen matters, the
resolution is an argument: `n_bins` for signal, `bp_per_px` and `dpi` for
label-aware packing.

::: pygenomic_tracks.geometry
    options:
      members:
        - signal_steps
        - bin_signal
        - to_stairs
        - gene_models
        - link_arcs
        - logo_stacks
        - position_totals
        - feature_rows
        - text_width_bp
        - widen
        - pack_rows
        - genomic_unit
