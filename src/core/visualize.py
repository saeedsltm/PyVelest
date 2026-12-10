from pathlib import Path

from matplotlib import rcParams
from matplotlib.lines import Line2D
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from numpy import (
    append,
    arange,
    array,
    asarray,
    linspace,
    deg2rad,
    histogram2d,
)
from obspy.geodetics.base import degrees2kilometers as d2k
from pandas import concat, read_csv
from scipy.stats import median_abs_deviation
from ultraplot import Figure
from scipy.ndimage import gaussian_filter
import cartopy.mpl.ticker as cticker

from src.io.model import read_vmodel

rcParams.update(
    {
        "font.family": "STIXGeneral",
        "mathtext.fontset": "stix",
        "font.size": 9,
    }
)


def plot_events(config, stage_n=3):

    catalog_ini_file = Path("inputs") / "catalog_qc.csv"

    if stage_n == 1:

        catalog_sel_file = Path("outputs/stage_01") / "select.csv"
        stations_sel_file = Path("outputs/stage_01") / "stations_sel.csv"
        fig_outfile = Path("figures") / f"events_st{stage_n:02d}.png"

    elif stage_n == 3:

        catalog_sel_file = Path("outputs/stage_02") / "select.csv"
        stations_sel_file = Path("outputs/stage_02") / "stations_sel.csv"
        fig_outfile = Path("figures") / f"events_st{stage_n:02d}.png"

    elif stage_n == 5:

        catalog_sel_file = Path("outputs/stage_fn") / "relocated.csv"
        stations_sel_file = Path("outputs/stage_fn") / "stations.csv"
        fig_outfile = Path("figures") / f"events_st{stage_n:02d}.png"

    cat_ini = read_csv(catalog_ini_file)
    cat_sel = read_csv(catalog_sel_file)
    stations_sel = read_csv(stations_sel_file)

    requisites = ["ort", "lat", "lon", "dep"]

    cat_ini = cat_ini.dropna(subset=requisites)
    cat_sel = cat_sel.dropna(subset=requisites)

    min_lat = config.FIGURE_SETTINGS.min_sei_lat
    max_lat = config.FIGURE_SETTINGS.max_sei_lat
    min_lon = config.FIGURE_SETTINGS.min_sei_lon
    max_lon = config.FIGURE_SETTINGS.max_sei_lon
    min_depth = config.FIGURE_SETTINGS.min_sei_depth
    max_depth = config.FIGURE_SETTINGS.max_sei_depth

    axes_shape = array(
        [
            [1],
            [2],
        ]
    )

    figsize = (5.5 / 2.54, 7.0 / 2.54)
    dpi = 300

    fig = Figure(
        figsize=figsize,
        dpi=dpi,
    )

    # Two stacked maps: initial catalog on top, relocated catalog below.
    axes = fig.add_subplots(axes_shape, proj=["cyl", "cyl"], aspect="equal")

    for ax in axes:
        for spine in ax.spines.values():
            spine.set_linewidth(0.3)
        
    # ---------------------------------------------------------
    # Basemap
    # ---------------------------------------------------------

    provinces = cfeature.NaturalEarthFeature(
        "cultural",
        "admin_1_states_provinces_lakes",
        "10m",
        facecolor="none",
    )

    for ax in axes[:, 0]:

        ax.set_extent(
            [min_lon, max_lon, min_lat, max_lat], crs=ccrs.PlateCarree()
        )

        ax.add_feature(cfeature.OCEAN.with_scale("10m"), facecolor="#dbe9f4")
        ax.add_feature(cfeature.LAND.with_scale("10m"), facecolor="#f4f0e8")
        ax.add_feature(
            cfeature.COASTLINE.with_scale("10m"),
            edgecolor="#3b3b3b",
            linewidth=0.6,
        )
        ax.add_feature(
            cfeature.BORDERS.with_scale("10m"),
            edgecolor="#5f5f5f",
            linestyle="--",
            linewidth=0.5,
        )
        ax.add_feature(
            provinces,
            edgecolor="#9a9a9a",
            linestyle=":",
            linewidth=0.35,
        )

        # Ultraplot draws its own major/minor gridliners on geo axes; style
        # those instead of adding a second graticule.
        ax.format(
            lonlocator=("multiple", 1.0),
            latlocator=("multiple", 1.0),
            lonlabels="b",
            latlabels="l",
            lonformatter=cticker.LongitudeFormatter(
                number_format=".1f",
                degree_symbol="°",
            ),
            latformatter=cticker.LongitudeFormatter(
                number_format=".1f",
                degree_symbol="°",
            ),
            dms=False,
            grid=True,
            gridlinestyle=":",
            gridlinewidth=0.25,
            gridcolor="gray",
            gridalpha=0.45,
            labelcolor="black",
            labelsize=6,
        )

    # ---------------------------------------------------------
    # Seismicity and stations
    # ---------------------------------------------------------

    def draw_map(ax, cat):

        events = ax.scatter(
            cat.lon.values,
            cat.lat.values,
            s=cat.mag.values**2 * 0.1,
            c=cat.dep.values,
            lw=0.1,
            ec="k",
            vmin=min_depth,
            vmax=max_depth,
            cmap="hawaii_r",
        )
        cbar = ax.colorbar(
            events,
            loc="ll",
            label="Depth (km)",
            width=0.5,
            ticklen=2.0,
            ticklabelsize=6,
            labelsize=5,
            orientation="vertical",
            frame=False,
            reverse=True,
        )
        cbar.ax.yaxis.set_label_position("left")
        cbar.ax.yaxis.labelpad = 6

        stations = ax.scatter(
            stations_sel.lon.values,
            stations_sel.lat.values,
            s=20,
            c=(
                stations_sel.ptcorr.values
                if stage_n == 5
                else stations_sel.nObs.values
            ),
            m="^",
            lw=0.2,
            ec="k",
            vmin=(-1 if stage_n == 5 else 0),
            vmax=(1 if stage_n == 5 else stations_sel.nObs.max()),
            joinstyle="miter",
            cmap="negpos" if stage_n == 5 else "sunrise",
        )
        cbar = ax.colorbar(
            stations,
            loc="ul",
            label="St corr (s)" if stage_n == 5 else "No. obs (#)",
            width=0.5,
            ticklen=2.0,
            ticklabelsize=6,
            labelsize=5,
            orientation="vertical",
            frame=False,
        )
        cbar.ax.yaxis.set_label_position("left")
        cbar.ax.yaxis.labelpad = 6

    draw_map(axes[0, 0], cat_ini)
    draw_map(axes[1, 0], cat_sel)

    # ---------------------------------------------------------
    # Depth histograms as small insets
    # ---------------------------------------------------------

    dep_bins = arange(min_depth, max_depth + 2, 2)
    hist_max = 0

    inset_axes = []

    for ax, cat in zip(axes[:, 0], (cat_ini, cat_sel)):

        ins = ax.inset_axes(
            [0.75, 0.725, 0.20, 0.25],
            transform="axes",
            projection="cartesian",
            zorder=10,
        )

        # Hide right and bottom spines
        ins.spines["right"].set_visible(False)
        ins.spines["bottom"].set_visible(False)

        # Transparent background
        ins.patch.set_alpha(0)

        # Major ticks
        ins.tick_params(
            axis="both",
            which="major",
            labelsize=3.5,
            length=0.8,
            width=0.25,
            pad=0.8,
        )

        # Minor ticks
        ins.tick_params(
            axis="both",
            which="minor",
            length=0.4,
            width=0.2,
        )

        counts, _, _ = ins.hist(
            cat.dep.values,
            dep_bins,
            lw=0.2,
            histtype="bar",
            filled=True,
            alpha=0.75,
            edgecolor="k",
            color="#E07A3F",
            orientation="horizontal",
        )
        hist_max = max(hist_max, counts.max())

        ins.set_ylim(max_depth + 0.5, min_depth - 0.5)
        ins.grid(
            which="major",
            linestyle=":",
            linewidth=0.2,
            color="gray",
            alpha=0.45,
        )
        ins.set_xticks([])
        ins.set_yticks(arange(min_depth, max_depth + 1, 10))
        ins.tick_params(labelsize=3.5, length=1.2, width=0.3, pad=0.8)
        for spine in ins.spines.values():
            spine.set_linewidth(0.20)
        ins.text(
            0.65,
            0.95,
            f"N={cat.shape[0]}",
            transform=ins.transAxes,
            ha="left",
            va="top",
            fontsize=4.5,
        )

        inset_axes.append(ins)

    # Same count scale in both insets so bar lengths are comparable.
    for ins in inset_axes:
        ins.set_xlim(0, 1.05 * hist_max)

    fig.save(
        fig_outfile,
        bbox_inches="tight",
    )


def plot_models(config, stage_n, run_n):

    if stage_n == 1:

        root = Path("outputs/stage_01")
        run_dir = root / f"run_{run_n:02d}"

        fig_outfile = Path("figures") / f"models_st01_run_{run_n:02d}.png"

    elif stage_n == 3:

        root = Path("outputs/stage_03")
        run_dir = root / f"run_{run_n:02d}"

        fig_outfile = Path("figures") / f"models_st03_run_{run_n:02d}.png"

    imodel = config.INPUTS.vmodel
    imodel = read_vmodel(imodel)

    imodel_files = sorted(Path(run_dir).rglob("model.mod"))
    omodels_files = sorted(Path(run_dir).rglob("velocity_states.csv"))
    amodel_file = run_dir / "summary" / "averaged.csv"
    smodel_file = run_dir / "summary" / "simplified.csv"

    imodels = [read_vmodel(m) for m in imodel_files]

    omodels = []
    for omodel_file in omodels_files:
        omodel = read_csv(omodel_file)
        if not any(omodel.columns.isin(["model", "state_type"])):
            continue
        omodel = omodel[omodel.model == 1]  # extract only vp model
        valid = omodel[omodel["state_type"].isin(["iteration", "final_state"])]
        max_iter = valid["iteration"].max()
        if (
            "final_state"
            in valid.loc[valid["iteration"] == max_iter, "state_type"].values
        ):
            selected_state = "final_state"
        else:
            selected_state = "iteration"

        omodel = valid.loc[
            (valid["iteration"] == max_iter)
            & (valid["state_type"] == selected_state)
        ]
        omodels.append(omodel)

    amodel = read_csv(amodel_file)
    amodel = amodel[amodel.model == 1]
    smodel = read_csv(smodel_file)
    smodel = smodel[smodel.model == 1]

    depth_min = config.FIGURE_SETTINGS.min_vel_depth
    depth_max = config.FIGURE_SETTINGS.max_vel_depth

    velp_min = config.FIGURE_SETTINGS.min_vel_vp
    velp_max = config.FIGURE_SETTINGS.max_vel_vp

    figsize = (4.5 / 2.54, 6.0 / 2.54)
    dpi = 300
    show_initial = True
    xlim = (
        velp_min,
        velp_max,
    )
    ylim = (
        depth_max,
        depth_min,
    )

    # ---------------------------------------------------------
    # Select velocity type
    # ---------------------------------------------------------

    layer_attribute = "layers_vp"
    initial_layers = imodel.layers_vp

    # ---------------------------------------------------------
    # Create figure
    # ---------------------------------------------------------

    fig = Figure(figsize=figsize, dpi=dpi)
    ax = fig.add_subplot()

    # ---------------------------------------------------------
    # Plot initial/reference model
    # ---------------------------------------------------------

    if show_initial:

        velocity = asarray(
            [layer.vel for layer in initial_layers],
            dtype=float,
        )
        velocity = append(velocity, velocity[-1])

        depth = asarray(
            [layer.depth for layer in initial_layers],
            dtype=float,
        )
        depth = append(depth, depth_max * 2)

        ax.plot(
            velocity,
            depth,
            drawstyle="steps-pre",
            linewidth=0.6,
            label="Initial model",
            color="violet5",
            zorder=70,
        )

    # ---------------------------------------------------------
    # Plot random models
    # ---------------------------------------------------------

    for i, model in enumerate(imodels):

        layers = getattr(model, layer_attribute)

        velocity = asarray(
            [layer.vel for layer in layers],
            dtype=float,
        )
        velocity = append(velocity, velocity[-1])

        depth = asarray(
            [layer.depth for layer in layers],
            dtype=float,
        )
        depth = append(depth, depth_max * 2)

        # Stepwise layered velocity model
        ax.plot(
            velocity,
            depth,
            drawstyle="steps-pre",
            linewidth=0.4,
            label="Random models" if i == 0 else None,
            color="gray5",
            zorder=50,
        )

    # ---------------------------------------------------------
    # Plot inverted models
    # ---------------------------------------------------------

    for i, model in enumerate(omodels):

        velocity = model.velocity.values
        velocity = append(velocity, velocity[-1])
        depth = model.depth.values
        depth = append(depth, depth_max * 2)

        # Stepwise layered velocity model
        ax.plot(
            velocity,
            depth,
            drawstyle="steps-pre",
            linewidth=0.6,
            label="Inverted models" if i == 0 else None,
            alpha=0.50,
            color="teal5",
            zorder=60,
        )

    # ---------------------------------------------------------
    # Plot averaged model
    # ---------------------------------------------------------

    velocity = amodel.velocity.values
    velocity = append(velocity, velocity[-1])
    depth = amodel.depth.values
    depth = append(depth, depth_max * 2)

    # Stepwise layered velocity model
    ax.plot(
        velocity,
        depth,
        drawstyle="steps-pre",
        linewidth=0.6,
        label="Averaged model",
        color="orange5",
        zorder=80,
    )

    # ---------------------------------------------------------
    # Plot simplified model
    # ---------------------------------------------------------

    velocity = smodel.velocity.values
    velocity = append(velocity, velocity[-1])
    depth = smodel.depth.values
    depth = append(depth, depth_max * 2)

    # Stepwise layered velocity model
    ax.plot(
        velocity,
        depth,
        drawstyle="steps-pre",
        linewidth=1.0,
        label="Simplified model",
        color="darkred",
        zorder=90,
    )

    # ---------------------------------------------------------
    # Axes
    # ---------------------------------------------------------

    ax.invert_yaxis()

    # Hide right and bottom spines
    ax.spines["right"].set_visible(False)
    ax.spines["bottom"].set_visible(False)

    # ---------------------------------------------------------
    # Ticks
    # ---------------------------------------------------------

    ax.tick_params(
        axis="both",
        which="major",
        direction="in",
        length=1.2,
        width=0.3,
        labelsize=5,
        top=True,
        bottom=False,
        left=True,
        right=False,
        labeltop=True,
        labelbottom=False,
    )

    ax.tick_params(
        axis="both",
        which="minor",
        direction="in",
        length=0.6,
        width=0.2,
        top=True,
        bottom=False,
        left=True,
        right=False,
    )

    ax.minorticks_on()

    # ---------------------------------------------------------
    # Formatter
    # ---------------------------------------------------------

    ax.format(
        xlabel="Vp (km/s)",
        xlabelweight="bold",
        xformatter="%.1f",
        xlim=xlim,
        ylabel="Depth (km)",
        ylabelweight="bold",
        ylim=ylim,
    )

    # Move X-axis label to top
    ax.xaxis.set_label_position("top")

    # ---------------------------------------------------------
    # Grid
    # ---------------------------------------------------------

    ax.grid(which="major", alpha=0.2, linewidth=0.3, linestyle=":")

    # ---------------------------------------------------------
    # Legend
    # ---------------------------------------------------------

    ax.legend(fontsize=5, frameon=False, loc="lower left", ncol=1, pad=0.5)

    fig.save(fig_outfile)


def _iteration_stats(attempts, column):

    return (
        attempts.groupby("iteration")[column]
        .agg(
            mean="mean",
            robust_std=lambda x: median_abs_deviation(
                x, scale="normal", nan_policy="omit"
            ),
            q05=lambda x: x.quantile(0.05),
            q25=lambda x: x.quantile(0.25),
            q75=lambda x: x.quantile(0.75),
            q95=lambda x: x.quantile(0.95),
        )
        .sort_index()
    )


def plot_statistics(config, stage_n):

    if stage_n == 1:

        root = Path("outputs/stage_01")
        n_runs = config.STAGE_01.n_runs
        fig_outfile = Path("figures") / "statistics_st01.png"

    elif stage_n == 3:

        root = Path("outputs/stage_03")
        n_runs = config.STAGE_03.n_runs
        fig_outfile = Path("figures") / "statistics_st03.png"

    max_res = config.FIGURE_SETTINGS.max_res

    # ---------------------------------------------------------
    # Statistics per run
    # ---------------------------------------------------------

    stats = {}

    for run_n in range(1, n_runs + 1):

        run_dir = root / f"run_{run_n:02d}"

        attempts_files = sorted(Path(run_dir).rglob("attempts.csv"))
        attempts = concat(
            [read_csv(file) for file in attempts_files],
            ignore_index=True,
        )

        stats[run_n] = (
            _iteration_stats(attempts, "data_variance"),
            _iteration_stats(attempts, "rms_residual"),
        )

    # ---------------------------------------------------------
    # Figure
    # ---------------------------------------------------------

    figsize = (9.0 / 2.54, 6.0 / 2.54)
    dpi = 300

    fig = Figure(figsize=figsize, dpi=dpi, share=False)

    ax_left, ax_right = fig.add_subplots(ncols=2)

    colors = rcParams["axes.prop_cycle"].by_key()["color"]

    for run_n, (datavar, rms) in stats.items():

        color = colors[(run_n - 1) % len(colors)]

        for ax, values in ((ax_left, datavar), (ax_right, rms)):

            x = values.index

            # Spread over the starting models of this run. Arrays rather
            # than pandas Series, whose names ultraplot would auto-label.
            ax.fill_between(
                x,
                values["q05"].values,
                values["q95"].values,
                alpha=0.07,
                color=color,
                lw=0,
            )
            ax.fill_between(
                x,
                values["q25"].values,
                values["q75"].values,
                alpha=0.16,
                color=color,
                lw=0,
            )

            ax.plot(
                x,
                values["mean"].values,
                linewidth=0.9,
                color=color,
                label=f"Run {run_n:02d}",
            )
            ax.plot(
                x,
                (values["mean"] + values["robust_std"]).values,
                linestyle="--",
                linewidth=0.4,
                color=color,
            )
            ax.plot(
                x,
                (values["mean"] - values["robust_std"]).values,
                linestyle="--",
                linewidth=0.4,
                color=color,
            )

    # ---------------------------------------------------------
    # Axes
    # ---------------------------------------------------------

    ax_left.set_ylabel(r"Data Variance ($s^2$)", fontweight="bold")
    ax_right.set_ylabel(r"RMS Residual ($s$)", fontweight="bold")

    for ax in (ax_left, ax_right):
        ax.set_xlabel("Iteration", fontweight="bold")
        ax.set_ylim(0, max_res)

    it_min = min(datavar.index.min() for datavar, _ in stats.values())
    it_max = max(datavar.index.max() for datavar, _ in stats.values())

    for ax in (ax_left, ax_right):
        ax.format(xlocator=arange(int(it_min), int(it_max) + 1, 2), fontsize=6)

    # ---------------------------------------------------------
    # Ticks and grid
    # ---------------------------------------------------------

    for ax in (ax_left, ax_right):

        ax.tick_params(
            which="major",
            direction="in",
            length=1,
            width=0.5,
            labelsize=5,
            top=True,
            right=True,
        )
        ax.tick_params(
            which="minor",
            direction="in",
            length=0.5,
            width=0.15,
            top=True,
            right=True,
        )
        ax.minorticks_on()
        ax.grid(
            which="major",
            alpha=0.2,
            linewidth=0.3,
            linestyle=":",
        )

    # ---------------------------------------------------------
    # Legend
    # ---------------------------------------------------------

    sigma_handle = Line2D([], [], linestyle="--", linewidth=0.5, color="gray")

    for ax in (ax_left, ax_right):

        handles, labels = ax.get_legend_handles_labels()
        ax.legend(
            handles + [sigma_handle],
            labels + [r"$\pm$ robust $\sigma$"],
            fontsize=4,
            frameon=False,
            loc="upper right",
            ncol=1,
        )

    # ---------------------------------------------------------
    # Save
    # ---------------------------------------------------------

    fig.save(fig_outfile)


def plot_dislocations(config, stage_n, run_n):

    fig_outfile = Path("figures") / f"dislocation_{run_n:02d}.png"

    catalog_ini_file = Path("outputs/stage_02") / "select.csv"
    catalog_prt_file = (
        Path("outputs/stage_04") / f"run_{run_n:02d}" / "perturb.csv"
    )
    catalog_fin_file = (
        Path("outputs/stage_04") / f"run_{run_n:02d}" / "relocated.csv"
    )
    catalog_ref_file = Path("outputs/stage_04") / "run_00" / "relocated.csv"

    if not catalog_ref_file.exists():
        raise FileNotFoundError(
            f"Stage-04 control reference not found: {catalog_ref_file}"
        )

    cat_ini = read_csv(catalog_ini_file)
    cat_prt = read_csv(catalog_prt_file)
    cat_fin = read_csv(catalog_fin_file)
    cat_ref = read_csv(catalog_ref_file)

    n_evt = min(len(cat_ini), len(cat_prt), len(cat_fin), len(cat_ref))
    cat_ini = cat_ini.iloc[:n_evt].reset_index(drop=True)
    cat_prt = cat_prt.iloc[:n_evt].reset_index(drop=True)
    cat_fin = cat_fin.iloc[:n_evt].reset_index(drop=True)
    cat_ref = cat_ref.iloc[:n_evt].reset_index(drop=True)

    delta = [
        config.STAGE_04.dx_km * 1.5,
        config.STAGE_04.dy_km * 1.5,
        config.STAGE_04.dz_km * 1.5,
    ]

    min_gap = 50
    max_gap = config.EVENT_SELECTION.max_gap_deg
    min_mds = 0
    max_mds = 200

    # ------------------------------------------------------------------
    # Dislocations
    # ------------------------------------------------------------------
    components = ["lat", "lon", "dep"]

    # Imposed shift is measured from the input catalog; the relocation effect
    # is measured from the zero-perturbation control.
    dis_prt = cat_prt[components] - cat_ini[components]
    dis_fin = cat_fin[components] - cat_ref[components]

    axes_shape = array(
        [
            [1, 2, 3],
            [4, 5, 6],
        ]
    )

    figsize = (5.5 / 2.54, 6.0 / 2.54)
    dpi = 300

    fig = Figure(
        figsize=figsize,
        dpi=dpi,
        share=False,
    )

    axs = fig.add_subplots(axes_shape)
    axs.grid(
        which="major",
        alpha=0.2,
        linewidth=0.3,
        linestyle=":",
    )
    # ---------------------------------------------------------
    # Dislocations
    # ---------------------------------------------------------

    for j, component in enumerate(components):

        # ==============================================================
        # Row 1: dislocations for individual events
        # ==============================================================
        ax = axs[0, j]
        ax.format(
            ylim=(-delta[j], delta[j]),
            xlabel="Event",
            ylabel=f"$\\Delta${component} (km)",
        )

        x = arange(len(cat_ini))

        # Azimuthal gap constrains the epicenter; minimum station distance
        # constrains the depth. The VELEST CNV output carries the gap but not
        # the minimum distance, so the latter is taken from the input catalog
        # (dmn), which a +-few-km perturbation does not change.
        if component == "dep":
            color_prt = cat_prt.dmn.values
            color_fin = cat_prt.dmn.values
        else:
            color_prt = cat_prt.gap.values
            color_fin = cat_fin.gap.values

        ax.scatter(
            x,
            (
                d2k(dis_prt[component].values)
                if j < 2
                else dis_prt[component].values
            ),
            s=cat_ini.mag.values**2 * 0.1,
            c=color_prt,
            lw=0.1,
            ec="k",
            m="h",
            vmin=min_mds if component == "dep" else min_gap,
            vmax=max_mds if component == "dep" else max_gap,
            cmap="Spectral_r",
        )
        points = ax.scatter(
            x,
            (
                d2k(dis_fin[component].values)
                if j < 2
                else dis_fin[component].values
            ),
            s=cat_ini.mag.values**2 * 0.1,
            c=color_fin,
            lw=0.1,
            ec="k",
            m="o",
            vmin=min_mds if component == "dep" else min_gap,
            vmax=max_mds if component == "dep" else max_gap,
            cmap="Spectral_r",
        )
        ax.axhline(0, lw=0.8, ls="--")
        ax.colorbar(
            points,
            loc="right",
            label=(
                "Min distance (km)"
                if component == "dep"
                else "Azimuthal gap (°)"
            ),
            pad=0.1,
            width=0.1,
        )

        # ==============================================================
        # Row 2: histograms
        # ==============================================================
        ax = axs[1, j]

        ax.format(
            xlim=(-delta[j], delta[j]),
            ylabel="Number of events",
            xlabel=f"$\\Delta${component} (km)",
        )

        data = (
            d2k(dis_prt[component].dropna())
            if j < 2
            else dis_prt[component].dropna()
        ).values
        # mean_prt = data.mean()
        # std_prt = median_abs_deviation(data, scale="normal", nan_policy="omit")
        ax.hist(
            data,
            linspace(-delta[j], delta[j], 11),
            lw=0.3,
            histtype="bar",
            filled=True,
            alpha=0.7,
            edgecolor="k",
            color="#E07A3F",
            label="Initial → Perturbed" if j == 0 else None,
        )
        data = (
            d2k(dis_fin[component].dropna())
            if j < 2
            else dis_fin[component].dropna()
        ).values
        mean_fin = data.mean()
        std_fin = median_abs_deviation(data, scale="normal", nan_policy="omit")
        ax.hist(
            data,
            linspace(-delta[j], delta[j], 11),
            lw=0.3,
            histtype="bar",
            filled=True,
            alpha=0.7,
            edgecolor="k",
            color="#4C78A8",
            label="Control → Final" if j == 0 else None,
        )

        ax.text(
            0.97,
            0.97,
            (
                # f"Perturbed: μ = {mean_prt:.2f}\n"
                # f"             σ = {std_prt:.2f}\n"
                f"μ = {mean_fin:.2f}\n"
                f"σ = {std_fin:.2f}"
            ),
            transform=ax.transAxes,
            ha="right",
            va="top",
            fontsize=8,
        )
        ax.axvline(0, lw=0.8, ls="--")

    fig.legend(loc="t")

    fig.save(
        fig_outfile,
        bbox_inches="tight",
    )


def plot_sta_azi(config, stage_n):

    catalog_ini_file = Path("inputs") / "catalog_qc.csv"
    fig_outfile = Path("figures") / f"sta_azi_{stage_n:02d}.png"

    # Read phase arrivals.
    data = read_csv(catalog_ini_file)
    data = data.dropna(subset=["pha", "azm", "dis"]).copy()

    data["pha"] = data["pha"].str.upper()
    data["azm"] = data["azm"] % 360

    # Binning parameters.
    azi_width = 5
    dist_width = 10

    azi_bins = arange(0, 360 + azi_width, azi_width)

    dist_max = config.STUDY_AREA.stations_within
    dist_bins = arange(0, dist_max + dist_width, dist_width)

    theta_edges = deg2rad(azi_bins)

    # Calculate 2D histograms.
    phases = ["P", "S"]
    histograms = {}

    for phase in phases:

        subset = data[data["pha"] == phase]

        H, _, _ = histogram2d(
            subset["azm"],
            subset["dis"],
            bins=[azi_bins, dist_bins],
        )

        histograms[phase] = H.T

    # Smooth density fields.
    sigma_azi = 2.0
    sigma_dist = 2.0

    smoothed = {
        phase: gaussian_filter(
            H,
            sigma=(sigma_dist, sigma_azi),
            mode=("nearest", "wrap"),
        )
        for phase, H in histograms.items()
    }

    # Shared color scale.
    vmax = max(H.max() for H in smoothed.values())

    # Figure.
    figsize = (12 / 2.54, 6.5 / 2.54)
    dpi = 300

    fig = Figure(
        figsize=figsize,
        dpi=dpi,
    )

    axes_shape = array([[1, 2]])

    axes = fig.add_subplots(
        axes_shape,
        ncols=2,
        proj="polar",
        refwidth=3.5,
    )

    axes.grid(
        which="major",
        alpha=0.2,
        linewidth=0.3,
        linestyle=":",
    )

    # Plot smoothed polar density maps.
    for ax, phase in zip(axes, phases):

        H = smoothed[phase]

        mesh = ax.pcolormesh(
            theta_edges,
            dist_bins,
            H,
            cmap="rocket_r",
            vmin=0,
            vmax=vmax,
            shading="flat",
        )

        ax.format(
            title=f"{phase}-wave (N={int(histograms[phase].sum())})",
            theta0="N",
            thetadir=-1,
            thetalocator=45,
            rlim=(0, dist_max),
            grid=True,
        )

    # Shared colorbar.
    fig.colorbar(
        mesh,
        loc="r",
        label="Smoothed number of observations",
    )

    fig.format(
        suptitle="Station Azimuth-Distance Observation Density",
    )

    fig.save(
        fig_outfile,
        bbox_inches="tight",
    )


def plot_loc_unc(config):

    min_depth = config.FIGURE_SETTINGS.min_sei_depth
    max_depth = config.FIGURE_SETTINGS.max_sei_depth
    max_res = config.FIGURE_SETTINGS.max_res

    # ============================================================
    # Input files
    # ============================================================

    files = [
        # Path("outputs/stage_02/relocated.csv"),
        Path("outputs/stage_05/relocated.csv"),
    ]

    labels = [
        # "Stage02",
        "Stage05",
    ]

    data = {label: read_csv(file) for file, label in zip(files, labels)}

    # ============================================================
    # Create UltraPlot figure
    # ============================================================

    png_file = Path("figures/unc_01.png")

    axes_shape = array(
        [
            [1, 2, 3],
        ]
    )

    figsize = (5.5 / 2.54, 6.0 / 2.54)
    dpi = 300

    fig = Figure(figsize=figsize, dpi=dpi, share=False)
    axs = fig.add_subplots(axes_shape)

    axs.grid(True, ls=":")
    axs[0].invert_yaxis()

    for label, df in data.items():

        x = df["dep"].values
        axs[0].histh(
            x,
            bins=linspace(min_depth, max_depth, int(max_depth) + 1),
            lw=0.3,
            histtype="bar",
            filled=True,
            edgecolor="w",
            color="gray",
        )
        axs[0].set_xlabel("Events (#)")
        axs[0].set_ylabel("Depth (km)")

        x = df["gap"].values
        axs[1].hist(
            x,
            bins=linspace(30, 360, 21),
            lw=0.3,
            histtype="bar",
            filled=True,
            edgecolor="w",
            color="gray",
        )
        axs[1].set_xlabel("Gap (°)")
        axs[1].set_ylabel("Events (#)")

        x = df["rms"].values
        axs[2].hist(
            x,
            bins=linspace(0, max_res, 21),
            lw=0.3,
            histtype="bar",
            filled=True,
            edgecolor="w",
            color="gray",
        )
        axs[2].set_xlabel("RMS (s)")
        axs[2].set_ylabel("Events (#)")

    fig.savefig(png_file, dpi=300)

    # ============================================================
    # Create UltraPlot figure
    # ============================================================

    png_file = Path("figures/unc_02.png")
    axes_shape = array(
        [
            [1, 2],
        ]
    )

    figsize = (5.5 / 2.54, 6.0 / 2.54)
    dpi = 300

    fig = Figure(
        figsize=figsize,
        dpi=dpi,
        share=False,
    )
    axs = fig.add_subplots(axes_shape)
    axs.grid(True, ls=":")

    for label, df in data.items():

        df = df[df.dep <= 30]

        x = df["erh"].values
        axs[0].hist(
            x,
            bins=linspace(0, 10.0, 20),
            lw=0.3,
            histtype="bar",
            filled=True,
            edgecolor="w",
            color="gray",
        )
        axs[0].set_xlabel("ERH (km)")
        axs[0].set_ylabel("Events (#)")

        x = df["erz"].values
        axs[1].hist(
            x,
            bins=linspace(0, 10.0, 20),
            lw=0.3,
            histtype="bar",
            filled=True,
            edgecolor="w",
            color="gray",
        )
        axs[1].set_xlabel("ERZ (km)")
        axs[1].set_ylabel("Events (#)")

    fig.savefig(png_file, dpi=300)

    # ============================================================
    # Create UltraPlot figure
    # ============================================================

    png_file = Path("figures/unc_03.png")
    axes_shape = array(
        [
            # [1, 2] if config.SYNTHETIC_MODELS.phase_mode > 1 else [1],
            [1]
        ]
    )

    figsize = (5.5 / 2.54, 6.0 / 2.54)
    dpi = 300

    fig = Figure(figsize=figsize, dpi=dpi, sharey=True)
    axs = fig.add_subplots(axes_shape)

    axs.format(
        xlim=(-max_res, max_res),
        xlabel="Phases residual (s)",
        ylabel="Events (#)",
    )
    axs.grid(True, ls=":")

    for label, df in data.items():

        x = df[df.pha == "P"].res.values
        axs[0].hist(
            x,
            bins=linspace(-max_res, max_res, 21),
            lw=0.3,
            histtype="bar",
            filled=True,
            edgecolor="w",
            color="gray",
            label="P-phase",
            alpha=0.75,
        )

        if config.SYNTHETIC_MODELS.phase_mode > 1:
            x = df[df.pha == "S"].res.values
            axs[0].hist(
                x,
                bins=linspace(-max_res, max_res, 21),
                lw=0.3,
                histtype="bar",
                filled=True,
                edgecolor="w",
                color="khaki",
                label="S-phase",
                alpha=0.75,
            )
        axs[0].legend(loc="ur", ncol=1, frame=False)

    fig.savefig(png_file, dpi=300)
