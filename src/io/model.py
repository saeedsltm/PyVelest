from pathlib import Path
from shutil import copy

from numpy import allclose, arange, array_equal
from pandas import DataFrame, concat, read_csv

from src.model.Models import LAYER, VMODEL


def read_vmodel(vmodel_file: str | Path) -> VMODEL:
    vmodel = VMODEL.model_construct()
    with open(vmodel_file) as f:
        for l, line in enumerate(f):
            if l == 0:
                vmodel.model_name = line.strip()
            elif l == 1:
                vmodel.n_layers, _header = [
                    int(v) if i == 0 else v for i, v in enumerate(line.split())
                ]
            elif 1 < l < vmodel.n_layers + 2:
                vel, depth, vdamp = [float(i) for i in line.split()[:3]]
                layer = LAYER.model_validate(
                    {"vel": vel, "depth": depth, "vdamp": vdamp}
                )
                vmodel.layers_vp.append(layer)
            elif vmodel.n_layers + 2 < l < 2 * (vmodel.n_layers + 2):
                vel, depth, vdamp = [float(i) for i in line.split()[:3]]
                layer = LAYER.model_validate(
                    {"vel": vel, "depth": depth, "vdamp": vdamp}
                )
                vmodel.layers_vs.append(layer)
    return vmodel


def simplify_model(
    df,
    averaged_modelfile,
    simplified_modelfile,
    velocity_threshold=0.2,
    depth_threshold=None,
):
    """
    Calculate the average velocity model from the last inversion
    iteration and simplify it by merging adjacent layers.

    The first layer is always preserved and is never merged.

    Two adjacent layers can be merged based on either of the following
    criteria:

    1. Velocity criterion:
       The absolute velocity differences between adjacent layers are
       smaller than or equal to ``velocity_threshold``.

       If Vs exists, both Vp and Vs must satisfy this criterion.

    2. Depth criterion:
       If ``depth_threshold`` is specified, layers whose depth
       separation is smaller than or equal to ``depth_threshold`` can
       also be merged.

       When a merge occurs because of the depth criterion, the depth
       of the resulting layer is set to the mean of the two original
       depths.

    Vs is optional. If no Vs model (model=2) is present, the
    simplification is performed using Vp only.

    Parameters
    ----------
    df : pandas.DataFrame
        DataFrame containing all inverted velocity models.

        Required columns:

            iteration
            model
            layer
            depth
            velocity

        model=1 -> Vp
        model=2 -> Vs

    averaged_modelfile : str or path-like
        Output file for the averaged model.

    simplified_modelfile : str or path-like
        Output file for the simplified model.

    velocity_threshold : float, default=0.2
        Maximum absolute velocity difference between two adjacent
        layers for velocity-based merging.

        If Vs exists, both conditions must be satisfied:

            abs(dVp) <= velocity_threshold
            abs(dVs) <= velocity_threshold

    depth_threshold : float or None, default=None
        Maximum depth separation between two adjacent layers for
        depth-based merging.

        If specified, two adjacent layers are merged when their depth
        separation is smaller than or equal to this value.

        A depth-based merge does not require the velocity criterion
        to be satisfied.

        When a depth-based merge occurs, the depth of the resulting
        layer is the mean of the two layer depths.

        If None, depth-based merging is disabled.

    Returns
    -------
    average_df : pandas.DataFrame
        Averaged model from the last inversion iteration.

    final_df : pandas.DataFrame
        Final averaged and simplified velocity model.
    """

    # =============================================================
    # 1. Validation
    # =============================================================

    required_columns = {
        "iteration",
        "model",
        "layer",
        "depth",
        "velocity",
    }

    missing = required_columns.difference(df.columns)

    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")

    if df.empty:
        raise ValueError("Input DataFrame is empty.")

    if velocity_threshold < 0:
        raise ValueError("velocity_threshold must be >= 0.")

    if depth_threshold is not None and depth_threshold < 0:
        raise ValueError("depth_threshold must be >= 0 or None.")

    # Work on a copy so the input DataFrame is never modified.
    data = df.copy()

    # =============================================================
    # 2. Select last inversion iteration
    # =============================================================

    # valid = data[data["state_type"].isin(["iteration", "final_state"])]
    # max_iter = valid["iteration"].max()
    # if "final_state" in valid.loc[
    #     valid["iteration"] == max_iter, "state_type"
    # ].values:
    #     selected_state = "final_state"
    # else:
    #     selected_state = "iteration"
    
    # data = valid.loc[
    #     (valid["iteration"] == max_iter) &
    #     (valid["state_type"] == selected_state)
    # ].copy() 

    # =============================================================
    # 3. Check Vp and Vs availability
    # =============================================================

    models = set(data["model"].unique())

    # Vp is mandatory.
    if 1 not in models:
        raise ValueError("No Vp model found (model=1).")

    # Vs is optional.
    has_vs = 2 in models

    # =============================================================
    # 4. Average Vp
    # =============================================================

    vp = (
        data[data["model"] == 1]
        .groupby("layer", as_index=False)
        .agg(
            depth=("depth", "mean"),
            velocity=("velocity", "mean"),
        )
        .sort_values("layer")
        .reset_index(drop=True)
    )

    # =============================================================
    # 5. Average Vs -- only if available
    # =============================================================

    if has_vs:

        vs = (
            data[data["model"] == 2]
            .groupby("layer", as_index=False)
            .agg(
                depth=("depth", "mean"),
                velocity=("velocity", "mean"),
            )
            .sort_values("layer")
            .reset_index(drop=True)
        )

    else:

        vs = None

    # =============================================================
    # 6. Check Vp / Vs structure
    # =============================================================

    if has_vs:

        if not array_equal(
            vp["layer"].to_numpy(),
            vs["layer"].to_numpy(),
        ):
            raise ValueError("Vp and Vs have different layer structures.")

        if not allclose(
            vp["depth"].to_numpy(),
            vs["depth"].to_numpy(),
        ):
            vs["depth"] = vp["depth"].copy()

    # =============================================================
    # 7. Construct averaged DataFrame
    # =============================================================

    average_vp = DataFrame(
        {
            # "iteration": max_iter,
            "model": 1,
            "layer": vp["layer"],
            "depth": vp["depth"],
            "velocity": vp["velocity"],
        }
    )

    if has_vs:

        average_vs = DataFrame(
            {
                # "iteration": max_iter,
                "model": 2,
                "layer": vs["layer"],
                "depth": vs["depth"],
                "velocity": vs["velocity"],
            }
        )

        average_df = concat(
            [
                average_vp,
                average_vs,
            ],
            ignore_index=True,
        )

    else:

        average_df = average_vp.copy()

    # =============================================================
    # 8. Create common layer representation
    # =============================================================

    layers = DataFrame(
        {
            "layer": vp["layer"].to_numpy(),
            "depth": vp["depth"].to_numpy(),
            "vp": vp["velocity"].to_numpy(dtype=float),
        }
    )

    if has_vs:
        layers["vs"] = vs["velocity"].to_numpy(dtype=float)

    # =============================================================
    # 9. Simplify the model
    #
    # IMPORTANT:
    #
    # Index 0 = first layer.
    #
    # It is permanently fixed and is NEVER merged.
    #
    # Therefore simplification starts from index 1.
    # =============================================================

    changed = True

    while changed:

        changed = False

        # Start from layer 2.
        #
        # Index 0 is the fixed first layer.

        i = 1

        while i < len(layers) - 1:

            current = layers.iloc[i]
            deeper = layers.iloc[i + 1]

            # -----------------------------------------------------
            # A. Vp velocity difference
            # -----------------------------------------------------

            dvp = abs(deeper["vp"] - current["vp"])

            # -----------------------------------------------------
            # B. Velocity-based merge criterion
            # -----------------------------------------------------

            if has_vs:

                dvs = abs(deeper["vs"] - current["vs"])

                velocity_merge = (
                    dvp <= velocity_threshold and dvs <= velocity_threshold
                )

            else:

                velocity_merge = dvp <= velocity_threshold

            # -----------------------------------------------------
            # C. Depth-based merge criterion
            # -----------------------------------------------------

            depth_difference = deeper["depth"] - current["depth"]

            if depth_threshold is not None:

                depth_merge = depth_difference <= depth_threshold

            else:

                depth_merge = False

            # -----------------------------------------------------
            # D. Final merge criterion
            #
            # Merge if EITHER:
            #
            #   velocity criterion is satisfied
            #
            # OR
            #
            #   depth criterion is satisfied.
            # -----------------------------------------------------

            merge = velocity_merge or depth_merge

            # -----------------------------------------------------
            # E. Perform merge
            # -----------------------------------------------------

            if merge:

                # -------------------------------------------------
                # Average Vp
                # -------------------------------------------------

                layers.at[
                    layers.index[i + 1],
                    "vp",
                ] = (current["vp"] + deeper["vp"]) / 2.0

                # -------------------------------------------------
                # Average Vs if available
                # -------------------------------------------------

                if has_vs:

                    layers.at[
                        layers.index[i + 1],
                        "vs",
                    ] = (current["vs"] + deeper["vs"]) / 2.0

                # -------------------------------------------------
                # Determine new depth
                #
                # If the merge was caused by the depth criterion,
                # use the mean depth.
                #
                # Otherwise preserve the original behavior and
                # use the top depth of the current layer.
                # -------------------------------------------------

                if depth_merge:

                    merged_depth = (current["depth"] + deeper["depth"]) / 2.0

                else:

                    merged_depth = current["depth"]

                layers.at[
                    layers.index[i + 1],
                    "depth",
                ] = merged_depth

                # -------------------------------------------------
                # Remove current layer
                # -------------------------------------------------

                layers = layers.drop(index=layers.index[i]).reset_index(
                    drop=True
                )

                changed = True

                # -------------------------------------------------
                # Do NOT increment i.
                #
                # The newly merged layer must be tested against
                # the next deeper layer.
                # -------------------------------------------------

            else:

                i += 1

    # =============================================================
    # 10. Renumber layers
    # =============================================================

    layers["layer"] = arange(
        1,
        len(layers) + 1,
    )

    # =============================================================
    # 11. Convert back to long DataFrame
    # =============================================================

    final_vp = DataFrame(
        {
            # "iteration": max_iter,
            "model": 1,
            "layer": layers["layer"],
            "depth": layers["depth"],
            "velocity": layers["vp"],
        }
    )

    if has_vs:

        final_vs = DataFrame(
            {
                # "iteration": max_iter,
                "model": 2,
                "layer": layers["layer"],
                "depth": layers["depth"],
                "velocity": layers["vs"],
            }
        )

        final_df = concat(
            [
                final_vp,
                final_vs,
            ],
            ignore_index=True,
        )

    else:

        final_df = final_vp.copy()

    # =============================================================
    # 12. Save results
    # =============================================================

    average_df.to_csv(
        averaged_modelfile,
        index=False,
    )

    final_df.to_csv(
        simplified_modelfile,
        index=False,
    )

    # =============================================================
    # 13. Return results
    # =============================================================

    return average_df, final_df


def write_vmodel(vmodel: VMODEL, vmodelout: str | Path):
    with open(vmodelout, "w") as fp:
        fp.write(f"{vmodel.model_name[:40]:40}\n")
        fp.write(
            f"{vmodel.n_layers:3d}        vel,depth,vdamp,phase(f5.2,5x,f7.2,2x,f7.3,3x,a1)\n"
        )
        for i, layer in enumerate(vmodel.layers_vp):
            line = f"{layer.vel:5.2f}     {layer.depth:5.2f}    {layer.vdamp:5.2f}"
            if i == 0:
                fp.write(line + "           P-VELOCITY MODEL\n")
            else:
                fp.write(line + "\n" if i + 2 <= vmodel.n_layers else line)
        if bool(vmodel.layers_vs):
            fp.write(f"\n{vmodel.n_layers:3d}\n")
            for i, layer in enumerate(vmodel.layers_vs):
                line = f"{layer.vel:5.2f}     {layer.depth:5.2f}    {layer.vdamp:5.2f}"
                if i == 0:
                    fp.write(line + "           S-VELOCITY MODEL\n")
                else:
                    fp.write(
                        line + "\n" if i + 2 <= 2 * vmodel.n_layers else line
                    )


def simplified2vmodel(config, simplified_modelfile, final_modelfile):
    first_layer_dmp = config.SYNTHETIC_MODELS.first_layer_dmp
    last_layer_dmp = config.SYNTHETIC_MODELS.last_layer_dmp
    vmodel = VMODEL.model_construct()
    model_df = read_csv(simplified_modelfile)
    vmodel.model_name = "Simplified"
    vmodel.n_layers = (
        int(model_df.shape[0] / 2)
        if 2 in model_df.model.values
        else model_df.shape[0]
    )    
    for r, row in model_df.iterrows():
        if row.model == 1:
            layer = LAYER.model_validate(
                {
                    "vel": row.velocity,
                    "depth": row.depth,
                    "vdamp": (
                        first_layer_dmp
                        if r == 0
                        else (
                            last_layer_dmp
                            if r == (vmodel.n_layers - 1)
                            else 1.0
                        )
                    ),
                }
            )
            vmodel.layers_vp.append(layer)
        elif row.model == 2:
            # vmodel.n_layers /= 2
            layer = LAYER.model_validate(
                {
                    "vel": row.velocity,
                    "depth": row.depth,
                    "vdamp": (
                        first_layer_dmp
                        if r == vmodel.n_layers
                        else (
                            last_layer_dmp
                            if r == (vmodel.n_layers - 1) * 2
                            else 1.0
                        )
                    ),
                }
            )
            vmodel.layers_vs.append(layer)
    write_vmodel(vmodel, final_modelfile)


def prepare_model(config, stage_n, run_n=None):
    if stage_n == 1:

        # outputs
        rootout = Path("outputs/stage_01")
        run_dir = rootout / f"run_{run_n:02d}"

        # Read / Implement / Write
        if run_n == 1:
            vmodel_input = Path("inputs") / "vmodel.dat"
        else:
            vmodel_input = (
                rootout / f"run_{run_n-1:02d}" / "summary" / "model.mod"
            )
        n_models = config.SYNTHETIC_MODELS.n_models
        velocity_std = config.SYNTHETIC_MODELS.velocity_std
        depth_std = config.SYNTHETIC_MODELS.depth_std
        seed = config.SYNTHETIC_MODELS.seed
        vmodel = read_vmodel(vmodel_input)
        vmodels = vmodel.generate_random_models(
            n_models, velocity_std, depth_std, seed
        )
        for n_model, vmodel in enumerate(vmodels, 1):
            model_dir = run_dir / f"model_{n_model:02d}"
            vmodel_out = model_dir / "model.mod"
            write_vmodel(vmodel, vmodel_out)

    elif stage_n == 2:

        # inputs
        pre_run_n = config.STAGE_01.n_runs
        model_input = (
            Path("outputs/stage_01")
            / f"run_{pre_run_n:02d}"
            / "summary"
            / "model.mod"
        )

        # outputs
        run_dir = Path("outputs/stage_02")

        # Read / Implement / Write
        copy(model_input, run_dir)

    if stage_n == 3:

        # outputs
        rootout = Path("outputs/stage_03")
        run_dir = rootout / f"run_{run_n:02d}"

        # Read / Implement / Write
        if run_n == 1:
            vmodel_input = Path("outputs/stage_02") / "model.mod"
        else:
            vmodel_input = (
                rootout / f"run_{run_n-1:02d}" / "summary" / "model.mod"
            )
        n_models = config.STAGE_03.n_models
        velocity_std = config.SYNTHETIC_MODELS.velocity_std
        depth_std = config.SYNTHETIC_MODELS.depth_std
        seed = config.SYNTHETIC_MODELS.seed
        vmodel = read_vmodel(vmodel_input)
        vmodels = vmodel.generate_random_models(
            n_models, velocity_std, depth_std, seed
        )
        for n_model, vmodel in enumerate(vmodels, 1):
            model_dir = run_dir / f"model_{n_model:02d}"
            vmodel_out = model_dir / "model.mod"
            write_vmodel(vmodel, vmodel_out)

    if stage_n == 4:

        stg_03_run_n = config.STAGE_03.n_runs

        # outputs
        rootout = Path("outputs/stage_04")
        run_dir = rootout / f"run_{run_n:02d}"

        # Read / Implement / Write
        vmodel_input = (
            Path(f"outputs/stage_03/run_{stg_03_run_n:02d}/summary")
            / "model.mod"
        )
        vmodel = read_vmodel(vmodel_input)
        vmodel_out = run_dir / "model.mod"
        write_vmodel(vmodel, vmodel_out)

    elif stage_n == 5:

        # inputs
        run_n = config.STAGE_03.n_runs
        model_input = (
            Path("outputs/stage_03")
            / f"run_{run_n:02d}"
            / "summary"
            / "model.mod"
        )

        # outputs
        run_dir = Path("outputs/stage_05")

        # Read / Implement / Write
        copy(model_input, run_dir)


def finalized_inverted_models(config, stage_n, run_n):

    if stage_n == 1:
        root = Path("outputs/stage_01")
    elif stage_n == 3:
        root = Path("outputs/stage_03")

    run_dir = root / f"run_{run_n:02d}"

    # inputs
    omodels_files = sorted(run_dir.rglob("velocity_summary.csv"))

    # outputs
    averaged_modelfile = run_dir / "summary" / "averaged.csv"
    simplified_modelfile = run_dir / "summary" / "simplified.csv"
    final_modelfile = run_dir / "summary" / "model.mod"

    # processing
    omodels = []
    for omodel_file in omodels_files:
        omodel = read_csv(omodel_file)
        valid = omodel[omodel["state_type"].isin(["iteration", "final_state"])]
        max_iter = valid["iteration"].max()
        if "final_state" in valid.loc[
            valid["iteration"] == max_iter, "state_type"
        ].values:
            selected_state = "final_state"
        else:
            selected_state = "iteration"
        
        omodel = valid.loc[
            (valid["iteration"] == max_iter) &
            (valid["state_type"] == selected_state)
        ]        
        omodels.append(omodel)    
    omodels = concat(omodels)

    velocity_threshold = config.SYNTHETIC_MODELS.velocity_threshold
    depth_threshold = config.SYNTHETIC_MODELS.depth_threshold
    simplify_model(
        omodels,
        averaged_modelfile,
        simplified_modelfile,
        velocity_threshold,
        depth_threshold,
    )
    simplified2vmodel(config, simplified_modelfile, final_modelfile)
