from pathlib import Path
from shutil import rmtree


def prepare_workspace(config):

    outputs = Path("outputs")
    figures = Path("figures")

    if config.GLOBAL_SETTINGS.clean_workspace:
        for folder in [outputs, figures]:
            if folder.exists():
                rmtree(folder)

    outputs.mkdir(parents=True, exist_ok=True)
    figures.mkdir(parents=True, exist_ok=True)

    for directory in [
        "stage_01",
        "stage_02",
        "stage_03",
        "stage_04",
        "stage_05",
        "stage_fn",
    ]:
        target = Path("outputs") / directory
        target.mkdir(parents=True, exist_ok=True)

        if directory == "stage_01":
            n_runs = config.STAGE_01.n_runs
            n_models = config.SYNTHETIC_MODELS.n_models
        elif directory == "stage_03":
            n_runs = config.STAGE_03.n_runs
            n_models = config.STAGE_03.n_models
        elif directory == "stage_04":
            n_runs = config.STAGE_04.n_runs
        else:
            continue

        if directory in ["stage_01", "stage_03"]:
            for n_run in range(1, n_runs + 1):
                run_dir = target / f"run_{n_run:02d}"
                run_dir.mkdir(parents=True, exist_ok=True)
                sum_dir = run_dir / "summary"
                sum_dir.mkdir(parents=True, exist_ok=True)
                for n_model in range(1, n_models + 1):
                    model_dir = run_dir / f"model_{n_model:02d}"
                    model_dir.mkdir(parents=True, exist_ok=True)

        if directory == "stage_04":
            # run_00 holds the zero-perturbation control used as the reference.
            for n_run in range(0, n_runs + 1):
                run_dir = target / f"run_{n_run:02d}"
                run_dir.mkdir(parents=True, exist_ok=True)
