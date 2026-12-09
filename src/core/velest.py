import os
from concurrent.futures import ThreadPoolExecutor, as_completed
from functools import partial
from pathlib import Path
from subprocess import run

from tqdm import tqdm

from src.io.catalog import cnv2csv
from src.io.velest import read_velest_inversion

# Only these two tables are consumed downstream: attempts.csv by
# plot_statistics and the min-RMS state selection, velocity_states.csv by
# the model averaging. The remaining parser results are kept in memory but
# not written, they were never read back.
INVERSION_OUTPUTS = (
    "attempts",
    "velocity_states",
)


def _execute_velest(cmn_inpfile):
    """Run VELEST inside the control file's own directory.

    VELEST reads ``velest.cmn`` and writes ``fort.*`` in its working
    directory, so each invocation gets an isolated directory and can run
    concurrently with the others.
    """
    cmn_inpfile = Path(cmn_inpfile).resolve()
    executable = (Path("src/exc") / "velest").resolve()

    result = run(
        [str(executable)],
        cwd=cmn_inpfile.parent,
        check=False,
        capture_output=True,
        text=True,
    )

    if result.returncode != 0:
        raise RuntimeError(
            f"VELEST failed with exit code {result.returncode} "
            f"for {cmn_inpfile}\n"
            f"--- stdout ---\n{result.stdout}\n"
            f"--- stderr ---\n{result.stderr}"
        )

    # Units written without an explicit file land as fort.* in the CWD.
    for filepath in cmn_inpfile.parent.glob("fort.*"):
        filepath.unlink()

    return result


def _run_parallel(tasks, desc):
    """Run zero-argument callables concurrently, propagating the first error."""
    tasks = list(tasks)
    if not tasks:
        return

    n_workers = min(len(tasks), os.cpu_count() or 1)

    with ThreadPoolExecutor(max_workers=n_workers) as pool:
        futures = [pool.submit(task) for task in tasks]
        try:
            for future in tqdm(
                as_completed(futures), total=len(futures), desc=desc
            ):
                future.result()
        except Exception:
            for future in futures:
                future.cancel()
            raise


def _write_inversion_outputs(inv_inpfile, out_dir):
    results = read_velest_inversion(inv_inpfile)
    for name in INVERSION_OUTPUTS:
        results[name].to_csv(Path(out_dir) / f"{name}.csv", index=False)
    return results


def _process_model(model_dir):
    model_dir = Path(model_dir)
    _execute_velest(model_dir / "velest.cmn")
    _write_inversion_outputs(model_dir / "velout.inv", model_dir)
    return model_dir


def _process_stage_04_run(run_dir):
    run_dir = Path(run_dir)
    _execute_velest(run_dir / "velest.cmn")
    _write_inversion_outputs(run_dir / "velout.inv", run_dir)
    cnv2csv(run_dir / "velout.cnv", run_dir / "relocated.csv")
    return run_dir


def _model_dirs(run_dir, n_models):
    return [run_dir / f"model_{n:02d}" for n in range(1, n_models + 1)]


def run_velest(config, stage_n, run_n=None):

    if stage_n == 1:

        run_dir = Path("outputs/stage_01") / f"run_{run_n:02d}"
        n_models = config.SYNTHETIC_MODELS.n_models

        _run_parallel(
            [partial(_process_model, d) for d in _model_dirs(run_dir, n_models)],
            desc="+++ Running VELEST ...",
        )

    if stage_n == 2:

        _execute_velest(Path("outputs/stage_02") / "velest.cmn")

    if stage_n == 3:

        run_dir = Path("outputs/stage_03") / f"run_{run_n:02d}"
        n_models = config.STAGE_03.n_models

        _run_parallel(
            [partial(_process_model, d) for d in _model_dirs(run_dir, n_models)],
            desc="+++ Running VELEST ...",
        )

    if stage_n == 4:

        # Stage-4 runs share no outputs, but they are kept sequential like all
        # other run_xx loops; only model_xx within a run may execute together.
        run_dir = Path("outputs/stage_04") / f"run_{run_n:02d}"
        _process_stage_04_run(run_dir)

    if stage_n == 5:

        _execute_velest(Path("outputs/stage_05") / "velest.cmn")