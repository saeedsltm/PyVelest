from pathlib import Path

from src.core.final import (
    prepare_final_catalog,
    prepare_final_model,
    prepare_final_stations,
)
from src.core.velest import run_velest
from src.core.visualize import (
    plot_dislocations,
    plot_events,
    plot_models,
    plot_statistics,
    plot_sta_azi,
    plot_loc_unc,
)
from src.io.catalog import prepare_catalog, reselect_best, summarize_catalog
from src.io.cmn import prepare_cmn
from src.io.config import read_config
from src.io.model import (
    finalized_inverted_models,
    prepare_model,
    report_velocity_stability,
)
from src.io.station import finalized_inverted_stations, prepare_station
from src.io.workspace import prepare_workspace


class Main:
    def __init__(self, config_path: str):
        self.config = read_config(config_path)
        prepare_workspace(self.config)

    def load_catalog(self):
        self.catalog = summarize_catalog(self.config)

    def stage_01(self):
        print(" STAGE 01 ".center(50, "="))
        n_runs = self.config.STAGE_01.n_runs
        for n in range(1, n_runs + 1):
            print(f"+++ Execution number {n} ...")
            prepare_station(self.config, stage_n=1, run_n=n)
            prepare_model(self.config, stage_n=1, run_n=n)
            prepare_catalog(self.config, self.catalog, stage_n=1, run_n=n)
            prepare_cmn(self.config, stage_n=1, run_n=n)
            run_velest(self.config, stage_n=1, run_n=n)
            finalized_inverted_models(self.config, stage_n=1, run_n=n)
            finalized_inverted_stations(self.config, stage_n=1, run_n=n)
            plot_models(self.config, stage_n=1, run_n=n)
        plot_events(self.config, stage_n=1)
        plot_statistics(self.config, stage_n=1)
        plot_sta_azi(self.config, stage_n=1)

    def stage_02(self, input_stage):
        print(" STAGE 02 ".center(50, "="))
        prepare_station(self.config, stage_n=2, input_stage=input_stage)
        prepare_model(self.config, stage_n=2, input_stage=input_stage)
        prepare_catalog(self.config, self.catalog, stage_n=2)
        prepare_cmn(self.config, stage_n=2)
        run_velest(self.config, stage_n=2)
        reselect_best(self.config, self.catalog, stage_n=2)

    def stage_03(self):
        print(" STAGE 03 ".center(50, "="))
        n_runs = self.config.STAGE_03.n_runs
        for n in range(1, n_runs + 1):
            print(f"+++ Execution number {n} ...")
            prepare_station(self.config, stage_n=3, run_n=n)
            prepare_model(self.config, stage_n=3, run_n=n)
            prepare_catalog(self.config, stage_n=3, run_n=n)
            prepare_cmn(self.config, stage_n=3, run_n=n)
            run_velest(self.config, stage_n=3, run_n=n)
            finalized_inverted_models(self.config, stage_n=3, run_n=n)
            finalized_inverted_stations(self.config, stage_n=3, run_n=n)
            plot_models(self.config, stage_n=3, run_n=n)
        plot_events(self.config, stage_n=3)
        plot_statistics(self.config, stage_n=3)

    def stage_04(self):
        print(" STAGE 04 ".center(50, "="))
        n_runs = self.config.STAGE_04.n_runs

        print("+++ Execution number 0 (zero-perturbation control) ...")
        prepare_station(self.config, stage_n=4, run_n=0)
        prepare_model(self.config, stage_n=4, run_n=0)
        prepare_catalog(self.config, self.catalog, stage_n=4, run_n=0)
        prepare_cmn(self.config, stage_n=4, run_n=0)
        run_velest(self.config, stage_n=4, run_n=0)

        for n in range(1, n_runs + 1):
            print(f"+++ Execution number {n} ...")
            prepare_station(self.config, stage_n=4, run_n=n)
            prepare_model(self.config, stage_n=4, run_n=n)
            prepare_catalog(self.config, self.catalog, stage_n=4, run_n=n)
            prepare_cmn(self.config, stage_n=4, run_n=n)
            run_velest(self.config, stage_n=4, run_n=n)
            plot_dislocations(self.config, stage_n=4, run_n=n)

        report_velocity_stability(self.config)

    def stage_05(self):
        print(" STAGE 05 ".center(50, "="))
        prepare_station(self.config, stage_n=5)
        prepare_model(self.config, stage_n=5)
        prepare_catalog(self.config, self.catalog, stage_n=5)
        prepare_cmn(self.config, stage_n=5)
        run_velest(self.config, stage_n=5)
        reselect_best(self.config, self.catalog, stage_n=5)
        prepare_final_model(self.config)
        prepare_final_catalog(self.config)
        prepare_final_stations(self.config)
        plot_events(self.config, stage_n=5)
        plot_loc_unc(self.config)


if __name__ == "__main__":
    config = Path("configs") / "user.yaml"
    app = Main(config.as_posix())
    app.load_catalog()
    app.stage_01()
    app.stage_02(input_stage=1)
    app.stage_03()
    app.stage_02(input_stage=3)
    app.stage_04()
    app.stage_05()
