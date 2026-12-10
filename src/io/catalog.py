from __future__ import annotations

import re
import warnings
from datetime import datetime as dt
from math import sqrt
from pathlib import Path
from shutil import copy

from numpy import nan, random
from obspy import UTCDateTime as utc
from obspy import read_events
from obspy.core.event import (
    Catalog,
    Magnitude,
    Origin,
)
from obspy.core.event.base import QuantityError
from obspy.core.event.origin import OriginQuality
from obspy.geodetics.base import gps2dist_azimuth as gps
from obspy.geodetics.base import kilometer2degrees as k2d
from obspy.geodetics.base import degrees2kilometers as d2k
from pandas import DataFrame, read_csv, isna

from src.io.select3D import select_events_3d

warnings.filterwarnings("ignore")


def check_qc(config, catalog):

    lat_min, lat_max = config.STUDY_AREA.min_lat, config.STUDY_AREA.max_lat
    lon_min, lon_max = config.STUDY_AREA.min_lon, config.STUDY_AREA.max_lon

    quilified_cat = catalog.copy()

    n_bad_events = 0
    n_bad_phases = 0

    for event in catalog:
        
        if event.event_type == "explosion":
            quilified_cat.events.remove(event)
            n_bad_events += 1
            continue

        po = event.preferred_origin()

        if (
            po is None
            or po.time is None
            or po.latitude is None
            or po.longitude is None
            or po.depth is None
        ):
            quilified_cat.events.remove(event)
            n_bad_events += 1
            continue

        if (
            (po.latitude < lat_min)
            or (po.latitude > lat_max)
            or (po.longitude < lon_min)
            or (po.longitude > lon_max)
        ):
            quilified_cat.events.remove(event)
            n_bad_events += 1
            continue

    for event in quilified_cat:

        po = event.preferred_origin()
        arrivals = po.arrivals.copy()

        for arrival in arrivals:

            pick = arrival.pick_id.get_referred_object()
            dt = pick.time - po.time

            if dt < 0.0 or abs(dt) > 1e3:

                po.arrivals.remove(arrival)
                event.picks.remove(pick)

                n_bad_phases += 1

    print(f"+++ {n_bad_events} unqulified events have been removed!")
    print(f"+++ {n_bad_phases} inconsistent phases have been removed!")

    return quilified_cat


def get_picks_info(event, eid, stations_df):
    """Extract VELEST-ready pick rows from one ObsPy event.

    Distances are returned in kilometers and travel times in seconds. Picks
    whose phase or station cannot be resolved are ignored because they cannot
    be represented reliably in the catalog summary.
    """
    origin = event.preferred_origin()
    if origin is None:
        if not event.origins:
            raise ValueError(f"Event {eid} has no origin")
        origin = event.origins[0]

    station_info = {}
    for row in stations_df.itertuples(index=False):
        distance_m, azimuth, _ = gps(
            origin.latitude, origin.longitude, row.lat, row.lon
        )
        station_info[row.code] = (distance_m * 1e-3, azimuth)

    phases = []
    for arrival in origin.arrivals:
        phase = (arrival.phase or "").upper()
        if not phase or phase[0] not in "PS" or arrival.pick_id is None:
            continue
        elif phase.startswith("P"):
            phase = "P"
        elif phase.startswith("S"):
            phase = "S"
        else:
            continue

        pick = arrival.pick_id.get_referred_object()
        if pick is None or pick.waveform_id is None:
            continue
        sta = pick.waveform_id.station_code
        if sta not in station_info:
            continue

        dist, azimuth = station_info[sta]
        if "extra" not in pick.__dict__:
            weight = 0
        else:
            weight_info = pick.extra.get("nordic_pick_weight", {"value": 0})
            weight = weight_info.get("value", 0)
        phases.append(
            {
                "eid": eid,
                "sta": sta,
                "dis": dist,
                "azm": azimuth,
                "pha": phase,
                "wet": weight,
                "ptt": pick.time - origin.time,
                "res": arrival.time_residual,
            }
        )
    return phases


def summarize_catalog(config):

    # inputs
    cat_inpfile = config.INPUTS.catalog

    # outputs
    cat_qc_outfile = Path("inputs/catalog_qc.out")
    cat_outfile = Path("inputs/catalog_qc.csv")

    # processing
    if not cat_qc_outfile.exists() or config.INPUTS.qc_check:
        cat = read_events(cat_inpfile)
        cat_qulified = check_qc(config, cat)
        cat_qulified.write(
            cat_qc_outfile, format="NORDIC", nordic_format="NEW"
        )
    else:
        cat_qulified = read_events(cat_qc_outfile)
    stations_df = read_csv(config.INPUTS.stations)
    data = []
    for eid, event in enumerate(cat_qulified, 1):
        po = event.preferred_origin() or event.origins[0]
        pm = event.preferred_magnitude() or None
        ort = po.time
        lat = po.latitude
        lon = po.longitude
        dep = po.depth * 1e-3
        mag = pm.mag if pm else None
        gap = po.quality.azimuthal_gap or None
        rms = po.quality.standard_error or None
        nst = po.quality.used_station_count or None
        erh = (
            d2k(
                sqrt(
                    po.longitude_errors.uncertainty**2
                    + po.latitude_errors.uncertainty**2
                )
            )
            if po.longitude_errors and po.latitude_errors
            else None
        )
        erz = po.depth_errors.uncertainty * 1e-3 if po.depth_errors else None
        event_info = {
            "eid": eid,
            "ort": ort,
            "lat": lat,
            "lon": lon,
            "dep": dep,
            "mag": mag,
            "gap": gap,
            "rms": rms,
            "nst": nst,
            "erh": erh,
            "erz": erz,
        }
        phase_info = get_picks_info(event, eid, stations_df)
        phase_info.append(event_info)
        data.extend(phase_info)
    cat_df = DataFrame(data)
    cat_df.to_csv(cat_outfile, index=False, float_format="%.3f")

    return cat_qulified


def select(config, catalog, catalog_sum_file, select_csv_outfile):

    # process
    df = read_csv(catalog_sum_file)
    df = df.dropna(subset=["ort", "lat", "lon", "dep"])

    mask = (
        df["lat"].between(config.STUDY_AREA.min_lat, config.STUDY_AREA.max_lat)
        & df["lon"].between(
            config.STUDY_AREA.min_lon, config.STUDY_AREA.max_lon
        )
        & df["dep"].between(
            config.STUDY_AREA.min_dep, config.STUDY_AREA.max_dep
        )
    )

    limits = (
        ("erh", config.EVENT_SELECTION.max_horizontal_error_km, "le"),
        ("erz", config.EVENT_SELECTION.max_depth_error_km, "le"),
        ("rms", config.EVENT_SELECTION.max_rms_sec, "le"),
        ("gap", config.EVENT_SELECTION.max_gap_deg, "le"),
        ("nst", config.EVENT_SELECTION.min_used_stations, "ge"),
    )

    for column, limit, operator in limits:

        if limit is None:

            continue

        comparison = (
            df[column] <= limit if operator == "le" else df[column] >= limit
        )

        mask &= comparison | df[column].isna()

    filtered = df[mask].copy()
    selected = select_events_3d(filtered, config)

    selected.to_csv(select_csv_outfile, index=False, float_format="%.3f")

    cat_sel = Catalog()

    for eid in selected.eid:

        event = catalog[int(eid) - 1]

        cat_sel.events.append(event)

    return cat_sel


def make_origin(origin_data):
    origin = Origin(
        time=origin_data["time"],
        latitude=origin_data["latitude"],
        longitude=origin_data["longitude"],
        depth=(
            origin_data["depth_km"] * 1000.0
            if origin_data["depth_km"]
            else None
        ),
        latitude_errors=(
            QuantityError(k2d(origin_data["latitude_errors"]))
            if origin_data["latitude_errors"]
            else None
        ),
        longitude_errors=(
            QuantityError(k2d(origin_data["longitude_errors"]))
            if origin_data["longitude_errors"]
            else None
        ),
        depth_errors=(
            QuantityError(origin_data["depth_errors"] * 1e3)
            if origin_data["depth_errors"]
            else None
        ),
        quality=(
            OriginQuality(azimuthal_gap=origin_data["gap"])
            if origin_data["gap"]
            else None
        ),
    )
    return origin


def make_magnitude(origin_data):
    magnitude = Magnitude(
        mag=origin_data["magnitude"],
        magnitude_type="ML",
    )
    return magnitude


def make_catalog(events_df, catalog):

    catalog_final = Catalog()

    events_df = events_df.replace({nan: None})

    for eid, event_df in events_df.groupby(["eid"]):

        event_info = event_df.iloc[-1]
        eid = eid[0] - 1

        event = catalog.events[eid].copy()
        po = event.preferred_origin()
        arrivals = []
        picks = []

        event_df = event_df.set_index(["sta", "pha"])
        for arrival in po.arrivals:
            pick = arrival.pick_id.get_referred_object()
            sta = pick.waveform_id.station_code
            if sta not in event_df.index.get_level_values("sta"):
                continue
            pha = (
                "P"
                if "P" in pick.phase_hint.upper()
                else "S" if "S" in pick.phase_hint.upper() else None
            )
            try:
                row = event_df.loc[(sta, pha)]
                arrival.time_residual = row.res
                arrivals.append(arrival)
                picks.append(pick)
            except KeyError:
                continue

        if not event_info.ort:

            origin_data = {
                "time": utc(1900, 1, 1),
                "latitude": 0,
                "longitude": 0,
                "depth_km": 0,
                "magnitude": 0,
                "latitude_errors": None,
                "longitude_errors": None,
                "depth_errors": None,
                "gap": None,
            }
            po.arrivas = []
            event.picks = []

        else:

            origin_data = {
                "time": utc(event_info.ort),
                "latitude": event_info.lat,
                "longitude": event_info.lon,
                "depth_km": event_info.dep,
                "magnitude": event_info.mag,
                "latitude_errors": event_info.ery,
                "longitude_errors": event_info.erx,
                "depth_errors": event_info.erz,
                "gap": event_info.gap,
            }

        origin = make_origin(origin_data)
        event.origins.append(origin)
        event.preferred_origin_id = origin.resource_id
        event.preferred_origin().arrivals = arrivals
        event.picks = picks
        event.origins = [event.preferred_origin()]

        magnitude = make_magnitude(origin_data)
        event.magnitudes.append(magnitude)
        event.preferred_magnitude_id = magnitude.resource_id

        catalog_final.events.append(event)

    return catalog_final


def catalog_to_cnv(
    catalog,
    stations_inpfile,
    unused_stations_outfile,
    cnv_outfile,
    use_pick_time_errors=False,
):
    """
    Convert an ObsPy Catalog to VELEST CNV format.

    Parameters
    ----------
    catalog : obspy.core.event.Catalog
    csv_outfile : str or Path
    default_weight : int
        Weight assigned when no uncertainty exists.
    use_pick_time_errors : bool
        Convert pick.time_errors.uncertainty to VELEST weights.
    """

    # processing
    stations_df = read_csv(stations_inpfile)
    station_codes = set(stations_df["code"].astype(str))
    default_weight = 0
    unused_st = []

    with open(cnv_outfile, "w") as f:

        for event in catalog:

            if event.preferred_origin():
                origin = event.preferred_origin()
            else:
                origin = event.origins[0]

            if event.preferred_magnitude():
                magnitude = event.preferred_magnitude().mag
            elif event.magnitudes:
                magnitude = event.magnitudes[0].mag
            else:
                magnitude = None

            ort = origin.time

            lat = abs(origin.latitude)
            lon = abs(origin.longitude)
            gap = rms = mds = None
            if origin.quality:
                gap = origin.quality.azimuthal_gap or None
                rms = origin.quality.standard_error or None
                mds = origin.quality.minimum_distance or None

            ns = "N" if origin.latitude >= 0 else "S"
            ew = "E" if origin.longitude >= 0 else "W"

            depth = origin.depth / 1000.0 if origin.depth else 0.0

            # -------------------------
            # Event header
            # -------------------------

            header = (
                f"{ort.strftime('%y%m%d %H%M %S.%f')[:-4]} "
                f"{lat:7.4f}{ns}"
                f"{lon:9.4f}{ew}"
                f"{depth:7.2f}"
            )
            header += f"{magnitude:7.2f}" if not isna(magnitude) else 7 * " "
            header += f"{gap:7.0f}" if not isna(gap) else 7 * " "
            header += f"{rms:7.2f}" if not isna(rms) else 7 * " "
            header += f"{d2k(mds):7.2f}" if not isna(mds) else 7 * " "
            
            f.write(header + "\n")

            observations = []
            repetitions = []

            for arrival in origin.arrivals:
                if arrival.pick_id is None:
                    continue
                pick = arrival.pick_id.get_referred_object()
                if pick is None or pick.waveform_id is None:
                    continue
                sta = pick.waveform_id.station_code[:4].ljust(4)
                if sta.strip() not in station_codes:
                    unused_st.append(sta.strip())
                    continue
                phase = (arrival.phase or "").upper()
                if (
                    not phase
                    or phase[0] not in "PS"
                    or arrival.pick_id is None
                ):
                    continue
                elif phase.startswith("P"):
                    phase = "P"
                elif phase.startswith("S"):
                    phase = "S"
                else:
                    continue
                tt = pick.time - origin.time
                if tt < 0.0 or abs(tt) > 99.9:
                    continue
                weight = default_weight
                # 1. Nordic operator weight (highest priority)
                if (
                    hasattr(pick, "extra")
                    and "nordic_pick_weight" in pick.extra
                ):
                    try:
                        weight = int(pick.extra["nordic_pick_weight"]["value"])
                    except KeyError:
                        weight = 0

                # 2. Otherwise derive from pick uncertainty
                elif use_pick_time_errors and pick.time_errors:

                    err = pick.time_errors.uncertainty

                    if err is not None:
                        if err <= 0.05:
                            weight = 0
                        elif err <= 0.10:
                            weight = 1
                        elif err <= 0.20:
                            weight = 2
                        elif err <= 0.50:
                            weight = 3
                        else:
                            weight = 4
                obs = f"{sta}{phase}{weight:d}{tt:6.2f}"
                rep = f"{sta}{phase}"
                observations.append(obs) if rep not in repetitions else None
                repetitions.append(rep)

            # six observations per line
            if len(observations) < 3:
                print(f"+++ WARNING! {ort} skipped because it has fewer than 3 obs ({len(observations)}). MUST BE MANAGED!")
            f.writelines(
                "".join(observations[i : i + 6]) + "\n"
                for i in range(0, len(observations), 6)
            )

            f.write("\n")

        f.write("9999\n")

    unused_st = sorted(set(unused_st))
    unused_st_df = DataFrame({"code": unused_st})
    with open(unused_stations_outfile, "w") as f:
        f.write(
            "# Stations in the catalog but outside the specified region are listed below:\n"
        )
        unused_st_df.to_csv(f, index=False)


def get_eid(line):
    args = line.split()
    return int(args[-3])


def add_origin(line, header):
    date = re.sub(r"\s+", "0", line[1:7])
    time = re.sub(r"\s+", "0", line[8:20])
    time = time.replace("60.000", "59.999")
    ort = dt.strptime(f"{date} {time}", "%y%m%d %H:%M:%S.%f")
    lat = float(line[21:28])
    lon = float(line[30:37])
    dep = float(line[39:46])
    mag = float(line[47:51])
    nst = float(line[52:55])
    dmn = float(line[56:59])
    gap = float(line[60:63])
    rms = float(line[64:68])
    header.update(
        {
            "ort": ort,
            "lat": lat,
            "lon": lon,
            "dep": dep,
            "mag": mag,
            "nst": nst,
            "dmn": dmn,
            "gap": gap,
            "rms": rms,
        }
    )
    return header


def add_statistics(line, header):
    args = line.split()
    erx = float(args[0])
    ery = float(args[1])
    erz = float(args[2])
    erh = sqrt(erx**2 + ery**2)

    header.update({"erx": erx, "ery": ery, "erh": erh, "erz": erz})
    return header


def add_phase_info(line):
    sta = line[2:6].strip()
    dis = float(line[7:11])
    azm = float(line[12:15])
    pha = line[21:23].strip()
    res = float(line[58:65])
    data = {
        "sta": sta,
        "dis": dis,
        "azm": azm,
        "pha": pha,
        "res": res,
    }
    return data


def summarize_single_events(single_events_file, sum_outfile):
    events_df = []
    header = {}
    phases = []
    eid = None
    with open(single_events_file) as f:
        for line in f:
            if "E V E N T" in line:
                header = {}
                phases = []
                eid = get_eid(line)
            elif "ERROR" in line:
                header.update({"eid": eid})
                info = {"eid": eid}
                phases.append(info)
                phases.append(header)
                events_df.extend(phases)
            elif "DATE  ORIGIN" in line:
                line = next(f)
                header = add_origin(line, header)
                header.update({"eid": eid})
            elif "ERX  ERY  ERZ" in line:
                line = next(f)
                header = add_statistics(line, header)
                header.update({"eid": eid})
            elif "STN  DIST" in line:
                line = next(f)
                line = next(f)
                while line.strip() and "$$$" not in line:
                    info = add_phase_info(line)
                    info.update({"eid": eid})
                    phases.append(info)
                    line = next(f)
                    if "$$$" in line:
                        phases.append(header)
                        events_df.extend(phases)
    events_df = DataFrame(events_df)
    events_df.to_csv(sum_outfile, index=False, float_format="%.3f")
    return events_df


def convert_single_events(
    single_events_file, catalog, cat_outfile, sum_outfile
):
    events_df = summarize_single_events(single_events_file, sum_outfile)
    catalog = make_catalog(events_df, catalog)
    catalog.write(cat_outfile, format="NORDIC", nordic_format="NEW")
    return catalog


def cnv2csv(cnv_inpfile, csv_outfile):
    data = []
    with open(cnv_inpfile) as fo:
        for line in fo:
            if len(line) > 35 and line[25] in "SN" and line[35] in "EW":
                ort = line[:17]
                ort = ort[:-5] + "59.99" if ort[-5] == "6" else ort
                ort = dt.strptime(ort, "%y%m%d %H%M %S.%f")
                lat = float(line[18:25])
                lon = float(line[27:35])
                dep = float(line[37:43])
                mag = float(line[46:50]) if line[46:50].strip() else None
                gap = float(line[54:57]) if line[54:57].strip() else None
                rms = float(line[63:67]) if line[63:67].strip() else None
                info = {
                    "ort": ort,
                    "lat": lat,
                    "lon": lon,
                    "dep": dep,
                    "mag": mag,
                    "gap": gap,
                    "rms": rms,
                }
                data.append(info)
    cnv_df = DataFrame(data)
    cnv_df.to_csv(
        csv_outfile,
        index=False,
    )


def reselect_best(config, catalog, stage_n):

    rootpath = Path(f"outputs/stage_{stage_n:02d}")

    # inputs
    single_events_file = rootpath / "single_events.out"

    # outputs
    cat_rel_outfile = rootpath / "relocated.out"
    cat_sum_outfile = rootpath / "relocated.csv"
    select_cnv_outfile = rootpath / "select.cnv"
    select_csv_outfile = rootpath / "select.csv"

    cat_rel = convert_single_events(
        single_events_file, catalog, cat_rel_outfile, cat_sum_outfile
    )

    cat_sel = select(
        config,
        cat_rel,
        cat_sum_outfile,
        select_csv_outfile,
    )

    stations_inpfile = rootpath / "stations_sel.csv"
    unused_stations_outfile = rootpath / "unused_st_sel.csv"
    catalog_to_cnv(
        cat_sel, stations_inpfile, unused_stations_outfile, select_cnv_outfile
    )
    print(f"+++ {len(cat_sel)} events selcted after relocation.")


def perturb_catalog(
    config, run_n, cat_cnv_file, cat_csv_file, cnv_outfile, csv_outfile
):

    lat_std = k2d(config.STAGE_04.dx_km)
    lon_std = k2d(config.STAGE_04.dy_km)
    dep_std = config.STAGE_04.dz_km
    seed = config.STAGE_04.seed

    cat_csv = read_csv(cat_csv_file)

    rng = random.default_rng(seed + run_n)

    nEvt = len(cat_csv)
    cat_csv["lat"] += lat_std * rng.choice([-1, 1], nEvt)
    cat_csv["lon"] += lon_std * rng.choice([-1, 1], nEvt)
    cat_csv["dep"] += dep_std * rng.choice([-1, 1], nEvt)

    with open(cat_cnv_file) as fo, open(cnv_outfile, "w") as go:
        eid = 0
        for line in fo:
            if len(line) > 35 and line[25] in "NS" and line[35] in "EW":
                lat = cat_csv.iloc[eid].lat
                lon = cat_csv.iloc[eid].lon
                dep = cat_csv.iloc[eid].dep
                line = (
                    line[:18]
                    + f"{lat:7.4f}"
                    + line[25]
                    + f"{lon:9.4f}"
                    + line[35]
                    + f"{dep:7.2f}"
                    + line[43:]
                )
                eid += 1
            go.write(line)
    cat_csv.to_csv(csv_outfile, index=False, float_format="%.3f")


def prepare_catalog(config, cat_inp=None, stage_n=1, run_n=None):

    if stage_n == 1:

        root = Path("outputs/stage_01")

        # inputs
        catalog_csv_inpfile = Path("inputs/catalog_qc.csv")
        stations_inpfile = root / "stations_sel.csv"
        unused_stations_outfile = root / "unused_st.csv"

        # output
        select_csv_outfile = root / "select.csv"
        select_cnv_outfile = root / "select.cnv"

        cat_sel = select(
            config,
            cat_inp,
            catalog_csv_inpfile,
            select_csv_outfile,
        )
        print(f"+++ {len(cat_sel)}/{len(cat_inp)} events were selected.")

        catalog_to_cnv(
            cat_sel,
            stations_inpfile,
            unused_stations_outfile,
            select_cnv_outfile,
        )

    elif stage_n == 2:

        # output
        root_out = Path("outputs/stage_02")
        stations_inpfile = root_out / "stations_sel.csv"
        unused_stations_outfile = root_out / "unused_st.csv"
        original_cnv_outfile = root_out / "original.cnv"
        original_csv_outfile = root_out / "original.csv"

        catalog_to_cnv(
            cat_inp,
            stations_inpfile,
            unused_stations_outfile,
            original_cnv_outfile,
        )

        cnv2csv(original_cnv_outfile, original_csv_outfile)

    elif stage_n == 3:

        root = Path("outputs/stage_03")
        cat_sel = Path("outputs/stage_02") / "select.cnv"

        # output
        run_dir = root / f"run_{run_n:02d}"

        for n_model in range(1, config.STAGE_03.n_models + 1):
            model_dir = run_dir / f"model_{n_model:02d}"
            copy(cat_sel, model_dir)

    elif stage_n == 4:

        root = Path("outputs/stage_04")

        # inputs
        cat_cnv_file = Path("outputs/stage_02") / "select.cnv"
        cat_csv_file = Path("outputs/stage_02") / "select.csv"

        # output
        run_dir = root / f"run_{run_n:02d}"
        cnv_outfile = root / f"run_{run_n:02d}" / "perturb.cnv"
        csv_outfile = root / f"run_{run_n:02d}" / "perturb.csv"

        if run_n == 0:
            # Unperturbed control catalog; the relocation is the reference.
            copy(cat_cnv_file, cnv_outfile)
            copy(cat_csv_file, csv_outfile)
        else:
            perturb_catalog(
                config,
                run_n,
                cat_cnv_file,
                cat_csv_file,
                cnv_outfile,
                csv_outfile,
            )

    elif stage_n == 5:
        # output
        root_out = Path("outputs/stage_05")
        stations_inpfile = root_out / "stations_sel.csv"
        unused_stations_outfile = root_out / "unused_st.csv"
        original_cnv_outfile = root_out / "original.cnv"
        csv_outfile = root_out / "original.csv"

        catalog_to_cnv(
            cat_inp,
            stations_inpfile,
            unused_stations_outfile,
            original_cnv_outfile,
        )

        cnv2csv(original_cnv_outfile, csv_outfile)
