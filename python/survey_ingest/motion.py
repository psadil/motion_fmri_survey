"""Head motion: read the raw files, find each run's respiration peak, notch
filter the motion parameters, and compute framewise displacement.

The filter's steps use the pymrimisc.motion functions and parameters of
data/motion/gather.py, which processed UKB, except for ABCC, whose bands are given
and whose filter pads runs as XCP-D does. Only notch_cutoffs() needs every run; the
other steps work on batches.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import polars as pl
from pymrimisc import motion
from scipy import signal

from . import transforms
from .io import as_frame, as_list, entities, files, write_parquet

PARAMS = ["trans_x", "trans_y", "trans_z", "rot_x", "rot_y", "rot_z"]
FILTERED = [f"{p}_filtered" for p in PARAMS]
HCP_COLUMNS = [*PARAMS, *(f"{p}_derivative1" for p in PARAMS)]
PEAK_LOWER = 0.1
PEAK_UPPER = 0.6


def _read_hcp(path: str) -> pl.DataFrame:
    """One HCP run, without the derivatives. Rotations go from degrees to
    radians."""
    src = Path(path)
    rmsd = pl.read_csv(
        src.with_name("Movement_RelativeRMS.txt"),
        separator="\n",
        has_header=False,
        new_columns=["rmsd"],
        schema={"rmsd": pl.Float64},
    ).with_row_index("t")
    # polars cannot split on runs of whitespace
    regressors = pd.read_csv(src, sep=r"\s+", names=HCP_COLUMNS)
    return (
        pl.from_pandas(regressors)
        .with_row_index("t")
        .with_columns(pl.selectors.starts_with("rot") * np.pi / 180)
        .join(rmsd, on="t")
        .drop(pl.selectors.contains("deriv"))
        .sort("t")
    )


def _read_fmriprep(path: str) -> pl.DataFrame:
    """One fMRIPrep confounds file."""
    return (
        pl.read_csv(path, separator="\t", null_values="n/a")
        .select(pl.selectors.starts_with("rot", "trans", "rmsd"))
        .drop(pl.selectors.ends_with("power2"), pl.selectors.contains("deriv"))
        .with_row_index("t")
    )


def _read_transforms(path: str, boldref: str) -> pl.DataFrame:
    """One run's fMRIPrep head-motion transforms (ABCC)."""
    ref = transforms.read_reference(boldref)
    fsl = transforms.to_fsl(transforms.read_transforms(path), ref)
    return (
        pl.DataFrame(transforms.parameters(fsl, ref), schema=PARAMS, orient="row")
        .with_columns(rmsd=pl.Series(transforms.rmsd(fsl, ref)).fill_nan(None))
        .with_row_index("t")
    )


READERS = {
    "hcp": _read_hcp,
    "fmriprep": _read_fmriprep,
    "transforms": _read_transforms,
}
COLUMNS = [*PARAMS, "rmsd"]


def read_runs(reader: str, manifest: dict, out: str) -> None:
    """Read the runs of a batch into one parquet file.

    manifest: one entry per run: its entities (sub, ses, ...) and the files to
    read (path and, for transforms, boldref). A run with a missing file is left
    out (runs_table() then marks it missing); any other error stops the batch.
    """
    runs = as_frame(manifest)
    keys = entities(runs)
    paths = files(runs)
    frames = []
    for row in runs.iter_rows(named=True):
        try:
            d = READERS[reader](*(row[p] for p in paths))
        except FileNotFoundError:
            continue
        frames.append(
            d.select(
                *(pl.lit(row[k], dtype=runs.schema[k]).alias(k) for k in keys),
                pl.col("t"),
                *(pl.col(c).cast(pl.Float64) for c in COLUMNS),
            )
        )
    schema = {
        **{k: runs.schema[k] for k in keys},
        "t": pl.UInt32,
        **{c: pl.Float64 for c in COLUMNS},
    }
    write_parquet(pl.concat(frames) if frames else pl.DataFrame(schema=schema), out)


def _load(raw: str, fill_null: str) -> pl.DataFrame:
    d = pl.read_parquet(raw)
    return d.fill_null(0) if fill_null == "before" else d


def _peak(series: pl.Series, tr: float) -> float:
    try:
        return motion.find_peak_freq(series, tr=tr, lower=PEAK_LOWER, upper=PEAK_UPPER)
    except ValueError:
        # too short to have any frequency in the search band
        return np.nan


def run_peaks(
    raw: str, out: str, index, peak_col: str, tr: float, fill_null: str
) -> None:
    """The frequency with the most power in peak_col (the translation along
    the phase encoding direction), for each run."""
    index = as_list(index)
    d = _load(raw, fill_null)
    rows = []
    for _, group in d.group_by(index, maintain_order=True):
        run = group.sort("t")
        peak = pl.lit(_peak(run[peak_col], tr), dtype=pl.Float64).alias(peak_col)
        rows.append(run.select(index).head(1).with_columns(peak))
    schema = {**{c: d.schema[c] for c in index}, peak_col: pl.Float64}
    write_parquet(pl.concat(rows) if rows else pl.DataFrame(schema=schema), out)


def notch_cutoffs(peaks, out: str, peak_col: str, col_for_peak, tr: float) -> None:
    """The notch filter's band for each level of col_for_peak. w0 and bw are
    the centre and width that notch_runs() applies."""
    col_for_peak = as_list(col_for_peak)
    tmp = pl.concat([pl.read_parquet(p) for p in as_list(peaks)])
    band = (
        tmp.filter(pl.col(peak_col).is_not_nan())
        .group_by("sub", *col_for_peak)
        .agg(pl.col(peak_col).median())
        .group_by(col_for_peak)
        .agg(
            med=pl.col(peak_col).median(),
            lower=pl.col(peak_col).quantile(0.5, interpolation="nearest"),
            upper=pl.col(peak_col).quantile(0.75, interpolation="nearest"),
            n_sub=pl.len(),
        )
        .sort(col_for_peak)
    )
    empty = band.filter(pl.col("upper") <= pl.col("lower"))
    if empty.height:
        # iirnotch's Q would divide by zero.
        raise ValueError(
            f"The notch band has no width for {empty.select(col_for_peak).rows()}"
            f" (participants: {empty['n_sub'].to_list()})"
        )
    rows = band.to_dicts()
    write_parquet(
        band.with_columns(
            w0=pl.Series([(r["upper"] + r["lower"]) / 2 for r in rows], dtype=pl.Float64),
            bw=pl.Series([r["upper"] - r["lower"] for r in rows], dtype=pl.Float64),
            tr=pl.lit(tr, dtype=pl.Float64),
            peak_col=pl.lit(peak_col),
        ),
        out,
    )


def fd(run: pl.DataFrame) -> pl.Series:
    """Framewise displacement from the parameters in run, 0 at the first frame."""
    return motion.add_fd(run)["framewise_displacement"]


def _band_stop_xcpd(series: pl.Series, tr: float, bw: float, w0: float) -> pl.Series:
    """motion.filter_band_stop() with XCP-D's padding: the run's first and last
    values, each repeated over the run's length."""
    b, a = signal.iirnotch(w0=w0, Q=w0 / bw, fs=1 / tr)
    x = series.to_numpy()
    return pl.Series(signal.filtfilt(b, a, x, padtype="constant", padlen=len(x) - 1))


BAND_STOPS = {"pymrimisc": motion.filter_band_stop, "xcpd": _band_stop_xcpd}


def notch(
    run: pl.DataFrame, bands: pl.DataFrame, by: list[str], tr: float, band_stop: str
) -> pl.DataFrame:
    """A run's motion parameters, filtered with the band for its level of by."""
    band = bands.join(run.select(by).head(1), on=by, how="semi")
    if band.is_empty():
        raise ValueError(f"No notch band for {run.select(by).row(0, named=True)}")
    b = band.to_dicts()[0]
    w0 = (b["upper"] + b["lower"]) / 2
    bw = b["upper"] - b["lower"]
    f = BAND_STOPS[band_stop]
    return run.select("t", *(f(run[p], tr=tr, w0=w0, bw=bw).alias(p) for p in PARAMS))


def notch_runs(
    raw: str,
    cutoffs: str,
    out: str,
    index,
    col_for_band,
    tr: float,
    fill_null: str,
    band_stop: str,
) -> None:
    """Notch filter each motion parameter of each run (rmsd excepted), then
    add framewise displacement from the raw and the filtered parameters.

    cutoffs has a band for each level of col_for_band; band_stop names the
    filter, one of BAND_STOPS.
    """
    index = as_list(index)
    col_for_band = as_list(col_for_band)
    d = _load(raw, fill_null)
    keys = [c for c in d.columns if c not in ("t", *COLUMNS)]
    bands = pl.read_parquet(cutoffs)
    runs = []
    for _, group in d.group_by(index, maintain_order=True):
        run = group.sort("t")
        filtered = notch(run, bands, col_for_band, tr, band_stop)
        runs.append(
            run.select(*keys, "t", *COLUMNS).with_columns(
                *(filtered[p].alias(f) for p, f in zip(PARAMS, FILTERED)),
                framewise_displacement=fd(run),
                framewise_displacement_filtered=fd(filtered),
            )
        )
    schema = {
        **{c: d.schema[c] for c in keys},
        "t": pl.UInt32,
        **{c: pl.Float64 for c in [*COLUMNS, *FILTERED]},
        "framewise_displacement": pl.Float64,
        "framewise_displacement_filtered": pl.Float64,
    }
    result = pl.concat(runs) if runs else pl.DataFrame(schema=schema)
    write_parquet(result.fill_null(0) if fill_null == "after" else result, out)
