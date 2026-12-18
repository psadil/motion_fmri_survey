"""Head motion: read the raw files, find each run's respiration peak, notch
filter the motion parameters, and compute framewise displacement.

The filter's steps use the pymrimisc.motion functions and parameters of
data/motion/gather.py, which processed UKB. Only notch_cutoffs() needs every
run; the other steps work on batches.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import polars as pl
from pymrimisc import motion

from .io import as_frame, as_list, entities, write_parquet

PARAMS = ["trans_x", "trans_y", "trans_z", "rot_x", "rot_y", "rot_z"]
FILTERED = [f"{p}_filtered" for p in PARAMS]
HCP_COLUMNS = [*PARAMS, *(f"{p}_derivative1" for p in PARAMS)]
XCPD_COLUMNS = [
    "rot_x",
    "rot_y",
    "rot_z",
    "trans_x",
    "trans_y",
    "trans_z",
    "rot_x_filtered",
    "rot_y_filtered",
    "rot_z_filtered",
    "trans_x_filtered",
    "trans_y_filtered",
    "trans_z_filtered",
    "rmsd",
    "framewise_displacement",
    "framewise_displacement_filtered",
]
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


def _read_xcpd(path: str) -> pl.DataFrame:
    """One XCP-D motion.tsv, every column kept: the manuscript uses XCP-D's own
    framewise displacement for ABCC."""
    d = pl.read_csv(
        path,
        separator="\t",
        schema_overrides={c: pl.Float64 for c in XCPD_COLUMNS},
    )
    if d.columns != XCPD_COLUMNS:
        msg = f"Unexpected columns in {path}: {d.columns}"
        raise ValueError(msg)
    return d.with_row_index("t")


READERS = {"hcp": _read_hcp, "fmriprep": _read_fmriprep, "xcpd": _read_xcpd}
COLUMNS = {
    "hcp": [*PARAMS, "rmsd"],
    "fmriprep": [*PARAMS, "rmsd"],
    "xcpd": XCPD_COLUMNS,
}


def read_runs(reader: str, manifest: dict, out: str) -> None:
    """Read the runs of a batch into one parquet file.

    manifest: one entry per run: its entities (sub, ses, ...) and path, the
    file to read. A run whose file is missing is left out (runs_table() then
    marks it missing); any other error stops the batch.
    """
    runs = as_frame(manifest)
    keys = entities(runs)
    columns = COLUMNS[reader]
    frames = []
    for row in runs.iter_rows(named=True):
        try:
            d = READERS[reader](row["path"])
        except FileNotFoundError:
            continue
        frames.append(
            d.select(
                *(pl.lit(row[k], dtype=runs.schema[k]).alias(k) for k in keys),
                pl.col("t"),
                *(pl.col(c).cast(pl.Float64) for c in columns),
            )
        )
    schema = {
        **{k: runs.schema[k] for k in keys},
        "t": pl.UInt32,
        **{c: pl.Float64 for c in columns},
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


def _fd(run: pl.DataFrame) -> pl.Series:
    return motion.add_fd(run)["framewise_displacement"]


def notch_runs(
    raw: str, cutoffs: str, out: str, index, col_for_peak, tr: float, fill_null: str
) -> None:
    """Notch filter each motion parameter of each run (rmsd excepted), then
    add framewise displacement from the raw and the filtered parameters."""
    index = as_list(index)
    col_for_peak = as_list(col_for_peak)
    d = _load(raw, fill_null)
    bands = pl.read_parquet(cutoffs)
    runs = []
    for _, group in d.group_by(index, maintain_order=True):
        run = group.sort("t")
        band = bands.join(run.select(col_for_peak).head(1), on=col_for_peak, how="semi")
        b = band.to_dicts()[0]
        w0 = (b["upper"] + b["lower"]) / 2
        bw = b["upper"] - b["lower"]
        filtered = run.select(
            "t",
            *(
                motion.filter_band_stop(run[p], tr=tr, w0=w0, bw=bw).alias(p)
                for p in PARAMS
            ),
        )
        runs.append(
            run.select(*index, "t", *PARAMS, "rmsd").with_columns(
                *(filtered[p].alias(f) for p, f in zip(PARAMS, FILTERED)),
                framewise_displacement=_fd(run),
                framewise_displacement_filtered=_fd(filtered),
            )
        )
    schema = {
        **{c: d.schema[c] for c in index},
        "t": pl.UInt32,
        **{c: pl.Float64 for c in [*PARAMS, "rmsd", *FILTERED]},
        "framewise_displacement": pl.Float64,
        "framewise_displacement_filtered": pl.Float64,
    }
    result = pl.concat(runs) if runs else pl.DataFrame(schema=schema)
    write_parquet(result.fill_null(0) if fill_null == "after" else result, out)
