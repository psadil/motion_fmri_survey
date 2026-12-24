"""Manifests in, parquet files out."""

import os
from importlib import metadata
from pathlib import Path

import polars as pl

PACKAGES = [
    "numpy",
    "scipy",
    "pandas",
    "polars",
    "nitime",
    "nibabel",
    "pymrimisc",
]


def versions() -> dict[str, str]:
    """Versions of the packages that the numerical steps depend on."""
    return {p: metadata.version(p) for p in PACKAGES}


def as_list(x) -> list:
    """reticulate passes an R vector of length 1 as a scalar."""
    return x if isinstance(x, list) else [x]


def as_frame(manifest: dict) -> pl.DataFrame:
    """A manifest (an R data frame passed as a named list) as a DataFrame.

    R integers arrive as Int64; the only one, ABCC's run, is stored as Int8.
    """
    d = pl.DataFrame({k: as_list(v) for k, v in manifest.items()})
    return d.with_columns(pl.col(pl.Int64).cast(pl.Int8))


# A manifest's columns of files to read, in the order that readers take them.
FILES = ["path", "boldref"]


def files(manifest: pl.DataFrame) -> list[str]:
    return [c for c in FILES if c in manifest.columns]


def entities(manifest: pl.DataFrame) -> list[str]:
    """Every manifest column except the files to read."""
    return [c for c in manifest.columns if c not in FILES]


def write_parquet(d: pl.DataFrame, out: str) -> None:
    """Write through a temporary file, so a failed write leaves no file."""
    dst = Path(out)
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name(f".{dst.name}.tmp")
    d.write_parquet(tmp)
    os.replace(tmp, dst)


def combine(parts, out: str) -> None:
    """Concatenate batch files into one file, streaming."""
    dst = Path(out)
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name(f".{dst.name}.tmp")
    pl.scan_parquet(as_list(parts)).sink_parquet(tmp)
    os.replace(tmp, dst)


def runs_table(manifest: dict, data: str, out: str, index) -> None:
    """One row per run in the manifest, with the rows read from it.

    status is "ok" when the run has rows in data and "missing" when it has none
    (its file was missing, or empty).
    """
    index = as_list(index)
    runs = as_frame(manifest)
    # Streaming: this runs in the main job, where the in-memory engine would
    # load the index columns of every frame (15.5 GB for ABCC's 83 million).
    counts = (
        pl.scan_parquet(data)
        .group_by(index)
        .agg(n_rows=pl.len())
        .collect(engine="streaming")
    )
    runs = runs.with_columns(
        pl.col(c).cast(counts.schema[c]) for c in index if c in runs.columns
    )
    write_parquet(
        runs.join(counts, on=index, how="left")
        .with_columns(pl.col("n_rows").fill_null(0))
        .with_columns(
            status=pl.when(pl.col("n_rows") > 0)
            .then(pl.lit("ok"))
            .otherwise(pl.lit("missing"))
        ),
        out,
    )
