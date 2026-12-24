"""Motion computed from fMRIPrep's transforms, against the motion files that come
with a dataset: SpaceTop's confounds, and the XCP-D motion files of the ABCC,
which take their parameters from fMRIPrep's confounds.

Both were made with fMRIPrep 25.1.4, so parameters computed from the transforms as
that version computes them should give the same values.
"""

import numpy as np
import polars as pl

from . import transforms
from .io import as_frame, as_list, write_parquet
from .motion import PARAMS, fd, notch

FD = "framewise_displacement"


def _run(parameters: np.ndarray, row: dict, by: list[str]) -> pl.DataFrame:
    """Motion parameters as a run, with the columns that its band depends on."""
    return (
        pl.DataFrame(parameters, schema=PARAMS, orient="row")
        .with_row_index("t")
        .with_columns(pl.lit(row[c]).alias(c) for c in by)
    )


def _difference(a: pl.Series, b: pl.Series) -> float | None:
    return (a - b).abs().max()


def compare(
    manifest: dict,
    out: str,
    tr: float,
    cutoffs: str | None = None,
    col_for_band=None,
) -> None:
    """One row per run of manifest, which names the run's transforms (path), its
    boldref and the file to compare with (other):

    - n_volumes, n_other: volumes in the transforms and in the other file;
    - rmsd, fd: the largest difference (mm) from the other file's values, with
      fMRIPrep 25.1.4's parameters. Null when the numbers of volumes differ;
    - fd_filtered: the same after XCP-D's filter, with the bands in cutoffs. Null
      without cutoffs;
    - mean_fd, mean_fd_other: mean framewise displacement as the survey computes
      it (transforms.parameters()), and the other file's.
    """
    by = as_list(col_for_band) if cutoffs else []
    bands = pl.read_parquet(cutoffs) if cutoffs else None
    columns = ["rmsd", FD, *([f"{FD}_filtered"] if cutoffs else [])]
    rows = []
    for row in as_frame(manifest).iter_rows(named=True):
        ref = transforms.read_reference(row["boldref"])
        fsl = transforms.to_fsl(transforms.read_transforms(row["path"]), ref)
        other = pl.read_csv(
            row["other"],
            separator="\t",
            null_values="n/a",
            columns=columns,
            schema_overrides={c: pl.Float64 for c in columns},
        )
        result = {
            **{k: row[k] for k in ("sub", "ses", "task")},
            "run": int(row["run"]),
            "n_volumes": fsl.shape[0],
            "n_other": other.height,
            "mean_fd": fd(_run(transforms.parameters(fsl, ref), row, by))[1:].mean(),
            "mean_fd_other": other[FD][1:].mean(),
        }
        if fsl.shape[0] == other.height:
            rebuilt = _run(transforms.parameters_25_1(fsl, ref), row, by)
            rmsd = pl.Series(transforms.rmsd(fsl, ref)).fill_nan(None)
            result["rmsd"] = _difference(rmsd, other["rmsd"])
            result["fd"] = _difference(fd(rebuilt), other[FD])
            if cutoffs:
                filtered = notch(rebuilt, bands, by, tr, "xcpd")
                result["fd_filtered"] = _difference(
                    fd(filtered), other[f"{FD}_filtered"]
                )
        rows.append(result)
    schema = {
        **{k: pl.String for k in ("sub", "ses", "task")},
        **{k: pl.Int32 for k in ("run", "n_volumes", "n_other")},
        **{k: pl.Float64 for k in ("rmsd", "fd", "fd_filtered")},
        **{k: pl.Float64 for k in ("mean_fd", "mean_fd_other")},
    }
    write_parquet(pl.DataFrame(rows, schema=schema), out)
