"""ABCC's motion, computed from fMRIPrep's transforms, against XCP-D's.

XCP-D's motion.tsv takes its parameters from the ABCC's fMRIPrep, so parameters
computed from the transforms as that version computes them should give the same
values.
"""

import numpy as np
import polars as pl

from . import transforms
from .io import as_frame, as_list, write_parquet
from .motion import PARAMS, fd, notch

FD = ["framewise_displacement", "framewise_displacement_filtered"]


def _run(parameters: np.ndarray, row: dict, by: list[str]) -> pl.DataFrame:
    """Motion parameters as a run, with the columns that its band depends on."""
    return (
        pl.DataFrame(parameters, schema=PARAMS, orient="row")
        .with_row_index("t")
        .with_columns(pl.lit(row[c]).alias(c) for c in by)
    )


def compare_xcpd(
    manifest: dict, cutoffs: str, out: str, col_for_band, tr: float
) -> None:
    """One row per run of manifest, which names the run's transforms (path), its
    boldref and XCP-D's motion file (xcpd):

    - n_volumes, n_xcpd: volumes in the transforms and in XCP-D's file;
    - rmsd, fd, fd_filtered: the largest difference (mm) from XCP-D's values, with
      fMRIPrep 25.1.4's parameters. Null when the numbers of volumes differ;
    - mean_fd, mean_fd_xcpd: mean framewise displacement as the survey computes it
      (transforms.parameters()), and XCP-D's.
    """
    by = as_list(col_for_band)
    bands = pl.read_parquet(cutoffs)
    rows = []
    for row in as_frame(manifest).iter_rows(named=True):
        ref = transforms.read_reference(row["boldref"])
        fsl = transforms.to_fsl(transforms.read_transforms(row["path"]), ref)
        xcpd = pl.read_csv(
            row["xcpd"],
            separator="\t",
            null_values="n/a",
            columns=["rmsd", *FD],
            schema_overrides={c: pl.Float64 for c in ["rmsd", *FD]},
        )
        result = {
            **{k: row[k] for k in ("sub", "ses", "task", "run")},
            "n_volumes": fsl.shape[0],
            "n_xcpd": xcpd.height,
            "mean_fd": fd(_run(transforms.parameters(fsl, ref), row, by))[1:].mean(),
            "mean_fd_xcpd": xcpd[FD[0]][1:].mean(),
        }
        if fsl.shape[0] == xcpd.height:
            rebuilt = _run(transforms.parameters_25_1(fsl, ref), row, by)
            filtered = notch(rebuilt, bands, by, tr, "xcpd")
            rmsd = pl.Series(transforms.rmsd(fsl, ref)).fill_nan(None)
            result |= {
                "rmsd": (rmsd - xcpd["rmsd"]).abs().max(),
                "fd": (fd(rebuilt) - xcpd[FD[0]]).abs().max(),
                "fd_filtered": (fd(filtered) - xcpd[FD[1]]).abs().max(),
            }
        rows.append(result)
    schema = {
        **{k: pl.String for k in ("sub", "ses", "task")},
        **{k: pl.Int32 for k in ("run", "n_volumes", "n_xcpd")},
        **{k: pl.Float64 for k in ("rmsd", "fd", "fd_filtered")},
        **{k: pl.Float64 for k in ("mean_fd", "mean_fd_xcpd")},
    }
    write_parquet(pl.DataFrame(rows, schema=schema), out)
