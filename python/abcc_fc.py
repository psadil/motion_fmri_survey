"""Connectivity of ABCC rest runs, and Gram matrices of runs and of units.

A run's connectivity is the Pearson correlation of every pair of parcels'
time series (the upper triangle, row by row). A run's series may come from
several atlases' files, whose parcels are placed side by side in the order
of the files. Each parcel's series is
z-scored with its population SD, so the correlation of several runs'
concatenated z-scored series is the average of the runs' correlations,
weighted by their numbers of volumes. A unit (a child's run or set of runs)
is that average, so the Gram matrix of units is S K S', where K is the Gram
matrix of runs and S holds each unit's weights on its runs.

Parcels whose series are missing (XCP-D's n/a for parcels below its coverage
threshold) or constant have no connectivity in that run: their edges are NaN
and the run lists them. The run Gram matrix uses the edges of a set of
parcels that the chosen runs all have.
"""

import logging
import os
import time
from pathlib import Path

import numpy as np
import polars as pl
from scipy import sparse

logging.basicConfig(
    format="%(asctime)s | %(levelname)-8s | %(message)s", level=logging.INFO
)

# XCP-D's column of outlier volumes in *_outliers.tsv (1: censored)
OUTLIER_COLUMN = "framewise_displacement"
VOLUMES = ("all", "uncensored")
# Rows of runs per block of the run Gram matrix, which is computed in float64
BLOCK = 2000


def read_timeseries(path: Path) -> np.ndarray:
    """Volumes x parcels, NaN where XCP-D wrote n/a."""
    path = Path(path)
    if path.name.endswith(".tsv"):
        frame = pl.read_csv(path, separator="\t", infer_schema_length=0)
        values = pl.all().str.strip_chars()
        frame = frame.select(
            pl.when(values.is_in(["n/a", "NaN", "nan"])).then(None).otherwise(values).name.keep()
        )
        return frame.cast(pl.Float64).to_numpy().astype(np.float64)
    if path.name.endswith(".ptseries.nii"):
        import nibabel as nb

        return np.asarray(nb.load(path).get_fdata(), dtype=np.float64)
    raise ValueError(f"unknown time series format: {path.name}")


def read_series(paths) -> np.ndarray:
    """Volumes x parcels of one run: the series in `paths` (a path, or one
    per atlas) side by side."""
    paths = [paths] if isinstance(paths, (str, Path)) else list(paths)
    parts = [read_timeseries(Path(p)) for p in paths]
    if len({len(part) for part in parts}) != 1:
        raise ValueError(f"the atlases' files of {paths[0]} differ in their numbers of volumes")
    return np.hstack(parts)


def kept_volumes(
    n_volumes: int, outliers: Path | None, volumes: str, n_keep: int | None
) -> np.ndarray | None:
    """Indices of the volumes a run's connectivity uses, or None if the run
    has fewer than n_keep of them.

    `volumes` "all" keeps every volume in the file, including those that
    XCP-D censored and filled by interpolation; "uncensored" drops those.
    With n_keep, the first n_keep of the volumes kept.
    """
    if volumes not in VOLUMES:
        raise ValueError(f"volumes must be one of {VOLUMES}")
    keep = np.arange(n_volumes)
    if volumes == "uncensored":
        flags = pl.read_csv(outliers, separator="\t").get_column(OUTLIER_COLUMN)
        if len(flags) != n_volumes:
            raise ValueError(f"{outliers} has {len(flags)} volumes, the series {n_volumes}")
        keep = keep[flags.to_numpy() == 0]
    if n_keep is not None:
        if len(keep) < n_keep:
            return None
        keep = keep[:n_keep]
    return keep


def correlation(series: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Upper triangle of the correlations of the columns of `series`
    (volumes x parcels), and the parcels without connectivity.

    Correlations are mean products of z-scores (population SD), so they
    average over runs as described in the module docstring.
    """
    mean = series.mean(axis=0)
    sd = series.std(axis=0)
    bad = ~np.isfinite(mean) | ~(sd > 0)
    z = (series - mean) / np.where(bad, 1, sd)
    z[:, bad] = 0
    corr = z.T @ z / len(series)
    corr[bad, :] = np.nan
    corr[:, bad] = np.nan
    return corr[np.triu_indices(series.shape[1], 1)], np.flatnonzero(bad)


def chunk_connectivity(
    timeseries,
    outliers,
    dst,
    volumes: str = "all",
    n_keep: int | None = None,
) -> pl.DataFrame:
    """Connectivity of the runs in `timeseries`, one row per run, written to
    `dst` (.npy, float32).

    `timeseries` gives each run's time series files (see read_series()).
    `outliers` gives each run's *_outliers.tsv (used with volumes
    "uncensored"). Returns, per run, the row in `dst`, the volumes in its
    series and in its connectivity (null and all NaN if it has fewer than
    n_keep), the parcels without connectivity, joined by ";", and the number
    of parcels.
    """
    dst = Path(dst)
    rows = []
    fc = None
    for i, (ts_paths, out_path) in enumerate(zip(timeseries, outliers, strict=True)):
        series = read_series(ts_paths)
        if fc is None:
            n_parcels = series.shape[1]
            fc = np.full((len(timeseries), n_parcels * (n_parcels - 1) // 2), np.nan, np.float32)
        elif series.shape[1] != n_parcels:
            raise ValueError(f"run {i} of {dst.name} has {series.shape[1]} parcels, not {n_parcels}")
        keep = kept_volumes(
            len(series), Path(out_path) if out_path else None, volumes, n_keep
        )
        if keep is None:
            rows.append((i, len(series), None, "", n_parcels))
            continue
        values, bad = correlation(series[keep])
        fc[i] = values
        rows.append((i, len(series), len(keep), ";".join(map(str, bad)), n_parcels))
    save_atomic(fc, dst)
    return pl.DataFrame(
        rows,
        schema={
            "row": pl.Int64,
            "n_volumes": pl.Int64,
            "n_used": pl.Int64,
            "bad_parcels": pl.Utf8,
            "n_parcels": pl.Int64,
        },
        orient="row",
    )


def edge_mask(n_parcels: int, keep_parcels) -> np.ndarray:
    """Edges (in the order of the upper triangle) between kept parcels."""
    keep = np.zeros(n_parcels, dtype=bool)
    keep[np.asarray(keep_parcels, dtype=np.intp)] = True
    i, j = np.triu_indices(n_parcels, 1)
    return keep[i] & keep[j]


def load_runs(chunks, rows, keep_parcels, n_parcels: int) -> np.ndarray:
    """Runs x kept edges (float32): row rows[k] of chunk file chunks[k], in
    the order given."""
    mask = edge_mask(n_parcels, keep_parcels)
    chunks = np.asarray(chunks)
    rows = np.asarray(rows, dtype=np.intp)
    X = np.empty((len(rows), int(mask.sum())), dtype=np.float32)
    for chunk in np.unique(chunks):
        at = np.flatnonzero(chunks == chunk)
        values = np.load(chunk, mmap_mode="r")
        if values.shape[1] != len(mask):
            raise ValueError(f"{chunk} has {values.shape[1]} edges, not {len(mask)}")
        X[at] = values[rows[at]][:, mask]
    bad = ~np.isfinite(X).all(axis=1)
    if bad.any():
        raise ValueError(f"{bad.sum()} runs lack connectivity between the kept parcels")
    return X


def gram_blocks(X: np.ndarray, block: int = BLOCK) -> np.ndarray:
    """X X' in float64, computed by blocks of rows so that only two blocks
    are converted from float32 at a time."""
    n = len(X)
    K = np.empty((n, n))
    for i0 in range(0, n, block):
        A = X[i0 : i0 + block].astype(np.float64)
        for j0 in range(i0, n, block):
            B = A if j0 == i0 else X[j0 : j0 + block].astype(np.float64)
            K[i0 : i0 + len(A), j0 : j0 + len(B)] = A @ B.T
            if j0 != i0:
                K[j0 : j0 + len(B), i0 : i0 + len(A)] = K[i0 : i0 + len(A), j0 : j0 + len(B)].T
    return K


def save_atomic(array: np.ndarray, dst) -> None:
    """Write `array` to `dst` (.npy) through a temporary file in its folder."""
    dst = Path(dst)
    dst.parent.mkdir(parents=True, exist_ok=True)
    tmp = dst.with_name(f".{dst.name}.{os.getpid()}.tmp")
    with open(tmp, "wb") as f:
        np.save(f, array)
    tmp.rename(dst)


def run_gram(chunks, rows, keep_parcels, n_parcels: int, dst) -> None:
    """Gram matrix of the runs' connectivity on the kept parcels' edges,
    rows and columns in the order of the runs, written to `dst` (.npy)."""
    start = time.perf_counter()
    X = load_runs(chunks, rows, keep_parcels, n_parcels)
    logging.info(f"{X.shape[0]} runs x {X.shape[1]} edges read ({time.perf_counter() - start:.0f} s)")
    K = gram_blocks(X)
    del X
    save_atomic(K, dst)
    logging.info(f"run Gram matrix {K.shape} written ({time.perf_counter() - start:.0f} s)")


def weight_matrix(unit, run, weight, n_units: int, n_runs: int) -> sparse.csr_array:
    """S: units x runs, S[unit, run] = weight."""
    S = sparse.coo_array(
        (np.asarray(weight, np.float64), (np.asarray(unit, np.intp), np.asarray(run, np.intp))),
        shape=(n_units, n_runs),
    ).tocsr()
    totals = S.sum(axis=1)
    if not np.allclose(totals, 1):
        raise ValueError("each unit's weights must sum to 1")
    return S


def unit_gram(K_runs_src, unit, run, weight, n_units: int) -> np.ndarray:
    """S K S' for the units whose weights on the runs (rows of the run Gram
    matrix in K_runs_src) are given by (unit, run, weight)."""
    K_runs = np.load(K_runs_src, mmap_mode="r")
    run = np.asarray(run, np.intp)
    used, local = np.unique(run, return_inverse=True)
    K = np.asarray(K_runs[np.ix_(used, used)], dtype=np.float64)
    S = weight_matrix(unit, local.ravel(), weight, n_units, len(used))
    G = S @ (S @ K).T
    return (G + G.T) / 2


def write_unit_gram(K_runs_src, unit, run, weight, n_units: int, dst) -> None:
    """unit_gram(), written to `dst` (.npy)."""
    save_atomic(unit_gram(K_runs_src, unit, run, weight, n_units), dst)


# --- checks -------------------------------------------------------------------


def check(seed: int = 0) -> None:
    """Check the connectivity and Gram matrices on simulated runs.

    1. A run's connectivity equals np.corrcoef, NaN on the edges of missing
       or constant parcels.
    2. The volume-weighted average of runs' connectivity equals the
       connectivity of their concatenated z-scored series.
    3. Chunk files round-trip: time series written as XCP-D-style TSVs (n/a
       for a missing parcel, an outliers file) give the same connectivity,
       with all or uncensored volumes, and so do the same series split into
       two atlases' files.
    4. The blockwise run Gram matrix equals X X'.
    5. S K S' equals the Gram matrix of explicitly averaged connectivity.
    """
    import tempfile

    rng = np.random.default_rng(seed)

    def report(label, error, tolerance):
        print(f"{label}: {error:.2e}")
        if not error <= tolerance:
            raise AssertionError(f"{label} is above {tolerance:g}")

    n_parcels = 12
    iu = np.triu_indices(n_parcels, 1)
    mixing = rng.standard_normal((n_parcels, n_parcels))

    def series(n):
        return rng.standard_normal((n, n_parcels)) @ mixing + 5

    # 1. Against np.corrcoef
    s = series(200)
    values, bad = correlation(s)
    report("max difference from np.corrcoef", np.abs(values - np.corrcoef(s, rowvar=False)[iu]).max(), 1e-12)
    s[:, 3] = np.nan
    s[:, 7] = 1.0
    values, bad = correlation(s)
    nan_edges = np.isin(iu[0], [3, 7]) | np.isin(iu[1], [3, 7])
    if not (list(bad) == [3, 7] and np.isnan(values[nan_edges]).all() and np.isfinite(values[~nan_edges]).all()):
        raise AssertionError("missing and constant parcels are not flagged")

    # 2. Weighted average of runs = connectivity of concatenated z-scored runs
    runs = [series(n) for n in (150, 220, 90)]
    z = [(r - r.mean(axis=0)) / r.std(axis=0) for r in runs]
    concatenated = np.corrcoef(np.vstack(z), rowvar=False)[iu]
    lengths = np.array([len(r) for r in runs])
    average = sum(n * correlation(r)[0] for n, r in zip(lengths, runs)) / lengths.sum()
    report("max difference of the weighted average from concatenated runs", np.abs(average - concatenated).max(), 1e-12)

    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        # 3. TSV round trip
        names = [f"parcel{i}" for i in range(n_parcels)]
        paths, outlier_paths, expected_all, expected_unc, n_clean = [], [], [], [], []
        for k in range(4):
            s = series(100 + 10 * k)
            flags = (rng.random(len(s)) < 0.2).astype(int)
            text = s.astype(object)
            if k == 1:
                text[:, 5] = "n/a"
            frame = pl.DataFrame({name: [str(v) for v in text[:, j]] for j, name in enumerate(names)})
            path = tmp / f"run{k}_timeseries.tsv"
            frame.write_csv(path, separator="\t")
            out = tmp / f"run{k}_outliers.tsv"
            pl.DataFrame({OUTLIER_COLUMN: flags}).write_csv(out, separator="\t")
            paths.append(str(path))
            outlier_paths.append(str(out))
            if k == 1:
                s[:, 5] = np.nan
            expected_all.append(correlation(s)[0])
            expected_unc.append(correlation(s[flags == 0])[0])
            n_clean.append(int((flags == 0).sum()))
        meta = chunk_connectivity(paths, outlier_paths, tmp / "all.npy")
        fc = np.load(tmp / "all.npy")
        report(
            "chunk round trip, all volumes",
            np.nanmax(np.abs(fc - np.vstack(expected_all))),
            1e-6,
        )
        if meta.get_column("bad_parcels").to_list() != ["", "5", "", ""]:
            raise AssertionError("missing parcels are not recorded")
        split_paths = []
        for k, path in enumerate(paths):
            frame = pl.read_csv(path, separator="\t", infer_schema_length=0)
            pair = [tmp / f"run{k}_atlas{a}.tsv" for a in (1, 2)]
            frame.select(names[:8]).write_csv(pair[0], separator="\t")
            frame.select(names[8:]).write_csv(pair[1], separator="\t")
            split_paths.append([str(x) for x in pair])
        chunk_connectivity(split_paths, outlier_paths, tmp / "split.npy")
        report(
            "chunk round trip, two atlases' files",
            np.nanmax(np.abs(np.load(tmp / "split.npy") - fc)),
            0,
        )
        pl.read_csv(split_paths[2][1], separator="\t").head(50).write_csv(split_paths[2][1], separator="\t")
        try:
            chunk_connectivity(split_paths, outlier_paths, tmp / "short.npy")
        except ValueError as error:
            if "numbers of volumes" not in str(error):
                raise
        else:
            raise AssertionError("atlases' files of different lengths are not refused")
        chunk_connectivity(paths, outlier_paths, tmp / "unc.npy", volumes="uncensored")
        fc = np.load(tmp / "unc.npy")
        report(
            "chunk round trip, uncensored volumes",
            np.nanmax(np.abs(fc - np.vstack(expected_unc))),
            1e-6,
        )
        n_keep = sorted(n_clean)[1]  # one run has too few uncensored volumes
        meta = chunk_connectivity(
            paths, outlier_paths, tmp / "fixed.npy", volumes="uncensored", n_keep=n_keep
        )
        fc = np.load(tmp / "fixed.npy")
        enough = np.array(n_clean) >= n_keep
        used = meta.get_column("n_used").to_list()
        if not (
            all(u == n_keep for u, e in zip(used, enough) if e)
            and all(u is None for u, e in zip(used, enough) if not e)
            and np.isnan(fc[~enough]).all()
        ):
            raise AssertionError("n_keep is not applied")

        # 4. Blockwise Gram matrix, and loading kept parcels' edges
        X = rng.standard_normal((53, 40)).astype(np.float32)
        report("blockwise Gram matrix", np.abs(gram_blocks(X, block=7) - X.astype(np.float64) @ X.T.astype(np.float64)).max(), 1e-10)
        keep = [0, 1, 2, 4, 6, 8, 9, 10, 11]  # parcel 5 (n/a in run 1) left out
        X_runs = load_runs(
            [str(tmp / "all.npy")] * 4, [3, 0, 1, 2], keep, n_parcels
        )
        mask = edge_mask(n_parcels, keep)
        report(
            "runs loaded in the order given, kept edges",
            np.abs(X_runs - np.vstack(expected_all)[[3, 0, 1, 2]][:, mask]).max(),
            1e-6,
        )

        # 5. Unit Gram matrix
        X = rng.standard_normal((30, 200))
        np.save(tmp / "K.npy", X @ X.T)
        # units: run 4 alone, runs 1 and 7 (weights by volumes), run 4 and 9
        unit = [0, 1, 1, 2, 2]
        run = [4, 1, 7, 4, 9]
        weight = [1.0, 150 / 370, 220 / 370, 0.5, 0.5]
        U = np.vstack([X[4], (150 * X[1] + 220 * X[7]) / 370, (X[4] + X[9]) / 2])
        report(
            "S K S' against averaged connectivity",
            np.abs(unit_gram(tmp / "K.npy", unit, run, weight, 3) - U @ U.T).max(),
            1e-10,
        )
    print("OK")
