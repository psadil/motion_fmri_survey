"""Permutation test of the difference in accuracy between the motion groups.

Tests whether the high-motion group's models predict phenotypes more
accurately than the low-motion group's (fig-performance). The null hypothesis
is that accuracy does not depend on how participants are grouped by motion.
Each permutation shuffles mean framewise displacement (FD) across the 859
participants in data/model_pool.parquet. It then re-forms the two overlapping
groups of 700 by the rule in flag_motion_groups() in R/cost.R (rank by FD,
ties broken by participant ID). Finally it refits both groups' models with
fit_split() from tools/lrr.py, unchanged, at one training-set size and scan
length (600 participants and 58 min by default). Permutation 0 is the
observed grouping.

Why refit the models. The 18 phenotypes share participants, connectivity, and
cross-validation folds, and the groups share 541 participants. So the
phenotypes' differences in accuracy are correlated, and they are not
independent of the split into folds. A sign (binomial) test or a t-test
across phenotypes treats them as independent and does not control the
false-positive rate. Zeng et al. (2026, bioRxiv,
doi:10.64898/2026.05.17.724301) describe the same problem for tests across
cross-validation folds and repetitions. Refitting in every permutation puts
these dependencies into the null distribution, along with the variability
from which participants fall in each group.

Exchangeability (--scheme). HCPYA participants are related, and FD is
correlated within families, most strongly between monozygotic twins. The
default permutations therefore keep families intact, in a two-level
simplification of the multi-level block permutation of Winkler et al. (2015,
NeuroImage, 123, 253-268):
- twin (default): each participant is MZ or DZ (a twin whose co-twin is in
  the pool) or S (anyone else). The `sibtype` column, written by
  write_model_pool() in R/cost.R, holds this type. Families with the same
  makeup (e.g., MZ-MZ-S) swap their FD values as blocks. Within a family,
  values move only between members of the same type.
- family: families of the same size swap FD values as blocks, then values
  are shuffled within each family.
- free: FD is shuffled across all participants, ignoring families (for
  comparison).

Outputs. Each permutation writes <dst>/scheme=<scheme>/perm=<perm>.parquet,
with one row per phenotype. Each column holds the accuracy of each group's
models on Fisher's z scale, averaged over splits:
- z_fold_{low,high}: correlations within each test fold, averaged over folds,
  as get_performance() in R/cost.R does (fig-performance).
- z_pool_{low,high}: correlations of the predictions pooled over a split's
  test folds, as rescore_predictions() does (the phenotype-spread analysis).
- z_shared_* and z_exclusive_*: the same, for participants in both groups
  and for participants in only one group.
- u: the ratio of the phenotype's SDs (high / low) after the covariates (age
  and sex by default) are regressed out within each group, as
  summarise_phenotype_spread() does. It is used for the spread correction.
The test statistic, such as the mean over phenotypes of z_fold_high -
z_fold_low, is computed in R. Its p-value is
(1 + #{|T_perm| >= |T_observed|}) / (1 + number of permutations).
The observed value comes from permutation 0, which uses the same --splits as
the other permutations. It therefore differs slightly from the manuscript's
50-split estimate.

Motion adjustments (--covariates, --feature-covariates). These are the
options of tools/lrr.py, passed to fit_split(): FD regressed from the
phenotypes, or FD's slope removed from the connectivity features. The models
always see each participant's own FD, so only the grouping moves, and the
null distribution is that of the adjusted models. u is computed with the same
covariates as the models. Each file records the settings, including the grid
of fractions and where the adjustments are estimated (columns fracs and
adjust_within; see tools/lrr.py), and permutations with other than the
default settings must go to another --dst, such as data/permutations-fd.
Copy data/permutations/gram_length=<length>.npz there first, so that the
tasks need not read data/fc.

Computation. The Gram matrix of the pool's connectivity at --length is
computed once. It is saved to <dst>/gram_length=<length>.npz, and later tasks
read that file instead of the 859 connectivity files. Task i runs
permutations i, i + n, i + 2n, ..., where n is --n-tasks, and skips any that
are already written. Failed tasks can therefore be rerun. Permutation p draws
from a generator seeded with (--seed, p), so its result does not depend on
which task runs it.

Run from the repository root (see tools/run_permutations.sbatch):

    pixi run -e models python tools/permute_lrr.py 0 --n-tasks 100
    pixi run -e models python tools/permute_lrr.py --status --n-tasks 100
    # FD regressed from the phenotypes
    pixi run -e models python tools/permute_lrr.py 0 --n-tasks 100 \\
        --covariates age sex fd --dst data/permutations-fd
"""

import argparse
import logging
import os
import socket
import sys
import time
from pathlib import Path

import numpy as np
import polars as pl

sys.path.insert(0, str(Path(__file__).resolve().parent))
import lrr

SCHEMES = ["twin", "family", "free"]
SIBTYPES = {"MZ", "DZ", "S"}
VERSIONS = ["fold", "pool", "shared", "exclusive"]
N_OUTER = 10  # outer and inner folds, as in the main analysis (tools/lrr.py)
N_INNER = 10


def permute_fd(
    fd: np.ndarray,
    families: np.ndarray,
    sibtypes: np.ndarray,
    scheme: str,
    rng: np.random.Generator,
) -> np.ndarray:
    """FD shuffled under one exchangeability scheme (see the module docstring)."""
    if scheme == "free":
        return fd[rng.permutation(len(fd))]
    if scheme == "family":
        sibtypes = np.full(len(fd), "S")
    _, family = np.unique(families, return_inverse=True)
    members = [np.flatnonzero(family == f) for f in range(family.max() + 1)]
    # Members sorted by type, so that families with the same signature line up
    members = [m[np.argsort(sibtypes[m], kind="stable")] for m in members]
    signature = np.array(["-".join(sibtypes[m]) for m in members])
    out = np.empty_like(fd)
    for sig in np.unique(signature):
        ids = np.flatnonzero(signature == sig)
        donors = ids[rng.permutation(len(ids))]
        for target, donor in zip(ids, donors, strict=True):
            values = fd[members[donor]]
            types = sibtypes[members[target]]
            for t in np.unique(types):
                j = np.flatnonzero(types == t)
                values[j] = values[j][rng.permutation(len(j))]
            out[members[target]] = values
    return out


def motion_groups(
    fd: np.ndarray, subs: np.ndarray, ntot: int
) -> tuple[np.ndarray, np.ndarray]:
    """Same rule as flag_motion_groups() in R/cost.R: rank by FD, ties by ID."""
    order = np.lexsort((subs, fd))
    rank = np.empty(len(fd), dtype=np.int64)
    rank[order] = np.arange(1, len(fd) + 1)
    return rank <= ntot, rank > len(fd) - ntot


def residual_sd(y: np.ndarray, covariates: np.ndarray) -> np.ndarray:
    beta, *_ = np.linalg.lstsq(covariates, y, rcond=None)
    return (y - covariates @ beta).std(axis=0, ddof=1)


def load_data(pool_src: Path, scheme: str, covariates) -> dict:
    pool = lrr.load_pool(pool_src)
    if scheme == "twin":
        if "sibtype" not in pool.columns:
            raise ValueError(
                f"{pool_src} lacks the sibtype column that --scheme twin needs: "
                "re-export it with targets::tar_make(model_pool_parquet)"
            )
        unknown = set(pool.get_column("sibtype").unique()) - SIBTYPES
        if unknown:
            raise ValueError(f"{pool_src} has unknown sibtypes {sorted(unknown)}")
        sibtypes = pool.get_column("sibtype").to_numpy().astype(str)
    else:
        sibtypes = np.full(pool.height, "S")
    in_low = pool.get_column("in_low").to_numpy()
    in_high = pool.get_column("in_high").to_numpy()
    if in_low.sum() != in_high.sum():
        raise ValueError(f"{pool_src}: the motion groups differ in size")
    measure_cols = [c for c in pool.columns if c.startswith(lrr.MEASURE_PREFIX)]
    return {
        "subs": pool.get_column("sub").to_numpy(),
        "measures": [c.removeprefix(lrr.MEASURE_PREFIX) for c in measure_cols],
        "y": pool.select(measure_cols).to_numpy().astype(np.float64),
        "fd": pool.get_column("fd").to_numpy().astype(np.float64),
        "covariates": lrr.covariate_matrix(pool, covariates),
        "families": pool.get_column("family").cast(pl.Utf8).to_numpy(),
        "sibtypes": sibtypes,
        "in_low": in_low,
        "in_high": in_high,
        "ntot": int(in_low.sum()),
    }


def load_gram(fc_src: Path, subs: np.ndarray, length: int, cache: Path) -> np.ndarray:
    """K = X X' for the pool's connectivity, read from or saved to `cache`."""
    if cache.exists():
        with np.load(cache) as saved:
            if not np.array_equal(saved["subs"], subs):
                raise ValueError(f"{cache} is for other participants: delete it")
            logging.info(f"read the Gram matrix from {cache}")
            return saved["K"]
    start = time.perf_counter()
    X = lrr.load_fc(fc_src, subs, length)
    K = X @ X.T
    del X
    cache.parent.mkdir(parents=True, exist_ok=True)
    # Tasks that start together may all write the file; each writes its own
    tmp = cache.with_name(f"{cache.name}.{socket.gethostname()}.{os.getpid()}.tmp")
    with open(tmp, "wb") as f:
        np.savez(f, K=K, subs=subs)
    tmp.replace(cache)
    logging.info(
        f"computed the Gram matrix from {fc_src} and saved it to {cache} "
        f"({time.perf_counter() - start:.0f} s)"
    )
    return K


def group_accuracy(
    K: np.ndarray,
    data: dict,
    rows: np.ndarray,
    shared: pl.Series,
    splits: int,
    nsub: int,
    fd_features: bool = False,
) -> pl.DataFrame:
    """Accuracy of one group's models per phenotype (Fisher z, mean over splits)."""

    def z(mask: pl.Expr | None = None) -> pl.Expr:
        y_true, y_pred = pl.col("y_true"), pl.col("y_pred")
        if mask is not None:
            y_true, y_pred = y_true.filter(mask), y_pred.filter(mask)
        return pl.corr(y_true, y_pred).arctanh()

    in_shared = pl.col("sub").is_in(shared.implode())
    per_split = []
    for it in range(splits):
        scores, predictions = lrr.fit_split(
            K=K[np.ix_(rows, rows)],
            y=data["y"][rows],
            covariates=data["covariates"][rows],
            fd=data["fd"][rows],
            families=data["families"][rows],
            subs=data["subs"][rows],
            measures=data["measures"],
            it=it,
            nsubs=[nsub],
            n_outer=N_OUTER,
            n_inner=N_INNER,
            fd_baseline=False,  # not used here
            fd_features=fd_features,
        )
        folds = scores.group_by("measure").agg(z_fold=pl.col("r").arctanh().mean())
        pooled = predictions.group_by("measure").agg(
            z_pool=z(), z_shared=z(in_shared), z_exclusive=z(~in_shared)
        )
        per_split.append(folds.join(pooled, on="measure"))
    return pl.concat(per_split).group_by("measure").agg(pl.all().mean())


def run_permutation(
    perm: int, data: dict, K: np.ndarray, args: argparse.Namespace
) -> pl.DataFrame:
    if perm == 0:
        fd = data["fd"]
    else:
        rng = np.random.default_rng([args.seed, perm])
        fd = permute_fd(
            data["fd"], data["families"], data["sibtypes"], args.scheme, rng
        )
    in_low, in_high = motion_groups(fd, data["subs"], data["ntot"])
    if perm == 0 and not (
        np.array_equal(in_low, data["in_low"])
        and np.array_equal(in_high, data["in_high"])
    ):
        raise AssertionError("the observed groups differ from in_low and in_high")
    # The model pipeline sees each participant's own FD; only the grouping moves
    shared = pl.Series("sub", data["subs"][in_low & in_high])
    frame = None
    for group, rows in (("low", in_low), ("high", in_high)):
        acc = group_accuracy(
            K,
            data,
            np.flatnonzero(rows),
            shared,
            args.splits,
            args.nsub,
            fd_features="fd" in args.feature_covariates,
        )
        acc = acc.rename({c: f"{c}_{group}" for c in acc.columns if c != "measure"})
        frame = acc if frame is None else frame.join(acc, on="measure")
    u = residual_sd(data["y"][in_high], data["covariates"][in_high]) / residual_sd(
        data["y"][in_low], data["covariates"][in_low]
    )
    frame = frame.join(
        pl.DataFrame({"measure": data["measures"], "u": u}), on="measure"
    )
    return (
        frame.with_columns(
            perm=pl.lit(perm, dtype=pl.Int64),
            scheme=pl.lit(args.scheme),
            seed=pl.lit(args.seed, dtype=pl.Int64),
            n_splits=pl.lit(args.splits, dtype=pl.Int64),
            nsub=pl.lit(args.nsub, dtype=pl.Int64),
            length=pl.lit(args.length, dtype=pl.Int64),
            covariates=pl.lit(lrr.covariate_label(args.covariates)),
            feature_covariates=pl.lit(lrr.covariate_label(args.feature_covariates)),
            fracs=pl.lit(lrr.FRACS_LABEL),
            adjust_within=pl.lit(lrr.ADJUST_WITHIN),
        )
        .select(
            "perm",
            "measure",
            *[f"z_{v}_{g}" for v in VERSIONS for g in ("low", "high")],
            "u",
            "scheme",
            "seed",
            "n_splits",
            "nsub",
            "length",
            "covariates",
            "feature_covariates",
            "fracs",
            "adjust_within",
        )
        .sort("measure")
    )


def is_finished(path: Path, settings: dict) -> bool:
    """Whether `path` exists; raises if it was written with other settings.

    Files written before a setting existed lack its column and are read
    with the value they used (lrr.LEGACY_SETTINGS). So permutations fit
    before the grid of fractions was extended and the adjustments were
    re-estimated in the inner loop are not mixed with newer ones.
    """
    if not path.exists():
        return False
    written = lrr.read_settings(path, list(settings))
    if written != [settings]:
        raise ValueError(
            f"{path} was written with {written}, not {settings}: "
            "move it or choose another --dst"
        )
    return True


def array_spec(tasks: list[int]) -> str:
    """Task indices as sbatch --array ranges, e.g. 0-3,7."""
    parts, start = [], None
    for i, t in enumerate(tasks):
        start = t if start is None else start
        if i + 1 == len(tasks) or tasks[i + 1] != t + 1:
            parts.append(str(t) if start == t else f"{start}-{t}")
            start = None
    return ",".join(parts)


def report_status(out_dir: Path, n_perm: int, n_tasks: int) -> None:
    done = {int(p.stem.removeprefix("perm=")) for p in out_dir.glob("perm=*.parquet")}
    missing = sorted(set(range(n_perm + 1)) - done)
    print(f"{out_dir}: {n_perm + 1 - len(missing)} of {n_perm + 1} permutations")
    if missing:
        tasks = sorted({p % n_tasks for p in missing})
        print(f"missing {len(missing)}, from tasks --array={array_spec(tasks)}")


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__.split("\n\n")[0],
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "task", type=int, nargs="?", help="array task, 0 to --n-tasks - 1"
    )
    parser.add_argument(
        "--n-tasks",
        type=int,
        default=100,
        help="tasks the permutations are dealt across",
    )
    parser.add_argument(
        "--status", action="store_true", help="count finished permutations and exit"
    )
    parser.add_argument(
        "--n-perm", type=int, default=2000, help="permutations besides the observed (0)"
    )
    parser.add_argument("--splits", type=int, default=10, help="splits per group")
    parser.add_argument(
        "--scheme", choices=SCHEMES, default="twin", help="how FD moves"
    )
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--nsub", type=int, default=max(lrr.NSUBS), help="training N")
    parser.add_argument(
        "--length", type=int, default=max(lrr.LENGTHS), help="seconds of data"
    )
    parser.add_argument("--fc", type=Path, default=Path("data/fc"))
    parser.add_argument("--pool", type=Path, default=Path("data/model_pool.parquet"))
    parser.add_argument("--dst", type=Path, default=Path("data/permutations"))
    parser.add_argument(
        "--covariates",
        nargs="+",
        choices=lrr.COVARIATES,
        default=list(lrr.DEFAULT_COVARIATES),
        help="regressed from the phenotypes within each training set",
    )
    parser.add_argument(
        "--feature-covariates",
        nargs="*",
        choices=lrr.FEATURE_COVARIATES,
        default=[],
        help="slope removed from the features within each training set",
    )
    args = parser.parse_args()

    out_dir = args.dst / f"scheme={args.scheme}"
    if args.status:
        report_status(out_dir, args.n_perm, args.n_tasks)
        return
    if args.task is None or not 0 <= args.task < args.n_tasks:
        parser.error("task must be between 0 and --n-tasks - 1")

    settings = {
        "scheme": args.scheme,
        "seed": args.seed,
        "n_splits": args.splits,
        "nsub": args.nsub,
        "length": args.length,
        "covariates": lrr.covariate_label(args.covariates),
        "feature_covariates": lrr.covariate_label(args.feature_covariates),
        "fracs": lrr.FRACS_LABEL,
        "adjust_within": lrr.ADJUST_WITHIN,
    }
    adjusted = any(settings[k] != v for k, v in lrr.SETTING_DEFAULTS.items())
    main_dir = parser.get_default("dst").resolve()
    if adjusted and args.dst.resolve().is_relative_to(main_dir):
        parser.error(
            f"--dst is within {parser.get_default('dst')}, which is read as the "
            "main analysis: choose another folder for these covariates"
        )
    perms = range(args.task, args.n_perm + 1, args.n_tasks)
    todo = [
        p for p in perms if not is_finished(out_dir / f"perm={p:05d}.parquet", settings)
    ]
    logging.info(
        f"task {args.task} of {args.n_tasks}: {len(todo)} permutations to run, "
        f"{len(perms) - len(todo)} already written ({settings})"
    )
    if not todo:
        return

    data = load_data(args.pool, args.scheme, args.covariates)
    K = load_gram(
        args.fc, data["subs"], args.length, args.dst / f"gram_length={args.length}.npz"
    )
    for perm in todo:
        start = time.perf_counter()
        frame = run_permutation(perm, data, K, args)
        lrr.write_atomic(frame, out_dir / f"perm={perm:05d}.parquet")
        diff = frame.get_column("z_fold_high") - frame.get_column("z_fold_low")
        logging.info(
            f"perm {perm}: mean z difference (high - low) {diff.mean():.4f}, "
            f"{(diff > 0).sum()} of {len(diff)} phenotypes favor high motion "
            f"({time.perf_counter() - start:.0f} s)"
        )


if __name__ == "__main__":
    main()
