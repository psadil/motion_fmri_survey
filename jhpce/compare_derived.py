"""Compare the jhpce project's outputs with the legacy files.

From the repository root, after copying the outputs from JHPCE (see
jhpce/README.md):

    pixi run python jhpce/compare_derived.py [data/derived]

For each output with a legacy counterpart, prints the runs found in only one
of them and the largest absolute difference in each column, over every frame
of motion and over 5,000 runs chosen at random of each spectrum (ABCC's has
318 million rows). The
Python here reproduces the legacy files' raw motion, framewise displacement
and spectra to within about 1e-13. The notch-filtered columns differ at about
1e-14 from floating point alone; more than that means different cutoffs (see
<dataset>_notch.parquet), as when HCPA and HCPD run at their true TR (0.8 s)
instead of the legacy 0.72 s, which also moves their spectra's frequencies.
"""

import sys
from pathlib import Path

import polars as pl

NEW = Path(sys.argv[1] if len(sys.argv) > 1 else "data/derived")
MOTION = Path("data/motion/derivatives")
EVENTS = Path("data/events/derivatives")
HCP = ["sub", "ses", "task", "ped"]
BIDS = ["sub", "ses", "task", "run"]
TOL = 1e-9
SAMPLE_RUNS = 5000
FD = ["framewise_displacement", "framewise_displacement_filtered"]


def show(title: str, d: pl.DataFrame) -> None:
    print(f"\n== {title}")
    with pl.Config(tbl_rows=-1, tbl_cols=-1, tbl_width_chars=200, fmt_str_lengths=60):
        print(d)


def runs_only_in(old: pl.LazyFrame, new: pl.LazyFrame, index: list[str]) -> str:
    a = old.select(index).unique().collect(engine="streaming")
    b = new.select(index).unique().collect(engine="streaming")
    return (
        f"runs: legacy {a.height}, new {b.height}; only legacy "
        f"{a.join(b, on=index, how='anti').height}, only new "
        f"{b.join(a, on=index, how='anti').height}"
    )


def compare(a: pl.Expr, b: pl.Expr, is_float: bool) -> tuple[pl.Expr, pl.Expr]:
    """The absolute difference, and whether it counts as one: NaN (or null)
    in both counts as equal, in one only as a difference."""
    diff = (a - b).abs()
    over = diff > TOL
    if is_float:
        nan = a.is_nan() | b.is_nan()
        over = pl.when(nan).then(a.is_nan() != b.is_nan()).otherwise(over)
        diff = pl.when(nan).then(None).otherwise(diff)
    over = over.fill_null(False) | (a.is_null() != b.is_null())
    return diff, over


def column_diffs(old: pl.LazyFrame, new: pl.LazyFrame, keys: list[str]) -> pl.DataFrame:
    schema, schema_new = old.collect_schema(), new.collect_schema()
    cols = [
        c for c, t in schema.items() if c not in keys and t.is_numeric() and c in schema_new
    ]
    j = old.join(new, on=keys, how="inner", suffix="_new")
    diff = {c: compare(pl.col(c), pl.col(f"{c}_new"), schema[c].is_float()) for c in cols}
    return (
        j.select(
            pl.len().alias("rows"),
            *(d.max().alias(f"{c}|max") for c, (d, _) in diff.items()),
            *(o.sum().alias(f"{c}|over") for c, (_, o) in diff.items()),
        )
        .collect(engine="streaming")
        .unpivot()
        .with_columns(pl.col("variable").str.split("|"))
        .with_columns(
            column=pl.col("variable").list.first(),
            stat=pl.col("variable").list.get(-1),
        )
        .filter(pl.col("column") != "rows")
        .pivot("stat", index="column", values="value")
        .with_columns(pl.col("over").cast(pl.Int64))
        .rename({"max": "max_abs_diff", "over": f"n_over_{TOL:g}"})
    )


def fd_flips(old: pl.LazyFrame, new: pl.LazyFrame, keys: list[str]) -> pl.DataFrame:
    j = old.select(*keys, *FD).join(
        new.select(*keys, *FD), on=keys, how="inner", suffix="_new"
    )
    return j.select(
        *(
            ((pl.col(c) > thr) != (pl.col(f"{c}_new") > thr))
            .sum()
            .alias(f"{c} > {thr}")
            for c in FD
            for thr in (0.2, 0.5, 0.9)
        )
    ).collect()


def motion(dataset: str, index: list[str]) -> None:
    old = pl.scan_parquet(MOTION / f"{dataset}.parquet")
    new = pl.scan_parquet(NEW / f"{dataset}.parquet")
    keys = [*index, "t"]
    print(f"\n#### {dataset}: {runs_only_in(old, new, index)}")
    show(f"{dataset}: motion", column_diffs(old, new, keys))
    show(f"{dataset}: frames whose FD threshold decision differs", fd_flips(old, new, keys))
    notch = NEW / f"{dataset}_notch.parquet"
    if notch.exists():
        show(f"{dataset}: notch band as applied", pl.read_parquet(notch))
    runs = NEW / f"{dataset}_runs.parquet"
    if runs.exists():
        show(f"{dataset}: runs table", pl.read_parquet(runs).group_by("status").len())


def spectrum(dataset: str, legacy: str, index: list[str]) -> None:
    old = pl.scan_parquet(MOTION / f"{legacy}.parquet")
    new = pl.scan_parquet(NEW / f"{dataset}_spectrum.parquet")
    keys = [*index, "param", "freq"]
    print(f"\n#### {dataset} spectrum: {runs_only_in(old, new, index)}")
    grid_old = old.select("freq").unique().collect(engine="streaming")
    grid_new = new.select("freq").unique().collect(engine="streaming")
    shared = grid_old.join(grid_new, on="freq").height
    print(f"frequencies: legacy {grid_old.height}, new {grid_new.height}, shared {shared}")
    if shared < grid_new.height:
        # Frequency 0 is in every grid; little else is when the TR differs.
        print(
            f"{grid_new.height - shared} of the new frequencies are not in the legacy"
            " file (a different TR?); pxx is compared at the shared ones only"
        )
    runs = new.select(index).unique().collect(engine="streaming")
    runs = runs.sample(n=min(SAMPLE_RUNS, runs.height), seed=0)
    show(
        f"{dataset}: spectrum of {runs.height} runs chosen at random",
        column_diffs(
            old.join(runs.lazy(), on=index, how="semi"),
            new.join(runs.lazy(), on=index, how="semi"),
            keys,
        ),
    )


def hcp_events(dataset: str, legacy: str) -> None:
    old = pl.read_parquet(EVENTS / f"{legacy}.parquet")
    new = pl.read_parquet(NEW / f"{dataset}_evs.parquet")
    keys = ["sub", "task", "dir", "trial_type"]
    count = (
        old.group_by("task", "dir")
        .agg(legacy_runs=pl.struct("sub").n_unique(), legacy_rows=pl.len())
        .join(
            new.group_by("task", "dir").agg(
                new_runs=pl.struct("sub").n_unique(), new_rows=pl.len()
            ),
            on=["task", "dir"],
            how="full",
            coalesce=True,
        )
        .sort("task", "dir")
    )
    show(f"{dataset}: EV rows", count)
    a = old.sort([*keys, "onset"]).with_columns(i=pl.int_range(pl.len()).over(keys))
    b = new.sort([*keys, "onset"]).with_columns(i=pl.int_range(pl.len()).over(keys))
    show(
        f"{dataset}: EVs of the same file and line",
        column_diffs(a.lazy(), b.lazy(), [*keys, "i"]),
    )


def main() -> None:
    for dataset, index in [
        ("hcpa", HCP),
        ("hcpd", HCP),
        ("hcpya", HCP),
        ("spacetop", BIDS),
    ]:
        motion(dataset, index)
    for dataset, legacy, index in [
        ("hcpa", "hcpa_spectrum", HCP),
        ("hcpd", "hcpd_spectrum", HCP),
        ("hcpya", "hcpya_spectrum", HCP),
        ("spacetop", "spacetop_spectrum2", BIDS),
        ("abcc", "abcc_spectrum", BIDS),
    ]:
        spectrum(dataset, legacy, index)
    runs = pl.read_parquet(NEW / "abcc_runs.parquet")
    show("abcc: runs table", runs.group_by("status").len())
    for dataset, legacy in [
        ("hcpa", "HCPAgingRec"),
        ("hcpd", "HCPDevelopmentRec"),
        ("hcpya", "human-connectome-project-openaccess"),
    ]:
        hcp_events(dataset, legacy)
    # The legacy events are ABCD's; the new ones are ABCC's.
    abcc = pl.read_parquet(NEW / "abcc_events.parquet")
    show(
        "abcc events by task and trial type",
        abcc.group_by("task", "trial_type").len().sort("task", "trial_type"),
    )


if __name__ == "__main__":
    main()
