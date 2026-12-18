"""Multitaper spectra of the motion parameters.

Rebuilt from data/motion/gather_spectrum.py and gather_abcc_spectrum.py: the
same nitime call with the same parameters, on each of the six motion
parameters of each run of at least 100 volumes.
"""

import nitime.algorithms as tsa
import polars as pl
from scipy import signal

from .io import as_list, write_parquet
from .motion import PARAMS

MIN_VOLUMES = 100


def _psd(x, tr: float):
    return tsa.multi_taper_psd(
        signal.detrend(x),
        Fs=1 / tr,
        adaptive=True,
        jackknife=False,
        NW=8,
        NFFT=512,
    )


def spectrum_runs(raw: str, out: str, index, tr: float, fill_null: str) -> None:
    """The spectrum (freq, pxx) of each motion parameter (param) of each run.

    fill_null "before" replaces nulls with 0 first, as gather_spectrum.py did
    for HCPD and HCPYA; "after" does so on the spectra, as it did for SpaceTop.
    A series that nitime cannot handle is skipped, with a message, as before.
    """
    index = as_list(index)
    d = pl.read_parquet(raw)
    if fill_null == "before":
        d = d.fill_null(0)
    parts = []
    for _, group in d.group_by(index, maintain_order=True):
        if group.height < MIN_VOLUMES:
            continue
        run = group.sort("t")
        keys = run.select(index).head(1)
        for param in PARAMS:
            try:
                freq, pxx, _ = _psd(run[param].to_numpy(), tr)
            except Exception as e:
                print(f"{keys.row(0)} {param}: {e}")
                continue
            parts.append(
                keys.with_columns(param=pl.lit(param)).join(
                    pl.DataFrame({"freq": freq, "pxx": pxx}), how="cross"
                )
            )
    schema = {
        **{c: d.schema[c] for c in index},
        "param": pl.String,
        "freq": pl.Float64,
        "pxx": pl.Float64,
    }
    result = pl.concat(parts) if parts else pl.DataFrame(schema=schema)
    write_parquet(result.fill_null(0) if fill_null == "after" else result, out)
