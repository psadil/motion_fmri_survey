"""Python steps of the ingest, the targets that read the datasets on JHPCE
(_targets.R, R/ingest_python.R).

R calls these through reticulate. Every function reads its inputs from files
and writes one parquet file, so no data frames cross between R and Python;
from R come only paths, parameters and manifests (named lists, one entry per
run: the run's entities and the file to read).

- motion: read the raw motion files, find the respiration peak, notch filter,
  framewise displacement
- spectrum: multitaper spectra of the motion parameters
- io: manifests, atomic parquet writes, combining batches, run tables
"""

from . import io, motion, spectrum

__all__ = ["io", "motion", "spectrum"]
