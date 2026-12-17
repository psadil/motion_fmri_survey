# Motion

This repo is for curating motions files on JHPCE into something easier to work with.

## Scripts

This is the main one for bringing everything together. It'll create

```shell
gather
```

## Status

The jhpce targets project (jhpce/README.md) now gathers the HCP, SpaceTop
and ABCC motion and spectra. These scripts remain as the record of how the
UKB files in derivatives/ (ukb.parquet, ukb_spectrum.parquet) were made.
abcd.py, which `gather` runs for the ABCD motion that ABCC's replaced, was
removed on 2026-12-16 (`git log -- data/motion/abcd.py`).
