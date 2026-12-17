# Motion

This repo is for curating motions files on JHPCE into something easier to work with.

## Scripts

This is the main one for bringing everything together. It'll create

```shell
gather
```

## Status

The jhpce targets project (jhpce/README.md) now gathers the HCP, SpaceTop
and ABCC motion and spectra. The scripts here remain as the record of how
the UKB files in derivatives/ (ukb.parquet, ukb_spectrum.parquet) were made:
`gather`, `ukb`, ukb.py, gather.py and gather_spectrum.py. Those only for
the other datasets were removed once the jhpce project's outputs matched
theirs: abcd.py, which `gather` runs for the ABCD motion that ABCC's
replaced, on 2026-12-16; hcp.py, which `gather` also runs, gather-wide.py and
gather_abcc_spectrum.py on 2026-12-17 (`git log -- data/motion`).
