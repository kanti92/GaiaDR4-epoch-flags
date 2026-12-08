# GaiaDR4-epoch-flags

[![Python](https://img.shields.io/badge/python-3.10%20%7C%203.12-blue.svg)](https://www.python.org/)
[![pandas](https://img.shields.io/badge/pandas-2-150458.svg)](https://pandas.pydata.org/)
[![tests](https://github.com/kanti92/GaiaDR4-epoch-flags/actions/workflows/tests.yml/badge.svg)](https://github.com/kanti92/GaiaDR4-epoch-flags/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)](LICENSE)

Quality analysis of the epoch astrometry of the [Gaia](https://www.cosmos.esa.int/web/gaia) space mission, the individual measurements that feed every orbital fit of Data Release 4. The package answers three questions about a delivery of epoch data. Which processing flags appear, and with which gates, window classes and CCD columns. How many measurements of each star a given flag whitelist keeps, as a function of brightness. How many transits are recorded twice. It was developed during my work in the Gaia Data Processing and Analysis Consortium (DPAC) on the exoplanet and substellar-companion pipeline, before the orbit vetting of [GaiaDR4-orbit-vetting](https://github.com/kanti92/GaiaDR4-orbit-vetting). This repository contains the code and the method. The data, the flag lists adopted by the pipeline and the results belong to the consortium and are not included.

## The problem

### The data

Gaia scans the sky continuously. Every time a star crosses the focal plane (a *transit*) it is measured by nine CCDs in a row, the astrometric field, so the raw material of the mission is a table with one row per star, transit and CCD, hundreds of millions of rows for a few hundred thousand stars of interest. Each row carries the measured position along the scan, its error, and three pieces of context.

- A **processing flag**, a bitmap that records what happened to that CCD measurement in the pipeline (nominal, saturated, truncated window, cosmic ray, and so on).
- The **gate**, the electronic shutter that shortens the exposure for bright stars so that they do not saturate. Faint stars are not gated.
- The **window class**, the size and shape of the small window read out around the star, which depends on its brightness.

### The task

The orbit pipeline accepts a measurement only if its flag is in a whitelist. The whitelist decides how many measurements of each star survive, and the measurements of the bright stars are the ones with gates, with special windows and with the most flags. A whitelist that is too narrow keeps almost everything for a faint star and throws away a large part of a bright one, and the bright stars are precisely the ones the radial-velocity surveys know best, the ones that later serve as confirmed orbits. Choosing the whitelist is therefore a trade-off, measurements of lesser quality against coverage of the brightest stars, and the choice has to be argued with numbers rather than with the meaning of the flag bits.

Three analyses give those numbers.

1. **Flag composition.** For each gate, window class and CCD column, the share of the measurements that carry each flag, in windows of magnitude. This is where a flag that appears only on gated stars, or only on the first CCD column, is found.
2. **Retention curves.** For each star, the fraction of its measurements that a whitelist keeps, binned in the magnitude of the star and compared between the baseline whitelist and candidate extensions. The violin per magnitude bin shows directly what each choice costs or gains for the bright end.
3. **Duplicated transits.** Two transits of the same star closer than a minute are the same observation recorded twice. They would count twice in the fit, and their frequency per magnitude bin is a check on the delivery itself.

## What the package does

Four small modules in `gaiaepochs/`, all operating on a plain pandas table with the column names given as arguments, so nothing depends on an internal format.

**`prepare.py`.** Joins the per-source photometry onto the per-CCD table, converts fluxes to magnitudes with the Gaia zero points, selects rows by value or range, and numbers the nine rows of each transit so that the CCD column becomes an explicit variable (the first column defines the window and behaves differently from the other eight).

**`flags.py`.** `flag_fractions` tabulates the share of each flag per group (gate, window class, CCD column, or any column), sorted so that the flags that dominate some group come first, and `plot_flag_fractions` draws it as stacked bars. Applied in windows of magnitude it gives the flag composition as a function of brightness.

**`retention.py`.** `retention_per_source` computes, for every star, the fraction of its measurements accepted by a whitelist. `retention_by_magnitude` repeats it for several whitelists in overlapping magnitude bins and returns both the per-source table and a summary (mean, dispersion, number of stars per bin). `plot_retention` draws the violins per bin, one colour per whitelist.

**`duplicates.py`.** `duplicate_transits` finds the transits of a star closer in time than a threshold and returns the per-source counts and the duplicated rows, and `duplicates_by_magnitude` gives the share of affected stars per magnitude bin.

A synthetic generator (`synthetic.py`) builds a per-source and a per-CCD table with invented flag values and an invented dependence on brightness, so that the notebook and the tests run without any Gaia product.

## Installation

```bash
git clone https://github.com/kanti92/GaiaDR4-epoch-flags.git
cd GaiaDR4-epoch-flags
pip install -e .          # numpy, pandas, matplotlib, pyarrow
pip install -e .[dev]     # + pytest, ruff
```

Python 3.10 or later.

## Usage

```python
import gaiaepochs as ge

s = ge.make_synthetic_transits(n_sources=400, seed=0)          # or your own per-source and per-CCD tables
phot = [c for c in s["sources"].columns if c.startswith("phot_")]
df = ge.attach_source_columns(s["transits"], s["sources"], phot)
df = ge.add_magnitudes(df)                                      # mag_g, mag_bp, mag_rp, bp_rp
df = ge.add_ccd_index(df, n_ccd=9)                              # ccd_column 1..9

ge.flag_fractions(df, by="gate", top=5)                                             # which flags come with which gate
ge.flag_fractions(ge.select(df, "mag_g", (3, 8)), by="ccd_column")                 # bright stars, per CCD column

whitelists = {"baseline": [0], "extended": [0, 4096, 1024]}
long, summary = ge.retention_by_magnitude(df, whitelists, mag_col="mag_g", flag_col="ccd_flags")
ge.plot_retention(long)                                                             # measurements kept per star vs magnitude

per_source, dups = ge.duplicate_transits(df, threshold_s=100)
```

The column names (`source_id`, `transit_id`, `time_day_since_ref_epoch`, `ccd_flags`, `gate`, `window_class`) are the defaults and can all be changed through the arguments.

## Notebook

[`notebooks/01_flags_gates_retention.ipynb`](notebooks/01_flags_gates_retention.ipynb) runs the three analyses end to end on the synthetic table, flag composition per gate, window class and CCD column in windows of magnitude, retention curves of a baseline and an extended whitelist, and duplicated transits per magnitude bin. It is stored without outputs and runs in under a minute on a laptop.

## Repository layout

| File | Role |
|---|---|
| `gaiaepochs/prepare.py` | photometry join, fluxes to magnitudes, row selection, CCD numbering |
| `gaiaepochs/flags.py` | share of each flag per gate / window class / CCD column, stacked bars |
| `gaiaepochs/retention.py` | measurements kept per star under a whitelist, per magnitude bin, violins |
| `gaiaepochs/duplicates.py` | transits recorded twice within a few seconds |
| `gaiaepochs/synthetic.py` | synthetic per-source and per-CCD tables |
| `notebooks/` | the notebook above |
| `tests/` | pytest suite on the synthetic table, run by the GitHub Actions workflow |

## Development

```bash
pip install -e .[dev]
ruff check .      # linter (syntax errors, undefined names, unused imports)
pytest -q         # test suite, a few seconds
```

The tests check the magnitude round trip against the zero points, that every transit gets CCD columns 1 to 9 and a truncated one is dropped, that the flag fractions sum to one per group and are sorted, that a whitelist that is a superset of another never keeps fewer measurements, and that the duplicated transits injected in the synthetic table are all recovered. The same two commands run in GitHub Actions ([`.github/workflows/tests.yml`](.github/workflows/tests.yml)) on Python 3.10 and 3.12 for every push to `main` and every pull request.

## Author

Carles Cantero Mitjans, Department of Astronomy, University of Geneva. [LinkedIn](https://www.linkedin.com/in/carlescantero) · [ORCID](https://orcid.org/0000-0003-2073-782X)

## License

MIT, see [LICENSE](LICENSE).
