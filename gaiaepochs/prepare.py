#! /usr/bin/env python

__author__ = "Carles Cantero Mitjans"

"""
    Preparation of the per-CCD table, join of the per-source photometry, fluxes to magnitudes with the
    Gaia zero points, row selection by value or range, and numbering of the CCD columns of each transit.
"""

import numpy as np

# Gaia (E)DR3 photometric zero points in the Vega system (Riello et al. 2021)
ZERO_POINTS = {"g": 25.6873668671, "bp": 25.3385422158, "rp": 24.7478955012}


def flux_to_magnitude(flux, flux_err=None, band="g"):
    """Convert a flux (e-/s) and its error into a magnitude and its error for a Gaia band."""
    if band not in ZERO_POINTS:
        raise ValueError(f"band must be one of {sorted(ZERO_POINTS)}")
    flux = np.asarray(flux, float)
    with np.errstate(divide="ignore", invalid="ignore"):
        mag = -2.5 * np.log10(flux) + ZERO_POINTS[band]
        if flux_err is None:
            return mag
        err = (2.5 / np.log(10)) * np.asarray(flux_err, float) / flux
    return mag, err


def attach_source_columns(transits, sources, fields, key="source_id"):
    """Left-join columns of a per-source table onto a per-transit (or per-CCD) table."""
    for name, tab in (("transits", transits), ("sources", sources)):
        if key not in tab.columns:
            raise ValueError(f"'{key}' missing in {name}")
    missing = [f for f in fields if f not in sources.columns]
    if missing:
        raise ValueError(f"fields missing in sources: {missing}")
    return transits.merge(sources[[key] + list(fields)].drop_duplicates(key), on=key, how="left")


def add_magnitudes(df, bands=("g", "bp", "rp"), flux="phot_{band}_median_flux", flux_err="phot_{band}_mad_flux"):
    """Add mag_<band> and mag_<band>_err from the flux columns, plus the bp_rp colour when both exist."""
    out = df.copy()
    for b in bands:
        fcol, ecol = flux.format(band=b), flux_err.format(band=b)
        if fcol not in out.columns:
            raise ValueError(f"'{fcol}' not in table")
        if ecol in out.columns:
            out[f"mag_{b}"], out[f"mag_{b}_err"] = flux_to_magnitude(out[fcol], out[ecol], b)
        else:
            out[f"mag_{b}"] = flux_to_magnitude(out[fcol], band=b)
    if "mag_bp" in out.columns and "mag_rp" in out.columns:
        out["bp_rp"] = out["mag_bp"] - out["mag_rp"]
    return out


def select(df, columns, values):
    """Filter rows by equality or by an inclusive (low, high) range on one or several columns."""
    if isinstance(columns, str):
        columns, values = [columns], [values]
    if len(columns) != len(values):
        raise ValueError("one value (or range) per column")
    mask = np.ones(len(df), bool)
    for col, val in zip(columns, values):
        if col not in df.columns:
            raise ValueError(f"column '{col}' not in table")
        if isinstance(val, (list, tuple)) and len(val) == 2:
            mask &= (df[col] >= val[0]).to_numpy() & (df[col] <= val[1]).to_numpy()
        else:
            mask &= (df[col] == val).to_numpy()
    return df[mask]


def add_ccd_index(df, n_ccd=9, key=("source_id", "transit_id"), name="ccd_column"):
    """Keep the transits with exactly n_ccd rows and number their rows 1..n_ccd in table order.

    The rows of a transit are stored in the order of the astrometric field, so the index is the
    CCD column (AF1 is the first one and behaves differently, it is the one that defines the window).
    """
    key = list(key)
    g = df.groupby(key, sort=False)
    out = df[g[key[0]].transform("size").to_numpy() == n_ccd].copy()
    out[name] = out.groupby(key, sort=False).cumcount().to_numpy() + 1
    return out
