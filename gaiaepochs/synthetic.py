#! /usr/bin/env python

__author__ = "Carles Cantero Mitjans"

"""
    A synthetic per-source table and the per-CCD table of its transits, with the column layout the
    rest of the package expects, so that the notebook and the tests run without any Gaia product.
    The flag values and their dependence on brightness are invented.
"""

import numpy as np
import pandas as pd


def make_synthetic_transits(n_sources=400, mean_transits=40, n_ccd=9, frac_duplicated=0.05, seed=0):
    """Build a toy per-source table and the per-CCD table of its transits.

    The flag values and their dependence on brightness are invented. There is a nominal flag (0),
    two flags that appear mostly on bright, gated stars (1024 on the first CCD column, 4096 on
    all of them), and two rare ones (16, 32). A few sources have transits duplicated within a
    minute, as a book-keeping artefact would produce.

    Returns
    -------
    dict with keys 'sources' (one row per source, with fluxes), 'transits' (one row per source,
    transit and CCD) and 'n_duplicates' (number of duplicated transits injected).
    """
    rng = np.random.default_rng(seed)
    zp = {"g": 25.6873668671, "bp": 25.3385422158, "rp": 24.7478955012}
    mag_g = np.r_[rng.uniform(3, 12, n_sources // 3), rng.uniform(12, 20, n_sources - n_sources // 3)]
    colour = rng.normal(1.0, 0.4, n_sources)
    mags = {"g": mag_g, "bp": mag_g + 0.3 * colour, "rp": mag_g - 0.7 * colour}
    sources = {"source_id": np.arange(10**17, 10**17 + n_sources, dtype="int64")}
    for b, m in mags.items():
        flux = 10 ** (-0.4 * (m - zp[b]))
        sources[f"phot_{b}_median_flux"] = flux
        sources[f"phot_{b}_mean_flux"] = flux * rng.normal(1, 0.005, n_sources)
        sources[f"phot_{b}_mad_flux"] = flux * 10 ** rng.uniform(-2.5, -1.5, n_sources)
        sources[f"phot_{b}_mean_flux_error"] = flux * 10 ** rng.uniform(-3, -2, n_sources)
    sources = pd.DataFrame(sources)

    gate = np.where(mag_g < 12, np.clip(np.round(4 + (mag_g - 3) * 0.8 + rng.normal(0, 0.7, n_sources)), 1, 11), 0)
    window_class = np.digitize(mag_g, [11, 13, 16])
    rows, tid = [], 10**9
    for k in range(n_sources):
        n_tr = rng.poisson(mean_transits) + 5
        times = np.sort(rng.uniform(0, 1000, n_tr))
        bright = mag_g[k] < 12
        for t in times:
            flags = np.zeros(n_ccd, int)
            flags[rng.random(n_ccd) < (0.25 if bright else 0.02)] = 4096
            if bright and rng.random() < 0.4:
                flags[0] = 1024
            rare = rng.random(n_ccd)
            flags[rare < 0.01] = 16
            flags[(rare >= 0.01) & (rare < 0.015)] = 32
            rows.append((k, tid, t, int(gate[k]), int(window_class[k]), int(rng.integers(2)),
                         int(rng.integers(1, 8)), flags))
            tid += 1
    # duplicated transits, a copy of an existing transit a few seconds later
    dup_sources = rng.choice(n_sources, int(frac_duplicated * n_sources), replace=False)
    n_dup = 0
    for k in dup_sources:
        own = [r for r in rows if r[0] == k]
        for r in rng.choice(len(own), rng.integers(1, 4), replace=False):
            src = own[r]
            rows.append((k, tid, src[2] + rng.uniform(5, 80) / 86400, src[3], src[4], src[5], src[6], src[7]))
            tid += 1
            n_dup += 1
    transits = pd.DataFrame({
        "source_id": np.repeat([sources["source_id"].iloc[r[0]] for r in rows], n_ccd),
        "transit_id": np.repeat([r[1] for r in rows], n_ccd),
        "time_day_since_ref_epoch": np.repeat([r[2] for r in rows], n_ccd),
        "gate": np.repeat([r[3] for r in rows], n_ccd),
        "window_class": np.repeat([r[4] for r in rows], n_ccd),
        "fov_id": np.repeat([r[5] for r in rows], n_ccd),
        "ccd_row": np.repeat([r[6] for r in rows], n_ccd),
        "ccd_flags": np.concatenate([r[7] for r in rows]),
    })
    return {"sources": sources, "transits": transits, "n_duplicates": n_dup}
