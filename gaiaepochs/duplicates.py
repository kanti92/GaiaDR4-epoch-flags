#! /usr/bin/env python

__author__ = "Carles Cantero Mitjans"

"""
    Transits of the same star recorded twice within a few seconds. They are a book-keeping artefact,
    not a second observation, and would count twice in a fit.
"""

import numpy as np
import pandas as pd

from .retention import magnitude_bins


def duplicate_transits(df, time_col="time_day_since_ref_epoch", key="source_id", transit_col="transit_id",
                       threshold_s=100):
    """Transits of the same source closer in time than `threshold_s` seconds.

    Works on any table with one or more rows per transit (the rows are first reduced to one per
    source and transit). Returns a per-source DataFrame (n_transits, n_duplicates, fraction in per
    cent) and the table of the duplicated transits with the time gap to the previous one.
    """
    t = df.drop_duplicates([key, transit_col])[[key, transit_col, time_col]]
    t = t.sort_values([key, time_col]).copy()
    t["delta_t_s"] = t.groupby(key)[time_col].diff() * 86400
    t["is_duplicate"] = t["delta_t_s"].between(0, threshold_s)
    per_source = t.groupby(key).agg(n_transits=(transit_col, "size"), n_duplicates=("is_duplicate", "sum"))
    per_source["fraction"] = 100 * per_source["n_duplicates"] / per_source["n_transits"]
    return per_source, t[t["is_duplicate"]].drop(columns="is_duplicate")


def duplicates_by_magnitude(df, mag_col="mag_g", bins=None, key="source_id", **kw):
    """Per magnitude bin, the per-source duplicate fractions and the share of sources with any duplicate."""
    bins = bins or magnitude_bins()
    per_source, _ = duplicate_transits(df, key=key, **kw)
    per_source[mag_col] = df.groupby(key)[mag_col].first().reindex(per_source.index)
    rows, fractions = [], {}
    for lo, hi in bins:
        sel = per_source[(per_source[mag_col] >= lo) & (per_source[mag_col] < hi)]
        label = f"{lo:g}-{hi:g}"
        fractions[label] = sel["fraction"].to_numpy()
        rows.append({"bin": label, "n_sources": len(sel),
                     "sources_with_duplicates": 100 * (sel["n_duplicates"] > 0).mean() if len(sel) else np.nan,
                     "mean_fraction": sel["fraction"].mean() if len(sel) else np.nan})
    return pd.DataFrame(rows), fractions
