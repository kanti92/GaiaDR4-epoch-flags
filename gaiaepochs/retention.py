#! /usr/bin/env python

__author__ = "Carles Cantero Mitjans"

"""
    Retention of the measurements under a flag whitelist. For every star, the fraction of its CCD
    measurements whose flag is accepted, binned in the magnitude of the star and compared between a
    baseline whitelist and candidate extensions. This curve is the argument for or against accepting a
    flag, it shows directly how many measurements of the bright stars each choice keeps.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


def magnitude_bins(lo=2, hi=22, width=2, step=1):
    """Overlapping magnitude bins [m, m + width) every `step`, as (low, high) tuples."""
    return [(m, m + width) for m in np.arange(lo, hi - width + step, step)]


def retention_per_source(df, accepted_flags, flag_col="ccd_flags", key="source_id"):
    """Fraction of the rows of each source whose flag is in `accepted_flags`.

    Returns a DataFrame indexed by source with n_obs, n_accepted and rate (per cent).
    """
    ok = df[flag_col].isin(list(accepted_flags))
    out = pd.DataFrame({"n_obs": df.groupby(key).size(), "n_accepted": ok.groupby(df[key]).sum()})
    out["rate"] = 100 * out["n_accepted"] / out["n_obs"]
    return out


def retention_by_magnitude(df, whitelists, mag_col="mag_g", bins=None, flag_col="ccd_flags", key="source_id"):
    """Per-source retention of several whitelists, in bins of the magnitude of the source.

    Parameters
    ----------
    whitelists : dict
        Name -> iterable of accepted flag values. The first entry is the baseline.
    bins : list of (low, high)
        Magnitude bins, `magnitude_bins()` by default. A source enters a bin when its magnitude is
        in [low, high).

    Returns
    -------
    long : DataFrame with columns whitelist, bin, source_id, n_obs, n_accepted, rate (one row per
           whitelist, bin and source)
    summary : DataFrame with the mean and standard deviation of the rate, the mean number of
              accepted rows and the number of sources per whitelist and bin
    """
    bins = bins or magnitude_bins()
    mag = df.groupby(key)[mag_col].first()
    parts = []
    for name, flags in whitelists.items():
        ret = retention_per_source(df, flags, flag_col, key)
        ret[mag_col] = mag.reindex(ret.index)
        for lo, hi in bins:
            sel = ret[(ret[mag_col] >= lo) & (ret[mag_col] < hi)].copy()
            sel["whitelist"], sel["bin"] = name, f"{lo:g}-{hi:g}"
            parts.append(sel.reset_index())
    long = pd.concat(parts, ignore_index=True)
    summary = (long.groupby(["whitelist", "bin"], sort=False)
               .agg(mean_rate=("rate", "mean"), std_rate=("rate", "std"),
                    mean_accepted=("n_accepted", "mean"), n_sources=("source_id", "size"))
               .reset_index())
    return long, summary


def plot_retention(long, ax=None, colors=None, width=0.8, title=None):
    """Violins of the per-source retention rate per magnitude bin, one colour per whitelist."""
    ax = ax or plt.gca()
    names = list(dict.fromkeys(long["whitelist"]))
    bins = list(dict.fromkeys(long["bin"]))
    colors = colors or [f"C{i}" for i in range(len(names))]
    for k, name in enumerate(names):
        data, pos = [], []
        for j, b in enumerate(bins):
            r = long.loc[(long["whitelist"] == name) & (long["bin"] == b), "rate"].to_numpy()
            if len(r) > 1:
                data.append(r)
                pos.append(j)
        if not data:
            continue
        v = ax.violinplot(data, positions=pos, showmeans=True, showextrema=False, widths=width)
        for body in v["bodies"]:
            body.set_facecolor(colors[k])
            body.set_edgecolor(colors[k])
            body.set_alpha(0.5)
        v["cmeans"].set_color(colors[k])
        ax.plot([], [], color=colors[k], lw=6, alpha=0.5, label=name)
    ax.set_xticks(range(len(bins)))
    ax.set_xticklabels(bins, rotation=45)
    ax.set_xlabel("G magnitude bin")
    ax.set_ylabel("measurements kept per source [%]")
    ax.set_ylim(-2, 102)
    ax.legend(loc="lower left")
    if title:
        ax.set_title(title)
    return ax
