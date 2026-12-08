#! /usr/bin/env python

__author__ = "Carles Cantero Mitjans"

"""
    Which processing flags appear, and with which gates, window classes and CCD columns. The share of
    each flag per group, as a table and as stacked bars, is the first look at a new delivery of epoch
    astrometry and the way to find the flags that only penalise the bright stars.
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


def flag_fractions(df, by="gate", flag_col="ccd_flags", top=None):
    """Fraction of the rows of each group (gate, window class, CCD column...) that carry each flag.

    Returns a DataFrame with one row per flag value and one column per group, each column summing
    to one, sorted so that the flags with the largest share in some group come first. With `top`
    only the first `top` flags are kept.
    """
    tab = pd.crosstab(df[flag_col], df[by], normalize="columns")
    tab = tab.loc[tab.max(axis=1).sort_values(ascending=False).index]
    return tab.iloc[:top] if top else tab


def plot_flag_fractions(frac, ax=None, title=None, xlabel=None, annotate=True, min_label=0.02):
    """Stacked bars of `flag_fractions`, one bar per group, one colour per flag."""
    ax = ax or plt.gca()
    x = np.arange(frac.shape[1])
    bottom = np.zeros(frac.shape[1])
    for flag, row in frac.iterrows():
        ax.bar(x, row.to_numpy(), bottom=bottom, label=str(flag))
        if annotate:
            for xi, v, b in zip(x, row.to_numpy(), bottom):
                if v > min_label:
                    ax.text(xi, b + v / 2, f"{v:.2f}", ha="center", va="center", fontsize=7)
        bottom += row.to_numpy()
    ax.set_xticks(x)
    ax.set_xticklabels([str(c) for c in frac.columns])
    ax.set_ylim(0, 1.05)
    ax.set_xlabel(xlabel or frac.columns.name)
    ax.set_ylabel("fraction of CCD measurements")
    ax.legend(title=frac.index.name, fontsize=8, loc="upper right")
    if title:
        ax.set_title(title)
    return ax


def flag_counts(df, flag_col="ccd_flags"):
    """Number of rows per flag value, most common first."""
    return df[flag_col].value_counts()
