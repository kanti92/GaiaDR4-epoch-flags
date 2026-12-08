#! /usr/bin/env python

__author__ = "Carles Cantero Mitjans"
__version__ = "0.1.0"

"""
    gaiaepochs: quality of the Gaia epoch astrometry, flags, gates and retention.

    Modules
    -------
    prepare      per-CCD table preparation, photometry join, fluxes to magnitudes, CCD numbering
    flags        share of each flag per gate, window class or CCD column, stacked bars
    retention    measurements kept per star under a flag whitelist, per magnitude bin, violins
    duplicates   transits recorded twice within a few seconds
    synthetic    toy per-source and per-CCD tables to run everything without any data
"""

from .prepare import ZERO_POINTS, flux_to_magnitude, attach_source_columns, add_magnitudes, select, add_ccd_index
from .flags import flag_counts, flag_fractions, plot_flag_fractions
from .retention import magnitude_bins, retention_per_source, retention_by_magnitude, plot_retention
from .duplicates import duplicate_transits, duplicates_by_magnitude
from .synthetic import make_synthetic_transits

__all__ = ["ZERO_POINTS", "flux_to_magnitude", "attach_source_columns", "add_magnitudes", "select", "add_ccd_index",
           "flag_counts", "flag_fractions", "plot_flag_fractions",
           "magnitude_bins", "retention_per_source", "retention_by_magnitude", "plot_retention",
           "duplicate_transits", "duplicates_by_magnitude", "make_synthetic_transits"]
