"""Paired Analysis of Retention and Exchange for pulse shape discrimination."""

from .api import compare, compare_csv, gamma_csv, gamma_counts, demo
from .core import exchange_weights
from .report import Report

__version__ = "0.2.0"
__all__ = ["compare", "compare_csv", "gamma_csv", "gamma_counts", "demo",
           "exchange_weights", "Report"]
