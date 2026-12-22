"""Exception hierarchy. Every class carries the exit code used by the CLI."""

from __future__ import annotations


class PhyloCompareError(Exception):
    """Base class for all anticipated failures."""

    exit_code = 1


class ConfigError(PhyloCompareError):
    """Invalid configuration file or option value."""

    exit_code = 2


class TreeParseError(PhyloCompareError):
    """The input could not be read as a tree in the detected format."""

    exit_code = 3


class TreeValidationError(PhyloCompareError):
    """The input is syntactically readable but not a usable phylogenetic tree."""

    exit_code = 4


class TaxonMismatchError(PhyloCompareError):
    """Taxon sets are not compatible with the requested comparison."""

    exit_code = 5


class RootingError(PhyloCompareError):
    """The requested rooted analysis is not justified by the input."""

    exit_code = 6


class MetricUnavailableError(PhyloCompareError):
    """The requested metric is undefined for these trees."""

    exit_code = 7
