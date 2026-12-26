"""ogham_audit: Reproducible coding-theory and epigraphic wear auditor for Ogham inscriptions."""

from ._version import __version__
from .analyzer import render_markdown, run_full_audit
from .arris3d import measure_arris_roughness, measure_arris_roughness_lowdof
from .codec import AICME_LETTERS, FORFEDA_DIGRAPHS, parse_reading, strict_legible_runs
from .corpus import CorpusBundle, load_corpus
from .stats import (
    exact_aicme_permutation_test,
    exact_sign_test_two_sided,
    fisher_exact_two_sided,
    paired_sign_flip_permutation_p,
    stone_cluster_bootstrap_or_ci,
)

__all__ = [
    "__version__",
    "AICME_LETTERS",
    "FORFEDA_DIGRAPHS",
    "CorpusBundle",
    "exact_aicme_permutation_test",
    "exact_sign_test_two_sided",
    "fisher_exact_two_sided",
    "load_corpus",
    "measure_arris_roughness",
    "measure_arris_roughness_lowdof",
    "paired_sign_flip_permutation_p",
    "parse_reading",
    "render_markdown",
    "run_full_audit",
    "stone_cluster_bootstrap_or_ci",
    "strict_legible_runs",
]
