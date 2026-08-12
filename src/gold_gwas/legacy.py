"""Compatibility launchers for the original workflow scripts.

The scripts are deliberately packaged as data instead of being copied into a
user's working directory.  This keeps the historical interfaces available
while the public ``gold-gwas`` command provides stable, portable entry points.
"""

from __future__ import annotations

from contextlib import contextmanager
from importlib.resources import as_file, files
from pathlib import Path
import shutil
import sys
from typing import Iterator, Sequence

from gold_gwas.external import run


LEGACY_WORKFLOWS = {
    "ld-assemblies": "run_ld_calculation.sh",
    "ld-alignment": "run_ld_calculation_from_aln.sh",
    "mask": "run_maskfasta.sh",
    "plot": "run_pyseer_plotting.sh",
}

CORRELATION_COMMANDS = {
    "gene": "gene_pheno_correlation.py",
    "gene-tree": "gene_pheno_tree_weighted.py",
    "kmer": "kmer_pheno_correlation.py",
    "kmer-tree": "kmer_pheno_tree_weighted.py",
}


@contextmanager
def packaged_file(*parts: str) -> Iterator[Path]:
    resource = files("gold_gwas.resources").joinpath(*parts)
    with as_file(resource) as path:
        yield path


def run_legacy(workflow: str, arguments: Sequence[str]) -> None:
    """Execute a bundled Bash workflow, preserving its historical arguments."""
    if workflow not in LEGACY_WORKFLOWS:
        raise ValueError(f"Unknown legacy workflow: {workflow}")
    shell = shutil.which("bash")
    if shell is None:
        raise RuntimeError(
            "A POSIX Bash shell is required for this compatibility workflow. "
            "Use Linux, macOS, WSL, or a container."
        )
    with packaged_file("legacy", LEGACY_WORKFLOWS[workflow]) as script:
        run([shell, script, *arguments])


def run_correlation(mode: str, arguments: Sequence[str]) -> None:
    """Execute one of the four maintained association-analysis commands."""
    if mode not in CORRELATION_COMMANDS:
        raise ValueError(f"Unknown association mode: {mode}")
    with packaged_file("correlation", CORRELATION_COMMANDS[mode]) as script:
        run([sys.executable, script, *arguments])
