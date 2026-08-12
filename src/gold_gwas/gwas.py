"""The portable pyseer LMM invocation used by ``gold-gwas gwas``."""

from __future__ import annotations

from pathlib import Path
from typing import Sequence

from gold_gwas.external import require_executables, run
from gold_gwas.tree import write_tree_matrix


def run_lmm(
    *,
    tree: Path,
    phenotypes: Path,
    kmers: Path,
    output_dir: Path,
    prefix: str,
    threads: int,
    min_af: float,
    extra_pyseer_args: Sequence[str] = (),
    force: bool = False,
    matrix_only: bool = False,
) -> Path:
    """Create an LMM similarity matrix and optionally execute pyseer."""
    if threads < 1:
        raise ValueError("threads must be at least one")
    if not 0 < min_af <= 1:
        raise ValueError("min-af must be greater than zero and at most one")
    for label, path in (("tree", tree), ("phenotypes", phenotypes), ("kmers", kmers)):
        if not path.is_file():
            raise FileNotFoundError(f"{label} file was not found: {path}")

    output_dir.mkdir(parents=True, exist_ok=True)
    similarity = output_dir / f"{prefix}_phylogeny.tsv"
    results = output_dir / f"{prefix}_kmers.txt"
    if results.exists() and not force and not matrix_only:
        raise FileExistsError(
            f"Refusing to overwrite existing results: {results}. Use --force to rerun."
        )

    write_tree_matrix(tree, similarity, matrix="lmm")
    if matrix_only:
        return similarity

    require_executables(["pyseer"])
    command = [
            "pyseer",
            "--lmm",
            "--phenotypes",
            phenotypes,
            "--kmers",
            kmers,
            "--similarity",
            similarity,
            "--min-af",
            str(min_af),
            "--output-patterns",
            output_dir / "kmer_patterns.txt",
            "--cpu",
            str(threads),
            *extra_pyseer_args,
        ]
    with results.open("w", encoding="utf-8") as result_handle:
        run(command, cwd=output_dir, stdout=result_handle)
    return results
