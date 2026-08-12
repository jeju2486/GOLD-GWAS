"""Public command-line interface for GOLD-GWAS."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

from gold_gwas import __version__
from gold_gwas.external import WORKFLOW_TOOLS, find_executable, missing_executables
from gold_gwas.gwas import run_lmm
from gold_gwas.kmers import unique_kmers_from_fastas
from gold_gwas.legacy import CORRELATION_COMMANDS, run_correlation, run_legacy
from gold_gwas.outliers import split_high_pvalue_outliers
from gold_gwas.tree import write_tree_matrix


def _path(value: str) -> Path:
    return Path(value).expanduser().resolve()


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="gold-gwas",
        description="Genome-wide omission of target-region-linked unitigs for bacterial GWAS.",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    commands = parser.add_subparsers(dest="command", required=True)

    check = commands.add_parser("check", help="report required external programs")
    check.add_argument("--workflow", choices=["all", *WORKFLOW_TOOLS], default="all")
    check.add_argument("--strict", action="store_true", help="exit non-zero when a program is missing")

    ld = commands.add_parser("ld", help="calculate linkage disequilibrium")
    ld_sub = ld.add_subparsers(dest="ld_source", required=True)
    for name, help_text in (
        ("assemblies", "call core SNPs from genome assemblies using Snippy"),
        ("alignment", "calculate LD from a core_alignment.fasta file"),
    ):
        item = ld_sub.add_parser(name, help=help_text)
        item.add_argument("--input", "-i", required=True, type=_path)
        item.add_argument("--output", "-o", required=True, type=_path)
        item.add_argument("--threads", "-t", "-p", required=True, type=int)

    mask = commands.add_parser("mask", help="exclude target/LD-linked unitigs")
    mask.add_argument("--input", "-i", required=True, type=_path, help="assembly FASTA directory")
    mask.add_argument("--output", "-o", required=True, type=_path)
    mask.add_argument("--ld-distance", "-d", required=True, type=int, help="flanking LD distance in bp")
    mask.add_argument("--threads", "-t", required=True, type=int)
    target = mask.add_mutually_exclusive_group(required=True)
    target.add_argument("--summary", "-s", type=_path, help="precomputed target-region TSV")
    target.add_argument("--gene-fasta", "-g", type=_path, help="target genes for ABRicate")
    mask.add_argument("--debug", "-x", action="store_true")

    gwas = commands.add_parser("gwas", help="run pyseer LMM on retained unitigs")
    gwas.add_argument("--tree", "-t", required=True, type=_path)
    gwas.add_argument("--phenotypes", "--phenotype", "-p", required=True, type=_path)
    gwas.add_argument("--kmers", "-k", required=True, type=_path, help="retained .pyseer or .pyseer.gz file")
    gwas.add_argument("--output", "-o", required=True, type=_path)
    gwas.add_argument("--prefix", "-P", default="gold")
    gwas.add_argument("--threads", "-T", type=int, default=1)
    gwas.add_argument("--min-af", type=float, default=0.05)
    gwas.add_argument("--matrix-only", action="store_true")
    gwas.add_argument("--force", action="store_true")
    gwas.add_argument("--pyseer-arg", action="append", default=[], help="additional single pyseer argument")

    matrix = commands.add_parser("tree-matrix", help="write a tree-derived matrix")
    matrix.add_argument("--tree", required=True, type=_path)
    matrix.add_argument("--output", required=True, type=_path)
    matrix.add_argument("--type", choices=("lmm", "distance", "topology"), default="lmm")
    matrix.add_argument("--midpoint-root", action="store_true")

    kmer = commands.add_parser("unique-kmers", help="write unique k-mers from a list of FASTAs")
    kmer.add_argument("--input-list", "-i", required=True, type=_path)
    kmer.add_argument("--output", "-o", required=True, type=_path)
    kmer.add_argument("--kmer-size", "-k", type=int, default=31)

    outliers = commands.add_parser("filter-outliers", help="split fourth-column p-value outliers")
    outliers.add_argument("--input", "-i", required=True, type=_path)
    outliers.add_argument("--output-dir", "-o", required=True, type=_path)

    association = commands.add_parser("association", help="run maintained gene/k-mer association analyses")
    association.add_argument("mode", choices=sorted(CORRELATION_COMMANDS))
    association.add_argument("arguments", nargs=argparse.REMAINDER, help="arguments accepted by the selected analysis")

    legacy = commands.add_parser("legacy", help="execute an original Bash workflow unchanged")
    legacy.add_argument("workflow", choices=["ld-assemblies", "ld-alignment", "mask", "plot"])
    legacy.add_argument("arguments", nargs=argparse.REMAINDER)
    return parser


def _check(workflow: str, strict: bool) -> int:
    selected = WORKFLOW_TOOLS if workflow == "all" else {workflow: WORKFLOW_TOOLS[workflow]}
    missing_any = False
    for workflow_name, tools in selected.items():
        print(f"[{workflow_name}]")
        for tool in tools:
            location = find_executable(tool.name)
            state = location if location else "MISSING"
            print(f"  {tool.name:22} {state}  # {tool.purpose}")
            missing_any = missing_any or location is None
    return 1 if strict and missing_any else 0


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    try:
        if args.command == "check":
            return _check(args.workflow, args.strict)
        if args.command == "ld":
            workflow = "ld-assemblies" if args.ld_source == "assemblies" else "ld-alignment"
            if args.threads < 1:
                raise ValueError("threads must be at least one")
            required = [tool.name for tool in WORKFLOW_TOOLS[workflow]]
            if missing := missing_executables(required):
                raise RuntimeError(f"{workflow} cannot start; missing: {', '.join(missing)}")
            run_legacy(workflow, ["-i", str(args.input), "-o", str(args.output), "-p", str(args.threads)])
            return 0
        if args.command == "mask":
            if args.threads < 1 or args.ld_distance < 0:
                raise ValueError("threads must be positive and LD distance cannot be negative")
            command = ["-i", str(args.input), "-d", str(args.ld_distance), "-o", str(args.output), "-t", str(args.threads)]
            command.extend(["-s", str(args.summary)] if args.summary else ["-g", str(args.gene_fasta)])
            if args.debug:
                command.append("-x")
            run_legacy("mask", command)
            return 0
        if args.command == "gwas":
            result = run_lmm(
                tree=args.tree, phenotypes=args.phenotypes, kmers=args.kmers,
                output_dir=args.output, prefix=args.prefix, threads=args.threads,
                min_af=args.min_af, extra_pyseer_args=args.pyseer_arg,
                force=args.force, matrix_only=args.matrix_only,
            )
            print(result)
            return 0
        if args.command == "tree-matrix":
            write_tree_matrix(args.tree, args.output, matrix=args.type, midpoint_root=args.midpoint_root)
            print(args.output)
            return 0
        if args.command == "unique-kmers":
            count = unique_kmers_from_fastas(args.input_list, args.output, kmer_size=args.kmer_size)
            print(f"Wrote {count} unique {args.kmer_size}-mers to {args.output}")
            return 0
        if args.command == "filter-outliers":
            normal, high = split_high_pvalue_outliers(args.input, args.output_dir)
            print(f"normal/low: {normal}")
            print(f"high outliers: {high}")
            return 0
        if args.command == "association":
            run_correlation(args.mode, args.arguments)
            return 0
        if args.command == "legacy":
            run_legacy(args.workflow, args.arguments)
            return 0
    except (FileNotFoundError, RuntimeError, ValueError, OSError) as exc:
        print(f"gold-gwas: error: {exc}", file=sys.stderr)
        return 2
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
