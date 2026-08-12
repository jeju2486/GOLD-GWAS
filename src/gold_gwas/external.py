"""External executable requirements and safe command execution."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import shutil
import subprocess
from typing import Iterable, Sequence


@dataclass(frozen=True)
class Executable:
    name: str
    purpose: str


WORKFLOW_TOOLS: dict[str, tuple[Executable, ...]] = {
    "ld-assemblies": (
        Executable("snippy-multi", "build per-assembly variant calls"),
        Executable("snippy-core", "create a core-genome VCF"),
        Executable("plink", "calculate linkage disequilibrium"),
    ),
    "ld-alignment": (
        Executable("snp-sites", "convert a core alignment to VCF"),
        Executable("plink", "calculate linkage disequilibrium"),
    ),
    "mask": (
        Executable("bedtools", "expand and extract target regions"),
        Executable("unitig-caller", "call unitigs"),
        Executable("bwa", "map unitigs to excluded regions"),
    ),
    "gwas": (Executable("pyseer", "run the linear mixed-model GWAS"),),
    "plot": (
        Executable("phandango_mapper", "map significant unitigs"),
        Executable("annotate_hits_pyseer", "annotate significant unitigs"),
    ),
}


def find_executable(name: str) -> str | None:
    """Return a PATH-resolved executable, or ``None`` if it is unavailable."""
    return shutil.which(name)


def missing_executables(names: Iterable[str]) -> list[str]:
    return [name for name in names if find_executable(name) is None]


def require_executables(names: Iterable[str]) -> None:
    missing = missing_executables(names)
    if missing:
        joined = ", ".join(missing)
        raise RuntimeError(
            f"Required executable(s) not found on PATH: {joined}. "
            "Install the GOLD-GWAS Conda environment or make them available on PATH."
        )


def run(
    command: Sequence[str | Path],
    *,
    cwd: Path | None = None,
    stdout: object | None = None,
) -> None:
    """Run a command with argument boundaries intact and fail loudly on error."""
    rendered = [str(part) for part in command]
    subprocess.run(rendered, cwd=cwd, check=True, stdout=stdout)
