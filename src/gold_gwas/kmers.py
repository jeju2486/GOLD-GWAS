"""Small, reusable sequence utilities retained from the original tool."""

from __future__ import annotations

from pathlib import Path


def unique_kmers_from_fastas(input_list: Path, output: Path, *, kmer_size: int = 31) -> int:
    """Write sorted unique k-mers from the FASTA paths in ``input_list``."""
    if kmer_size < 1:
        raise ValueError("k-mer size must be at least one.")
    try:
        from Bio import SeqIO
    except ImportError as exc:  # pragma: no cover - protected by project metadata
        raise RuntimeError("K-mer generation requires Biopython.") from exc

    kmers: set[str] = set()
    for raw_path in input_list.read_text(encoding="utf-8").splitlines():
        cleaned_path = raw_path.strip()
        if not cleaned_path:
            continue
        fasta_path = Path(cleaned_path)
        if not fasta_path.is_file():
            raise FileNotFoundError(f"FASTA listed in {input_list} was not found: {fasta_path}")
        for record in SeqIO.parse(fasta_path, "fasta"):
            sequence = str(record.seq).upper()
            kmers.update(sequence[index : index + kmer_size] for index in range(len(sequence) - kmer_size + 1))

    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text("".join(f"{kmer}\n" for kmer in sorted(kmers)), encoding="utf-8")
    return len(kmers)
