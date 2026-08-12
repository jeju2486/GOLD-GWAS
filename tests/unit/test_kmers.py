from gold_gwas.kmers import unique_kmers_from_fastas


def test_unique_kmers_are_sorted_and_deduplicated(tmp_path):
    fasta = tmp_path / "example.fasta"
    fasta.write_text(">first\nAACAA\n>second\nACAAA\n", encoding="utf-8")
    inputs = tmp_path / "inputs.txt"
    inputs.write_text(f"\n{fasta}\n", encoding="utf-8")
    output = tmp_path / "kmers.txt"

    count = unique_kmers_from_fastas(inputs, output, kmer_size=3)

    assert count == 4
    assert output.read_text(encoding="utf-8").splitlines() == ["AAA", "AAC", "ACA", "CAA"]
