from importlib.resources import files


def test_legacy_and_association_resources_are_packaged():
    root = files("gold_gwas.resources")
    assert root.joinpath("legacy", "run_maskfasta.sh").is_file()
    assert root.joinpath("correlation", "kmer_pheno_correlation.py").is_file()
