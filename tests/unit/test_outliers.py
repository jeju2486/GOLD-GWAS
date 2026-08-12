import pandas as pd

from gold_gwas.outliers import split_high_pvalue_outliers


def test_outlier_split_preserves_invalid_pvalues_in_normal_output(tmp_path):
    source = tmp_path / "results.tsv"
    pd.DataFrame(
        {
            "variant": ["a", "b", "c", "d", "e", "f"],
            "af": [0.1] * 6,
            "beta": [0.2] * 6,
            "lrt-pvalue": [0.5, 0.4, 0.3, 0.2, 0.1, 0.0],
        }
    ).to_csv(source, sep="\t", index=False)

    normal, high = split_high_pvalue_outliers(source, tmp_path / "out")

    assert normal.is_file()
    assert high.is_file()
    assert "f" in pd.read_csv(normal, sep="\t")["variant"].tolist()
