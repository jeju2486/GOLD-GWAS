"""IQR-based result splitting retained from the original utility script."""

from __future__ import annotations

from pathlib import Path


def split_high_pvalue_outliers(input_path: Path, output_dir: Path) -> tuple[Path, Path]:
    """Split rows by IQR of ``-log10`` of the fourth (p-value) column.

    The historical output filenames are preserved. Invalid, missing, and
    non-positive p-values remain in the normal/low output rather than causing
    an uninformative infinity in the IQR calculation.
    """
    try:
        import numpy as np
        import pandas as pd
    except ImportError as exc:  # pragma: no cover - protected by project metadata
        raise RuntimeError("Outlier filtering requires numpy and pandas.") from exc

    if not input_path.is_file():
        raise FileNotFoundError(f"Input file was not found: {input_path}")
    frame = pd.read_csv(input_path, sep="\t")
    if frame.shape[1] < 4:
        raise ValueError("Expected at least four columns, with p-values in column four.")

    pvalues = pd.to_numeric(frame.iloc[:, 3], errors="coerce")
    valid = pvalues.gt(0) & pvalues.le(1)
    log_pvalues = -np.log10(pvalues.where(valid))
    q1, q3 = log_pvalues.quantile([0.25, 0.75])
    cutoff = q3 + 1.5 * (q3 - q1)
    high = frame.loc[valid & log_pvalues.gt(cutoff)].copy()
    normal = frame.loc[~(valid & log_pvalues.gt(cutoff))].copy()

    output_dir.mkdir(parents=True, exist_ok=True)
    normal_path = output_dir / "filtered_kmers_normal_and_low.txt"
    high_path = output_dir / "high_outliers_kmers.txt"
    normal.to_csv(normal_path, sep="\t", index=False)
    high.to_csv(high_path, sep="\t", index=False)
    return normal_path, high_path
