#!/usr/bin/env python3
"""
gene_pheno_correlation.py

Calculate raw positive/negative phenotype association for significant genes using:
  1) binary phenotype file
  2) gene presence/absence Rtab matrix
  3) significant genes file

Input matrix format expected:
  Gene    sample1 sample2 sample3 ...
  geneA   1       0       1       ...

Presence is interpreted as numeric value > 0 by default.

Outputs a TSV with raw 2x2 counts, Fisher p-value, odds ratio, phi coefficient,
and positive/negative direction.
"""

import argparse
import math
import sys
from typing import Dict, List, Optional, Set, Tuple

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact


# ------------------------------------------------------------
# Readers
# ------------------------------------------------------------

def read_phenotype(path: str, sample_col: str, pheno_col: str) -> Dict[str, int]:
    df = pd.read_csv(path, sep=None, engine="python")

    if sample_col not in df.columns:
        raise ValueError(f"Sample column '{sample_col}' not found in phenotype file.")
    if pheno_col not in df.columns:
        raise ValueError(f"Phenotype column '{pheno_col}' not found in phenotype file.")

    df = df[[sample_col, pheno_col]].copy()
    df[sample_col] = df[sample_col].astype(str)

    if df[sample_col].duplicated().any():
        dup = df.loc[df[sample_col].duplicated(), sample_col].head(10).tolist()
        raise ValueError(f"Duplicated sample names in phenotype file. Examples: {dup}")

    df[pheno_col] = df[pheno_col].astype(int)
    bad_values = sorted(set(df[pheno_col]) - {0, 1})
    if bad_values:
        raise ValueError(f"Phenotype column must contain only 0/1 values. Found: {bad_values}")

    sample_to_pheno = dict(zip(df[sample_col], df[pheno_col]))
    n = len(sample_to_pheno)
    n1 = sum(sample_to_pheno.values())
    n0 = n - n1

    print(f"[phenotype] samples={n}", file=sys.stderr)
    print(f"[phenotype] phenotype_1={n1}", file=sys.stderr)
    print(f"[phenotype] phenotype_0={n0}", file=sys.stderr)

    return sample_to_pheno


def read_significant_features(path: str, variant_col: str) -> Tuple[Set[str], pd.DataFrame]:
    """
    Read significant-gene file.

    The only required field is the first/variant column. Metadata is kept on a
    best-effort basis. If the table is malformed, the script falls back to
    first-column-only parsing.
    """
    try:
        df = pd.read_csv(path, sep=r"\s+", engine="python")
        if variant_col not in df.columns:
            raise ValueError(f"Variant column '{variant_col}' not found.")

        df[variant_col] = df[variant_col].astype(str)
        df = df.drop_duplicates(subset=[variant_col]).copy()
        features = set(df[variant_col])
        metadata = df.set_index(variant_col, drop=False)

        print(f"[significant] features={len(features)}", file=sys.stderr)
        return features, metadata

    except Exception as e:
        print(f"[warning] Could not parse significant file as full table: {e}", file=sys.stderr)
        print("[warning] Falling back to first-column-only parsing.", file=sys.stderr)

        features: List[str] = []
        with open(path, "r") as f:
            _ = f.readline()  # header
            for line in f:
                line = line.strip()
                if not line:
                    continue
                features.append(line.split()[0])

        features_set = set(features)
        metadata = pd.DataFrame({variant_col: sorted(features_set)})
        metadata = metadata.set_index(variant_col, drop=False)

        print(f"[significant] features={len(features_set)}", file=sys.stderr)
        return features_set, metadata


def read_rtab_header(path: str, feature_col: str) -> List[str]:
    with open(path, "r") as f:
        header = f.readline().strip().split()

    if not header:
        raise ValueError("Presence/absence matrix appears to be empty.")

    if header[0] != feature_col:
        print(
            f"[warning] First matrix column is '{header[0]}', expected '{feature_col}'. "
            "Using first column as feature ID anyway.",
            file=sys.stderr,
        )

    samples = header[1:]
    if len(samples) == 0:
        raise ValueError("No sample columns found in presence/absence matrix header.")

    if len(samples) != len(set(samples)):
        seen = set()
        dup = []
        for s in samples:
            if s in seen:
                dup.append(s)
            seen.add(s)
        raise ValueError(f"Duplicated sample names in matrix header. Examples: {dup[:10]}")

    print(f"[matrix] samples_in_header={len(samples)}", file=sys.stderr)
    return samples


def parse_matrix_row(line: str, expected_n_values: int) -> Optional[Tuple[str, List[str]]]:
    line = line.strip()
    if not line:
        return None
    parts = line.split()
    if len(parts) < 2:
        return None

    feature = parts[0]
    values = parts[1:]

    if len(values) != expected_n_values:
        return feature, values

    return feature, values


# ------------------------------------------------------------
# Statistics
# ------------------------------------------------------------

def value_is_present(value: str, threshold: float) -> bool:
    try:
        return float(value) > threshold
    except ValueError:
        v = value.strip().lower()
        return v in {"1", "true", "t", "yes", "y", "present"}


def safe_rate(num: float, den: float) -> float:
    if den == 0:
        return float("nan")
    return num / den


def odds_ratio_pc(a: float, b: float, c: float, d: float, pseudocount: float = 0.5) -> float:
    return ((a + pseudocount) * (d + pseudocount)) / ((b + pseudocount) * (c + pseudocount))


def phi_from_table(a: float, b: float, c: float, d: float) -> float:
    denom = (a + b) * (c + d) * (a + c) * (b + d)
    if denom <= 0:
        return float("nan")
    return ((a * d) - (b * c)) / math.sqrt(denom)


def direction_from_rates(present_rate: float, absent_rate: float) -> str:
    if math.isnan(present_rate) or math.isnan(absent_rate):
        return "undefined"
    if present_rate > absent_rate:
        return "positive"
    if present_rate < absent_rate:
        return "negative"
    return "neutral"


def fisher_pvalue(a: int, b: int, c: int, d: int) -> float:
    try:
        _, p = fisher_exact([[a, b], [c, d]], alternative="two-sided")
        return p
    except Exception:
        return float("nan")


def analyse_feature(
    feature: str,
    row_values: List[str],
    matrix_samples: List[str],
    matched_samples: List[str],
    sample_to_pheno: Dict[str, int],
    threshold: float,
) -> Dict[str, object]:
    sample_to_value = dict(zip(matrix_samples, row_values))

    present = set()
    absent = set()

    for sample in matched_samples:
        is_present = value_is_present(sample_to_value[sample], threshold=threshold)
        if is_present:
            present.add(sample)
        else:
            absent.add(sample)

    a = sum(1 for s in present if sample_to_pheno[s] == 1)
    b = sum(1 for s in present if sample_to_pheno[s] == 0)
    c = sum(1 for s in absent if sample_to_pheno[s] == 1)
    d = sum(1 for s in absent if sample_to_pheno[s] == 0)

    n_present = a + b
    n_absent = c + d

    present_rate = safe_rate(a, n_present)
    absent_rate = safe_rate(c, n_absent)

    return {
        "variant": feature,
        "n_samples_used": len(matched_samples),
        "n_present": n_present,
        "n_absent": n_absent,
        "present_pheno1": a,
        "present_pheno0": b,
        "absent_pheno1": c,
        "absent_pheno0": d,
        "present_pheno1_rate": present_rate,
        "absent_pheno1_rate": absent_rate,
        "odds_ratio_pc05": odds_ratio_pc(a, b, c, d),
        "fisher_pvalue": fisher_pvalue(a, b, c, d),
        "direction": direction_from_rates(present_rate, absent_rate),
        "phi": phi_from_table(a, b, c, d),
    }


# ------------------------------------------------------------
# Main
# ------------------------------------------------------------

def main() -> None:
    parser = argparse.ArgumentParser(
        description="Raw positive/negative phenotype correlation for significant genes from an Rtab matrix."
    )

    parser.add_argument("--phenotype", required=True, help="Phenotype file with sample and binary phenotype columns.")
    parser.add_argument("--matrix", required=True, help="Gene presence/absence Rtab matrix: Gene sample1 sample2 ...")
    parser.add_argument("--significant", required=True, help="Significant genes file; first/variant column contains gene IDs.")
    parser.add_argument("--out", required=True, help="Output TSV file.")

    parser.add_argument("--sample-col", default="Samples", help="Sample column in phenotype file. Default: Samples")
    parser.add_argument("--pheno-col", default="Binary", help="Binary phenotype column in phenotype file. Default: Binary")
    parser.add_argument("--variant-col", default="variant", help="Variant column in significant file. Default: variant")
    parser.add_argument("--feature-col", default="Gene", help="First column name in matrix. Default: Gene")
    parser.add_argument("--presence-threshold", type=float, default=0.0, help="Numeric values > threshold are presence. Default: 0.0")
    parser.add_argument("--min-present", type=int, default=1, help="Minimum present count among matched samples. Default: 1")
    parser.add_argument("--min-absent", type=int, default=1, help="Minimum absent count among matched samples. Default: 1")
    parser.add_argument("--keep-missing", action="store_true", help="Output significant genes not found in the matrix.")

    args = parser.parse_args()

    sample_to_pheno_all = read_phenotype(args.phenotype, args.sample_col, args.pheno_col)
    significant_features, metadata_df = read_significant_features(args.significant, args.variant_col)
    matrix_samples = read_rtab_header(args.matrix, args.feature_col)

    matched_samples = [s for s in matrix_samples if s in sample_to_pheno_all]
    matched_set = set(matched_samples)

    print(f"[matched] samples_used={len(matched_samples)}", file=sys.stderr)
    print(f"[matched] phenotype_samples_missing_from_matrix={len(set(sample_to_pheno_all) - set(matrix_samples))}", file=sys.stderr)
    print(f"[matched] matrix_samples_not_in_phenotype={len(set(matrix_samples) - set(sample_to_pheno_all))}", file=sys.stderr)

    if not matched_samples:
        raise ValueError("No matching samples between phenotype file and matrix header.")

    sample_to_pheno = {s: sample_to_pheno_all[s] for s in matched_samples}
    n1 = sum(sample_to_pheno.values())
    n0 = len(sample_to_pheno) - n1
    print(f"[matched] phenotype_1={n1}", file=sys.stderr)
    print(f"[matched] phenotype_0={n0}", file=sys.stderr)

    if n1 == 0 or n0 == 0:
        raise ValueError("Matched samples contain only one phenotype class. Cannot test association.")

    results = []
    found_features: Set[str] = set()
    n_rows = 0
    n_bad_width = 0
    n_written = 0
    n_skipped_not_significant = 0
    n_skipped_min_count = 0

    expected_n_values = len(matrix_samples)

    print("[matrix] streaming rows...", file=sys.stderr)
    with open(args.matrix, "r") as f:
        _ = f.readline()
        for line in f:
            n_rows += 1
            parsed = parse_matrix_row(line, expected_n_values)
            if parsed is None:
                continue

            feature, values = parsed
            if len(values) != expected_n_values:
                n_bad_width += 1
                if n_bad_width <= 5:
                    print(
                        f"[warning] Skipping row with wrong number of values: {feature} "
                        f"observed={len(values)} expected={expected_n_values}",
                        file=sys.stderr,
                    )
                continue

            if feature not in significant_features:
                n_skipped_not_significant += 1
                continue

            found_features.add(feature)
            row = analyse_feature(
                feature=feature,
                row_values=values,
                matrix_samples=matrix_samples,
                matched_samples=matched_samples,
                sample_to_pheno=sample_to_pheno,
                threshold=args.presence_threshold,
            )

            if row["n_present"] < args.min_present or row["n_absent"] < args.min_absent:
                n_skipped_min_count += 1
                continue

            results.append(row)
            n_written += 1
            if n_written % 1000 == 0:
                print(f"[progress] written={n_written}", file=sys.stderr)

    result_df = pd.DataFrame(results)
    missing_features = significant_features - found_features

    if args.keep_missing and missing_features:
        total_n = len(matched_samples)
        total_pheno1 = sum(sample_to_pheno.values())
        total_pheno0 = total_n - total_pheno1
        missing_rows = []
        for feature in sorted(missing_features):
            missing_rows.append({
                "variant": feature,
                "n_samples_used": total_n,
                "n_present": 0,
                "n_absent": total_n,
                "present_pheno1": 0,
                "present_pheno0": 0,
                "absent_pheno1": total_pheno1,
                "absent_pheno0": total_pheno0,
                "present_pheno1_rate": float("nan"),
                "absent_pheno1_rate": safe_rate(total_pheno1, total_n),
                "odds_ratio_pc05": float("nan"),
                "fisher_pvalue": float("nan"),
                "direction": "missing_from_matrix",
                "phi": float("nan"),
            })
        result_df = pd.concat([result_df, pd.DataFrame(missing_rows)], ignore_index=True) if not result_df.empty else pd.DataFrame(missing_rows)

    if not result_df.empty:
        result_df = result_df.merge(
            metadata_df,
            how="left",
            left_on="variant",
            right_index=True,
            suffixes=("", "_sig"),
        )
        dup_col = f"{args.variant_col}_sig"
        if dup_col in result_df.columns:
            result_df = result_df.drop(columns=[dup_col])

        # Keep a convenient last column with the gene name itself.
        result_df["gene_info"] = result_df["variant"]
        cols = [c for c in result_df.columns if c != "gene_info"] + ["gene_info"]
        result_df = result_df[cols]

    result_df.to_csv(args.out, sep="\t", index=False)

    print("[done]", file=sys.stderr)
    print(f"[summary] matrix_rows_read={n_rows}", file=sys.stderr)
    print(f"[summary] matrix_rows_bad_width={n_bad_width}", file=sys.stderr)
    print(f"[summary] significant_features={len(significant_features)}", file=sys.stderr)
    print(f"[summary] significant_features_found={len(found_features)}", file=sys.stderr)
    print(f"[summary] significant_features_missing={len(missing_features)}", file=sys.stderr)
    print(f"[summary] skipped_min_count={n_skipped_min_count}", file=sys.stderr)
    print(f"[summary] output_rows={len(result_df)}", file=sys.stderr)
    print(f"[output] {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
