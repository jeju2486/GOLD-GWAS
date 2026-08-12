#!/usr/bin/env python3

import argparse
import math
import sys
from typing import Dict, Set, Tuple, Optional

import pandas as pd
from scipy.stats import fisher_exact


def read_phenotype(
    path: str,
    sample_col: str,
    pheno_col: str,
) -> Dict[str, int]:
    """
    Read phenotype file.

    Expected format:
        Samples Binary
        sample1 1
        sample2 0

    Returns:
        dict: sample -> phenotype 0/1
    """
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
        raise ValueError(
            f"Phenotype column must contain only 0/1 values. Found: {bad_values}"
        )

    sample_to_pheno = dict(zip(df[sample_col], df[pheno_col]))

    n = len(sample_to_pheno)
    n1 = sum(sample_to_pheno.values())
    n0 = n - n1

    print(f"[phenotype] samples={n}", file=sys.stderr)
    print(f"[phenotype] phenotype_1={n1}", file=sys.stderr)
    print(f"[phenotype] phenotype_0={n0}", file=sys.stderr)

    return sample_to_pheno

def read_annotations(path: str) -> pd.DataFrame:
    """
    Read annotation file.

    Expected loose format:
        variant ... annotation

    Uses:
        first whitespace-separated column = variant
        last whitespace-separated column  = gene_info

    Example last column:
        AE002098.2:605296-605326;hemA;;BBHPFMOM_00574
    """
    rows = []

    with open(path, "r") as f:
        for line_no, line in enumerate(f, start=1):
            line = line.strip()
            if not line:
                continue

            parts = line.split()

            if len(parts) < 2:
                continue

            variant = parts[0]
            gene_info = parts[-1]

            rows.append({
                "variant": variant,
                "gene_info": gene_info,
            })

    df = pd.DataFrame(rows)

    if df.empty:
        raise ValueError(f"No annotations could be read from: {path}")

    df = df.drop_duplicates(subset=["variant"], keep="first")
    df = df.set_index("variant", drop=False)

    print(f"[annotations] variants={len(df)}", file=sys.stderr)

    return df

def read_significant_kmers(
    path: str,
    variant_col: str,
) -> Tuple[Set[str], pd.DataFrame]:
    """
    Read significant kmer/unitig file.

    This function first tries normal pandas parsing.
    If that fails because rows are malformed, it falls back to reading
    only the first whitespace-separated field from each non-header line.

    Returns:
        significant_kmers: set of variant strings
        metadata_df: dataframe indexed by variant
    """
    try:
        df = pd.read_csv(path, sep=r"\s+", engine="python")

        if variant_col not in df.columns:
            raise ValueError(f"Variant column '{variant_col}' not found.")

        df[variant_col] = df[variant_col].astype(str)
        df = df.drop_duplicates(subset=[variant_col]).copy()
        significant_kmers = set(df[variant_col])
        metadata_df = df.set_index(variant_col, drop=False)

        print(f"[significant] kmers={len(significant_kmers)}", file=sys.stderr)
        return significant_kmers, metadata_df

    except Exception as e:
        print(
            f"[warning] Could not parse significant file as a regular table: {e}",
            file=sys.stderr,
        )
        print(
            "[warning] Falling back to first-column-only parsing.",
            file=sys.stderr,
        )

        kmers = []
        with open(path, "r") as f:
            header = f.readline().strip().split()

            for line in f:
                line = line.strip()
                if not line:
                    continue
                kmers.append(line.split()[0])

        significant_kmers = set(kmers)

        metadata_df = pd.DataFrame({variant_col: sorted(significant_kmers)})
        metadata_df = metadata_df.set_index(variant_col, drop=False)

        print(f"[significant] kmers={len(significant_kmers)}", file=sys.stderr)
        return significant_kmers, metadata_df


def parse_kmer_line(line: str) -> Optional[Tuple[str, Set[str]]]:
    """
    Parse pyseer-style unitig presence line.

    Example:
        CAAATTTAAACCAGTACAGCGTTGCCTCGCC | sample1:1 sample2:1

    Returns:
        variant, present_samples
    """
    line = line.strip()
    if not line:
        return None

    if "|" not in line:
        return None

    left, right = line.split("|", 1)
    variant = left.strip()

    present_samples = set()

    for token in right.strip().split():
        # token usually looks like sample_name:1
        if ":" in token:
            sample = token.rsplit(":", 1)[0]
        else:
            sample = token

        if sample:
            present_samples.add(sample)

    return variant, present_samples


def safe_rate(num: int, den: int) -> float:
    if den == 0:
        return float("nan")
    return num / den


def phi_coefficient(a: int, b: int, c: int, d: int) -> float:
    """
    Phi coefficient for 2x2 binary association.

        table:
                    pheno1  pheno0
        present       a       b
        absent        c       d
    """
    denom = (a + b) * (c + d) * (a + c) * (b + d)

    if denom == 0:
        return float("nan")

    return ((a * d) - (b * c)) / math.sqrt(denom)


def classify_direction(present_rate: float, absent_rate: float) -> str:
    if math.isnan(present_rate) or math.isnan(absent_rate):
        return "undefined"
    if present_rate > absent_rate:
        return "positive"
    if present_rate < absent_rate:
        return "negative"
    return "neutral"


def analyse_one_kmer(
    variant: str,
    present_samples_raw: Set[str],
    sample_to_pheno: Dict[str, int],
) -> Dict[str, object]:
    all_samples = set(sample_to_pheno.keys())

    present_samples = present_samples_raw & all_samples
    absent_samples = all_samples - present_samples

    ignored_present_samples = present_samples_raw - all_samples

    a = sum(1 for s in present_samples if sample_to_pheno[s] == 1)
    b = sum(1 for s in present_samples if sample_to_pheno[s] == 0)
    c = sum(1 for s in absent_samples if sample_to_pheno[s] == 1)
    d = sum(1 for s in absent_samples if sample_to_pheno[s] == 0)

    n_present = a + b
    n_absent = c + d

    present_rate = safe_rate(a, n_present)
    absent_rate = safe_rate(c, n_absent)

    direction = classify_direction(present_rate, absent_rate)

    table = [[a, b], [c, d]]

    try:
        odds_ratio, fisher_pvalue = fisher_exact(table, alternative="two-sided")
    except Exception:
        odds_ratio, fisher_pvalue = float("nan"), float("nan")

    phi = phi_coefficient(a, b, c, d)

    return {
        "variant": variant,
        "n_present": n_present,
        "n_absent": n_absent,
        "present_pheno1": a,
        "present_pheno0": b,
        "absent_pheno1": c,
        "absent_pheno0": d,
        "present_pheno1_rate": present_rate,
        "absent_pheno1_rate": absent_rate,
        "odds_ratio": odds_ratio,
        "fisher_pvalue": fisher_pvalue,
        "direction": direction,
        "phi": phi,
        "ignored_present_samples_not_in_pheno": len(ignored_present_samples),
    }


def main():
    parser = argparse.ArgumentParser(
        description=(
            "Calculate positive/negative phenotype correlation for significant "
            "kmers using phenotype and pyseer-style kmer presence/absence file."
        )
    )

    parser.add_argument(
        "--phenotype",
        required=True,
        help="Phenotype file with sample and binary phenotype columns.",
    )
    parser.add_argument(
        "--kmers",
        required=True,
        help="Kmer presence/absence file in pyseer unitig format.",
    )
    parser.add_argument(
        "--significant",
        required=True,
        help="Significant kmer file. The variant column should contain kmer/unitig sequences.",
    )
    parser.add_argument(
        "--out",
        required=True,
        help="Output TSV file.",
    )

    parser.add_argument(
        "--sample-col",
        default="Samples",
        help="Sample column name in phenotype file. Default: Samples",
    )
    parser.add_argument(
        "--pheno-col",
        default="Binary",
        help="Binary phenotype column name in phenotype file. Default: Binary",
    )
    parser.add_argument(
        "--variant-col",
        default="variant",
        help="Variant/kmer column name in significant file. Default: variant",
    )
    parser.add_argument(
        "--min-present",
        type=int,
        default=1,
        help="Minimum number of phenotype-matched samples where kmer is present. Default: 1",
    )
    parser.add_argument(
        "--keep-missing",
        action="store_true",
        help="Also output significant kmers not found in the kmer file.",
    )
    parser.add_argument(
    "--annotations",
    default=None,
    help=(
        "Optional annotated unitig file. "
        "First column should be variant/unitig, last column will be added as gene_info."
        ),
    )


    args = parser.parse_args()

    sample_to_pheno = read_phenotype(
        path=args.phenotype,
        sample_col=args.sample_col,
        pheno_col=args.pheno_col,
    )

    significant_kmers, metadata_df = read_significant_kmers(
        path=args.significant,
        variant_col=args.variant_col,
    )
    annotation_df = None
    if args.annotations is not None:
        annotation_df = read_annotations(args.annotations)

    results = []
    found_kmers = set()

    print("[kmers] streaming kmer file...", file=sys.stderr)

    n_lines = 0
    n_tested = 0
    n_skipped_not_significant = 0
    n_skipped_min_present = 0

    with open(args.kmers, "r") as f:
        for line in f:
            n_lines += 1

            parsed = parse_kmer_line(line)
            if parsed is None:
                continue

            variant, present_samples_raw = parsed

            if variant not in significant_kmers:
                n_skipped_not_significant += 1
                continue

            found_kmers.add(variant)

            row = analyse_one_kmer(
                variant=variant,
                present_samples_raw=present_samples_raw,
                sample_to_pheno=sample_to_pheno,
            )

            if row["n_present"] < args.min_present:
                n_skipped_min_present += 1
                continue

            results.append(row)
            n_tested += 1

            if n_tested % 1000 == 0:
                print(f"[progress] tested={n_tested}", file=sys.stderr)

    result_df = pd.DataFrame(results)

    missing_kmers = significant_kmers - found_kmers

    if args.keep_missing and missing_kmers:
        missing_rows = []
        for variant in sorted(missing_kmers):
            missing_rows.append(
                {
                    "variant": variant,
                    "n_present": 0,
                    "n_absent": len(sample_to_pheno),
                    "present_pheno1": 0,
                    "present_pheno0": 0,
                    "absent_pheno1": sum(sample_to_pheno.values()),
                    "absent_pheno0": len(sample_to_pheno) - sum(sample_to_pheno.values()),
                    "present_pheno1_rate": float("nan"),
                    "absent_pheno1_rate": safe_rate(
                        sum(sample_to_pheno.values()), len(sample_to_pheno)
                    ),
                    "odds_ratio": float("nan"),
                    "fisher_pvalue": float("nan"),
                    "direction": "missing_from_kmer_file",
                    "phi": float("nan"),
                    "ignored_present_samples_not_in_pheno": 0,
                }
            )

        if result_df.empty:
            result_df = pd.DataFrame(missing_rows)
        else:
            result_df = pd.concat(
                [result_df, pd.DataFrame(missing_rows)],
                ignore_index=True,
            )

    # Add pyseer/significant-file metadata if available
    if not result_df.empty:
        result_df = result_df.merge(
            metadata_df,
            how="left",
            left_on="variant",
            right_index=True,
            suffixes=("", "_sig"),
        )

        # If duplicate variant column appears from metadata, remove it
        duplicate_col = f"{args.variant_col}_sig"
        if duplicate_col in result_df.columns:
            result_df = result_df.drop(columns=[duplicate_col])
        if annotation_df is not None:
            result_df = result_df.merge(
                annotation_df[["gene_info"]],
                how="left",
                left_on="variant",
                right_index=True,
            )

            # Move gene_info to the last column
            cols = [c for c in result_df.columns if c != "gene_info"] + ["gene_info"]
            result_df = result_df[cols]

    result_df.to_csv(args.out, sep="\t", index=False)

    print("[done]", file=sys.stderr)
    print(f"[summary] kmer_lines_read={n_lines}", file=sys.stderr)
    print(f"[summary] significant_kmers={len(significant_kmers)}", file=sys.stderr)
    print(f"[summary] significant_kmers_found={len(found_kmers)}", file=sys.stderr)
    print(f"[summary] significant_kmers_missing={len(missing_kmers)}", file=sys.stderr)
    print(f"[summary] tested_kmers_written={len(result_df)}", file=sys.stderr)
    print(f"[summary] skipped_min_present={n_skipped_min_present}", file=sys.stderr)
    print(f"[output] {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
