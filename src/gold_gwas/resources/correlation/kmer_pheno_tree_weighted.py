#!/usr/bin/env python3

import argparse
import math
import sys
from typing import Dict, Set, Tuple, Optional, List

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, chi2_contingency


# ------------------------------------------------------------
# Input readers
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
    bad = sorted(set(df[pheno_col]) - {0, 1})
    if bad:
        raise ValueError(f"Phenotype column must contain only 0/1. Found: {bad}")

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

def read_significant_kmers(path: str, variant_col: str) -> Tuple[Set[str], pd.DataFrame]:
    """
    Read significant kmer file.

    First tries normal whitespace table parsing.
    If malformed rows cause failure, falls back to first-column-only parsing.
    """
    try:
        df = pd.read_csv(path, sep=r"\s+", engine="python")

        if variant_col not in df.columns:
            raise ValueError(f"Variant column '{variant_col}' not found.")

        df[variant_col] = df[variant_col].astype(str)
        df = df.drop_duplicates(subset=[variant_col]).copy()

        kmers = set(df[variant_col])
        meta = df.set_index(variant_col, drop=False)

        print(f"[significant] kmers={len(kmers)}", file=sys.stderr)
        return kmers, meta

    except Exception as e:
        print(f"[warning] Could not parse significant file as full table: {e}", file=sys.stderr)
        print("[warning] Falling back to first-column-only parsing.", file=sys.stderr)

        kmers = []
        with open(path, "r") as f:
            header = f.readline()
            for line in f:
                line = line.strip()
                if not line:
                    continue
                kmers.append(line.split()[0])

        kmers = set(kmers)
        meta = pd.DataFrame({variant_col: sorted(kmers)})
        meta = meta.set_index(variant_col, drop=False)

        print(f"[significant] kmers={len(kmers)}", file=sys.stderr)
        return kmers, meta


def parse_kmer_line(line: str) -> Optional[Tuple[str, Set[str]]]:
    """
    Parse pyseer-style unitig presence line.

    Example:
        CAAATTTAAACCAGTACAGCGTTGCCTCGCC | sample1:1 sample2:1
    """
    line = line.strip()
    if not line:
        return None
    if "|" not in line:
        return None

    left, right = line.split("|", 1)
    variant = left.strip()

    present = set()
    for token in right.strip().split():
        if ":" in token:
            sample = token.rsplit(":", 1)[0]
        else:
            sample = token
        if sample:
            present.add(sample)

    return variant, present


# ------------------------------------------------------------
# Tree weights
# ------------------------------------------------------------

def compute_fair_proportion_weights(tree_path: str, allowed_samples: Set[str]) -> Dict[str, float]:
    """
    Compute fair-proportion phylogenetic novelty weights.

    For each branch:
        each descendant tip receives branch_length / number_of_descendant_tips

    Then weights are normalized so:
        sum(weights) = N
    """
    try:
        from Bio import Phylo
    except ImportError:
        raise ImportError(
            "Biopython is required for tree parsing. Install with: pip install biopython"
        )

    tree = Phylo.read(tree_path, "newick")

    terminals = tree.get_terminals()
    tree_tips = {t.name for t in terminals if t.name is not None}

    matched_tips = sorted(tree_tips & allowed_samples)
    matched_set = set(matched_tips)

    if len(matched_tips) == 0:
        raise ValueError("No matching samples between phenotype file and tree tips.")

    print(f"[tree] total_tips={len(tree_tips)}", file=sys.stderr)
    print(f"[tree] matched_tips_with_phenotype={len(matched_tips)}", file=sys.stderr)

    missing_from_tree = allowed_samples - tree_tips
    extra_in_tree = tree_tips - allowed_samples

    print(f"[tree] phenotype_samples_missing_from_tree={len(missing_from_tree)}", file=sys.stderr)
    print(f"[tree] tree_tips_not_in_phenotype={len(extra_in_tree)}", file=sys.stderr)

    raw_q = {tip: 0.0 for tip in matched_tips}

    # For every clade except root, distribute its branch length over descendant matched tips.
    for clade in tree.find_clades(order="level"):
        branch_len = clade.branch_length

        if branch_len is None:
            branch_len = 0.0

        if branch_len < 0:
            raise ValueError("Negative branch length detected in tree.")

        descendants = [
            t.name
            for t in clade.get_terminals()
            if t.name is not None and t.name in matched_set
        ]

        if not descendants:
            continue

        contribution = branch_len / len(descendants)

        for tip in descendants:
            raw_q[tip] += contribution

    total_q = sum(raw_q.values())

    if total_q <= 0:
        print(
            "[warning] Total tree novelty weight is zero. "
            "This may happen if all branch lengths are zero/missing. "
            "Using uniform weights.",
            file=sys.stderr,
        )
        return {tip: 1.0 for tip in matched_tips}

    n = len(matched_tips)
    weights = {tip: n * q / total_q for tip, q in raw_q.items()}

    w_values = np.array(list(weights.values()), dtype=float)

    print(f"[weights] sum={w_values.sum():.6f}", file=sys.stderr)
    print(f"[weights] min={w_values.min():.6f}", file=sys.stderr)
    print(f"[weights] median={np.median(w_values):.6f}", file=sys.stderr)
    print(f"[weights] max={w_values.max():.6f}", file=sys.stderr)

    return weights


def write_weights(path: str, weights: Dict[str, float], sample_to_pheno: Dict[str, int]) -> None:
    rows = []
    for sample in sorted(weights):
        rows.append({
            "sample": sample,
            "phenotype": sample_to_pheno[sample],
            "tree_weight": weights[sample],
        })
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    print(f"[weights] wrote {path}", file=sys.stderr)


# ------------------------------------------------------------
# Association statistics
# ------------------------------------------------------------

def safe_rate(num: float, den: float) -> float:
    if den == 0:
        return float("nan")
    return num / den


def odds_ratio_from_table(a: float, b: float, c: float, d: float, pseudocount: float = 0.5) -> float:
    """
    Odds ratio with small pseudocount to avoid zero-cell infinity problems.

    Table:
                    phenotype 1    phenotype 0
        present          a              b
        absent           c              d
    """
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


def fisher_pvalue_raw(a: int, b: int, c: int, d: int) -> float:
    try:
        _, p = fisher_exact([[a, b], [c, d]], alternative="two-sided")
        return p
    except Exception:
        return float("nan")


def weighted_chi2_pvalue(a: float, b: float, c: float, d: float) -> float:
    """
    Approximate p-value for weighted 2x2 table.

    Warning:
        This is not an exact Fisher test. Weighted counts are fractional,
        so the p-value should be interpreted as approximate.
    """
    table = np.array([[a, b], [c, d]], dtype=float)

    if np.any(table < 0):
        return float("nan")

    if table.sum() <= 0:
        return float("nan")

    # chi2_contingency can fail if expected frequencies contain zero.
    try:
        chi2, p, dof, expected = chi2_contingency(table, correction=False)
        return p
    except Exception:
        return float("nan")


def analyse_one_kmer(
    variant: str,
    present_samples_raw: Set[str],
    sample_order: List[str],
    sample_to_pheno: Dict[str, int],
    weights: Dict[str, float],
) -> Dict[str, object]:

    sample_set = set(sample_order)

    present = present_samples_raw & sample_set
    absent = sample_set - present

    ignored = present_samples_raw - sample_set

    # Raw counts
    a = sum(1 for s in present if sample_to_pheno[s] == 1)
    b = sum(1 for s in present if sample_to_pheno[s] == 0)
    c = sum(1 for s in absent if sample_to_pheno[s] == 1)
    d = sum(1 for s in absent if sample_to_pheno[s] == 0)

    # Weighted counts
    aw = sum(weights[s] for s in present if sample_to_pheno[s] == 1)
    bw = sum(weights[s] for s in present if sample_to_pheno[s] == 0)
    cw = sum(weights[s] for s in absent if sample_to_pheno[s] == 1)
    dw = sum(weights[s] for s in absent if sample_to_pheno[s] == 0)

    n_present = a + b
    n_absent = c + d

    w_present = aw + bw
    w_absent = cw + dw

    raw_present_rate = safe_rate(a, n_present)
    raw_absent_rate = safe_rate(c, n_absent)

    weighted_present_rate = safe_rate(aw, w_present)
    weighted_absent_rate = safe_rate(cw, w_absent)

    raw_direction = direction_from_rates(raw_present_rate, raw_absent_rate)
    weighted_direction = direction_from_rates(weighted_present_rate, weighted_absent_rate)

    raw_or = odds_ratio_from_table(a, b, c, d)
    weighted_or = odds_ratio_from_table(aw, bw, cw, dw)

    raw_phi = phi_from_table(a, b, c, d)
    weighted_phi = phi_from_table(aw, bw, cw, dw)

    raw_p = fisher_pvalue_raw(a, b, c, d)
    weighted_p = weighted_chi2_pvalue(aw, bw, cw, dw)

    return {
        "variant": variant,
        "n_samples_used": len(sample_order),

        "n_present_raw": n_present,
        "n_absent_raw": n_absent,

        "present_pheno1_raw": a,
        "present_pheno0_raw": b,
        "absent_pheno1_raw": c,
        "absent_pheno0_raw": d,

        "present_pheno1_weighted": aw,
        "present_pheno0_weighted": bw,
        "absent_pheno1_weighted": cw,
        "absent_pheno0_weighted": dw,

        "present_weight_total": w_present,
        "absent_weight_total": w_absent,

        "raw_present_pheno1_rate": raw_present_rate,
        "raw_absent_pheno1_rate": raw_absent_rate,

        "weighted_present_pheno1_rate": weighted_present_rate,
        "weighted_absent_pheno1_rate": weighted_absent_rate,

        "raw_odds_ratio_pc05": raw_or,
        "weighted_odds_ratio_pc05": weighted_or,

        "raw_fisher_pvalue": raw_p,
        "weighted_chi2_pvalue_approx": weighted_p,

        "raw_direction": raw_direction,
        "weighted_direction": weighted_direction,

        "raw_phi": raw_phi,
        "weighted_phi": weighted_phi,

        "ignored_present_samples_not_in_pheno_or_tree": len(ignored),
    }


# ------------------------------------------------------------
# Main
# ------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description=(
            "Calculate raw and tree-weighted positive/negative phenotype "
            "correlation for significant kmers."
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
        help="Significant kmer file.",
    )
    parser.add_argument(
        "--tree",
        required=True,
        help="Newick tree file with tip names matching phenotype samples.",
    )
    parser.add_argument(
        "--out",
        required=True,
        help="Output TSV file.",
    )

    parser.add_argument(
        "--sample-col",
        default="Samples",
        help="Sample column in phenotype file. Default: Samples",
    )
    parser.add_argument(
        "--pheno-col",
        default="Binary",
        help="Phenotype column in phenotype file. Default: Binary",
    )
    parser.add_argument(
        "--variant-col",
        default="variant",
        help="Variant column in significant file. Default: variant",
    )
    parser.add_argument(
        "--min-present",
        type=int,
        default=1,
        help="Minimum raw present count among matched samples. Default: 1",
    )
    parser.add_argument(
        "--min-absent",
        type=int,
        default=1,
        help="Minimum raw absent count among matched samples. Default: 1",
    )
    parser.add_argument(
        "--write-weights",
        default=None,
        help="Optional output TSV for per-sample tree weights.",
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

    sample_to_pheno_all = read_phenotype(
        args.phenotype,
        sample_col=args.sample_col,
        pheno_col=args.pheno_col,
    )

    weights = compute_fair_proportion_weights(
        tree_path=args.tree,
        allowed_samples=set(sample_to_pheno_all.keys()),
    )

    # Restrict phenotype dictionary to samples present in tree.
    matched_samples = sorted(weights.keys())
    sample_to_pheno = {s: sample_to_pheno_all[s] for s in matched_samples}

    n1 = sum(sample_to_pheno.values())
    n0 = len(sample_to_pheno) - n1

    print(f"[matched] samples_used={len(matched_samples)}", file=sys.stderr)
    print(f"[matched] phenotype_1={n1}", file=sys.stderr)
    print(f"[matched] phenotype_0={n0}", file=sys.stderr)

    if n1 == 0 or n0 == 0:
        raise ValueError("Matched samples contain only one phenotype class. Cannot test association.")

    if args.write_weights:
        write_weights(args.write_weights, weights, sample_to_pheno)

    significant_kmers, metadata_df = read_significant_kmers(
        args.significant,
        variant_col=args.variant_col,
    )
    annotation_df = None
    if args.annotations is not None:
        annotation_df = read_annotations(args.annotations)

    results = []
    found_kmers = set()

    n_lines = 0
    n_parsed = 0
    n_tested = 0
    n_skipped_not_significant = 0
    n_skipped_min_count = 0

    print("[kmers] streaming kmer file...", file=sys.stderr)

    with open(args.kmers, "r") as f:
        for line in f:
            n_lines += 1

            parsed = parse_kmer_line(line)
            if parsed is None:
                continue

            n_parsed += 1
            variant, present_samples_raw = parsed

            if variant not in significant_kmers:
                n_skipped_not_significant += 1
                continue

            found_kmers.add(variant)

            row = analyse_one_kmer(
                variant=variant,
                present_samples_raw=present_samples_raw,
                sample_order=matched_samples,
                sample_to_pheno=sample_to_pheno,
                weights=weights,
            )

            if row["n_present_raw"] < args.min_present or row["n_absent_raw"] < args.min_absent:
                n_skipped_min_count += 1
                continue

            results.append(row)
            n_tested += 1

            if n_tested % 1000 == 0:
                print(f"[progress] tested={n_tested}", file=sys.stderr)

    result_df = pd.DataFrame(results)

    missing_kmers = significant_kmers - found_kmers

    if args.keep_missing and missing_kmers:
        missing_rows = []

        total_n = len(matched_samples)
        total_pheno1 = sum(sample_to_pheno.values())
        total_pheno0 = total_n - total_pheno1
        total_w_pheno1 = sum(weights[s] for s in matched_samples if sample_to_pheno[s] == 1)
        total_w_pheno0 = sum(weights[s] for s in matched_samples if sample_to_pheno[s] == 0)

        for variant in sorted(missing_kmers):
            missing_rows.append({
                "variant": variant,
                "n_samples_used": total_n,

                "n_present_raw": 0,
                "n_absent_raw": total_n,

                "present_pheno1_raw": 0,
                "present_pheno0_raw": 0,
                "absent_pheno1_raw": total_pheno1,
                "absent_pheno0_raw": total_pheno0,

                "present_pheno1_weighted": 0.0,
                "present_pheno0_weighted": 0.0,
                "absent_pheno1_weighted": total_w_pheno1,
                "absent_pheno0_weighted": total_w_pheno0,

                "present_weight_total": 0.0,
                "absent_weight_total": total_w_pheno1 + total_w_pheno0,

                "raw_present_pheno1_rate": float("nan"),
                "raw_absent_pheno1_rate": safe_rate(total_pheno1, total_n),

                "weighted_present_pheno1_rate": float("nan"),
                "weighted_absent_pheno1_rate": safe_rate(
                    total_w_pheno1,
                    total_w_pheno1 + total_w_pheno0,
                ),

                "raw_odds_ratio_pc05": float("nan"),
                "weighted_odds_ratio_pc05": float("nan"),

                "raw_fisher_pvalue": float("nan"),
                "weighted_chi2_pvalue_approx": float("nan"),

                "raw_direction": "missing_from_kmer_file",
                "weighted_direction": "missing_from_kmer_file",

                "raw_phi": float("nan"),
                "weighted_phi": float("nan"),

                "ignored_present_samples_not_in_pheno_or_tree": 0,
            })

        if result_df.empty:
            result_df = pd.DataFrame(missing_rows)
        else:
            result_df = pd.concat([result_df, pd.DataFrame(missing_rows)], ignore_index=True)

    # Add significant-file metadata.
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
    print(f"[summary] kmer_lines_parsed={n_parsed}", file=sys.stderr)
    print(f"[summary] significant_kmers={len(significant_kmers)}", file=sys.stderr)
    print(f"[summary] significant_kmers_found_in_kmer_file={len(found_kmers)}", file=sys.stderr)
    print(f"[summary] significant_kmers_missing_from_kmer_file={len(missing_kmers)}", file=sys.stderr)
    print(f"[summary] tested_kmers_written={len(result_df)}", file=sys.stderr)
    print(f"[summary] skipped_min_count={n_skipped_min_count}", file=sys.stderr)
    print(f"[output] {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
