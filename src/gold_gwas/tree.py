"""Tree-derived matrices used by the pyseer LMM workflow."""

from __future__ import annotations

from pathlib import Path


def write_tree_matrix(
    tree_path: Path,
    output_path: Path,
    *,
    matrix: str = "lmm",
    midpoint_root: bool = False,
) -> None:
    """Write a tab-separated phylogenetic matrix compatible with pyseer.

    ``matrix='lmm'`` reproduces pyseer's historical ``phylogeny_distance.py
    --lmm`` behaviour: the value for each pair is the root distance of its
    most recent common ancestor.  ``distance`` and ``topology`` provide the
    two other behaviours exposed by that script.
    """
    try:
        import dendropy
        import pandas as pd
    except ImportError as exc:  # pragma: no cover - protected by project metadata
        raise RuntimeError("Tree matrix generation requires DendroPy and pandas.") from exc

    tree = dendropy.Tree.get(
        path=str(tree_path), schema="newick", preserve_underscores=True
    )
    if midpoint_root:
        tree.reroot_at_midpoint(update_bipartitions=True, suppress_unifurcations=False)

    distance_matrix = tree.phylogenetic_distance_matrix()
    taxa = list(tree.taxon_namespace)
    labels = [taxon.label for taxon in taxa]
    values: dict[str, dict[str, float]] = {}
    for taxon_a in taxa:
        values[taxon_a.label] = {}
        for taxon_b in taxa:
            if matrix == "lmm":
                value = distance_matrix.mrca(taxon_a, taxon_b).distance_from_root()
            elif matrix == "distance":
                value = distance_matrix.patristic_distance(taxon_a, taxon_b)
            elif matrix == "topology":
                value = distance_matrix.path_edge_count(taxon_a, taxon_b)
            else:
                raise ValueError(f"Unknown tree matrix type: {matrix}")
            values[taxon_a.label][taxon_b.label] = value

    result = pd.DataFrame(values).reindex(index=labels, columns=labels)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    result.to_csv(output_path, sep="\t")
