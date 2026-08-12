# GOLD-GWAS

GOLD-GWAS (**G**enome-wide **O**mission of **L**inkage **D**isequilibrium
GWAS) identifies genomic covariation with a target gene or region while
avoiding the direct linkage signal around that target. It calls unitigs from a
set of bacterial assemblies, removes unitigs mapping to the target's LD-flank,
then tests the retained unitigs with a phylogeny-adjusted pyseer LMM.

Version 1.1 makes the tool installable as a Python package. Its bioinformatics
dependencies remain explicit external programs: they are installed with Conda
or Mamba, rather than bundled as a platform-specific executable. The original
shell interfaces are retained as compatibility entry points.

## Supported platform

The complete workflow is supported on Linux and macOS. Windows users should
run it through WSL2 or a Linux container because Snippy, PLINK, BWA, BEDTools,
and unitig-caller are POSIX bioinformatics tools.

## Installation

The reproducible route is:

```bash
git clone https://github.com/jeju2486/GOLD-GWAS.git
cd GOLD-GWAS
mamba env create -f envs/environment.yml
mamba activate gold-gwas
pip install -e '.[gwas,plots]'
gold-gwas check --strict
```

For an existing environment, install the Python package with
`pip install 'gold-gwas[gwas,plots]'`, install the executables reported by
`gold-gwas check`, and make them available on `PATH`.

## Main workflow

The modern command uses explicit long options and validates arguments before
starting a workflow. All paths may be absolute or relative.

```bash
# Choose exactly one LD route.
gold-gwas ld assemblies --input assemblies/ --output results/ld --threads 8
gold-gwas ld alignment  --input pirate_output/ --output results/ld --threads 8

# Detect the target from a FASTA sequence, build LD flanks, and remove matching unitigs.
gold-gwas mask \
  --input assemblies/ --output results/masked --ld-distance 3000 --threads 8 \
  --gene-fasta target_gene.fasta

# Or mask regions already recorded in a summary TSV.
gold-gwas mask \
  --input assemblies/ --output results/masked --ld-distance 3000 --threads 8 \
  --summary target_regions.tsv

# Run pyseer on the retained unitigs produced by mask.
gold-gwas gwas \
  --tree core.tree --phenotypes phenotype.tsv \
  --kmers results/masked/unitig_output/survived_unitigs.pyseer.gz \
  --output results/gwas --prefix target --threads 8
```

`gold-gwas gwas --matrix-only` creates only the phylogenetic LMM matrix. It is
useful for inspecting sample labels before a long GWAS. Existing result files
are never overwritten unless `--force` is supplied.

## Additional commands

```bash
# Generate a pyseer-compatible tree matrix.
gold-gwas tree-matrix --tree core.tree --output results/tree_lmm.tsv --type lmm

# Generate sorted unique k-mers from a newline-delimited FASTA list.
gold-gwas unique-kmers --input-list fasta_paths.txt --output all_31mers.txt

# Retain the original fourth-column p-value IQR split.
gold-gwas filter-outliers --input results/gwas/target_kmers.txt --output-dir results/gwas

# Raw or phylogeny-weighted associations retained from the original release.
gold-gwas association kmer -- --help
gold-gwas association kmer-tree -- --help
gold-gwas association gene -- --help
gold-gwas association gene-tree -- --help
```

The `association` command forwards options after `--` unchanged to the
corresponding retained analysis. This keeps existing phenotype, Rtab, Newick,
and pyseer-unitig input contracts intact.

## Compatibility commands

The original names continue to work from a source checkout:

```bash
bash run_ld_calculation.sh -i assemblies -o results/ld -p 8
bash run_ld_calculation_from_aln.sh -i pirate_output -o results/ld -p 8
bash run_maskfasta.sh -i assemblies -d 3000 -o results/masked -t 8 -g target.fasta
bash run_pyseer.sh -t core.tree -p phenotype.tsv -i results/masked/unitig_output \
  -o results/gwas -P target -T 8 -s path/to/pyseer_codes/scripts
```

They are thin wrappers around `scripts/legacy/`. New projects should use the
`gold-gwas` interface; compatibility scripts will remain while output-parity
tests are expanded.

## Input and output contracts

Input assemblies are FASTA files ending in `.fas`, `.fasta`, or `.fna`. The
summary-table mask route expects `Reference`, `Gene_presence`, `Contig`,
`Start`, and `End` columns, as in previous releases. The first assembly is
still used as the Snippy reference for compatibility; choose or order your
assemblies deliberately.

The masking output preserves historical names, notably:

```text
unitig_output/unitig.out.pyseer
unitig_output/survived_unitigs.pyseer.gz
```

The pyseer route writes `{prefix}_phylogeny.tsv`, `{prefix}_kmers.txt`, and
`kmer_patterns.txt` in the chosen output directory.

## External dependencies

The LD and masking routes use Snippy, snp-sites, PLINK 1.9, ABRicate,
BLAST+ (`makeblastdb`), BEDTools, unitig-caller, and BWA. The GWAS route needs
pyseer. R is only needed for the two optional legacy plotting scripts. Run
`gold-gwas check` to inspect the commands needed for each route.

## Development and validation

```bash
pip install -e '.[dev,gwas,plots]'
pytest
python -m build
```

The test suite focuses on input/output contracts, CLI parsing, and small,
deterministic fixtures. Full end-to-end validation requires a Linux or macOS
environment with the external tools above.

## Licensing

GOLD-GWAS code is released under the MIT license. The historic `pyseer_codes/`
directory is retained temporarily for compatibility and remains under its
upstream Apache-2.0 license; it is not installed by the new package.
