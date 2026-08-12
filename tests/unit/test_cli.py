from gold_gwas.cli import build_parser, main


def test_modern_ld_arguments_parse_to_expected_contract(tmp_path):
    args = build_parser().parse_args(
        [
            "ld",
            "assemblies",
            "--input",
            str(tmp_path / "assemblies"),
            "--output",
            str(tmp_path / "output"),
            "--threads",
            "4",
        ]
    )
    assert args.command == "ld"
    assert args.ld_source == "assemblies"
    assert args.threads == 4
    assert args.output.name == "output"


def test_check_is_nonfatal_without_optional_external_tools():
    assert main(["check", "--workflow", "gwas"]) == 0


def test_association_arguments_are_forwarded_after_separator():
    args = build_parser().parse_args(["association", "kmer", "--", "--help"])
    assert args.mode == "kmer"
    assert args.arguments == ["--help"]
