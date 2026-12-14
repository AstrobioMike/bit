import shutil
import pytest
from unittest.mock import patch, MagicMock
from bit.modules.assemble import check_conda_env, RunConfig
from bit.modules.general import get_package_path
from bit.tests.utils import run_cli

test_R1 = get_package_path("tests/data/mock-R1.fastq.gz")
test_R2 = get_package_path("tests/data/mock-R2.fastq.gz")

@pytest.mark.full
def test_assemble(tmp_path):
    reads_dir = tmp_path / "reads"
    reads_dir.mkdir()
    shutil.copy(test_R1, reads_dir)
    shutil.copy(test_R2, reads_dir)

    out_dir = tmp_path / "out"

    cmd = [
        "bit", "assemble",
        "-r", str(reads_dir),
        "-o", str(out_dir),
        "--run-fastp",
        "-j", "1",
        "-t", "1",
        "-m", "1e8",
    ]

    res = run_cli(cmd)

    assembly = out_dir / "mock" / "mock.fasta"
    assert assembly.exists(), f"Assembly file not found at {assembly}"

    summary_tsv = out_dir / "assembly-summaries.tsv"
    assert summary_tsv.exists(), f"Summary TSV not found at {summary_tsv}"
    text = summary_tsv.read_text().splitlines()
    assert text[0].startswith("Assembly\t")


@patch("bit.modules.assemble.os.path.exists")
@patch("bit.modules.snakemake.run")
@patch("bit.modules.assemble.get_package_path")
@patch("bit.modules.assemble.sys.platform", "linux")
def test_check_conda_env_creation_logic(mock_pkg_path, mock_run, mock_exists, monkeypatch, tmp_path):

    monkeypatch.setenv("CONDA_PREFIX", str(tmp_path))     # (where no bit-assemble is)
    config = RunConfig()

    # when the environment does NOT exist
    mock_exists.return_value = False

    mock_pkg_path.return_value = "/fake/path/assemble.yaml"

    mock_run.return_value = MagicMock(returncode=0)

    updated_config = check_conda_env(config)

    called_path = mock_exists.call_args_list[0][0][0]     # (the environment's path is what's checked first)
    assert "bit-assemble" in called_path

    # checking the conda create command was made correctly
    mock_run.assert_called_once()
    args_passed = mock_run.call_args[0][0]
    assert args_passed[0] == "conda"
    assert "env" in args_passed
    assert "create" in args_passed
    assert "--file" in args_passed
    assert "/fake/path/assemble.yaml" in args_passed

    # the environment is handed to snakemake by its path (activation by name fails outside conda's envs dirs)
    assert updated_config.conda_env == called_path


@patch("bit.modules.assemble.os.path.exists")
@patch("bit.modules.snakemake.run")
@patch("bit.modules.assemble.sys.platform", "linux")
@patch("bit.modules.snakemake._conda_channel_settings", lambda: ("https://conda.anaconda.org", {}))   # (not asked of conda)
def test_check_conda_env_creation_failure(mock_run, mock_exists, monkeypatch, tmp_path):

    monkeypatch.setenv("CONDA_PREFIX", str(tmp_path))     # (where no bit-assemble is)
    config = RunConfig()

    # when the conda env does NOT exist
    mock_exists.return_value = False

    mock_run.side_effect = Exception("Conda process died")

    with pytest.raises(SystemExit) as e:
        check_conda_env(config)

    assert e.value.code == 1


def test_run_config_carries_normalize():
    from bit.cli.assemble import build_parser
    args = build_parser().parse_args(["-1", "a", "-2", "b", "--normalize"])
    config = RunConfig.from_args(args)
    assert config.run_normalize is True
    assert "run_normalize=True" in config.key_value_pairs


def test_run_config_carries_the_normalize_memory_settings():
    from bit.cli.assemble import build_parser
    args = build_parser().parse_args(["-1", "a", "-2", "b", "--normalize", "--normalize-max-memory", "12.5"])
    config = RunConfig.from_args(args)
    assert config.normalize_max_memory == 12.5 and config.normalize_memory is None
    assert "normalize_max_memory=12.5" in config.key_value_pairs and "normalize_memory=None" in config.key_value_pairs


def test_run_config_carries_the_normalize_target_depth():
    from bit.cli.assemble import build_parser
    args = build_parser().parse_args(["-1", "a", "-2", "b", "--normalize", "--normalize-target-depth", "60"])
    assert "normalize_target_depth=60" in RunConfig.from_args(args).key_value_pairs
    args = build_parser().parse_args(["-1", "a", "-2", "b", "--normalize"])
    assert "normalize_target_depth=None" in RunConfig.from_args(args).key_value_pairs


def test_concise_help_hides_what_detailed_help_shows():
    import subprocess
    concise, detailed = (" ".join((r.stdout + r.stderr).split()) for r in
                         (subprocess.run(["bit", "assemble", flag], capture_output=True, text=True) for flag in ("-h", "-H")))
    for option in ("--normalize-target-depth", "--normalize-max-memory", "--min-contig-len", "--rerun-incomplete"):
        assert option not in concise and option in detailed
    for text in (concise, detailed):
        assert "--normalize " in text and "--assembler" in text
        assert text.index("-h, --help") < text.index("-H, --detailed-help")
    assert "Normalization Parameters" in detailed and "Snakemake Parameters" not in concise


@pytest.mark.parametrize("extra, said", [
    (["--normalize-target-depth", "60"], "only applies with --normalize"),
    (["--normalize", "--normalize-target-depth", "0"], "must be greater than 0"),
    (["--normalize-memory", "4"], "only applies with --normalize"),
    (["--normalize", "--normalize-max-memory", "0"], "must be greater than 0"),
    (["--normalize", "--normalize-memory", "4", "--normalize-max-memory", "8"], "can't both be specified"),
])
def test_normalize_memory_settings_are_checked(tmp_path, extra, said):
    import subprocess
    result = subprocess.run(["bit", "assemble", "-1", str(test_R1), "-2", str(test_R2), "-o", str(tmp_path / "out")] + extra,
                            capture_output=True, text=True)
    assert result.returncode != 0 and said in " ".join((result.stdout + result.stderr).split())


def test_memory_passed_to_normalize_reads(monkeypatch):
    # what the workflow's normalize step adds to `bit normalize-reads`: the setting given, or, with several samples
    # run at a time and none given, a cap of each one's share of 90% of the free memory
    import bit.modules.normalize_reads as nr
    monkeypatch.setattr(nr, "available_memory", lambda: 100 * 2**30)
    assert nr.memory_args_within_assemble(4, None, 3) == "--memory 4"
    assert nr.memory_args_within_assemble(None, 8.5, 3) == "--max-memory 8.5"
    assert nr.memory_args_within_assemble(None, None, 3) == "--max-memory 30.00"
    assert nr.memory_args_within_assemble(None, None, 1) == ""
    monkeypatch.setattr(nr, "available_memory", lambda: None)
    assert nr.memory_args_within_assemble(None, None, 3) == ""
