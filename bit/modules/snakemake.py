"""
The one place where bit builds and runs snakemake commands (used by `bit assemble`,
`bit ez-screen reads` and `bit run-wf`), so anything specific to the snakemake
version lives here.
"""

import json
import os
import re
import subprocess
from subprocess import run
from bit.modules.general import report_failure

# where conda gets a channel given by name, unless its configuration says otherwise (channel_alias, custom_channels)
CONDA_CHANNEL_ALIAS = "https://conda.anaconda.org"
# where pip gets the packages of an environment file's `pip:` section, unless PIP_INDEX_URL says otherwise
PIP_INDEX = "https://pypi.org"


# the subdirectory of a workflow run's output directory holding what the run writes about itself, apart from its
# results: the config it used and the command (written by bit), and the steps' logs and benchmarks
RUN_INFO_DIR = "run-info"


def default_conda_prefix():
    """Where per-rule conda environments are created (and re-used across runs)."""
    return os.path.expandvars("${CONDA_PREFIX}/envs")


# the conda environments of the workflows that bit sets up itself under a known name in the conda prefix, rather than
# snakemake under a hashed one, so they can be installed by hand where conda can't reach its channels (an environment
# file's rules use the named environment once it's there: env() in smk/rules/common.smk); {environment file: name}
KNOWN_PATH_ENVS = {
    "classify-seqs.yaml": "bit-classify-seqs",
}


def known_env_path(env_name, conda_prefix=None):
    """ where bit keeps a conda environment it sets up itself under a known name """
    return os.path.join(str(conda_prefix or default_conda_prefix()), env_name)


def create_known_env(env_name, yaml_path, env_path):
    """ creates a conda environment bit sets up itself (e.g. bit-assemble, bit-classify-seqs) at its known path """

    from bit.modules.general import report_message

    try:
        report_message(f"Creating conda environment {env_name} at {env_path}...")
        print("")
        run(["conda", "env", "create", "--file", str(yaml_path), "-p", str(env_path)], check=True)
        report_message("Conda environment created successfully!\nMoving on :)\n", "green")
        print("")
    except Exception as e:
        report_message(f"Failed to create conda environment {env_name} at {env_path}.", "red")
        report_message("Please check the error below:")
        print("\n" + str(e) + "\n")
        exit(1)


def build_snakemake_cmd(snakefile, directory, cores, config_pairs=None, use_conda=False,
                        conda_prefix=None, dry_run=False, rerun_incomplete=False,
                        extra_args=None, resources=None, configfile=None):
    """
    Returns the snakemake command as a list.

    resources:    `name=value` strings passed with --resources (totals the jobs running at once must fit in)
    config_pairs: `key=value` strings passed with --config
    configfile:   the config file to use in place of the one the Snakefile names (passed with --configfile)
    use_conda:    have snakemake create/activate the environments named in the rules
    extra_args:   anything else to hand to snakemake as given
    """
    # extra_args go first: a target given there (e.g. a rule name) would otherwise be read as another value of an
    # option that takes several (--resources, --config); bit's own options that follow all start with "--"
    cmd = [
        "snakemake", *[str(a) for a in extra_args or []],
        "--snakefile", str(snakefile),
        "--cores", str(cores),
        "--printshellcmds",
        "--directory", str(directory),
    ]

    if configfile:
        cmd += ["--configfile", str(configfile)]

    if use_conda:
        cmd += ["--software-deployment-method", "conda",
                "--conda-prefix", str(conda_prefix or default_conda_prefix())]

    if dry_run:
        cmd.append("--dry-run")
    if rerun_incomplete:
        cmd.append("--rerun-incomplete")
    if resources:
        cmd += ["--resources", *resources]

    # --config takes all following key=value items, so it goes last
    if config_pairs:
        cmd += ["--config", *config_pairs]

    return cmd


def planned_conda_envs(dry_run_report):
    """
    The environment files of the conda environments snakemake says (in a dry run's output) it would still have to
    create: those of the run's steps that aren't in the conda prefix yet, or are there incomplete.
    """

    found = re.findall(r"^(?:Incomplete )?Conda environment (.+) will be (?:re)?created\.\s*$", dry_run_report or "",
                       flags=re.MULTILINE)
    return list(dict.fromkeys(found))


def _conda_channel_settings():
    """ (channel_alias, custom_channels) of the conda configuration; the defaults where it can't be read """

    try:
        shown = subprocess.run(["conda", "config", "--show", "channel_alias", "custom_channels", "--json"],
                               capture_output=True, text=True, timeout=60)
        settings = json.loads(shown.stdout)
        alias = settings.get("channel_alias") or CONDA_CHANNEL_ALIAS
        custom = settings.get("custom_channels") or {}
        if isinstance(alias, str) and isinstance(custom, dict):
            return alias, custom
    except (OSError, ValueError, subprocess.SubprocessError):
        pass
    return CONDA_CHANNEL_ALIAS, {}


def conda_env_urls(env_files):
    """
    Where creating the conda environments of the given environment files downloads from: the channels each lists
    (by name: at conda's channel_alias, conda.anaconda.org unless configured otherwise), and PyPI for a `pip:` section.
    """

    import yaml # type: ignore

    channels, pip = [], False
    for env_file in env_files:
        try:
            with open(env_file) as f:
                env = yaml.safe_load(f) or {}
        except (OSError, yaml.YAMLError):
            continue
        # (`nodefaults` isn't a channel: it keeps conda from adding those of its configuration, e.g. ~/.condarc)
        channels += [str(c) for c in env.get("channels") or [] if str(c) != "nodefaults"]
        pip = pip or any(isinstance(d, dict) and "pip" in d for d in env.get("dependencies") or [])

    urls = []
    if channels:
        alias, custom = _conda_channel_settings()
        for channel in dict.fromkeys(channels):
            if "://" in channel:
                urls.append(channel)
            elif isinstance(custom.get(channel), str) and "://" in custom[channel]:
                urls.append(custom[channel])
            else:
                urls.append(alias)
    if pip:
        urls.append(os.environ.get("PIP_INDEX_URL") or PIP_INDEX)
    return list(dict.fromkeys(urls))


def run_snakemake(cmd):
    process = run(cmd)
    if process.returncode != 0:
        message = "Snakemake failed. Hopefully its output above can help you spot why."
        report_failure(message)
