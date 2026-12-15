"""
The one place where bit builds and runs snakemake commands (used by `bit assemble`,
`bit ez-screen reads` and `bit run-wf`), so anything specific to the snakemake
version lives here.
"""

import json
import os
import re
import subprocess
import sys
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
    "magrec.yaml": "bit-magrec",
    "magrec-osx.yaml": "bit-magrec",
}

# environment files with a version of their own for macOS, {environment file: its macOS version} (GTDB-Tk can't be
# installed there, and isn't run there either)
MACOS_ENV_FILES = {
    "magrec.yaml": "magrec-osx.yaml",
}


def platform_env_file(name):
    """ the environment file to use on this system for the given one (its macOS version on macOS, if it has one) """
    import sys
    return MACOS_ENV_FILES.get(name, name) if sys.platform == "darwin" else name


def known_env_path(env_name, conda_prefix=None):
    """ where bit keeps a conda environment it sets up itself under a known name """
    return os.path.join(str(conda_prefix or default_conda_prefix()), env_name)


# what installing an environment by hand needs beyond its environment file, {environment file: note}
KNOWN_ENV_INSTALL_NOTES = {
    "magrec.yaml": "with CHECKM_DATA_DIR set to a directory holding an empty file at genome_tree/genome_tree.derep.txt; "
                   "otherwise installing CheckM (v1, which dRep depends on) tries to download its 1.4 GB of data, which "
                   "isn't used (dRep is given checkm2's estimates)",
}
KNOWN_ENV_INSTALL_NOTES["magrec-osx.yaml"] = KNOWN_ENV_INSTALL_NOTES["magrec.yaml"]


def _checkm_data_stub(work_dir):
    """
    A directory that passes for CheckM (v1)'s data (its genome_tree/genome_tree.derep.txt), so installing the
    checkm-genome package (a dRep dependency) doesn't download the 1.4 GB of data it would otherwise fetch while being
    installed (and fail without internet access); dRep only runs CheckM when it isn't given genome quality, and the
    workflows give it checkm2's
    """
    stub = os.path.join(work_dir, "checkm-data-not-used")
    os.makedirs(os.path.join(stub, "genome_tree"), exist_ok=True)
    open(os.path.join(stub, "genome_tree", "genome_tree.derep.txt"), "a").close()
    return stub


def env_file_without_channels(yaml_path, out_path):
    """ a copy of a conda environment file without its channels, so conda takes the packages from wherever its own
    configuration says (e.g. a local channel or mirror where the usual ones can't be reached) """
    import yaml # type: ignore
    with open(yaml_path) as f:
        env = yaml.safe_load(f) or {}
    env.pop("channels", None)
    with open(out_path, "w") as f:
        yaml.safe_dump(env, f, sort_keys=False)


def create_known_env(env_name, yaml_path, env_path, without_channels=False):
    """
    Creates a conda environment bit sets up itself (e.g. bit-assemble, bit-classify-seqs) at its known path. With
    without_channels (where the channels can't be reached), it's created from its environment file without them,
    from whatever conda's configuration here can find; that returns None when it worked, or else conda's last lines,
    with anything it left removed (rather than stopping, as a failure with the channels does).
    """

    import tempfile
    from bit.modules.general import report_message

    with tempfile.TemporaryDirectory() as work_dir:
        env_vars = {**os.environ, "CHECKM_DATA_DIR": _checkm_data_stub(work_dir)}
        cmd = ["conda", "env", "create", "--file", str(yaml_path), "-p", str(env_path)]

        if without_channels:
            env_file = os.path.join(work_dir, os.path.basename(str(yaml_path)))
            env_file_without_channels(yaml_path, env_file)
            cmd[cmd.index("--file") + 1] = env_file
            report_message(f"The conda channels can't be reached, so {env_name} is being created from what the conda "
                           f"configuration here can find without them, at {env_path}...", initial_indent="    ",
                           subsequent_indent="    ")
            print("")
            done = run(cmd, env=env_vars, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
            if done.returncode == 0:
                report_message("Conda environment created successfully!\nMoving on :)\n", "green")
                print("")
                return None
            if os.path.isdir(env_path):
                import shutil
                shutil.rmtree(env_path, ignore_errors=True)
            lines = [line for line in (done.stdout or "").splitlines() if line.strip() and not line.startswith("Elapsed:")]
            return lines[-6:] or [f"conda exited with code {done.returncode}"]

        try:
            report_message(f"Creating conda environment {env_name} at {env_path}...")
            print("")
            run(cmd, env=env_vars, check=True)
            report_message("Conda environment created successfully!\nMoving on :)\n", "green")
            print("")
        except Exception as e:
            report_message(f"Failed to create conda environment {env_name} at {env_path}.", "red")
            report_message("Please check the error below:")
            print("\n" + str(e) + "\n")
            exit(1)


def set_up_known_envs(envs):
    """
    Creates those of the conda environments bit sets up itself, [(name, environment file, path)], that aren't there
    yet: from the conda channels, or where they can't be reached, from what conda's configuration here can find without
    them; stops saying how to install them by hand when neither works. Returns those created.
    """
    from bit.modules.connectivity import known_path_envs_note, require_internet, sites_answer
    to_create = [(name, env_file, path) for name, env_file, path in envs if not os.path.isdir(path)]
    if not to_create:
        return []
    urls = conda_env_urls([env_file for _, env_file, _ in to_create])
    if sites_answer(urls):
        for name, env_file, path in to_create:
            create_known_env(name, env_file, path)
        return to_create
    failed = create_known_envs_without_channels(to_create)
    if failed:
        require_internet(urls, what=None, env_note=known_path_envs_note(
            [e for e in to_create if e[0] in failed], failed))
    return to_create


def create_known_envs_without_channels(envs):
    """ create_known_env(..., without_channels=True) for each of [(name, environment file, path)]: {name: conda's last
    lines} of those that couldn't be created """
    return {name: why for name, env_file, path in envs
            if (why := create_known_env(name, env_file, path, without_channels=True))}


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


# the exit code of a workflow that stopped over a problem with its inputs (exit_with_message in rules/common.smk), having
# said what it was
INPUT_PROBLEM_EXIT_CODE = 65


def run_snakemake(cmd):
    process = run(cmd)
    if process.returncode == INPUT_PROBLEM_EXIT_CODE:
        sys.exit(1)
    if process.returncode != 0:
        message = "Snakemake failed. Hopefully its output above can help you spot why."
        report_failure(message)
