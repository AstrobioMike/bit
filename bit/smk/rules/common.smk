# helpers shared by the bit workflows (pulled in with `include:`)

import os
import sys
from bit.modules.snakemake import INPUT_PROBLEM_EXIT_CODE, KNOWN_PATH_ENVS, RUN_INFO_DIR, platform_env_file

# what a run writes about itself, apart from its results (the steps' logs and benchmarks; bit writes the config used and
# the command there too)
run_info_dir = RUN_INFO_DIR + "/"

_tty_colors = {
    'green' : '\033[0;32m%s\033[0m',
    'yellow' : '\033[0;33m%s\033[0m',
    'red' : '\033[0;31m%s\033[0m'
}

def env(name):
    """
    Path of one of the shared conda environment files (SMK is set by the workflow's Snakefile), or, for those bit sets
    up itself under a known name in the conda prefix (bit.modules.snakemake.KNOWN_PATH_ENVS), that environment once
    it's there. Until then, snakemake creates it from the file as usual (under its hashed name). On macOS, a file with a
    version of its own for there (bit.modules.snakemake.MACOS_ENV_FILES) is that version.
    """
    name = platform_env_file(name)
    conda_prefix = workflow.deployment_settings.conda_prefix
    if name in KNOWN_PATH_ENVS and conda_prefix:
        known = os.path.join(os.path.abspath(str(conda_prefix)), KNOWN_PATH_ENVS[name])
        if os.path.isdir(known):
            return known
    return os.path.join(SMK, "envs", name)


def color_text(text, color = 'green'):
    if sys.stdout.isatty():
        return _tty_colors[color] % text
    return text


def exit_with_message(message):
    """ stops the run over a problem with its inputs; bit then exits without adding to the message """
    print(color_text(f"\n    {message}\n", "yellow"), flush=True)
    print("  Exiting for now :(\n", file=sys.stderr)
    sys.exit(INPUT_PROBLEM_EXIT_CODE)


def read_id_list(path):
    """Reads a single-column file of IDs (blank lines ignored); they must be unique."""
    if not os.path.isfile(path):
        exit_with_message(f"The file '{path}' was not found :(")
    with open(path) as f:
        ids = [line.strip() for line in f if line.strip()]
    if not ids:
        exit_with_message(f"The file '{path}' holds no IDs :(")
    if len(set(ids)) != len(ids):
        exit_with_message(f"Not all IDs in the '{path}' file are unique :(")
    return ids


def combine_benchmarks(benchmarks_dir = run_info_dir + "benchmarks", out_name = "ALL-benchmarks.tsv"):
    """Combines the per-job snakemake benchmark files into one table (first column: the process)."""
    if not os.path.isdir(benchmarks_dir):
        return
    files = sorted(f for f in os.listdir(benchmarks_dir) if f.endswith("-benchmarks.tsv") and f != out_name)
    if not files:
        return
    lines, header = [], None
    for name in files:
        with open(os.path.join(benchmarks_dir, name)) as f:
            rows = [l.rstrip("\n") for l in f if l.strip()]
        if not rows:
            continue
        header = header or rows[0]
        process = name[:-len("-benchmarks.tsv")]
        lines += [f"{process}\t{row}" for row in rows[1:]]
    if header is None:
        return
    with open(os.path.join(benchmarks_dir, out_name), "w") as out:
        out.write(f"process\t{header}\n")
        out.write("".join(f"{l}\n" for l in lines))
