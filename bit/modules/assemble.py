import os
import json
from dataclasses import dataclass, field
from pathlib import Path
import numpy as np # type: ignore
from bit.modules.input_parsing import (get_input_reads_dict_from_dir,
                                       get_input_reads_dict_from_paths)
from bit.modules.general import (report_message,
                       report_failure,
                       get_package_path,
                       color_text,
                       log_command_run)
from bit.modules.snakemake import (build_snakemake_cmd, run_snakemake as run_snakemake_cmd, known_env_path,
                                   create_known_env)
import sys
import platform


def run_assembly(args, full_cmd_executed):
    reads_dict = gen_reads_dict(args)
    config = RunConfig.from_args(args)
    config = check_conda_env(config)
    run_snakemake(reads_dict, config)
    log_command_run(full_cmd_executed, config.output_dir)
    report_finished(args)

def gen_reads_dict(args):
    if args.reads_dir:
        reads_dict = get_input_reads_dict_from_dir(args.reads_dir)
    else:
        reads_dict = get_input_reads_dict_from_paths(args.read_1, args.read_2)

    return reads_dict

@dataclass
class RunConfig:
    output_dir: Path = field(init=None)
    base_output_dir: str = field(init=None)
    log_files_dir: Path = field(init=None)
    base_log_files_dir: str = field(init=None)
    reads_dir: Path = field(init=None)
    assembler: str = field(init=None)
    threads: int = field(init=None)
    run_fastp: bool = field(init=False)
    run_normalize: bool = field(init=False)
    normalize_target_depth: int = field(init=None)
    normalize_memory: float = field(init=None)
    normalize_max_memory: float = field(init=None)
    memory: str = field(init=None)
    min_contig_len: int = field(init=None)
    isolate: bool = field(init=False)
    num_cores: int = field(init=None)
    rerun_incomplete: bool = field(init=False)
    dry_run: bool = field(init=False)
    conda_env: str = field(init=False)

    @classmethod
    def from_args(cls, args):
        config = cls()
        config.populate_run_config(args)
        return config

    def populate_run_config(self, args):
        self.output_dir = Path(args.output_dir).resolve()
        self.base_output_dir = self.output_dir.name
        self.log_files_dir = self.output_dir / "log-files"
        self.base_log_files_dir = f"{self.base_output_dir}/log-files"
        self.reads_dir = Path(args.reads_dir).absolute() if args.reads_dir else None
        self.assembler = args.assembler
        self.threads = args.threads
        self.run_fastp = args.run_fastp
        self.run_normalize = args.normalize
        self.normalize_target_depth = args.normalize_target_depth
        self.normalize_memory = args.normalize_memory
        self.normalize_max_memory = args.normalize_max_memory
        self.memory = args.memory
        self.min_contig_len = args.min_contig_len
        self.isolate = args.isolate
        self.num_cores = args.jobs
        self.rerun_incomplete = args.rerun_incomplete
        self.dry_run = args.dry_run

    @property
    def key_value_pairs(self):
        return [f"{key}={str(value)}" for key, value in vars(self).items()]


def check_conda_env(config):

    conda_env = "bit-assemble"
    conda_env_path = known_env_path(conda_env)
    if sys.platform.startswith("linux"):
        yaml_path = str(get_package_path("smk/envs/assemble.yaml"))
    elif sys.platform.startswith("darwin"):
        yaml_path = str(get_package_path("smk/envs/assemble-osx-64.yaml"))
    else:
        message = f"Unsupported platform: {platform.system()}"
        report_message(message, "red")
        report_failure("Please use linux-64 or osx-64.", "yellow")

    if not os.path.exists(conda_env_path):
        from bit.modules.snakemake import conda_env_urls
        if getattr(config, "dry_run", False):
            # a dry run installs nothing, as snakemake's doesn't: it only says the environment would be created
            print(f"\n    {color_text('The conda environment bit-assemble is not set up yet. The run would first create it at:', 'yellow')}"
                  f"\n      {conda_env_path}\n")
            config.conda_env = conda_env_path
            return config
        # creating the environment downloads its programs from the conda channels; where they can't be reached, it's
        # tried without them, from whatever conda's configuration here can find (e.g. a local channel)
        from bit.modules.connectivity import require_internet, known_path_env_note, sites_answer
        if sites_answer(conda_env_urls([yaml_path])):
            create_known_env(conda_env, yaml_path, conda_env_path)
        else:
            failed = create_known_env(conda_env, yaml_path, conda_env_path, without_channels=True)
            if failed:
                require_internet(conda_env_urls([yaml_path]), what=None,
                                 env_note=known_path_env_note(conda_env, yaml_path, conda_env_path, {conda_env: failed}))

    config.conda_env = conda_env_path   # the path, so activation works wherever the bit environment lives
    return config


def run_snakemake(reads_dict, config):
    reads_json = json.dumps(reads_dict)

    cmd = build_snakemake_cmd(
        snakefile=get_package_path("smk/assemble.smk"),
        directory=config.output_dir,
        cores=config.num_cores,
        config_pairs=[f'reads_json={reads_json}', *config.key_value_pairs],
        use_conda=True,
        dry_run=config.dry_run,
        rerun_incomplete=config.rerun_incomplete,
    )

    run_snakemake_cmd(cmd)


def report_finished(args):
    border = "-" * 80
    print(f"\n{border}")
    if not args.dry_run:
        report_message("DONE!", color = "green")
        out_dir = str(args.output_dir) if str(args.output_dir).endswith("/") else f"{args.output_dir}/"
        out_file = Path(args.output_dir) / "assembly-summaries.tsv"
        print(f"    All outputs are in: {color_text(out_dir, 'green')}")
        print(f"    Summary table written to: {color_text(out_file, 'green')}")
    else:
        report_message("DRY-RUN COMPLETE!", color = "green")
        print("    No files were written, but you can see what would have been done above.")
    print(f"\n{border}\n")
