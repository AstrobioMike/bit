import sys
import shlex
import re
import shutil
import textwrap
import argparse
from pathlib import Path
from rich_argparse import RichHelpFormatter # type: ignore


# cli/assemble.py has as example of partial RawTextRichHelpFormatter usage
# and using the helper functions wrap_help and wrap_multiline_help from below

class CustomRichHelpFormatter(RichHelpFormatter):

    # this was added so help text appears on same line as subcommand for programs with subcommands
    def __init__(self, prog, indent_increment=2, max_help_position=24, width=None, **kwargs):
        super().__init__(prog, indent_increment=indent_increment,
                         max_help_position=max(max_help_position, 36),
                         width=width, **kwargs)

    def add_argument(self, action):
        super().add_argument(action)
        if hasattr(action, '_get_subactions'):
            self._action_max_length += 2

    def start_section(self, heading):
        if heading == "positional arguments":
            heading = "Available Subcommands"
        elif heading == "options":
            heading = "Optional Parameters"
        super().start_section(heading)
    group_name_formatter = lambda name: "Usage" if name.lower() == "usage" else name

class ParagraphRichHelpFormatter(CustomRichHelpFormatter):
    """
    As CustomRichHelpFormatter, but keeps paragraph breaks (blank lines) in the description,
    still wrapping each paragraph to the terminal width (find-overrep-seqs's detailed help uses it)
    """

    def _rich_fill_text(self, text, width, indent):
        import rich.text as r # type: ignore
        paragraphs = [p for p in text.split("\n\n") if p.plain.strip()]
        filled = []
        for p in paragraphs:
            t = super()._rich_fill_text(p, width, indent)
            t.rstrip()   # (in place)
            filled.append(t)
        return r.Text("\n\n").join(filled) + "\n\n"


def add_help(group, detailed=None):
    """ -h / --help; for a program with a detailed help menu too, `detailed` is the help text of its
    -H / --detailed-help, which is listed right after (the program's main() prints that menu) """
    group.add_argument(
        "-h",
        "--help",
        action = "help",
        help = wrap_help("Show concise help message" if detailed else "Show help message")
    )
    if detailed:
        group.add_argument(
            "-H",
            "--detailed-help",
            action = "store_true",
            help = detailed
        )

class VersionAction(argparse.Action):
    def __init__(self, option_strings, dest, **kwargs):
        super().__init__(option_strings, dest, nargs=0, **kwargs)

    def __call__(self, parser, namespace, values, option_string=None):
        from bit.modules.general import report_version
        report_version()
        parser.exit()

def add_version_arg(group):
    group.add_argument(
        "-v",
        "--version",
        action = VersionAction,
        help = wrap_help("Show bit version")
    )

def add_force(group):
    group.add_argument(
        "-F",
        "--force-overwrite",
        help = wrap_help("Replace this program's earlier outputs if they already exist (nothing else in the output directory is removed)"),
        action = "store_true",
    )

def add_seed(group):
    group.add_argument(
        "-s",
        "--seed",
        metavar="<INT>",
        help="Set the random seed if wanting control over the random number generator (default: None)",
        type=int,
        default=None,
    )

def add_common_snakemake_arguments(group, hidden=False):
    """ hidden: the arguments still parse, but aren't listed in the help menu """

    def shown(text):
        return argparse.SUPPRESS if hidden else wrap_help(text)

    group.add_argument(
        "-j",
        "--jobs",
        help = shown("Max number of jobs to run in parallel (default: 10)"),
        metavar = "<NUM>",
        action = "store",
        default = 10,
        type = int,
    )

    group.add_argument(
        "--rerun-incomplete",
        help = shown("Re-run jobs whose outputs are marked as incomplete (e.g., from a crashed run)"),
        action = "store_true",
    )

    group.add_argument(
        "--dry-run",
        help = shown("Do not execute anything, only show what would be done"),
        action = "store_true",
    )

def reconstruct_invocation(parser, args):
    """
    This is a helper for capturing the executed command-line (including default args) for logging.
    """
    cmd = [sys.executable, sys.argv[0]]

    # handling if there is a subcommand
    sub = getattr(args, "subcommand", None)
    if sub:
        cmd.append(sub)

    # gathering all actions
    all_actions = list(parser._actions)
    # including subparsers if they exist
    for a in parser._actions:
        if isinstance(a, argparse._SubParsersAction):
            subpar_action = a
            break
    else:
        subpar_action = None

    if sub and subpar_action:
        all_actions += subpar_action.choices[sub]._actions

    # walking through and getting settings for each item
    for action in all_actions:
        # skip help, the subparsers action itself, and version (an exiting flag,
        # never a real run parameter — avoids a noisy "--version None" in logs)
        if isinstance(action, (argparse._HelpAction,
                               argparse._SubParsersAction,
                               argparse._VersionAction,
                               VersionAction)):
            continue

        # named parameters handled here
        if action.option_strings:
            val = getattr(args, action.dest, None)
            if isinstance(action, argparse._StoreTrueAction):
                if val: cmd.append(action.option_strings[-1])
                continue
            if isinstance(action, argparse._StoreFalseAction):
                if not val: cmd.append(action.option_strings[-1])
                continue

            flag = next((o for o in action.option_strings if o.startswith("--")),
                        action.option_strings[0])

            # this little bit deals with cases where the value is a list or tuple
            if isinstance(val, (list, tuple)):
                for v in val:
                    cmd.append(flag)
                    cmd.append(str(v))
            else:
                cmd.append(flag)
                cmd.append(str(val))

        # positional parameters handled here
        else:
            val = getattr(args, action.dest, None)
            if val is None:
                continue
            if isinstance(val, (list, tuple)):
                cmd.extend(str(v) for v in val)
            else:
                cmd.append(str(val))

    return shlex.join(cmd)


def wrap_help(text, margin=30):
    term_width = shutil.get_terminal_size((80, 24)).columns
    help_width = max(10, term_width - margin)
    cleaned_text = " ".join(text.split())

    return textwrap.fill(cleaned_text, width=help_width)


def wrap_multiline_help(text, margin=30):
    term_width = shutil.get_terminal_size((80, 24)).columns
    help_width = max(10, term_width - margin)

    wrapped_lines = []

    for line in text.splitlines():
        # Separate the leading spaces from the actual text using regex
        match = re.match(r"^(\s*)(.*)$", line)
        lead = match.group(1)
        body = match.group(2)

        # If the line is empty, just keep the whitespace and move on
        if not body:
            wrapped_lines.append(lead)
            continue

        # Wrap the text, applying the extracted leading spaces to every new line it creates
        wrapped = textwrap.fill(
            body,
            width=help_width,
            initial_indent=lead,
            subsequent_indent=lead,
            break_on_hyphens=False
        )
        wrapped_lines.append(wrapped)

    return "\n".join(wrapped_lines)