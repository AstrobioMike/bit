#!/usr/bin/env python
"""
docs/update-program-params.py [--check]: refreshes the parameter tables of docs/programs.md from
bit's own argument parsers, so they can't drift from the help menus.

Each table sits between a pair of marker comments naming the command it belongs to, e.g.:

    <!-- params: bit fasta calc-gc -->
    ...table(s), rewritten by this script...
    <!-- /params -->

Everything outside the markers is hand-written and left alone. To document a new program, add its
section to docs/programs.md with an empty pair of markers and run this. Every parameter is listed,
including those only shown in a program's detailed help (-H); -h, -H and -v are left out, as they
are the same everywhere and covered at the top of the page.

Needs bit importable (e.g. run it in the bit-dev environment). With --check, nothing is written and
the exit status is 1 if the page is out of date.
"""

import argparse
import importlib
import inspect
import re
import sys
from pathlib import Path

from bit.cli.bit import SUBCOMMAND_MAP

PAGE = Path(__file__).resolve().parent / "programs.md"
MARKER = re.compile(r"(<!-- params: bit ([^>]+?) -->\n)(.*?)(<!-- /params -->)", re.DOTALL)
SKIPPED_FLAGS = {"-h", "--help", "-H", "--detailed-help", "-v", "--version"}


def get_parser(path):
    """ the parser of e.g. ["fasta", "calc-gc"], built as its detailed help (-H) is where there is one """
    module = importlib.import_module(SUBCOMMAND_MAP[path[0]])
    if "show_fine" in inspect.signature(module.build_parser).parameters:
        parser = module.build_parser(show_fine=True)
    elif hasattr(module, "command_build_parser"):      # a packaged workflow run as its own command
        parser = module.command_build_parser(module.NAME, show_fine=True)
    else:
        parser = module.build_parser()
    for name in path[1:]:
        subparsers = next(a for a in parser._actions if isinstance(a, argparse._SubParsersAction))
        parser = subparsers.choices[name]
    return parser


def escape_cell(text):
    """ keeps help text from being read as Markdown/HTML in a table cell (code spans are left as they are) """
    parts = re.split(r"(`[^`]*`)", " ".join(text.split()))
    for i in range(0, len(parts), 2):
        parts[i] = (parts[i].replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
                            .replace("*", "\\*").replace("|", "\\|"))
    return "".join(parts)


def describe(parser, action):
    if not action.help:
        return ""
    values = dict(vars(action), prog=parser.prog)
    if values.get("choices") is not None:
        values["choices"] = ", ".join(str(c) for c in values["choices"])
    return escape_cell(action.help % values)


def invocation(action):
    formatter = argparse.HelpFormatter("bit")
    if not action.option_strings:
        return formatter._format_args(action, action.dest).strip("[]")   # (optional when stdin is taken)
    flags = ", ".join(action.option_strings)
    if action.nargs == 0:
        return flags
    return f"{flags} {formatter._format_args(action, action.dest.upper())}"


def render(path):
    parser = get_parser(path)
    blocks = []
    for group in parser._action_groups:
        rows = []
        for action in group._group_actions:
            if isinstance(action, argparse._SubParsersAction) or action.help == argparse.SUPPRESS:
                continue
            if SKIPPED_FLAGS.intersection(action.option_strings):
                continue
            rows.append(f"| `{invocation(action)}` | {describe(parser, action)} |")
        if not rows:
            continue
        title = {"options": "Optional Parameters", "positional arguments": "Required Parameters"}.get(
            group.title, group.title)
        blocks.append(f"**{title.rstrip(':')}**\n\n| Parameter | Description |\n| --- | --- |\n" + "\n".join(rows))
    return "\n\n".join(blocks) + "\n" if blocks else ""


def main():
    check = "--check" in sys.argv[1:]
    text = PAGE.read_text()
    new_text = MARKER.sub(lambda m: m.group(1) + render(m.group(2).split()) + m.group(4), text)
    if new_text == text:
        print(f"{PAGE.name}: parameter tables are up to date")
        return
    if check:
        sys.exit(f"{PAGE.name}: parameter tables are out of date; run docs/update-program-params.py")
    PAGE.write_text(new_text)
    print(f"{PAGE.name}: parameter tables updated")


if __name__ == "__main__":
    main()
