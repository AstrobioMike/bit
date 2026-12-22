import os
import re
import shutil
import sys
import textwrap
import csv
import subprocess
from importlib.resources import files
from contextlib import contextmanager
import itertools
import threading
import time
import socket
from pathlib import Path
from importlib.metadata import version
import urllib.request
import urllib.error
# tqdm and pyarrow are imported where used, keeping them off the startup path
# of every subcommand that imports this module


def get_package_path(rel_path = ""):
    return os.path.join(files("bit") / rel_path)


def color_text(text, color = 'green'):
    tty_colors = {
        'green' : '\033[0;32m%s\033[0m',
        'orange': '\033[38;5;208m%s\033[0m',
        'red' : '\033[0;31m%s\033[0m',
        'teal' : '\033[0;36m%s\033[0m',
        'yellow' : '\033[0;33m%s\033[0m'
    }

    if sys.stdout.isatty() and color not in (None, "none"):
        return tty_colors[color] % text
    else:
        return text


def wprint(text, width = 80, initial_indent = "  ",
           subsequent_indent = "  "):
    print(textwrap.fill(text, width = width, initial_indent = initial_indent,
          subsequent_indent = subsequent_indent, break_on_hyphens = False))


def report_message(message, color = "yellow", width = 80,
                   initial_indent = "  ", subsequent_indent = "  ",
                   join = True, leading_newline = True, trailing_newline = False):

    if leading_newline:
        print("")

    if join:
        message = " ".join(message.split())

    wrapped = textwrap.fill(
        message,
        width = width,
        initial_indent = initial_indent,
        subsequent_indent = subsequent_indent,
        break_on_hyphens = False,
    )

    print(color_text(wrapped, color))

    if trailing_newline:
        print("")


def report_failure(message="", color = "red"):
    if message:
        print("")
        wprint(color_text(message, color))
    else:
        print("")
    print("\nExiting for now :(\n")
    sys.exit(1)


def log_command_run(full_cmd_executed, log_dir, log_file = None):
    if log_file is None:
        log_file = Path(log_dir) / "command-execution-info.txt"
    else:
        log_file = Path(log_file)
    with log_file.open("w") as f:
        f.write(f"bit version: v{version('bit')}\n\n")
        f.write(f"Rendered command:\n{full_cmd_executed}\n\n")


def check_files_are_found(paths_list):
    for path in paths_list:
        if not Path(path).is_file():
            print(f"\n    We were not able to find the input file: {path}")
            notify_premature_exit()


def is_fastq(path):
    """ True if a (possibly gzipped) read file's first record is fastq, False if fasta; an empty file counts as fastq """
    import gzip
    opener = gzip.open if is_gzipped(path) else open
    with opener(path, "rt") as f:
        for line in f:
            if line.strip():
                return line.startswith("@")
    return True


def check_read_files(read_1, read_2=None):
    """ Exits with a message if the read files aren't there, if both mates are the same file, or if one mate is
    fasta and the other fastq """
    check_files_are_found([read_1] + ([read_2] if read_2 else []))
    if not read_2:
        return
    if os.path.realpath(read_1) == os.path.realpath(read_2):
        print(f"\n    The same file was given for both read files: {read_1}")
        notify_premature_exit()
    if is_fastq(read_1) != is_fastq(read_2):
        print("\n    The two read files are in different formats (one fasta, one fastq); they need to be the same.")
        notify_premature_exit()


def read_file_problem(error):
    """ The message to print for an error raised while reading input reads: a cut-off or damaged gzip gets a plain
    explanation, anything else (truncated records, mismatched mates, unreadable formats) is printed as raised """
    if any(s in str(error) for s in ("deflate stream", "gzip header", "invalid block type", "invalid stored block",
                                     "invalid distance", "incorrect header check", "corrupt deflate")):
        return (f"A gzipped input file couldn't be read through to its end ({error}); it may be incomplete or "
                "damaged.")
    return str(error)


def is_protected_dir(path):
    """
    True if removing `path` would take out the current working directory, any directory
    containing it, the user's home directory, or the filesystem root. Symlinks are resolved.
    """
    target = Path(path).resolve()
    cwd = Path.cwd().resolve()
    return (target == cwd
            or target in cwd.parents
            or target == Path.home().resolve()
            or target == Path(target.anchor))


def _refuse_force_overwrite(headline, explanation):
    print(f"\n    {color_text(headline, 'yellow')}")
    print("\n" + textwrap.fill(" ".join(explanation.split()), width=90, initial_indent="    ",
                               subsequent_indent="    ", break_on_hyphens=False, break_long_words=False))
    notify_premature_exit()


def _is_bit_run_record(path):
    """ whether `path` is the record of the command run that bit writes into an output directory """
    try:
        with open(path) as f:
            return f.readline().startswith("bit version:")
    except (OSError, UnicodeDecodeError):
        return False


def remove_previous_outputs(output_dir, outputs, run_record, inputs=(), files_only=False):
    """
    What `-F/--force-overwrite` does to an output directory that already exists: removes the
    files and subdirectories the program itself writes there (`outputs`, names within
    `output_dir`, covering everything it can write whatever its settings), and nothing else.
    The directory itself and anything else in it are left as they are.

    Stops without removing anything if:
      - `output_dir` is the current directory, a directory containing it, the home directory or the filesystem root
        (is_protected_dir), unless `files_only`: the program only writes files named by its prefix (e.g.,
        `-o . -O sample1`), so removing them there is fine;
      - one of the `inputs` is among what would be removed, inside it, or a directory holding it;
      - one of `outputs` is there as a subdirectory with something in it, but the directory doesn't hold the record
        of an earlier run of the program (`run_record`, the file log_command_run writes): the
        subdirectory would be removed with everything in it, so it has to be bit's own.
    """
    out = Path(output_dir)
    if not out.is_dir():
        return

    present = [out / name for name in sorted(set(outputs)) if os.path.lexists(out / name)]
    dirs = [p for p in present if p.is_dir() and not p.is_symlink()]

    if is_protected_dir(out) and not files_only:
        _refuse_force_overwrite(
            f"Not overwriting in the output directory: {output_dir}",
            "This is the current directory, a directory containing it, or your home directory, and "
            "`-F/--force-overwrite` removes earlier outputs from the output directory. "
            "Please specify a dedicated output directory.")

    def among_removed(path):
        given = Path(path).resolve()
        for p in present:
            # (a symlink is removed itself, so only what it is matters, not where it points)
            removed = p.parent.resolve() / p.name
            if given == removed or given in removed.parents or (p in dirs and removed in given.parents):
                return True
        return False

    hit = [str(p) for p in inputs if p and among_removed(p)]
    if hit:
        _refuse_force_overwrite(
            f"Not overwriting in the output directory: {output_dir}",
            f"`-F/--force-overwrite` would remove input given to this run ({', '.join(hit)}). "
            "Please specify a different output directory or prefix.")

    subdirs = [p for p in dirs if any(p.iterdir())]
    if subdirs and not _is_bit_run_record(out / run_record):
        names = ", ".join(f"{p.name}/" for p in subdirs)
        _refuse_force_overwrite(
            f"Not overwriting in the output directory: {output_dir}",
            f"It holds {names}, which `-F/--force-overwrite` would remove with everything inside, but "
            f"not the record of an earlier run ({run_record}), so that may not be bit's output. "
            "Please remove it yourself or specify a different output directory.")

    for p in present:
        if p.is_dir() and not p.is_symlink():
            shutil.rmtree(p)
        else:
            p.unlink()


def check_if_output_dir_exists(output_dir, force_overwrite=False, outputs=(), run_record="command-execution-info.txt",
                               inputs=()):
    """
    Stops if `output_dir` exists and already holds any of this run's output names (`outputs`, or
    `run_record`), unless `force_overwrite`: then the program's own earlier outputs are removed from it
    (see remove_previous_outputs), and anything else there is kept. An existing directory holding none
    of them (e.g., another output prefix's run) is used as it is, unless it's the current directory, one
    holding it, home or the root. Without `outputs`, any existing directory stops the run unless forced.
    """
    if os.path.lexists(output_dir) and not Path(output_dir).is_dir():
        print(f"\n    {color_text(f'The output directory given is an existing file: {output_dir}', 'yellow')}")
        print("\n    Please specify a different output directory.")
        notify_premature_exit()
    if Path(output_dir).is_dir():
        # (the current directory, one holding it, home and the root are still never written into without -F)
        if outputs and not is_protected_dir(Path(output_dir)) and \
                not any(os.path.lexists(Path(output_dir) / name) for name in [*outputs, run_record]):
            return
        if not force_overwrite:
            print(f"\n    {color_text(f'Output directory already exists: {output_dir}', 'yellow')}")
            print("\n    Please specify a different output directory or add the `-F/--force-overwrite` flag"
                  "\n    (which replaces this program's own earlier outputs there, and leaves anything else).")
            notify_premature_exit()
        remove_previous_outputs(output_dir, outputs, run_record, inputs)


def notify_premature_exit(exit_code=1):
    print("\n  Exiting for now :(\n", file=sys.stderr)
    sys.exit(exit_code)


def tee(msg, log_path, end="\n"):
    ANSI_ESCAPE = re.compile(r'\x1B\[[0-?]*[ -/]*[@-~]')
    print(msg, end=end, file=sys.stdout)
    clean = ANSI_ESCAPE.sub('', msg)
    with open(log_path, "a") as f:
        f.write(clean + end)


def is_gzipped(file_path):
    with open(file_path, 'rb') as test_f:
        return test_f.read(2) == b'\x1f\x8b'


class _TooSlow(Exception):
    def __init__(self, mbps):
        self.mbps = mbps
        super().__init__(f"too slow: {mbps:.2f} MB/s")


def download_with_tqdm(url, target, filename=None, urlopen=False, leave=True,
                       retries=True, attempts=6, retry_wait=3,
                       speed_gate=False, min_mbps=2.0, probe_seconds=5.0,
                       probe_timeout=30):
    """
    Download `url` to `filename`, showing a tqdm progress bar, with optional
    transient-error retries and optional speed-gated route rerolling. Both are
    handled by a single unified attempt loop sharing one `attempts` budget.

    `target` is the tqdm bar label (desc); `filename` is the destination path.

    retries=True (default): transient failures (timeouts, connection resets,
    transient HTTP/URL errors) are retried up to `attempts` times, waiting
    `retry_wait` seconds between tries. A 404 is never retried (raised at once).
    Set retries=False for a single-shot download that raises on any error.

    speed_gate=False (default): don't judge throughput. speed_gate=True: GitHub
    release assets are served from a CDN whose per-connection throughput varies
    by edge node; a slow connection tends to stay slow, and reconnecting often
    lands on a faster edge. With the gate on, non-final attempts measure
    throughput over an initial `probe_seconds` window and, if it's below
    `min_mbps`, abort and reconnect to reroll the route. The final attempt
    accepts whatever speed it gets and runs to completion, so a persistently
    slow network still succeeds.

    On success returns the downloaded path (so callers can hand it straight to
    pandas etc.). `urlopen=True` short-circuits and returns the response object.

    Raises the last underlying error if every attempt fails.
    """
    if urlopen:
        opener = urllib.request.build_opener()
        opener.addheaders = [('User-Agent', 'curl/8.0')]
        urllib.request.install_opener(opener)
        return urllib.request.urlopen(url)

    # a single attempt if retries are off
    if not retries:
        attempts = 1

    floor_bytes_per_s = (min_mbps * 1024 * 1024) if speed_gate else 0.0
    last_err = None

    for attempt in range(1, attempts + 1):
        is_final = (attempt == attempts)
        # enforce the speed floor only on non-final attempts (and only if gated)
        floor = 0.0 if is_final else floor_bytes_per_s

        try:
            _stream_once(url, filename, target, leave, floor,
                         probe_seconds, connect_timeout=probe_timeout)
            if leave:
                sys.stderr.write("\n")
            return filename

        except _TooSlow as e:
            # performance failure: reroll immediately, no wait
            last_err = e
            report_message(
                f"that was a slow route (try {attempt}/{attempts - 1}), trying to get a faster one...",
                "yellow", initial_indent="          ", subsequent_indent="          ",
                width=90)
            print()
            continue

        except urllib.error.HTTPError as err:
            # a definitive 404 is never worth retrying
            if err.code == 404:
                raise
            last_err = err
            if is_final:
                raise
            wprint(color_text(
                f"    download failed (attempt {attempt}/{attempts}); retrying...",
                "yellow"))
            time.sleep(retry_wait)
            continue

        except (urllib.error.URLError, socket.timeout, TimeoutError,
                ConnectionError, OSError) as err:
            # transient network failure: wait, then retry
            last_err = err
            if is_final:
                raise
            wprint(color_text(
                f"    download failed (attempt {attempt}/{attempts}); retrying...",
                "yellow"))
            time.sleep(retry_wait)
            continue

    if last_err:
        raise last_err


def _stream_once(url, filename, desc, leave, floor_bytes_per_s,
                 probe_seconds, connect_timeout=30):
    """
    Stream url->filename with a tqdm bar. The bar's total is resolved from the
    download response's own Content-Length header (no separate probe request),
    so a bounded bar shows whenever the server reports a length, and a slow
    route isn't paid for twice. If floor_bytes_per_s > 0, measure throughput
    over the first `probe_seconds` and raise _TooSlow if under floor.
    `connect_timeout` bounds the connect/read so a stalled server surfaces as a
    transient error rather than hanging. Network/HTTP errors propagate to the
    caller's attempt loop.
    """
    chunk = 1024 * 256  # 256 KB reads
    start = time.monotonic()
    probed = False
    req = urllib.request.Request(url, headers={'User-Agent': 'curl/8.0'})
    # Write to a temp file alongside the destination and atomically rename into
    # place only on a fully successful read, so an interrupted download (network
    # drop, Ctrl-C, _TooSlow on the final attempt, process kill) never leaves a
    # truncated file at `filename` that a later "does it exist" check would
    # mistake for a complete download.
    from tqdm import tqdm # type: ignore

    tmp = f"{filename}.part"
    try:
        with urllib.request.urlopen(req, timeout=connect_timeout) as resp, open(tmp, "wb") as out, \
             tqdm(unit='B', unit_scale=True, unit_divisor=1024, miniters=1,
                  desc=desc, ncols=90, leave=leave, total=None) as bar:
            cl = resp.headers.get("Content-Length")
            total = int(cl) if cl else None
            if total is not None:
                bar.total = total
                bar.refresh()
            downloaded = 0
            while True:
                buf = resp.read(chunk)
                if not buf:
                    break
                out.write(buf)
                downloaded += len(buf)
                if total is not None:
                    bar.update(min(downloaded, total) - bar.n)
                else:
                    bar.update(len(buf))
                if floor_bytes_per_s > 0 and not probed:
                    elapsed = time.monotonic() - start
                    if elapsed >= probe_seconds:
                        probed = True
                        rate = downloaded / elapsed if elapsed > 0 else 0.0
                        if rate < floor_bytes_per_s:
                            bar.close()
                            raise _TooSlow(rate / (1024 * 1024))
            if total is not None and bar.n < total:
                bar.update(total - bar.n)
        os.replace(tmp, filename)
    except BaseException:
        # BaseException so Ctrl-C (KeyboardInterrupt) also cleans up the partial
        try:
            os.remove(tmp)
        except OSError:
            pass
        raise


def attempt_to_make_dir(dir_path):
    try:
        os.makedirs(dir_path, exist_ok=True)
    except Exception as e:
        report_failure(f"Failed to create directory '{dir_path}' with the following error:\n{e}")


def sniff_delimiter(line):

    try:
        dialect = csv.Sniffer().sniff(line, delimiters='\t,|; ')
        return dialect.delimiter
    except csv.Error:
        return None


def colnames(args):

    input_source = args.input_file
    if hasattr(input_source, "readline"):
        header_line = input_source.readline().rstrip('\n\r')
    else:
        with open(input_source) as f:
            header_line = f.readline().rstrip('\n\r')

    if not header_line:
        print("  File appears to be empty.", file=sys.stderr)
        sys.exit(1)

    delimiter = sniff_delimiter(header_line)
    if delimiter is None:
        print(f"\n  {color_text('Could not detect a delimiter :(', 'yellow')}")
        print("\n  But here's the first line:")
        print(f"    {header_line}")
        print()
        sys.exit(1)

    columns = header_line.split(delimiter)

    width = len(str(len(columns)))

    for i, name in enumerate(columns, 1):
        print(f"  {i:>{width}}  {name}")


def report_version():

    from datetime import datetime
    from importlib.metadata import version

    ver = f"v{version('bit')}"
    print()
    print(f"{' ' * 33} bit {color_text(ver, 'green')}")
    print(f"{' ' * 25} github.com/AstrobioMike/bit\n")

    print("    If you happen to find this toolset useful in your work, please be sure to")
    print("    cite it :)\n")

    print("  Lee M. bit: a multipurpose collection of bioinformatics tools. F1000Research 2022, 11:122")
    print("  https://doi.org/10.12688/f1000research.79530.1\n")

    today = datetime.today().strftime('%A')
    signoff = f"Happy {today} :)"
    print(f"{'':>51}{color_text(signoff,'green')}\n")


@contextmanager
def spinner(in_progress_msg, complete_msg, indent="    "): # pragma: no cover
    """
    Show a spinner while a block runs, report elapsed time only if >= 60 s
    """
    done = threading.Event()
    elapsed = [0.0]

    def spin():
        for char in itertools.cycle("⠋⠙⠹⠸⠼⠴⠦⠧⠇⠏"):
            if done.is_set():
                break
            sys.stderr.write(f"\r{indent}{char} {in_progress_msg}")
            sys.stderr.flush()
            time.sleep(0.1)
        if elapsed[0] >= 60:
            mins, secs = divmod(int(elapsed[0]), 60)
            time_str = f"(took ~{mins} min and {secs} sec)"
        else:
            time_str = ""
        # (padded to cover what's left of the in-progress message when that's the longer one)
        done_msg = f"{complete_msg}{time_str}"
        pad = " " * (max(0, len(in_progress_msg) - len(done_msg)) + 10)
        sys.stderr.write(f"\r{indent}✔ {done_msg}{pad}\n")
        sys.stderr.flush()
        time.sleep(0.1)

    t = threading.Thread(target=spin)
    t.start()
    start_time = time.monotonic()
    try:
        yield
    finally:
        elapsed[0] = time.monotonic() - start_time
        done.set()
        t.join()


@contextmanager
def transient_spinner(in_progress_msg, indent="    "): # pragma: no cover
    """
    Show a spinner while a block runs, then erase it
    """
    done = threading.Event()
    clear_line = "\r\033[K"  # carriage return + clear to end of line

    # if stderr isn't a terminal (redirected to a file/pipe), ANSI cursor codes
    # would just be written as literal garbage, so skip the spinner entirely
    if not sys.stderr.isatty():
        yield
        return

    def spin():
        # open a line below whatever is already on screen (e.g. a tqdm bar)
        sys.stderr.write("\n")
        sys.stderr.flush()
        for char in itertools.cycle("⠋⠙⠹⠸⠼⠴⠦⠧⠇⠏"):
            if done.is_set():
                break
            sys.stderr.write(f"\r{indent}{char} {in_progress_msg} \033[K")
            sys.stderr.flush()
            time.sleep(0.1)
        # erase the spinner line and move the cursor back up to the bar's line
        sys.stderr.write(f"{clear_line}\033[1A")
        sys.stderr.flush()

    t = threading.Thread(target=spin)
    t.start()
    try:
        yield
    finally:
        done.set()
        t.join()


def sort_bam_file(bam_file): # pragma: no cover
    """ writes a coordinate-sorted copy of the bam beside it (<name>.sorted.bam) and returns its path """

    stem = bam_file[:-4] if bam_file.endswith(".bam") else bam_file
    sorted_bam = stem + ".sorted.bam"
    report_message("Sorting BAM file...")
    with spinner("", ""):
        subprocess.run(["samtools", "sort", "-@", "4", "-o", sorted_bam, bam_file], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    return sorted_bam


def check_bam_file_is_indexed(bam_file): # pragma: no cover

    header_result = subprocess.run(
        ["samtools", "view", "-H", bam_file],
        capture_output=True, text=True
    )
    is_sorted = any(
        "SO:coordinate" in line
        for line in header_result.stdout.splitlines()
        if line.startswith("@HD")
    )

    sorted_for_you = False
    if not is_sorted:

        message = """
                    We're sorting and indexing the BAM for you. Why? Because it's common courtesy.
                    All the programs that don't do this for us when it's needed are just big jerks!
                    """

        report_message(message, color="orange", initial_indent="    ", subsequent_indent="    ")

        bam_file = sort_bam_file(bam_file)
        sorted_for_you = True

    if not Path(bam_file + ".bai").is_file():
        if not sorted_for_you:
            message = """
                      We're indexing the BAM for you. Why? Because it's common courtesy.
                      All the programs that don't do this for us when it's needed are just big jerks!
                      """

            report_message(message, color="orange", initial_indent="    ", subsequent_indent="    ")

        report_message("Indexing BAM file...")
        with spinner("", ""):
            subprocess.run(["samtools", "index", "-@", "4", bam_file], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

    return bam_file


def atomic_write_text(path, write_fn, encoding="utf-8"):
    """
    Write text through `<path>.part` and rename into place, so an interrupted write
    never leaves a truncated file looking like a complete one.
    """
    tmp = f"{path}.part"
    try:
        with open(tmp, "w", encoding=encoding) as f:
            write_fn(f)
            f.flush()
            os.fsync(f.fileno())
        os.replace(tmp, path)
    except BaseException:
        # BaseException so Ctrl-C (KeyboardInterrupt) also cleans up the partial
        try:
            os.remove(tmp)
        except OSError:
            pass
        raise


def write_table_tsv(table, out_path):
    """
    Write a pyarrow Table to a TSV, atomically

    """
    import pyarrow as pa # type: ignore
    import pyarrow.csv as pacsv # type: ignore

    table = table.combine_chunks()

    tmp = f"{out_path}.part"
    try:
        try:
            with open(tmp, "wb") as out:
                out.write(("\t".join(table.column_names) + "\n").encode())
                pacsv.write_csv(
                    table, out,
                    write_options=pacsv.WriteOptions(delimiter="\t",
                                                     include_header=False,
                                                     quoting_style="none"))
        except pa.ArrowInvalid:
            # a value carries a structural character; pandas quotes it instead
            table.to_pandas().to_csv(tmp, sep="\t", index=False)
        os.replace(tmp, out_path)
    except BaseException:
        # BaseException so Ctrl-C also cleans up the partial file
        try:
            os.remove(tmp)
        except OSError:
            pass
        raise


def write_accessions(out_path, accessions):
    """
    Write an accession list, one per line, atomically. Shared by every
    get-accs-from-* surface so they can't drift in how the file is produced.
    """
    def _write(f):
        for acc in accessions:
            f.write(str(acc) + "\n")

    atomic_write_text(out_path, _write)


def linguistic_complexity(seq, k=3):
    """
    we get the ratio of observed unique k-mers to the max possible unique k-mers in the seq
    (used to flag low-complexity sequences, e.g., by cov-analyzer and find-overrep-seqs)
    """
    seq = seq.upper()
    n = len(seq)
    if n < k:
        return 0.0
    observed = len({seq[i:i + k] for i in range(n - k + 1)})
    max_possible = min(n - k + 1, 4 ** k)
    return observed / max_possible


def full_prefix(output_prefix):
    """ an output prefix as it goes on the file names: a '-' is added unless it already ends in '-' or '_' """
    if output_prefix and not output_prefix.endswith(("-", "_")):
        return output_prefix + "-"
    return output_prefix
