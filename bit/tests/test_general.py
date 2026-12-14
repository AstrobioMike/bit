import os
import sys
import gzip
import socket
import urllib.error
from unittest import mock
import pytest # type: ignore
import bit.modules.general as general_mod
from bit.modules.general import (tee, report_failure, color_text, wprint,
                                 report_message, check_files_are_found,
                                 check_if_output_dir_exists, is_protected_dir,
                                 notify_premature_exit,
                                 is_gzipped, sniff_delimiter, colnames,
                                 log_command_run, report_version,
                                 download_with_tqdm, _TooSlow)


def test_tee_removes_ansi_and_logs(tmp_path):

    log_path = tmp_path / "test.log"
    msg_with_color = "\033[1mBold text\033[0m and normal"

    with mock.patch("sys.stdout", new_callable=mock.MagicMock()) as mock_stdout:
        tee(msg_with_color, log_path)

    calls = [mock.call(msg_with_color), mock.call("\n")]
    mock_stdout.write.assert_has_calls(calls)

    logged = log_path.read_text()
    assert "Bold text and normal" in logged
    assert "\033" not in logged

    log_path.unlink()
    tee("No newline", log_path, end="")
    assert log_path.read_text() == "No newline"


def test_report_failure_output_and_exit(capsys):

    with pytest.raises(SystemExit) as e:
        report_failure("Test error message", color="red")

    assert e.value.code == 1
    captured = capsys.readouterr()
    assert "Test error message" in captured.out
    assert "Exiting for now :(" in captured.out


def test_color_text_wraps_when_tty(monkeypatch):

    monkeypatch.setattr(sys.stdout, "isatty", lambda: True)
    out = color_text("hello", "red")
    assert "hello" in out
    assert out.startswith("\033")          # ANSI prefix applied
    assert out.endswith("\033[0m")


def test_color_text_plain_when_not_tty(monkeypatch):

    monkeypatch.setattr(sys.stdout, "isatty", lambda: False)
    assert color_text("hello", "red") == "hello"


def test_color_text_none_color_is_plain(monkeypatch):

    monkeypatch.setattr(sys.stdout, "isatty", lambda: True)
    assert color_text("hello", "none") == "hello"


def test_wprint_indents_and_wraps(capsys):

    wprint("word " * 40, width=40)
    out = capsys.readouterr().out
    assert out.startswith("  ")                       # initial indent
    assert all(len(line) <= 40 for line in out.splitlines())


def test_report_message_collapses_whitespace(capsys):

    report_message("a    b\n   c", color="none", leading_newline=False)
    out = capsys.readouterr().out
    assert "a b c" in out


def test_report_message_leading_and_trailing_newlines(capsys):

    report_message("hi", color="none", leading_newline=True, trailing_newline=True)
    out = capsys.readouterr().out
    assert out.startswith("\n")
    assert out.endswith("\n\n")


def test_check_files_are_found_passes_for_existing(tmp_path):

    f = tmp_path / "exists.txt"
    f.write_text("x")
    # should not raise / exit
    check_files_are_found([str(f)])


def test_check_files_are_found_exits_on_missing(tmp_path, capsys):

    missing = tmp_path / "nope.txt"
    with pytest.raises(SystemExit) as e:
        check_files_are_found([str(missing)])
    assert e.value.code == 1
    assert "not able to find" in capsys.readouterr().out


def test_check_if_output_dir_exists_no_force_exits(tmp_path, capsys):

    d = tmp_path / "outdir"
    d.mkdir()
    with pytest.raises(SystemExit) as e:
        check_if_output_dir_exists(str(d), force_overwrite=False)
    assert e.value.code == 1
    assert "already exists" in capsys.readouterr().out


OUTPUTS = ["summary.txt", "reads", "command-execution-info.txt"]


def _earlier_run(d, record=True):
    """ an output dir as an earlier run left it, plus a file and a directory of the user's own """
    (d / "reads").mkdir(parents=True)
    (d / "reads" / "a.fastq.gz").write_text("old")
    (d / "summary.txt").write_text("old")
    if record:
        (d / "command-execution-info.txt").write_text("bit version: v0\n\nRendered command:\nbit x\n")
    (d / "my-notes.txt").write_text("mine")
    (d / "my-dir").mkdir()
    (d / "my-dir" / "keep.txt").write_text("mine")


def test_check_if_output_dir_exists_force_removes_only_the_programs_outputs(tmp_path):

    d = tmp_path / "outdir"
    _earlier_run(d)
    check_if_output_dir_exists(str(d), force_overwrite=True, outputs=OUTPUTS)
    # the directory and everything the program doesn't write are still there
    assert sorted(p.name for p in d.iterdir()) == ["my-dir", "my-notes.txt"]
    assert (d / "my-notes.txt").read_text() == "mine"
    assert (d / "my-dir" / "keep.txt").read_text() == "mine"


def test_check_if_output_dir_exists_force_with_no_known_outputs_removes_nothing(tmp_path):

    d = tmp_path / "outdir"
    _earlier_run(d)
    before = sorted(str(p) for p in d.rglob("*"))
    check_if_output_dir_exists(str(d), force_overwrite=True)
    assert sorted(str(p) for p in d.rglob("*")) == before


def test_force_overwrite_keeps_a_subdirectory_that_may_not_be_bits(tmp_path, capsys):

    # a directory named like an output, but no record of a bit run beside it: refused, nothing removed
    d = tmp_path / "outdir"
    _earlier_run(d, record=False)
    with pytest.raises(SystemExit) as e:
        check_if_output_dir_exists(str(d), force_overwrite=True, outputs=OUTPUTS)
    assert e.value.code == 1
    out = " ".join(capsys.readouterr().out.split())
    assert "Not overwriting" in out and "reads/" in out
    assert (d / "reads" / "a.fastq.gz").read_text() == "old"
    assert (d / "summary.txt").read_text() == "old"

    # a file that only has the record's name doesn't count
    (d / "command-execution-info.txt").write_text("my own notes\n")
    with pytest.raises(SystemExit):
        check_if_output_dir_exists(str(d), force_overwrite=True, outputs=OUTPUTS)
    assert (d / "reads" / "a.fastq.gz").exists()

    # without subdirectories with anything in them, the same-named files are simply replaced
    (d / "reads" / "a.fastq.gz").unlink()
    check_if_output_dir_exists(str(d), force_overwrite=True, outputs=OUTPUTS)
    assert sorted(p.name for p in d.iterdir()) == ["my-dir", "my-notes.txt"]


def test_force_overwrite_unlinks_symlinks_rather_than_following_them(tmp_path):

    mine = tmp_path / "my-reads"
    mine.mkdir()
    (mine / "keep.fastq.gz").write_text("mine")
    d = tmp_path / "outdir"
    d.mkdir()
    (d / "reads").symlink_to(mine)
    check_if_output_dir_exists(str(d), force_overwrite=True, outputs=OUTPUTS)
    assert not (d / "reads").exists()
    assert (mine / "keep.fastq.gz").read_text() == "mine"


def test_force_overwrite_refuses_to_remove_an_input(tmp_path, capsys):

    d = tmp_path / "outdir"
    _earlier_run(d)
    elsewhere = tmp_path / "refs.fa"
    elsewhere.write_text(">a\nA\n")
    before = sorted(str(p) for p in d.rglob("*"))

    # an input that is one of the outputs, inside an output subdirectory, or a directory holding outputs
    for inputs in ([str(elsewhere), str(d / "summary.txt")], [str(d / "reads" / "a.fastq.gz")], [str(d)],
                   [str(tmp_path)]):
        with pytest.raises(SystemExit) as e:
            check_if_output_dir_exists(str(d), force_overwrite=True, outputs=OUTPUTS, inputs=inputs)
        assert e.value.code == 1
        assert "would remove input given to this run" in " ".join(capsys.readouterr().out.split())
        assert sorted(str(p) for p in d.rglob("*")) == before

    # inputs elsewhere, or beside the outputs in the output dir, are no problem
    (d / "my-reads.fq").write_text("@r\nA\n+\nI\n")
    check_if_output_dir_exists(str(d), force_overwrite=True, outputs=OUTPUTS,
                               inputs=[str(elsewhere), str(d / "my-reads.fq"), str(d / "my-dir")])
    assert not (d / "summary.txt").exists() and (d / "my-reads.fq").exists()


def test_check_if_output_dir_exists_force_refuses_protected_dirs(tmp_path, monkeypatch, capsys):

    home = tmp_path / "home"
    work = home / "project" / "run"
    work.mkdir(parents=True)
    (work / "summary.txt").write_text("mine")
    (home / "summary.txt").write_text("mine")
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.chdir(work)

    # nothing is removed from the current dir, directories containing it, home, or the root
    for protected in (".", "..", str(work), str(home / "project"), str(home), "~", "/"):
        with pytest.raises(SystemExit) as e:
            check_if_output_dir_exists(os.path.expanduser(protected), force_overwrite=True, outputs=OUTPUTS)
        assert e.value.code == 1
        assert "Not overwriting" in capsys.readouterr().out
    assert (work / "summary.txt").read_text() == "mine"
    assert (home / "summary.txt").read_text() == "mine"

    # a symlink pointing at a protected dir is resolved and refused too
    link = tmp_path / "link-to-project"
    link.symlink_to(home / "project")
    with pytest.raises(SystemExit):
        check_if_output_dir_exists(str(link), force_overwrite=True, outputs=OUTPUTS)
    assert (home / "project").is_dir()

    # ordinary output dirs, inside or beside the current one, have their earlier outputs replaced
    for out in (work / "outputs", home / "project" / "other-outputs"):
        out.mkdir()
        (out / "summary.txt").write_text("old")
        (out / "sentinel.txt").write_text("x")
        check_if_output_dir_exists(str(out), force_overwrite=True, outputs=OUTPUTS)
        assert [p.name for p in out.iterdir()] == ["sentinel.txt"]


def test_check_if_output_dir_exists_refuses_an_existing_file(tmp_path, capsys):

    f = tmp_path / "out"
    f.write_text("mine")
    for force in (False, True):
        with pytest.raises(SystemExit):
            check_if_output_dir_exists(str(f), force_overwrite=force, outputs=OUTPUTS)
        assert "existing file" in capsys.readouterr().out
    assert f.read_text() == "mine"


def test_check_if_output_dir_exists_without_this_runs_outputs_needs_no_force(tmp_path, capsys):

    # e.g. another output prefix's run there: nothing of this run's would be overwritten
    d = tmp_path / "outdir"
    d.mkdir()
    (d / "s1-summary.txt").write_text("other run's")
    check_if_output_dir_exists(str(d), force_overwrite=False, outputs=OUTPUTS)   # no raise
    assert (d / "s1-summary.txt").read_text() == "other run's"
    (d / "summary.txt").write_text("this run's")
    with pytest.raises(SystemExit):
        check_if_output_dir_exists(str(d), force_overwrite=False, outputs=OUTPUTS)
    assert "already exists" in capsys.readouterr().out


def test_is_protected_dir_root(tmp_path, monkeypatch):

    monkeypatch.chdir(tmp_path)
    assert is_protected_dir("/")
    assert not is_protected_dir(tmp_path / "anything")


def test_check_if_output_dir_exists_absent_is_noop(tmp_path):

    d = tmp_path / "not_there"
    check_if_output_dir_exists(str(d), force_overwrite=False)   # no raise
    assert not d.exists()


def test_notify_premature_exit(capsys):

    with pytest.raises(SystemExit) as e:
        notify_premature_exit()
    assert e.value.code == 1
    assert "Exiting for now" in capsys.readouterr().err


def test_is_gzipped_true(tmp_path):

    f = tmp_path / "f.gz"
    with gzip.open(f, "wt") as g:
        g.write("hello")
    assert is_gzipped(str(f)) is True


def test_is_gzipped_false(tmp_path):

    f = tmp_path / "f.txt"
    f.write_text("hello")
    assert is_gzipped(str(f)) is False


@pytest.mark.parametrize("line,expected", [
    ("a\tb\tc", "\t"),
    ("a,b,c", ","),
    ("a|b|c", "|"),
])
def test_sniff_delimiter_detects(line, expected):

    assert sniff_delimiter(line) == expected


def test_sniff_delimiter_returns_none_on_failure():

    # a single token with no delimiter candidates
    assert sniff_delimiter("singletoken") is None


def test_colnames_from_path(tmp_path, capsys):

    f = tmp_path / "table.tsv"
    f.write_text("colA\tcolB\tcolC\n1\t2\t3\n")

    class Args:
        input_file = str(f)

    colnames(Args())
    out = capsys.readouterr().out
    assert "colA" in out and "colB" in out and "colC" in out
    assert "1  colA" in out          # 1-indexed numbering


def test_colnames_empty_file_exits(tmp_path):

    f = tmp_path / "empty.tsv"
    f.write_text("")

    class Args:
        input_file = str(f)

    with pytest.raises(SystemExit) as e:
        colnames(Args())
    assert e.value.code == 1


def test_colnames_from_stream(capsys):

    import io

    class Args:
        input_file = io.StringIO("x\ty\n1\t2\n")

    colnames(Args())
    out = capsys.readouterr().out
    assert "x" in out and "y" in out


def test_log_command_run_writes_file(tmp_path):

    log_command_run("bit some-cmd --flag", str(tmp_path))
    log_file = tmp_path / "command-execution-info.txt"
    assert log_file.is_file()
    contents = log_file.read_text()
    assert "bit version: v" in contents
    assert "bit some-cmd --flag" in contents


def test_log_command_run_custom_path(tmp_path):

    custom = tmp_path / "mylog.txt"
    log_command_run("bit x", str(tmp_path), log_file=str(custom))
    assert custom.is_file()
    assert "bit x" in custom.read_text()


def test_report_version_runs(capsys):

    report_version()
    out = capsys.readouterr().out
    assert "bit" in out
    assert "github.com/AstrobioMike/bit" in out
    assert "F1000Research" in out


def test_tee_removes_ansi_and_logs(tmp_path):

    log_path = tmp_path / "test.log"
    msg_with_color = "\033[1mBold text\033[0m and normal"

    with mock.patch("sys.stdout", new_callable=mock.MagicMock()) as mock_stdout:
        tee(msg_with_color, log_path)

    # stdout write calls come as two separate writes: msg, then end
    calls = [mock.call(msg_with_color), mock.call("\n")]
    mock_stdout.write.assert_has_calls(calls)

    logged = log_path.read_text()
    assert "Bold text and normal" in logged
    assert "\033" not in logged

    log_path.unlink()
    tee("No newline", log_path, end="")
    assert log_path.read_text() == "No newline"


def test_report_failure_output_and_exit(capsys):

    with pytest.raises(SystemExit) as e:
        report_failure("Test error message", color="red")

    assert e.value.code == 1

    captured = capsys.readouterr()

    assert "Test error message" in captured.out
    assert "Exiting for now :(" in captured.out


################################################################################
# download_with_tqdm (retries + speed-gate now live inside this function)
################################################################################

def _fake_stream(fail_times, exc=None, dest_content=b"ok"):
    """
    _stream_once side effect: raise `exc` on the first `fail_times` calls, then
    "download" by writing dest_content to `filename`. fail_times=None fails every
    call. Signature mirrors _stream_once(url, filename, desc, leave,
    floor_bytes_per_s, probe_seconds).
    """
    if exc is None:
        exc = socket.timeout("handshake timed out")
    seen = {"count": 0}

    def _stream(url, filename, desc, leave, floor_bytes_per_s, probe_seconds, **kwargs):
        if fail_times is None or seen["count"] < fail_times:
            seen["count"] += 1
            raise exc
        with open(filename, "wb") as out:
            out.write(dest_content)
    return _stream


def test_download_with_tqdm_returns_path_on_success(tmp_path):
    """A clean download returns the destination path (callers feed it to pandas)."""
    dest = str(tmp_path / "out.bin")
    with mock.patch.object(general_mod, "_stream_once",
                           side_effect=_fake_stream(fail_times=0)), \
         mock.patch("bit.modules.general.urllib.request.urlopen"):
        result = download_with_tqdm("https://example.test/x", "label", dest)
    assert result == dest
    assert os.path.exists(dest)


def test_download_with_tqdm_urlopen_returns_response():
    """urlopen=True short-circuits and returns the response object."""
    sentinel = object()
    with mock.patch("bit.modules.general.urllib.request.urlopen",
                    return_value=sentinel), \
         mock.patch("bit.modules.general.urllib.request.build_opener"), \
         mock.patch("bit.modules.general.urllib.request.install_opener"):
        result = download_with_tqdm("https://example.test/x", "label",
                                    urlopen=True)
    assert result is sentinel


def test_download_with_tqdm_retries_then_succeeds(tmp_path):
    """A transient failure is retried the expected number of times, sleeping
    between attempts, then succeeds and returns the path."""
    dest = str(tmp_path / "out.bin")
    with mock.patch.object(general_mod, "_stream_once",
                           side_effect=_fake_stream(fail_times=2)), \
         mock.patch("bit.modules.general.urllib.request.urlopen"), \
         mock.patch("bit.modules.general.time.sleep") as mock_sleep:
        result = download_with_tqdm("https://example.test/x", "label", dest)
    assert result == dest
    assert mock_sleep.call_count == 2   # slept between the 2 failures, not after success


def test_download_with_tqdm_does_not_retry_404(tmp_path):
    """A 404 is not transient and must not be retried; it raises at once and
    sleep is never called."""
    dest = str(tmp_path / "out.bin")
    err = urllib.error.HTTPError("https://example.test/x", 404, "Not Found",
                                 hdrs=None, fp=None)
    with mock.patch.object(general_mod, "_stream_once",
                           side_effect=_fake_stream(fail_times=None, exc=err)), \
         mock.patch("bit.modules.general.urllib.request.urlopen"), \
         mock.patch("bit.modules.general.time.sleep") as mock_sleep:
        with pytest.raises(urllib.error.HTTPError):
            download_with_tqdm("https://example.test/x", "label", dest,
                               attempts=4)
    mock_sleep.assert_not_called()


def test_download_with_tqdm_exhausts_retries_and_raises(tmp_path):
    """When every attempt fails transiently, the last error propagates after
    exhausting the attempts budget."""
    dest = str(tmp_path / "out.bin")
    with mock.patch.object(general_mod, "_stream_once",
                           side_effect=_fake_stream(fail_times=None)), \
         mock.patch("bit.modules.general.urllib.request.urlopen"), \
         mock.patch("bit.modules.general.time.sleep"):
        with pytest.raises(socket.timeout):
            download_with_tqdm("https://example.test/x", "label", dest,
                               attempts=3)


def test_download_with_tqdm_no_retries_is_single_shot(tmp_path):
    """retries=False collapses to a single attempt: a transient error is raised
    immediately without sleeping."""
    dest = str(tmp_path / "out.bin")
    with mock.patch.object(general_mod, "_stream_once",
                           side_effect=_fake_stream(fail_times=None)), \
         mock.patch("bit.modules.general.urllib.request.urlopen"), \
         mock.patch("bit.modules.general.time.sleep") as mock_sleep:
        with pytest.raises(socket.timeout):
            download_with_tqdm("https://example.test/x", "label", dest,
                               retries=False)
    mock_sleep.assert_not_called()


def test_download_with_tqdm_speed_gate_rerolls_then_completes(tmp_path):
    """With speed_gate on, a _TooSlow on a non-final attempt rerolls (no sleep)
    and a subsequent good attempt completes."""
    dest = str(tmp_path / "out.bin")
    calls = {"n": 0}

    def _stream(url, filename, desc, leave, floor_bytes_per_s, probe_seconds, **kwargs):
        calls["n"] += 1
        if calls["n"] == 1:
            # first attempt is gated (floor enforced) and judged too slow
            assert floor_bytes_per_s > 0
            raise _TooSlow(0.5)
        with open(filename, "wb") as out:
            out.write(b"ok")

    with mock.patch.object(general_mod, "_stream_once", side_effect=_stream), \
         mock.patch("bit.modules.general.urllib.request.urlopen"), \
         mock.patch("bit.modules.general.time.sleep") as mock_sleep:
        result = download_with_tqdm("https://example.test/x", "label", dest,
                                    speed_gate=True)
    assert result == dest
    assert calls["n"] == 2
    mock_sleep.assert_not_called()   # slow-route reroll waits no time


################################################################################
# _stream_once end-to-end (real streaming loop, in-memory fake response)
################################################################################
# These exercise the real _stream_once / download_with_tqdm streaming code --
# the byte loop, the bounded- vs unknown-length bar branches, and the speed-gate
# probe math -- by patching urllib.request.urlopen in the general module to
# return an in-memory response. No sockets, threads, or ports: nothing to race
# or time out, so this is deterministic across platforms and CI.

import io
import time as _time
from pathlib import Path
from bit.modules.general import _stream_once


class _FakeResponse:
    """
    Minimal stand-in for the object urllib.request.urlopen returns: a context
    manager exposing .read(n) and .headers.get("Content-Length"). If per_read_delay
    > 0, each read sleeps that long, so throughput can be throttled deterministically
    to trip the speed gate. max_read caps how many bytes each read returns
    (regardless of the requested size) so a small payload still yields many reads --
    needed to let the speed-gate probe window elapse across several iterations.
    """
    def __init__(self, payload: bytes, known_length=True, per_read_delay=0.0,
                 max_read=None):
        self._buf = io.BytesIO(payload)
        self._delay = per_read_delay
        self._max_read = max_read
        self.headers = {"Content-Length": str(len(payload))} if known_length else {}

    # urllib responses expose headers.get(...); a dict already does.
    def read(self, n=-1):
        if self._delay:
            _time.sleep(self._delay)
        if self._max_read is not None:
            n = self._max_read if n is None or n < 0 else min(n, self._max_read)
        return self._buf.read(n)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self._buf.close()
        return False


def _patch_urlopen(payload, known_length=True, per_read_delay=0.0, max_read=None):
    """
    Return a fake urllib.request.urlopen that yields a fresh _FakeResponse each
    call (download_with_tqdm opens once for the size probe and again per stream
    attempt, so each call needs its own unread buffer).
    """
    def _fake(url_or_req, *args, **kwargs):
        return _FakeResponse(payload, known_length=known_length,
                             per_read_delay=per_read_delay, max_read=max_read)
    return _fake


def test_stream_once_writes_full_payload_known_length(tmp_path):
    """Real streaming loop: a Content-Length response streams every byte to disk
    and the bounded bar is filled to total."""
    payload = os.urandom(300_000)  # spans multiple 256 KB reads
    dest = str(tmp_path / "out.bin")
    with mock.patch("bit.modules.general.urllib.request.urlopen",
                    _patch_urlopen(payload, known_length=True)):
        _stream_once("https://example.test/x", dest, "label",
                     leave=False, floor_bytes_per_s=0.0, probe_seconds=5.0)
    assert Path(dest).read_bytes() == payload


def test_stream_once_writes_full_payload_unknown_length(tmp_path):
    """Real streaming loop: no Content-Length (total=None) still writes the whole
    payload via the len(buf) bar-update branch."""
    payload = os.urandom(300_000)
    dest = str(tmp_path / "out.bin")
    with mock.patch("bit.modules.general.urllib.request.urlopen",
                    _patch_urlopen(payload, known_length=False)):
        _stream_once("https://example.test/x", dest, "label",
                     leave=False, floor_bytes_per_s=0.0, probe_seconds=5.0)
    assert Path(dest).read_bytes() == payload


def test_download_with_tqdm_end_to_end_returns_path(tmp_path):
    """Full path through download_with_tqdm (size probe + real stream) returns the
    dest and lands the exact bytes."""
    payload = os.urandom(200_000)
    dest = str(tmp_path / "out.bin")
    with mock.patch("bit.modules.general.urllib.request.urlopen",
                    _patch_urlopen(payload, known_length=True)):
        result = download_with_tqdm("https://example.test/x", "label", dest,
                                    leave=False)
    assert result == dest
    assert Path(dest).read_bytes() == payload


def test_stream_once_speed_gate_raises_too_slow(tmp_path):
    """A throttled response under a high floor trips the probe: _stream_once raises
    _TooSlow once the probe window elapses."""
    # 1 KB per read with a 0.05s delay -> ~20 KB/s, far under the 10 MB/s floor.
    # 40 reads (~2s of stream) with a short 0.05s probe means the gate is checked
    # after ~1 read and trips immediately, well before the stream could finish --
    # no reliance on hitting a tight timing boundary.
    payload = os.urandom(40_000)
    dest = str(tmp_path / "out.bin")
    with mock.patch("bit.modules.general.urllib.request.urlopen",
                    _patch_urlopen(payload, known_length=True,
                                   per_read_delay=0.05, max_read=1024)):
        with pytest.raises(_TooSlow):
            _stream_once("https://example.test/x", dest, "label",
                         leave=False, floor_bytes_per_s=10 * 1024 * 1024,
                         probe_seconds=0.05)


def test_download_with_tqdm_speed_gate_reroll_then_final_completes(tmp_path):
    """End-to-end reroll through download_with_tqdm: the gated non-final attempt
    aborts and the final floor-free attempt streams the real bytes to disk.

    The reroll is driven deterministically off the floor argument (gated attempts
    get floor > 0) rather than real wall-clock throughput, so there's no timing
    boundary to flake on; the final attempt runs the real _stream_once loop.
    """
    payload = os.urandom(50_000)
    dest = str(tmp_path / "out.bin")
    real_stream_once = general_mod._stream_once

    def gated_or_real(url, filename, desc, leave, floor_bytes_per_s,
                      probe_seconds, **kwargs):
        if floor_bytes_per_s > 0:
            raise _TooSlow(0.5)          # gated attempt: reroll
        # final attempt (floor 0): run the genuine streaming loop
        return real_stream_once(url, filename, desc, leave,
                                floor_bytes_per_s, probe_seconds, **kwargs)

    with mock.patch("bit.modules.general.urllib.request.urlopen",
                    _patch_urlopen(payload, known_length=True)), \
         mock.patch.object(general_mod, "_stream_once", side_effect=gated_or_real), \
         mock.patch("bit.modules.general.time.sleep"):
        result = download_with_tqdm(
            "https://example.test/x", "label", dest, leave=False, attempts=2,
            speed_gate=True, min_mbps=10.0)
    assert result == dest
    assert Path(dest).read_bytes() == payload


################################################################################
# _stream_once atomic-write guarantee (real streaming loop)
################################################################################
# An interrupted download must not leave a truncated file at the destination
# (which a later "does it exist" gate would trust) nor a stray .part alongside
# it. These drive the real _stream_once so a regression to a direct
# open(filename, "wb") write would fail them.

class _FailingResponse:
    """Fake urlopen response that yields some bytes then raises mid-stream."""
    def __init__(self, payload: bytes, fail_after: int, exc):
        self._buf = io.BytesIO(payload)
        self._fail_after = fail_after
        self._exc = exc
        self._reads = 0
        self.headers = {"Content-Length": str(len(payload) + 1_000_000)}

    def read(self, n=-1):
        self._reads += 1
        if self._reads > self._fail_after:
            raise self._exc
        return self._buf.read(1024)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self._buf.close()
        return False


def test_stream_once_interrupted_leaves_no_file_or_part(tmp_path):
    """A mid-stream network error leaves neither the destination nor its .part."""
    payload = os.urandom(8 * 1024)
    dest = str(tmp_path / "out.bin")

    def _fake(url_or_req, *a, **k):
        return _FailingResponse(payload, fail_after=2,
                                exc=ConnectionResetError("mid-stream boom"))

    with mock.patch("bit.modules.general.urllib.request.urlopen", _fake):
        with pytest.raises(ConnectionResetError):
            _stream_once("https://example.test/x", dest, "label",
                         leave=False, floor_bytes_per_s=0.0, probe_seconds=5.0)

    assert not Path(dest).exists()            # no truncated file left to be trusted
    assert not Path(dest + ".part").exists()  # temp cleaned up


def test_stream_once_too_slow_leaves_no_file_or_part(tmp_path):
    """A _TooSlow abort from inside the real loop also leaves nothing behind."""
    payload = os.urandom(40_000)
    dest = str(tmp_path / "out.bin")
    with mock.patch("bit.modules.general.urllib.request.urlopen",
                    _patch_urlopen(payload, known_length=True,
                                   per_read_delay=0.05, max_read=1024)):
        with pytest.raises(_TooSlow):
            _stream_once("https://example.test/x", dest, "label",
                         leave=False, floor_bytes_per_s=10 * 1024 * 1024,
                         probe_seconds=0.05)

    assert not Path(dest).exists()
    assert not Path(dest + ".part").exists()


def test_download_with_tqdm_all_attempts_fail_leaves_no_file_or_part(tmp_path):
    """End-to-end: every attempt fails transiently -> the destination is clean
    (no truncated file, no .part) so the next run won't trust a partial."""
    payload = os.urandom(8 * 1024)
    dest = str(tmp_path / "out.bin")

    def _fake(url_or_req, *a, **k):
        # size probe reads headers only; stream attempts fail mid-body
        return _FailingResponse(payload, fail_after=2,
                                exc=ConnectionResetError("boom"))

    with mock.patch("bit.modules.general.urllib.request.urlopen", _fake), \
         mock.patch("bit.modules.general.time.sleep"):
        with pytest.raises(ConnectionResetError):
            download_with_tqdm("https://example.test/x", "label", dest,
                               leave=False, attempts=3)

    assert not Path(dest).exists()
    assert not Path(dest + ".part").exists()


def test_files_only_outputs_may_be_replaced_in_the_current_directory(tmp_path, monkeypatch):
    from bit.modules.general import remove_previous_outputs
    monkeypatch.chdir(tmp_path)
    (tmp_path / "s1-summary.tsv").write_text("old")
    (tmp_path / "keep.txt").write_text("mine")
    remove_previous_outputs(".", ["s1-summary.tsv", "s1-filtered.fastq.gz"], "s1-command-execution-info.txt",
                            files_only=True)
    assert sorted(p.name for p in tmp_path.iterdir()) == ["keep.txt"]


def test_check_read_files_refuses_the_same_file_twice(tmp_path, capsys):
    from bit.modules.general import check_read_files
    r = tmp_path / "r.fq"
    r.write_text("@a\nACGT\n+\nIIII\n")
    with pytest.raises(SystemExit):
        check_read_files(str(r), str(r))
    assert "same file" in capsys.readouterr().out


def test_check_read_files_refuses_mixed_formats(tmp_path, capsys):
    from bit.modules.general import check_read_files
    one, two = tmp_path / "r1.fq", tmp_path / "r2.fa"
    one.write_text("@a\nACGT\n+\nIIII\n")
    two.write_text(">a\nACGT\n")
    with pytest.raises(SystemExit):
        check_read_files(str(one), str(two))
    assert "different formats" in capsys.readouterr().out


def test_check_read_files_accepts_a_matching_pair(tmp_path):
    from bit.modules.general import check_read_files
    import gzip
    one, two = tmp_path / "r1.fq", tmp_path / "r2.fq.gz"
    one.write_text("@a\nACGT\n+\nIIII\n")
    with gzip.open(two, "wt") as f:
        f.write("@a\nACGT\n+\nIIII\n")
    check_read_files(str(one), str(two))
    check_read_files(str(one))


def test_read_file_problem_explains_a_cut_off_gzip():
    from bit.modules.general import read_file_problem
    assert "incomplete or damaged" in read_file_problem(OSError("incomplete deflate stream"))
    assert read_file_problem(ValueError("A fastq record in 'r.fq' ends early.")) == "A fastq record in 'r.fq' ends early."
