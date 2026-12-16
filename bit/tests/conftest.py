import os
import pytest # type: ignore


def pytest_addoption(parser):
    parser.addoption("--all", action="store_true",
                     help="also run the tests marked full (e.g., a real assembly, which first builds its conda "
                          "environment if it isn't there yet); the CI runs use this")


def internet_is_up():
    """
    Whether there is a connection: any of the large always-up sites answers (the same check bit makes before a
    download, through the real probe, as this runs at collection, before the autouse fixtures replace it)
    """
    from concurrent.futures import ThreadPoolExecutor
    from bit.modules.connectivity import GENERAL_SITES, probe

    with ThreadPoolExecutor(len(GENERAL_SITES)) as pool:
        return any(pool.map(probe, GENERAL_SITES))


def pytest_collection_modifyitems(config, items):
    # tests marked internet need a connection, and are skipped when there isn't one (checked once, only if any
    # such test was collected)
    online = [item for item in items if item.get_closest_marker("internet")]
    if online and not internet_is_up():
        skip = pytest.mark.skip(reason="needs an internet connection, and there doesn't seem to be one")
        for item in online:
            item.add_marker(skip)

    if config.getoption("--all"):
        return
    skip = pytest.mark.skip(reason="a full run (e.g., builds a conda environment the first time); add --all to run it")
    for item in items:
        if item.get_closest_marker("full"):
            item.add_marker(skip)


def pytest_configure(config):
    """
    The programs the tests start (the bit commands, snakemake) are measured for coverage too, through coverage's
    COVERAGE_PROCESS_START, but only when coverage is being collected: being measured makes each of them slower to
    start (a snakemake dry run takes twice as long), so with --no-cov they run as they are.

    The paths are full ones, for the programs started in another directory to find the settings too, and to leave
    what they measured with the rest rather than in that directory.
    """
    config.addinivalue_line("markers", "full: runs only with --all (e.g., a real assembly, which first builds its "
                                       "conda environment if it isn't there yet)")
    config.addinivalue_line("markers", "internet: needs an internet connection; skipped when there isn't one")
    cov = config.pluginmanager.get_plugin("_cov")
    if cov is not None and not getattr(cov, "_disabled", False):
        os.environ["COVERAGE_PROCESS_START"] = os.path.join(str(config.rootpath), "pyproject.toml")
        os.environ.setdefault("COVERAGE_FILE", os.path.join(str(config.rootpath), ".coverage"))


@pytest.fixture(autouse=True)
def local_servers_skip_the_proxy(monkeypatch):
    """
    Some tests serve files from a server of their own on 127.0.0.1. On a machine with a proxy set (http_proxy,
    https_proxy) but nothing in no_proxy, which is common on machines without a direct connection, urllib would send
    those requests to the proxy too, and each download would fail only after its retries (about 75 seconds apiece).
    The local addresses are added to no_proxy (to both spellings, as urllib reads the lowercase one when it is set).
    """
    local = "127.0.0.1,localhost,::1"
    for var in ("no_proxy", "NO_PROXY"):
        already = os.environ.get(var, "")
        monkeypatch.setenv(var, f"{already},{local}" if already else local)


@pytest.fixture(autouse=True)
def sites_answer(monkeypatch):
    """
    The tests don't use the network: the check made before a download (bit.modules.connectivity) finds every site
    answering, unless a test sets up otherwise.
    """
    monkeypatch.setattr("bit.modules.connectivity.probe", lambda url, timeout=None: True)
