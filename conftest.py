"""Test configuration shared by tkmatrix/tests.

Tiers (select them with -m):

* ``pytest -m "not network and not slow"``  the fast offline tier, what the CI runs on every pull request.
* ``pytest -m network``                     the online checks (MAST and the catalogs behind it).
* ``pytest -m unit``                        only the unit tests; a test with no type marker is a unit test.

Tests that need an online service carry ``@pytest.mark.network``. They are skipped, not failed, when the service cannot
be reached, and so is a test that fails with an error of the network or of the service (``service_errors.py``): an outage or a
throttling window of MAST does not say anything about tkmatrix and must not block a release. Their delay between requests, to be
kind with the service, is ``TKMATRIX_TEST_NETWORK_DELAY`` seconds (2 by default).
"""
import os
import socket
import time

import pytest

from tkmatrix.tests.service_errors import is_service_error, remove_corrupt_download

NETWORK_HOSTS = (("mast.stsci.edu", 443),)
_reachability = {}


def _reachable(host, port):
    key = (host, port)
    if key not in _reachability:
        try:
            with socket.create_connection(key, timeout=5):
                _reachability[key] = True
        except OSError:
            _reachability[key] = False
    return _reachability[key]


TYPES = ("integration", "e2e", "smoke", "regression", "perf")


def pytest_collection_modifyitems(config, items):
    for item in items:
        if not any(item.get_closest_marker(kind) for kind in TYPES):
            item.add_marker(pytest.mark.unit)


@pytest.fixture(autouse=True)
def _network_tests_are_polite_and_skip_when_offline(request):
    if request.node.get_closest_marker("network") is None:
        yield
        return
    unreachable = [host for host, port in NETWORK_HOSTS if not _reachable(host, port)]
    if unreachable:
        pytest.skip("online service not reachable: " + ", ".join(unreachable))
    delay = float(os.environ.get("TKMATRIX_TEST_NETWORK_DELAY", "2"))
    if delay > 0:
        time.sleep(delay)
    yield


@pytest.hookimpl(hookwrapper=True)
def pytest_runtest_makereport(item, call):
    """A test marked network that fails with an error of the network or of the service is a skip, not a failure."""
    outcome = yield
    report = outcome.get_result()
    if call.when == "call" and report.failed and call.excinfo is not None \
            and item.get_closest_marker("network") is not None and is_service_error(call.excinfo.value):
        # Without the broken file a retry (--reruns) downloads it again, so it stays a failure while there are retries left.
        if remove_corrupt_download(call.excinfo.value) \
                and getattr(item, "execution_count", 1) <= (getattr(item.config.option, "reruns", 0) or 0):
            return
        report.outcome = "skipped"
        report.longrepr = (str(item.fspath), item.location[1] or 0,
                           f"Skipped: online service error ({type(call.excinfo.value).__name__}): {call.excinfo.value}")
