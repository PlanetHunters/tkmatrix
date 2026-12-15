import socket
import subprocess
import sys

import pytest
import requests
import urllib3

from tkmatrix.tests.service_errors import CommandServiceError, check_command, is_service_error, remove_corrupt_download


def test_the_errors_of_the_network_are_service_errors():
    assert is_service_error(requests.exceptions.ConnectionError("down"))
    assert is_service_error(requests.exceptions.ReadTimeout("slow"))
    assert is_service_error(urllib3.exceptions.MaxRetryError(None, "https://mast.stsci.edu"))
    assert is_service_error(socket.timeout("timed out"))
    assert is_service_error(socket.gaierror("no name"))


def test_a_throttling_or_failing_server_is_a_service_error():
    for status in (429, 500, 503):
        response = requests.Response()
        response.status_code = status
        assert is_service_error(requests.exceptions.HTTPError("error", response=response)), status


def test_a_client_error_is_not_a_service_error():
    response = requests.Response()
    response.status_code = 404
    assert not is_service_error(requests.exceptions.HTTPError("not found", response=response))


def test_the_cause_of_the_error_counts():
    try:
        try:
            raise requests.exceptions.ConnectionError("down")
        except requests.exceptions.ConnectionError as error:
            raise RuntimeError("could not download the light curve") from error
    except RuntimeError as wrapped:
        assert is_service_error(wrapped)


@pytest.mark.parametrize("error", [AssertionError("the period is wrong"), ValueError("bad input"),
                                   KeyError("input_log10_mass_Mearth"), TypeError("NoneType"), RuntimeError("boom")])
def test_the_errors_of_the_code_are_not_service_errors(error):
    assert not is_service_error(error)


def command(code):
    return subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)


@pytest.mark.parametrize("code", [
    "raise TimeoutError('Timeout limit of 600 exceeded.')",
    "import requests; raise requests.exceptions.ConnectionError('down')",
    "from astroquery.exceptions import RemoteServiceError as E; raise E('Request failed.\\nNotify: the archive')",
    "try:\n    {}['star']\nexcept KeyError:\n    raise TimeoutError('slow')"])
def test_a_command_that_ends_with_a_service_error_raises_it(code):
    with pytest.raises(CommandServiceError) as raised:
        check_command(command(code))
    assert is_service_error(raised.value)


@pytest.mark.parametrize("code", [
    "raise ValueError('bad input')", "import sys; sys.exit(2)", "print('TimeoutError: slow'); raise KeyError('period')",
    "try:\n    raise TimeoutError('slow')\nexcept TimeoutError:\n    pass\nraise TypeError('NoneType')",
    "import traceback\ntry:\n    raise TimeoutError('slow')\nexcept TimeoutError:\n    traceback.print_exc()\n{}['star']"])
def test_a_command_that_fails_by_itself_is_a_failure(code):
    with pytest.raises(AssertionError):
        check_command(command(code))


def test_a_command_that_ends_well_passes():
    check_command(command("print('done')"))


def test_a_download_cut_by_the_service_is_removed_from_the_cache(tmp_path):
    folder = tmp_path / "mastDownload" / "TESS"
    folder.mkdir(parents=True)
    broken, healthy, outside = folder / "broken_lc.fits", folder / "healthy_lc.fits", tmp_path / "mine.fits"
    for file in (broken, healthy, outside):
        file.write_bytes(b"SIMPLE")
    message = "Not recognized as a supported data product:\n{}\nThis file may be corrupt due to an interrupted download."

    assert remove_corrupt_download(RuntimeError(message.format(broken)))
    assert remove_corrupt_download(RuntimeError(message.format(outside)))
    assert not remove_corrupt_download(RuntimeError(str(healthy)))

    assert sorted(file.name for file in tmp_path.rglob("*.fits")) == ["healthy_lc.fits", "mine.fits"]
    assert is_service_error(RuntimeError(message.format(broken)))
