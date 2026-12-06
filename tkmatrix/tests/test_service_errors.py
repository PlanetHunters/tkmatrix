import socket

import pytest
import requests
import urllib3

from tkmatrix.tests.service_errors import is_service_error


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
