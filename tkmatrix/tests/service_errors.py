"""Tells an error of an online service from an error of the code.

A test that needs MAST or Vizier can fail because the service is slow, throttles the machine of the CI, answers 5xx or
drops the connection. None of that says anything about tkmatrix, so such a failure of a test marked ``network`` is reported as a
skip, with the error, and does not block a release. An assertion that fails, or any error of the code, still fails.
"""
import pathlib
import re
import socket

SERVICE_ERROR_NAMES = {
    # requests, urllib3, http.client and the sockets
    "ConnectionError", "ConnectTimeout", "ReadTimeout", "Timeout", "TimeoutError", "ChunkedEncodingError",
    "ProxyError", "SSLError", "MaxRetryError", "NewConnectionError", "ProtocolError", "ConnectionResetError",
    "RemoteDisconnected", "IncompleteRead", "gaierror", "BrokenPipeError",
    # astroquery and lightkurve, when the service answers an error or nothing
    "RemoteServiceError", "TimeoutError", "SearchError", "ConnectionRefusedError",
}
SERVICE_ERROR_MODULES = ("requests", "urllib3", "http.client", "astroquery", "socket")
HTTP_ERROR_STATUS = (408, 425, 429, 500, 502, 503, 504)
# The last line of a traceback, "package.module.NameOfTheError: message"; the lines of the code are indented.
RAISED = re.compile(r"^((?:\w+\.)*)(\w+)(?::|$)")
CORRUPT_DOWNLOAD = "may be corrupt due to an interrupted download"


class CommandServiceError(Exception):
    """A command launched by a test ended with an error of the network or of an online service."""


def check_command(result):
    """Asserts that a command (``subprocess.run`` with its output as text) ended well. The exception of the command is only text in
    its output, so when it is one of the service it is raised as such here, and the test is skipped like any other."""
    output = result.stdout[-2000:] + result.stderr[-2000:]
    if result.returncode != 0 and (_raised_by_the_service(result.stderr) or CORRUPT_DOWNLOAD in result.stderr):
        raise CommandServiceError(output)
    assert result.returncode == 0, output


def _raised_by_the_service(stderr):
    """Whether the exception that ended the command, the last one of its output, is one of the service."""
    start = stderr.rfind("Traceback (most recent call last):")
    raised = [match for match in map(RAISED.match, stderr[start:].splitlines()[1:]) if match] if start >= 0 else []
    if not raised:
        return False
    module = raised[0][1].split(".")[0] or "builtins"
    return raised[0][2] in SERVICE_ERROR_NAMES and module in _service_packages()


def _service_packages():
    return {module.split(".")[0] for module in SERVICE_ERROR_MODULES} | {"lightkurve", "builtins"}


def remove_corrupt_download(exception):
    """Deletes the file that lightkurve could not read because its download was cut, and says whether there was one. It stays in the
    cache otherwise, and every test and every retry that needs it fails."""
    message = str(exception)
    if CORRUPT_DOWNLOAD not in message:
        return False
    for line in message.splitlines():
        file = pathlib.Path(line.strip())
        if file.suffix == ".fits" and "mastDownload" in file.parts:
            file.unlink(missing_ok=True)
    return True


def _chain(exception):
    seen = []
    while exception is not None and exception not in seen:
        seen.append(exception)
        exception = exception.__cause__ or exception.__context__
    return seen


def is_service_error(exception):
    """True when the exception, or the one that caused it, is an error of the network or of an online service."""
    for error in _chain(exception):
        if isinstance(error, (socket.timeout, socket.gaierror)):
            return True
        kind = type(error)
        if kind.__name__ in SERVICE_ERROR_NAMES and kind.__module__.split(".")[0] in _service_packages():
            return True
        if kind is CommandServiceError or CORRUPT_DOWNLOAD in str(error):
            return True
        if kind.__name__ == "HTTPError":
            status = getattr(getattr(error, "response", None), "status_code", None)
            if status in HTTP_ERROR_STATUS:
                return True
    return False
