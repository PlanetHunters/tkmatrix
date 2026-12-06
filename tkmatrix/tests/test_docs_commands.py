"""The commands, the options and the properties that the documents show must exist.

README.md, AGENTS.md, the guide for users and the pages of the documentation tell people to run
``python -m tkmatrix --option`` and to set properties of the YAML file. A command that is renamed or a property that is dropped
leaves those documents lying (the README still told people to run ``python3.8``); this test reads them, runs ``--help`` of
every command they mention and checks that every property of the tables of the user guide is in ``tkmatrix/properties.yaml``.
"""
import os
import pathlib
import re
import subprocess
import sys

import pytest
import yaml

ROOT = pathlib.Path(__file__).resolve().parents[2]
DOCUMENTS = [ROOT / "README.md", ROOT / "AGENTS.md", ROOT / "docs" / "AGENTS_USER.md"] + \
    sorted((ROOT / "docs" / "source").glob("*.rst"))
COMMAND = re.compile(r"python3?\s+-m\s+(tkmatrix(?:\.\w+)*)([^\n`]*)")
OPTION = re.compile(r"(?<![\w-])(--[A-Za-z][\w-]*)")

pytestmark = pytest.mark.smoke


def documented_commands():
    """{module: {option: [documents that show it]}} of every command of the documents."""
    found = {}
    for document in DOCUMENTS:
        if not document.exists():
            continue
        for module, rest in COMMAND.findall(document.read_text(encoding="utf-8")):
            options = found.setdefault(module, {})
            for option in OPTION.findall(rest):
                options.setdefault(option, set()).add(document.name)
    return found


COMMANDS = documented_commands()
_help_cache = {}


def help_of(module, workdir):
    """Runs ``python -m module --help`` in an empty directory, so that a command that does work instead of answering can neither
    write into the repository nor find anything to work on."""
    if module not in _help_cache:
        environment = dict(os.environ, MPLBACKEND="Agg", CUDA_VISIBLE_DEVICES="-1",
                           PYTHONPATH=str(ROOT) + os.pathsep + os.environ.get("PYTHONPATH", ""))
        try:
            _help_cache[module] = subprocess.run([sys.executable, "-W", "ignore", "-m", module, "--help"],
                                                 capture_output=True, text=True, timeout=120, env=environment,
                                                 cwd=str(workdir))
        except subprocess.TimeoutExpired:
            pytest.fail(f"python -m {module} --help did not answer in 120 s: does it start working instead?")
    return _help_cache[module]


def test_the_documents_show_the_command():
    """If the pattern stops matching, the test below would pass with nothing to check."""
    assert "tkmatrix" in COMMANDS, sorted(COMMANDS)


@pytest.mark.parametrize("module", sorted(COMMANDS))
def test_the_documented_command_runs_and_has_its_options(module, tmp_path_factory):
    result = help_of(module, tmp_path_factory.mktemp("help"))
    assert result.returncode == 0, f"python -m {module} --help failed:\n{result.stderr[-1500:]}"
    missing = {option: sorted(documents) for option, documents in COMMANDS[module].items()
               if option not in result.stdout and option != "--help"}
    assert not missing, f"{module} has no option {sorted(missing)}, which the documents show: {missing}"


def properties_of_the_user_guide():
    """The properties named in the first column of the tables of docs/AGENTS_USER.md: | `NAME` | ... or | `RV.NAME` | ..."""
    guide = ROOT / "docs" / "AGENTS_USER.md"
    if not guide.exists():
        return []
    return sorted(set(re.findall(r"^\|\s*`((?:RV\.)?[A-Z][A-Z0-9_]+)`\s*\|", guide.read_text(encoding="utf-8"), re.M)))


def test_the_guide_for_users_documents_properties():
    assert properties_of_the_user_guide(), "docs/AGENTS_USER.md has no table of properties"


@pytest.mark.parametrize("name", properties_of_the_user_guide())
def test_the_documented_property_exists(name):
    properties = yaml.safe_load((ROOT / "tkmatrix" / "properties.yaml").read_text(encoding="utf-8"))
    if name.startswith("RV."):
        assert name[3:] in properties["RV"], f"{name} is in the guide for users and not in properties.yaml"
    else:
        assert name in properties, f"{name} is in the guide for users and not in properties.yaml"
