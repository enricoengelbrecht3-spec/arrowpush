import json
import re
import subprocess
import sys
import zipfile

import pytest

from conftest import ROOT
from mechanism import main
from model import from_dict
from validate import validate

sys.path.insert(0, str(ROOT / "tools"))
from build_skill import build  # noqa: E402

SKILL = ROOT / "reaction-mechanisms"
TEXT = (SKILL / "SKILL.md").read_text(encoding="utf-8")


def test_frontmatter():
    _, head, body = TEXT.split("---\n", 2)
    assert "name: reaction-mechanisms" in head
    description = " ".join(head.split("description: >-")[1].split())
    assert len(description) <= 1024
    for word in ("ChemDraw", "CDXML", "electron-pushing", "Reaktionsmechanismus", "Mechanismus zeichnen", "Elektronenpfeile"):
        assert word in description
    assert len(body.splitlines()) < 150


def test_mentioned_files_exist():
    names = set(re.findall(r"`((?:references|scripts|examples)/[\w.-]+)`", TEXT))
    names |= {f"examples/{n}" for n in re.findall(r"`(\w+\.json)`", TEXT) if n != "mechanism.json"}
    assert names
    for name in names:
        assert (SKILL / name).is_file(), name


def test_format_example_is_valid():
    text = (SKILL / "references" / "format.md").read_text(encoding="utf-8")
    data = json.loads(re.search(r"```json\n(.*?)```", text, re.S).group(1))
    assert validate(from_dict(data)).ok


def test_only_known_packages_are_imported():
    allowed = {"rdkit", "numpy", "resvg_py", *sys.stdlib_module_names}
    allowed |= {p.stem for p in (SKILL / "scripts").glob("*.py")}
    for path in (SKILL / "scripts").glob("*.py"):
        found = re.findall(r"^\s*(?:from|import) (\w+)", path.read_text(encoding="utf-8"), re.M)
        assert set(found) <= allowed, path.name


def test_manifests_agree():
    plugin = json.loads((SKILL / ".claude-plugin" / "plugin.json").read_text(encoding="utf-8"))
    market = json.loads((ROOT.parent / ".claude-plugin" / "marketplace.json").read_text(encoding="utf-8"))
    entry = market["plugins"][0]
    assert plugin["name"] == entry["name"] == SKILL.name
    assert plugin["description"] == entry["description"]
    assert (ROOT.parent / entry["source"]).resolve() == SKILL
    assert f'version = "{plugin["version"]}"' in (ROOT / "pyproject.toml").read_text(encoding="utf-8")


def test_png(tmp_path, monkeypatch, capsys):
    svg, png = tmp_path / "a.svg", tmp_path / "a.png"
    command = ["render", str(SKILL / "examples" / "sn2.json"), "-o", str(svg), "--png", str(png)]
    assert main(command) == 0
    assert png.read_bytes().startswith(b"\x89PNG")
    svg.unlink()
    monkeypatch.setitem(sys.modules, "resvg_py", None)  # not installed
    assert main(command) == 1
    assert "pip install resvg-py" in capsys.readouterr().err
    assert not svg.exists()


@pytest.fixture(scope="module")
def unpacked(tmp_path_factory):
    folder = tmp_path_factory.mktemp("skill")
    with zipfile.ZipFile(build(folder / "skill.zip")) as archive:
        archive.extractall(folder)
    return folder


def test_zip_works_on_its_own(unpacked):
    names = {p.relative_to(unpacked).parts[0] for p in unpacked.iterdir()}
    assert names == {"skill.zip", ".claude-plugin", "skills"}
    skill = unpacked / "skills" / "reaction-mechanisms"
    assert (skill / "SKILL.md").is_file()
    assert not list(skill.rglob("__pycache__"))
    for command in (["check", "examples/e1.json"], ["render", "examples/sn2.json", "-o", str(unpacked / "a.svg")]):
        run = subprocess.run(
            [sys.executable, "scripts/mechanism.py", *command], cwd=skill, capture_output=True, text=True
        )
        assert run.returncode == 0, run.stderr
    assert (unpacked / "a.svg").stat().st_size > 1000
