import copy
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
EXAMPLES = sorted((ROOT / "reaction-mechanisms" / "examples").glob("*.json"))
RADICAL = ROOT / "tests" / "radical_addition.json"
MECHANISMS = EXAMPLES + [RADICAL]


def read(name):
    path = RADICAL if name == "radical" else ROOT / "reaction-mechanisms" / "examples" / f"{name}.json"
    return copy.deepcopy(json.loads(path.read_text(encoding="utf-8")))


@pytest.fixture
def example():
    return read
