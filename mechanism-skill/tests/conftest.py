import copy
import json
from functools import lru_cache
from pathlib import Path

import pytest

from layout import layout, layout_for_chemdraw
from model import load

ROOT = Path(__file__).resolve().parent.parent
EXAMPLES = sorted((ROOT / "reaction-mechanisms" / "examples").glob("*.json"))
RADICAL = ROOT / "tests" / "radical_addition.json"
MECHANISMS = EXAMPLES + [RADICAL]


@lru_cache
def scene_of(path):
    """Layout is the slow part, so all test files share the result."""
    return layout(load(path))


@lru_cache
def chemdraw_scene_of(path):
    return layout_for_chemdraw(load(path))


def read(name):
    path = RADICAL if name == "radical" else ROOT / "reaction-mechanisms" / "examples" / f"{name}.json"
    return copy.deepcopy(json.loads(path.read_text(encoding="utf-8")))


@pytest.fixture
def example():
    return read
