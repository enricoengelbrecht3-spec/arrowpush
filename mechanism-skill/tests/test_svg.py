import json
import re
import xml.etree.ElementTree as ET
from functools import lru_cache

import pytest
from rdkit import Chem

import mechanism as cli
from conftest import MECHANISMS, RADICAL, scene_of
from layout import _samples, layout, style_formula, style_name
from model import from_dict, load, parse_species
from to_svg import ACCENT, to_svg

import numpy as np

SVG = "{http://www.w3.org/2000/svg}"
each = pytest.mark.parametrize("path", MECHANISMS, ids=lambda p: p.stem)


@lru_cache
def tree_of(path):
    return ET.fromstring(to_svg(scene_of(path)).encode())


def labels(scene):
    found = [a.label for m in scene.molecules for a in m.atoms if a.label]
    return found + scene.texts


def overlap(a, b):
    return a[0] < b[2] and b[0] < a[2] and a[1] < b[3] and b[1] < a[3]


@each
def test_no_labels_overlap(path):
    items = labels(scene_of(path))
    for i, one in enumerate(items):
        for two in items[i + 1 :]:
            assert not any(overlap(a, b) for a in one.boxes for b in two.boxes), (one.text, two.text)


@each
def test_everything_is_inside_the_view_box(path):
    scene = scene_of(path)
    points = [(x, y) for label in labels(scene) for a, b, c, d in label.boxes for x, y in ((a, b), (c, d))]
    points += [p for d in scene.dots for p in d.points]
    points += [p for c in scene.curved for p in c.head.points]
    points += [tuple(p) for c in scene.curved for p in _samples(np.array(c.points)[None])[0]]
    points += [p for m in scene.molecules for b in m.bonds for l in b.lines for p in (l[:2], l[2:])]
    points += [p for a in scene.arrows for h in a.heads for p in h.points]
    assert all(2 < x < scene.width - 2 and 2 < y < scene.height - 2 for x, y in points)
    root = tree_of(path)
    assert root.get("viewBox") == f"0 0 {round(scene.width, 2):g} {round(scene.height, 2):g}"


@each
def test_curves_and_dots_stay_clear_of_labels(path):
    scene = scene_of(path)
    boxes = [b for label in labels(scene) for b in label.boxes]
    for curve in scene.curved:
        for p in _samples(np.array(curve.points)[None])[0]:
            assert not any(a < p[0] < c and b < p[1] < d for a, b, c, d in boxes), curve
    for dots in scene.dots:
        middle = tuple(np.mean(dots.points, axis=0))
        for x, y in [*dots.points, middle]:
            assert not any(a < x < c and b < y < d for a, b, c, d in boxes), dots


@each
def test_curved_arrow_count_equals_json(path):
    expected = sum(len(s["arrows"]) for s in json.loads(path.read_text(encoding="utf-8"))["steps"])
    groups = [g for g in tree_of(path).iter(f"{SVG}g") if "curved-arrow" in g.get("class", "").split()]
    assert len(groups) == len(scene_of(path).curved) == expected


@each
def test_states_are_drawn_once(path):
    data = load(path)
    total = len(data.steps[0].reactants)
    for before, after in zip(data.steps, data.steps[1:]):
        used = {a.GetAtomMapNum() for s in after.reactants for a in parse_species(s).GetAtoms()}
        dropped = [
            s for s in before.products if not used & {a.GetAtomMapNum() for a in parse_species(s).GetAtoms()}
        ]
        total += len(after.reactants) + len(dropped)
    total += len(data.steps[-1].products)
    assert len(scene_of(path).molecules) == total


@each
def test_svg_is_self_contained(path):
    text = to_svg(scene_of(path))
    for bad in ("<script", "<marker", "href", "url(", "@font-face"):
        assert bad not in text
    assert not re.search(r"\b(nan|inf)\b", text)
    root = tree_of(path)
    assert root.find(f"{SVG}title").text == load(path).title
    classes = {c for e in root.iter() for c in e.get("class", "").split()}
    assert {"atom", "bond", "curved-arrow", "step-1"} <= classes


@each
def test_map_numbers_are_not_shown(path):
    for molecule in scene_of(path).molecules:
        for atom in molecule.atoms:
            if atom.label:
                numbers = re.findall(r"\d+", atom.label.text)
                allowed = {str(atom.hydrogens), str(abs(atom.charge))}
                assert set(numbers) <= allowed


@each
def test_every_charge_is_drawn(path):
    for molecule in scene_of(path).molecules:
        for atom in molecule.atoms:
            sign = "+" if atom.charge > 0 else "\u2212"
            assert not atom.charge or sign in atom.label.text


def test_long_mechanisms_break_into_rows():
    path = next(p for p in MECHANISMS if p.stem == "fischer")
    scene = scene_of(path)
    assert scene.width <= 540
    assert len({round(a.start[1]) for a in scene.arrows}) > 1


@each
def test_plus_signs_are_level_with_the_reaction_arrow(path):
    scene = scene_of(path)
    levels = [a.start[1] for a in scene.arrows]
    for plus in (t for t in scene.texts if t.kind == "plus"):
        assert min(abs(plus.runs[0].y - 0.35 * 12 - y) for y in levels) < 0.01


@each
def test_minus_signs_do_not_look_like_lone_pairs(path):
    for molecule in scene_of(path).molecules:
        for atom in molecule.atoms:
            if atom.charge < 0:
                (box,) = [b for r, b in zip(atom.label.runs, atom.label.boxes) if "\u2212" in r.text]
                assert abs((box[0] + box[2]) / 2 - atom.x) > 3


def test_title_and_step_names_are_optional(example):
    def kinds(**options):
        data = {**example("sn2"), **options}
        return {t.kind for t in layout(from_dict(data)).texts}

    assert kinds().isdisjoint({"title", "step-label"})
    assert "title" in kinds(show_title=True) and "step-label" not in kinds(show_title=True)
    assert "step-label" in kinds(show_step_names=True)


def test_fishhooks_have_half_heads():
    kinds = [c.head.kind for c in scene_of(RADICAL).curved]
    assert len(kinds) == 3 and set(kinds) <= {"left", "right"}


def test_colours_and_background():
    scene = scene_of(MECHANISMS[0])
    assert ACCENT in to_svg(scene) and ACCENT not in to_svg(scene, mono=True)
    assert 'class="background"' in to_svg(scene)
    assert 'class="background"' not in to_svg(scene, transparent=True)


# --- stereochemistry -------------------------------------------------------


def drawn_cip(molecule):
    """Read the CIP code back from the drawn wedges alone."""
    mol = Chem.RWMol()
    index = {}
    conformer = Chem.Conformer(len(molecule.atoms))
    for a in molecule.atoms:
        atom = Chem.Atom(a.element)
        atom.SetFormalCharge(a.charge)
        atom.SetNumExplicitHs(a.hydrogens)
        atom.SetNoImplicit(True)
        atom.SetAtomMapNum(a.map)
        index[a.map] = mol.AddAtom(atom)
        conformer.SetAtomPosition(index[a.map], (a.x, -a.y, 0))
    kinds = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}
    directions = {"wedge": Chem.BondDir.BEGINWEDGE, "hash": Chem.BondDir.BEGINDASH, "": Chem.BondDir.NONE}
    for b in molecule.bonds:
        n = mol.AddBond(index[b.begin], index[b.end], kinds[b.order])
        mol.GetBondWithIdx(n - 1).SetBondDir(directions[b.stereo])
    mol.AddConformer(conformer)
    Chem.SanitizeMol(mol)
    Chem.AssignChiralTypesFromBondDirs(mol)
    Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return {a.GetAtomMapNum(): a.GetProp("_CIPCode") for a in mol.GetAtoms() if a.HasProp("_CIPCode")}


@pytest.mark.parametrize("start, end", [("@", "@"), ("@@", "@@"), ("@", "@@")])
@pytest.mark.parametrize("nucleophile_first", [True, False])
def test_wedges_show_the_right_stereochemistry(start, end, nucleophile_first):
    reactants = ["[OH-:1]", f"[CH3:4][C{start}H:2]([Br:3])[CH2:5][CH3:6]"]
    product = f"[OH:1][C{end}H:2]([CH3:4])[CH2:5][CH3:6]"
    data = {
        "steps": [
            {
                "reactants": reactants if nucleophile_first else reactants[::-1],
                "arrows": [
                    {"from": {"lone_pair": 1}, "to": {"new_bond": [1, 2]}},
                    {"from": {"bond": [2, 3]}, "to": {"atom": 3}},
                ],
                "products": [product, "[Br-:3]"],
            }
        ]
    }
    drawn = [drawn_cip(m) for m in layout(from_dict(data)).molecules]
    for molecule, smiles in ((max(drawn[:2], key=len), reactants[1]), (max(drawn[2:], key=len), product)):
        atom = next(a for a in parse_species(smiles).GetAtoms() if a.GetAtomMapNum() == 2)
        assert molecule == {2: atom.GetProp("_CIPCode")}


# --- text ------------------------------------------------------------------


@pytest.mark.parametrize(
    "text, subs",
    [
        ("H2O", ["2"]),
        ("H2SO4 (cat.)", ["2", "4"]),
        ("Pd(PPh3)4", ["3", "4"]),
        ("K2CO3, 2 equiv", ["2", "3"]),
        ("25 °C", []),
        ("2 equiv", []),
        ("10% NaOH, 2 h", []),
        ("THF, -78 °C", []),
        ("attack at C2", []),
    ],
)
def test_formula_subscripts(text, subs):
    runs = style_formula(text)
    assert "".join(t for t, _ in runs) == text
    assert [t for t, s in runs if s == "sub"] == subs


def test_ions_and_names():
    assert style_formula("H3O+")[-1] == ("+", "sup")
    assert ("N", "sub") in style_name("SN2 reaction")
    assert style_name("SNAKE 2") == [("SNAKE 2", "normal")]


def test_show_all_lone_pairs(example):
    data = example("sn2")
    data["show_lone_pairs"] = "all"
    dots = layout(from_dict(data)).dots
    # OH-: 3, Br: 3, methanol O: 2, bromide: 4
    assert len(dots) == 12


def test_lone_pair_styles(example):
    for style, tag in (("lines", "line"), ("dots", "circle")):
        data = example("sn2")
        data["lone_pair_style"] = style
        root = ET.fromstring(to_svg(layout(from_dict(data))).encode())
        pairs = [g for g in root.iter(f"{SVG}g") if "lone-pair" in g.get("class", "")]
        assert len(pairs) == 3
        assert {e.tag for g in pairs for e in g} == {SVG + tag}
    assert load(MECHANISMS[0]).lone_pair_style == "lines"


def test_unpaired_electrons_stay_dots():
    dots = scene_of(RADICAL).dots
    assert dots and all(len(d.points) == 1 and not d.line for d in dots)


# --- command line ----------------------------------------------------------


def test_render_writes_file(tmp_path):
    out = tmp_path / "out.svg"
    assert cli.main(["render", str(MECHANISMS[0]), "-o", str(out)]) == 0
    ET.parse(out)


def test_render_writes_nothing_when_invalid(tmp_path, example):
    data = example("sn2")
    del data["steps"][0]["arrows"][1]
    source, out = tmp_path / "bad.json", tmp_path / "out.svg"
    source.write_text(json.dumps(data), encoding="utf-8")
    assert cli.main(["render", str(source), "-o", str(out)]) == 1
    assert not out.exists()


def test_text_is_escaped(example):
    data = example("sn2")
    data["title"] = "A < B & C"
    data["steps"][0]["conditions"] = {"above": "<x> & \"y\""}
    root = ET.fromstring(to_svg(layout(from_dict(data))).encode())
    assert root.find(f"{SVG}title").text == "A < B & C"
