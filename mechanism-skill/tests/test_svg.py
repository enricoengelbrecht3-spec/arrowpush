import json
import re
import xml.etree.ElementTree as ET
from functools import lru_cache

import pytest
from rdkit import Chem

import mechanism as cli
from conftest import MECHANISMS, RADICAL, scene_of
from condense import without_repeats
from layout import _samples, layout, main_line, molecules_at_arrow, parts, style_formula, style_name
from model import FormatError, from_dict, load, parse_species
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


@pytest.mark.parametrize("path", [p for p in MECHANISMS if p != RADICAL], ids=lambda p: p.stem)
def test_molecules_enter_above_and_leave_below_the_arrow(path):
    scene = scene_of(path)
    at, arrows = iter(scene.molecules), iter(scene.arrows)
    for part in parts(load(path)):
        for step, (main, kept) in zip(part.steps, main_line(part)):
            arrow = next(arrows)
            level = arrow.start[1]
            entering, going = molecules_at_arrow(step, main, kept)
            for place, group in (("line", [step.reactants[main]]), ("above", entering), ("below", going)):
                for _ in group:
                    molecule = next(at)
                    xs, ys = zip(*((a.x, a.y) for a in molecule.atoms))
                    if place == "line":
                        assert max(xs) < arrow.start[0] and min(ys) - 0.1 <= level <= max(ys) + 0.1
                    else:
                        assert arrow.start[0] < min(xs) and max(xs) < arrow.end[0]
                        assert max(ys) < level if place == "above" else min(ys) > level
        next(at)  # the final product of this part
    assert not list(at)
    assert not [t for t in scene.texts if t.kind == "plus"]


def test_a_simple_step_stays_on_one_line(example):
    scene = scene_of(RADICAL)
    (plus,), (arrow,) = [t for t in scene.texts if t.kind == "plus"], scene.arrows
    assert abs(plus.runs[0].y - 0.35 * 12 - arrow.start[1]) < 0.01
    data = example("radical")
    data["steps"][0]["conditions"] = {"above": "ROOR"}
    assert not [t for t in layout(from_dict(data)).texts if t.kind == "plus"]


@each
def test_conditions_stand_between_the_arrow_and_the_molecules_above(path):
    scene = scene_of(path)
    for arrow in scene.arrows:
        texts = [t for t in scene.texts if t.kind == "condition" and t.step == arrow.step]
        for text in texts:
            assert max(b[3] for b in text.boxes) < arrow.start[1]
            for molecule in scene.molecules:
                if molecule.step == arrow.step and arrow.start[0] < molecule.atoms[0].x < arrow.end[0]:
                    ys = [a.y for a in molecule.atoms]
                    assert max(ys) < min(b[1] for b in text.boxes) or min(ys) > arrow.start[1]


def test_only_one_way_arrows_mark_what_leaves():
    def signs(name):
        return [t.step for t in scene_of(next(p for p in MECHANISMS if p.stem == name)).texts if t.kind == "minus"]

    assert signs("sn2") == [1] and signs("nitration") == [6]
    assert signs("aldol") == signs("e1") == signs("fischer") == []


def test_unchanged_molecules_are_drawn_once(example):
    data = example("sn2")
    for side in ("reactants", "products"):
        data["steps"][0][side].append("[CH3:31][CH2:32][NH:33][CH2:34][CH3:35]")
    scene = layout(from_dict(data))
    (spectator,) = [m for m in scene.molecules if m.atoms[0].map == 33]
    assert spectator.atoms[0].y < scene.arrows[0].start[1]


def test_compound_numbers_of_a_row_are_level():
    numbers = [t for t in scene_of(next(p for p in MECHANISMS if p.stem == "aldol")).texts if t.kind == "number"]
    assert len(numbers) == 5 and len({round(t.runs[0].y, 2) for t in numbers}) == 1


def test_new_part_starts_a_new_row_with_its_own_molecule(example):
    data = example("nitration")
    scene = layout(from_dict(data))
    levels = [round(a.start[1]) for a in scene.arrows]
    assert levels[1] < levels[2]
    first, second = parts(from_dict(data))
    assert [len(first.steps), len(second.steps)] == [2, 4]
    assert second.steps[0].reactants[main_line(second)[0][0]].startswith("[CH:11]1")
    data["steps"][2]["new_part"] = "yes"
    with pytest.raises(FormatError, match="new_part"):
        from_dict(data)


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
            if atom.label and not atom.hidden:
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


def test_unconnected_steps_keep_the_product_on_the_line():
    """Step 2 starts from other molecules, so the product of step 1 is still shown."""
    proton = lambda a, h, b: [{"from": {"lone_pair": a}, "to": {"new_bond": [a, h]}},
                              {"from": {"bond": [h, b]}, "to": {"atom": b}}]  # fmt: skip
    scene = layout(from_dict({"steps": [
        {"reactants": ["[CH3:1][O-:2]", "[H:3][Cl:4]"], "arrows": proton(2, 3, 4),
         "products": ["[CH3:1][O:2][H:3]", "[Cl-:4]"]},
        {"reactants": ["[CH3:11][S-:12]", "[H:13][Br:14]"], "arrows": proton(12, 13, 14),
         "products": ["[CH3:11][S:12][H:13]", "[Br-:14]"]},
    ]}))  # fmt: skip
    (plus,) = [t for t in scene.texts if t.kind == "plus"]
    assert abs(plus.runs[0].y - 0.35 * 12 - scene.arrows[1].start[1]) < 0.01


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
    assert ACCENT not in to_svg(scene) and ACCENT in to_svg(scene, red=True)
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
    # Br: 3, OH-: 3, bromide: 4, methanol O: 2
    assert len(dots) == 12


def test_lone_pair_styles(example):
    for style, tag in (("lines", "line"), ("dots", "circle")):
        data = example("sn2")
        data["lone_pair_style"] = style
        root = ET.fromstring(to_svg(layout(from_dict(data))).encode())
        pairs = [g for g in root.iter(f"{SVG}g") if "lone-pair" in g.get("class", "")]
        assert len(pairs) == 3
        assert {e.tag for g in pairs for e in g} == {SVG + tag}
    scene = scene_of(MECHANISMS[0])
    assert not [d for d in scene.dots if len(d.points) == 2]  # none by default


@each
def test_charges_are_circled_like_in_chemdraw(path):
    charges = [g for g in tree_of(path).iter(f"{SVG}g") if g.get("class") == "charge"]
    drawn = [a for m in scene_of(path).molecules for a in m.atoms if a.label and re.search("[+\u2212]", a.label.text)]
    assert len(charges) == len(drawn)


@each
def test_bonds_are_not_hidden_by_labels(path):
    for molecule in scene_of(path).molecules:
        spots = {a.map: (a.x, a.y) for a in molecule.atoms}
        for bond in molecule.bonds:
            if bond.order == 1 and not bond.stereo:
                (x0, y0, x1, y1), (a, b) = bond.lines[0], (spots[bond.begin], spots[bond.end])
                full = np.hypot(b[0] - a[0], b[1] - a[1])
                assert np.hypot(x1 - x0, y1 - y0) > 0.2 * full, (bond.begin, bond.end)
                for atom in molecule.atoms:  # a charge must not cut into a bond
                    for run, box in zip(atom.label.runs, atom.label.boxes) if atom.label else ():
                        if run.style == "circle":
                            points = np.linspace(a, b, 30)
                            inside = [box[0] < x < box[2] and box[1] < y < box[3] for x, y in points]
                            assert not any(inside), (bond.begin, bond.end, atom.map)


def steps_of(*pairs):
    return from_dict({"steps": [
        {"reactants": r, "products": p, "arrows": [{"from": {"lone_pair": 1}, "to": {"atom": 1}}]} for r, p in pairs
    ]})  # fmt: skip


def test_main_line_follows_the_final_product():
    ylide, ketone = "[CH2-:1][P+:2]([CH3:3])([CH3:4])[CH3:5]", "[CH3:6][C:7](=[O:8])[CH3:9]"
    ring = "[CH2:1]1[P:2]([CH3:3])([CH3:4])([CH3:5])[O:8][C:7]1([CH3:6])[CH3:9]"
    ends = ["[CH2:1]=[C:7]([CH3:6])[CH3:9]", "[O:8]=[P:2]([CH3:3])([CH3:4])[CH3:5]"]
    assert main_line(steps_of(([ylide, ketone], [ring]), ([ring], ends))) == [(1, 0), (0, 0)]


def test_main_line_does_not_depend_on_the_order(example):
    data = example("aldol")
    before = [s["reactants"][m] for s, (m, _) in zip(data["steps"], main_line(from_dict(data)))]
    for step in data["steps"]:
        step["reactants"].reverse()
    for step in data["steps"][:-1]:
        step["products"].reverse()
    assert [s["reactants"][m] for s, (m, _) in zip(data["steps"], main_line(from_dict(data)))] == before


@pytest.mark.parametrize("text, left", [
    ("NaOEt", ""), ("NaOEt, THF", "THF"), ("EtOH", ""), ("0 °C, EtOH", "0 °C"), ("NaOEt (cat.)", "NaOEt (cat.)"),
    ("heat", "\u0394T"), ("NaOEt, heat", "\u0394T"), ("CH3CH2OH; NaOEt; 2 h", "2 h"), ("H2O", "H2O"), ("", ""),
])  # fmt: skip
def test_conditions_do_not_repeat_drawn_molecules(text, left):
    drawn = [parse_species("[CH3:1][CH2:2][O-:3]"), parse_species("[CH3:4][CH2:5][O:6][H:7]")]
    assert without_repeats(text, drawn) == left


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
