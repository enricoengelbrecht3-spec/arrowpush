import copy
import json

import pytest

import mechanism as cli
from conftest import MECHANISMS, EXAMPLES
from model import FormatError, from_dict, load, parse_species
from validate import State, match_compounds, validate


def errors_of(data):
    return validate(from_dict(data)).errors


def step(reactants, arrows, products, **extra):
    return {"steps": [{"reactants": reactants, "arrows": arrows, "products": products, **extra}]}


def arrow(source, target, electrons=2):
    return {"from": source, "to": target, "electrons": electrons}


SN2 = dict(
    reactants=["[OH-:1]", "[CH3:2][Br:3]"],
    arrows=[
        arrow({"lone_pair": 1}, {"new_bond": [1, 2]}),
        arrow({"bond": [2, 3]}, {"atom": 3}),
    ],
    products=["[OH:1][CH3:2]", "[Br-:3]"],
)


def sn2(**changes):
    return copy.deepcopy(step(**{**SN2, **changes}))


def test_five_examples_exist():
    assert len(EXAMPLES) == 5


@pytest.mark.parametrize("path", MECHANISMS, ids=lambda p: p.stem)
def test_mechanisms_pass(path):
    report = validate(load(path))
    assert report.errors == []
    assert report.warnings == []


# --- broken copies ---------------------------------------------------------


def test_missing_arrow_names_step_arrow_and_atom():
    (error,) = errors_of(sn2(arrows=SN2["arrows"][:1]))
    assert error.startswith("Step 1, arrow 1: atom C2 would have 10 electrons (maximum 8).")
    assert "a bond to C2 is formed but no bond to it is broken" in error


def test_missing_arrow_in_each_example_fails(example):
    for path in MECHANISMS:
        data = json.loads(path.read_text(encoding="utf-8"))
        for s in range(len(data["steps"])):
            for a in range(len(data["steps"][s]["arrows"])):
                broken = json.loads(path.read_text(encoding="utf-8"))
                del broken["steps"][s]["arrows"][a]
                if not broken["steps"][s]["arrows"]:
                    continue
                found = errors_of(broken)
                assert any(e.startswith(f"Step {s + 1}") for e in found), (path.stem, s, a)


def test_wrong_charge(example):
    data = example("aldol")
    data["steps"][0]["products"][1] = "[CH2:3]=[CH:4][O:5]"
    text = "\n".join(errors_of(data))
    assert "Step 1: total charge is -1 in the reactants but 0 in the products" in text
    assert "Step 1: the arrows do not give the stated products" in text


def test_wrong_charge_same_total_shows_both_values():
    text = "\n".join(errors_of(sn2(products=["[OH-:1][CH3:2]", "[Br:3]"])))
    assert "O1 has 9 electrons (maximum 8)" in text


def test_five_bond_carbon_in_species():
    text = "\n".join(errors_of(sn2(reactants=["[OH-:1]", "[CH4:2][Br:3]"])))
    assert "Step 1, reactants: C2" in text


def test_new_bond_already_exists():
    data = sn2()
    data["steps"][0]["arrows"][0]["to"] = {"new_bond": [2, 3]}
    text = "\n".join(errors_of(data))
    assert "Step 1, arrow 1: 'new_bond' target C2-Br3 already exists (order 1)" in text


def test_bond_does_not_exist():
    data = sn2()
    data["steps"][0]["arrows"][0]["to"] = {"bond": [1, 2]}
    assert "Step 1, arrow 1: 'bond' target O1-C2 does not exist" in errors_of(data)[0]


def test_wrong_product_shows_expected_and_actual(example):
    data = example("aldol")
    data["steps"][1]["products"] = ["[O:5]=[CH:4][CH2:3][O:8][CH-:7][CH3:6]"]
    (error, *_) = errors_of(data)
    assert error.startswith("Step 2: the arrows do not give the stated products")
    assert "Stated in 'products':" in error and "Result of the arrows:" in error
    assert "Bond C3-C7: order 1 from the arrows, 0 stated" in error
    assert "O8: charge -1 from the arrows, 0 stated" in error


def test_changed_atom_between_steps(example):
    data = example("aldol")
    data["steps"][2]["reactants"][0] = "[O:5]=[CH:4][CH2:3][CH:7]([CH3:6])[OH:8]"
    text = "\n".join(errors_of(data))
    assert "Step 3, reactant 1:" in text and "changed since step 2" in text
    assert "Last known form:" in text


def test_atom_balance():
    text = "\n".join(errors_of(sn2(products=["[OH:1][CH3:2]"])))
    assert "Step 1: Br3 in the reactants but not in the products" in text


def test_hydrogen_count_balance():
    text = "\n".join(errors_of(sn2(products=["[OH:1][CH2:2]", "[Br-:3]"])))
    assert "C2 has 3 attached H in the reactants but 2 in the products" in text


def test_all_errors_are_reported():
    data = sn2()
    data["steps"][0]["arrows"] = [
        arrow({"lone_pair": 2}, {"new_bond": [1, 2]}),
        arrow({"bond": [1, 3]}, {"atom": 3}),
        arrow({"lone_pair": 9}, {"new_bond": [9, 2]}),
    ]
    text = "\n".join(errors_of(data))
    assert "arrow 1: C2 has no lone pair" in text
    assert "arrow 2: there is no bond O1-Br3" in text
    assert "arrow 3: atom 9 not found" in text


@pytest.mark.parametrize(
    "bad, message",
    [
        (arrow({"lone_pair": 1}, {"new_bond": [2, 1]}), None),
        (arrow({"lone_pair": 1}, {"bond": [2, 3]}), "not part of the target bond"),
        (arrow({"lone_pair": 1}, {"atom": 2}), "cannot move to an atom"),
        (arrow({"radical": 1}, {"new_bond": [1, 2]}, 1), "has no unpaired electron"),
        (arrow({"bond": [2, 3]}, {"atom": 1}), "does not contain the target atom"),
        (arrow({"bond": [2, 3]}, {"bond": [3, 2]}), "same bond"),
    ],
)
def test_arrow_connection_rules(bad, message):
    text = "\n".join(errors_of(sn2(arrows=[bad, SN2["arrows"][1]])))
    assert (message in text) if message else text == ""


def test_two_bonds_must_share_an_atom():
    data = step(
        ["[CH3:1][CH3:2]", "[CH2:3]=[CH2:4]"],
        [arrow({"bond": [1, 2]}, {"bond": [3, 4]})],
        ["[CH3:1][CH3:2]", "[CH2:3]=[CH2:4]"],
    )
    assert "share no atom" in errors_of(data)[0]


def test_same_lone_pair_cannot_be_used_twice():
    data = step(
        ["[NH3:1]", "[CH3+:2]", "[CH3+:3]"],
        [arrow({"lone_pair": 1}, {"new_bond": [1, 2]}), arrow({"lone_pair": 1}, {"new_bond": [1, 3]})],
        ["[NH3+:1]([CH3:2])[CH3:3]"],
    )
    assert any("arrow 1 and 2: 4 electrons are taken, but N1 has only 2" in e for e in errors_of(data))


def test_lonely_fishhook():
    data = step(
        ["[Br:1]", "[CH2:2]=[CH2:3]"],
        [arrow({"radical": 1}, {"new_bond": [1, 2]}, 1), arrow({"bond": [2, 3]}, {"atom": 3}, 1)],
        ["[Br:1][CH2:2][CH2:3]"],
    )
    text = "\n".join(errors_of(data))
    assert "order 0.5" in text and "fishhook arrow without its partner" in text


def test_homolysis():
    data = step(
        ["[Br:1][Br:2]"],
        [arrow({"bond": [1, 2]}, {"atom": 1}, 1), arrow({"bond": [1, 2]}, {"atom": 2}, 1)],
        ["[Br:1]", "[Br:2]"],
    )
    assert errors_of(data) == []


def test_resonance_must_keep_sigma_bonds():
    assert "must not make or break sigma bonds" in errors_of(sn2(type="resonance"))[0]


# --- between steps ---------------------------------------------------------


def test_hydrogen_may_be_exposed_later(example):
    # E1 step 3 maps a hydrogen that was only a count in steps 1 and 2.
    assert errors_of(example("e1")) == []


def test_hydrogen_must_not_change_its_host(example):
    data = example("fischer")
    s = data["steps"][3]
    for side in ("reactants", "products"):
        s[side] = [x.replace("H:9", "H:5") for x in s[side]]
    for a in s["arrows"]:
        for end in ("from", "to"):
            for key, value in a[end].items():
                if isinstance(value, list):
                    a[end][key] = [5 if v == 9 else v for v in value]
    text = "\n".join(errors_of(data))
    assert "Step 4, reactant 2: H5 was last on O3" in text


def test_mapped_hydrogen_must_keep_its_number():
    def protonation(h):
        return {
            "reactants": ["[OH-:1]", f"[H:{h}][Br:3]"],
            "arrows": [arrow({"lone_pair": 1}, {"new_bond": [1, h]}), arrow({"bond": [h, 3]}, {"atom": 3})],
            "products": [f"[OH:1][H:{h}]", "[Br-:3]"],
        }

    first = {
        "reactants": ["[H:4][OH2+:5]", "[Br-:3]"],
        "arrows": [arrow({"lone_pair": 3}, {"new_bond": [3, 4]}), arrow({"bond": [4, 5]}, {"atom": 5})],
        "products": ["[H:4][Br:3]", "[OH2:5]"],
    }
    assert errors_of({"steps": [first, protonation(4)]}) == []
    text = "\n".join(errors_of({"steps": [first, protonation(20)]}))
    assert "Step 2, reactant 2: H20 on Br3 replaces a hydrogen" in text


def test_unused_species_may_be_dropped(example):
    # Water from step 1 of the Fischer esterification is not listed in step 2.
    assert errors_of(example("fischer")) == []


# --- warnings --------------------------------------------------------------


def test_stereocentre_warning():
    data = step(
        ["[OH-:1]", "[CH3:4][C@H:2]([Br:3])[CH2:5][CH3:6]"],
        SN2["arrows"],
        ["[OH:1][CH:2]([CH3:4])[CH2:5][CH3:6]", "[Br-:3]"],
    )
    report = validate(from_dict(data))
    assert report.errors == []
    assert any("stereocentre C2 disappears" in w for w in report.warnings)


def test_electron_deficient_warning_once():
    loss = {
        "reactants": ["[H:2][BH2:1]"],
        "arrows": [arrow({"bond": [1, 2]}, {"atom": 2})],
        "products": ["[H-:2]", "[BH2+:1]"],
    }
    back = {
        "reactants": loss["products"],
        "arrows": [arrow({"lone_pair": 2}, {"new_bond": [1, 2]})],
        "products": loss["reactants"],
    }
    report = validate(from_dict({"steps": [loss, back]}))
    assert report.errors == []
    assert report.warnings == ["Step 1, products: B1 has only 4 valence electrons"]


# --- parsing ---------------------------------------------------------------


def test_mapped_hydrogens_survive():
    mol = parse_species("[H:5][O+:1]([H:6])[H:7]")
    assert sorted(a.GetAtomMapNum() for a in mol.GetAtoms()) == [1, 5, 6, 7]
    assert parse_species("[H:1][H:2]").GetNumAtoms() == 2


def test_kekule_forms_of_benzene_are_equal():
    one = "[CH:1]1=[CH:2][CH:3]=[CH:4][CH:5]=[CH:6]1"
    two = "[CH:1]1[CH:2]=[CH:3][CH:4]=[CH:5][CH:6]=1"
    a, b = (State.from_mols([parse_species(s)]) for s in (one, two))
    assert a.bonds != b.bonds
    assert a.smiles() == b.smiles()


def test_written_double_bonds_stay_where_they_are():
    for smiles, double in (
        ("[CH:1]1=[CH:2][CH:3]=[CH:4][CH:5]=[CH:6]1", {(1, 2), (3, 4), (5, 6)}),
        ("[CH:1]1[CH:2]=[CH:3][CH:4]=[CH:5][CH:6]=1", {(2, 3), (4, 5), (1, 6)}),
    ):
        bonds = State.from_mols([parse_species(smiles)]).bonds
        assert {tuple(sorted(k)) for k, order in bonds.items() if order == 2} == double


def test_lowercase_input_is_kekulized():
    bonds = State.from_mols([parse_species("[cH:1]1[cH:2][cH:3][cH:4][cH:5][nH0:6]1")]).bonds
    assert sorted(bonds.values()) == [1, 1, 1, 2, 2, 2]


@pytest.mark.parametrize("smiles", ["[Br+:1]1[CH2:2][CH2:3]1", "[Al-:1]([Cl:2])([Cl:3])([Cl:4])[Cl:5]", "[Li+:1]", "[CH3:1][Mg:2][Br:3]", "[BH4-:1]", "[CH3:1][P:2]([CH3:3])([CH3:4])=[CH2:5]", "[O:1]=[Os:2](=[O:3])(=[O:4])=[O:5]"])
def test_common_reagents_are_accepted(smiles):
    state = State.from_mols([parse_species(smiles)])
    assert len(state.smiles()) == 1
    assert min(state.nonbonding.values()) >= 0


@pytest.mark.parametrize(
    "smiles, message",
    [
        ("[CH3:1]C", "no map number"),
        ("[CH3:1][CH3:1]", "used more than once"),
        ("[CH3:1", "invalid SMILES"),
        ("[Na+:1].[OH-:2]", "several molecules"),
    ],
)
def test_bad_smiles(smiles, message):
    with pytest.raises(FormatError, match=message):
        parse_species(smiles)


def test_duplicate_map_number_across_species():
    text = "\n".join(errors_of(sn2(reactants=["[OH-:1]", "[CH3:1][Br:3]"])))
    assert "reactant 2: map number 1 is already used in reactant 1" in text


# --- compound numbers -------------------------------------------------------


def test_compound_numbers_match_with_exposed_hydrogens(example):
    names, errors = match_compounds(from_dict(example("aldol")))
    assert errors == []
    # Acetaldehyde is number 1 with and without a drawn hydrogen.
    assert names["[H:2][CH2:3][CH:4]=[O:5]"] == names["[CH3:6][CH:7]=[O:8]"] == "1"
    assert names["[O:5]=[CH:4][CH2:3][CH:7]([CH3:6])[O:8][H:2]"] == "4"


@pytest.mark.parametrize(
    "compounds, message",
    [
        ({"9": "CCCC"}, "Compound 9: 'CCCC' does not occur in any step"),
        ({"9": "C("}, "Compound 9: invalid SMILES"),
        ({"1": "CC=O", "2": "O=CC"}, "Compounds 1 and 2 are the same molecule"),
    ],
)
def test_wrong_compound_numbers(example, compounds, message):
    data = {**example("aldol"), "compounds": compounds}
    assert message in "\n".join(errors_of(data))


# --- format and command line ------------------------------------------------


def test_format_errors_are_collected():
    with pytest.raises(FormatError) as info:
        from_dict({"titel": "x", "steps": [{"type": "maybe", "reactants": [], "products": ["[H+:1]"], "arrows": [
            {"from": {"radical": 1}, "to": {"atom": 1}},
            {"from": {"bond": [1]}, "to": {"new_bond": [1, 1]}},
        ]}]})
    text = str(info.value)
    for part in ("'titel'", "'maybe'", "'reactants'", 'needs "electrons": 1', "Step 1, arrow 2: 'bond'", "'new_bond'"):
        assert part in text


def test_check_exit_codes(tmp_path, capsys):
    assert cli.main(["check", str(EXAMPLES[0])]) == 0
    bad = tmp_path / "bad.json"
    bad.write_text(json.dumps(sn2(arrows=SN2["arrows"][:1])), encoding="utf-8")
    assert cli.main(["check", str(bad)]) == 1
    assert "10 electrons" in capsys.readouterr().err
    bad.write_text("{", encoding="utf-8")
    assert cli.main(["check", str(bad)]) == 1
    assert cli.main(["check", str(tmp_path / "none.json")]) == 1
