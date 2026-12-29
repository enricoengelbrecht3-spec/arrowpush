# arrowpush: build specification

Build a Claude skill called `reaction-mechanisms`. It lets Claude create organic reaction mechanisms with curved electron-pushing arrows, check them, and draw them as SVG. On request it also writes an editable ChemDraw file (`.cdxml`).

Typical request to the finished skill: "Show me the mechanism of the Claisen condensation."

## 1. Core principle

Claude writes only the chemistry. Code does all the geometry.

```
Claude -> mechanism.json -> validate -> layout -> scene -+-> SVG    (always)
                                                         +-> CDXML  (only on request)
```

- Claude must never write coordinates, SVG or CDXML by hand.
- `layout` calculates every position exactly once and returns a scene.
- Both writers only translate the scene. They contain no chemistry and make no layout decisions, so both outputs look the same.

### Out of scope

Do not build a CDXML parser or importer, a library of named reactions, a quiz mode, a step-by-step viewer, a web app, or a reaction predictor.

## 2. Technology

- Python 3.10+
- Only runtime dependency: `rdkit` (installed with pip). Use the standard library for JSON, SVG and XML.
- Tests: `pytest`. A tool to turn SVG into PNG for visual checks is allowed as a development dependency.
- The skill must work without network access once RDKit is installed.

## 3. Repository

```
arrowpush/
├── README.md
├── SPEC.md
├── pyproject.toml
├── reaction-mechanisms/          # the skill; this folder is what gets zipped
│   ├── SKILL.md
│   ├── scripts/
│   │   ├── mechanism.py          # command-line entry point
│   │   ├── model.py              # data classes, JSON loading, format errors
│   │   ├── validate.py
│   │   ├── layout.py
│   │   ├── to_svg.py
│   │   └── to_cdxml.py
│   ├── references/
│   │   ├── format.md             # full JSON format
│   │   └── arrow-conventions.md  # arrow-pushing rules, common mistakes
│   └── examples/                 # the five example mechanisms as JSON
├── tests/
└── tools/build_skill.py          # makes dist/reaction-mechanisms.zip
```

Command line:

```
python scripts/mechanism.py check  in.json
python scripts/mechanism.py render in.json -o out.svg [--cdxml out.cdxml]
```

`render` always validates first and writes nothing if validation fails. Exit code is 0 on success and 1 on failure.

## 4. Mechanism format

```json
{
  "title": "Aldol addition of acetaldehyde",
  "steps": [
    {
      "label": "Enolate formation",
      "type": "equilibrium",
      "reactants": ["[OH-:1]", "[H:2][CH2:3][CH:4]=[O:5]"],
      "arrows": [
        {"from": {"lone_pair": 1}, "to": {"new_bond": [1, 2]}},
        {"from": {"bond": [2, 3]}, "to": {"bond": [3, 4]}},
        {"from": {"bond": [4, 5]}, "to": {"atom": 5}}
      ],
      "products": ["[OH:1][H:2]", "[CH2:3]=[CH:4][O-:5]"],
      "conditions": {"above": "NaOH", "below": "H2O"}
    }
  ]
}
```

### Species

- SMILES in which **every written atom has a map number**. Map numbers are unique within a step and mean the same atom throughout the whole mechanism.
- A hydrogen that takes part in an arrow must be its own mapped atom, e.g. `[H:2]`. All others stay as a hydrogen count, e.g. `[CH2:3]`.
- Use Kekulé form, not lowercase aromatic atoms, for any ring whose bonds are used by an arrow.
- `reactants` and `products` are lists with one molecule per entry, in left-to-right drawing order.

### Step fields

| Field | Meaning |
|---|---|
| `type` | `forward` (default), `equilibrium` or `resonance`. Sets the arrow between states. |
| `arrows` | List of curved arrows. |
| `conditions` | Optional text `above` and `below` the reaction arrow. |
| `label` | Optional step name. |

### Arrows

| Part | Allowed forms |
|---|---|
| `from` | `{"lone_pair": a}`, `{"bond": [a, b]}`, `{"radical": a}` |
| `to` | `{"atom": a}`, `{"bond": [a, b]}` (existing bond), `{"new_bond": [a, b]}` (atoms not bonded yet) |
| `electrons` | `2` (default, full arrowhead) or `1` (fishhook) |

`{"radical": a}` is only valid with `"electrons": 1`.

## 5. Validator

This is the most important part. It must *apply* the arrows and compare the result with the stated products.

### Algorithm

1. Parse each reactant and convert it to Kekulé form.
2. For each atom, store the attached hydrogen count and the number of nonbonding electrons:
   `nonbonding = outer electrons - formal charge - sum of bond orders - attached H`
3. For each bond, store its order.
4. Apply all arrows of the step together. For an arrow moving `n` electrons:
   - from a lone pair or radical: `nonbonding -= n`
   - from a bond: `order -= n / 2`
   - to an atom: `nonbonding += n`
   - to a bond or new bond: `order += n / 2`
5. Recalculate formal charges from the same formula. Never update charges by hand.
6. Build the resulting molecules, sanitize them, and compare canonical SMILES (with map numbers, without stereochemistry) against the stated products.

Half-integer bond orders are normal *while* fishhook arrows are being applied. Every order must be a whole number from 0 to 3 at the end.

### Checks

Errors:

- Invalid SMILES, a missing or duplicate map number, or an arrow that refers to an unknown atom
- `bond` used where there is no bond, or `new_bond` where one already exists
- A lone pair or radical source without enough electrons
- Source and target that do not connect: a lone pair or radical must be on an atom of the target bond, a bond source must contain the target atom, and two bonds must share an atom
- Too many electrons: more than 2 for H, more than 8 for period 2 elements
- Reactants and products with different atoms, hydrogen counts or total charge
- The result of the arrows differs from the stated products
- Between steps: an atom seen before appears in a species that does not match its last known form. A species made only of new map numbers is an added reagent and is allowed. Leaving species out of later steps is allowed.
- A `resonance` step that changes sigma bonds, i.e. one that adds or removes a connection between atoms

Warnings:

- A period 2 atom with fewer than 6 electrons
- Stereocentres that appear, disappear or change. The arrows cannot prove stereochemistry.

### Error messages

Claude reads these to repair its own JSON, so each one must name the step, the arrow and the atoms, and show expected and actual results:

```
Step 1, arrow 1: atom C2 would have 10 electrons (maximum 8).
  Likely cause: a bond to C2 is formed but no bond to it is broken.
```

Report all errors found, not just the first.

### Limits

A valid result means the electron bookkeeping is consistent. It does not prove that the pathway is the real one. State this in the README and in `SKILL.md`.

### RDKit details

These were checked with RDKit 2026.09.3:

- `Chem.MolFromSmiles` **removes mapped hydrogens by default**: `[H:5][O+:1]([H:6])[H:7]` turns into `[OH3+:1]`. Always parse with `SmilesParserParams` and `removeHs = False`.
- When building the result molecule, set `NoImplicit`, the explicit H count, the formal charge and the radical electrons on each atom. Otherwise RDKit adds hydrogens and hides mistakes.
- When comparing species, compare sorted canonical SMILES of sanitized molecules, so that two Kekulé forms of the same ring count as equal.

## 6. Layout

### Molecules

- Get 2D coordinates from RDKit (prefer CoordGen, fall back to the default method). Scale to a bond length of 14.4 pt.
- RDKit's y axis points up, while SVG and CDXML point down. Flip y once, in `layout.py`, and nowhere else.
- Keep atoms that carry over from one step to the next in the same orientation: align each new structure to the previous one using shared map numbers.
- In intermolecular steps, place the reacting molecules so that the two atoms forming a bond face each other with a clear gap.

### Drawing style

- Skeletal formulas: hide carbon labels, except for isolated carbons such as CH4, carbons with a charge or radical, and carbons where a label is needed for clarity.
- Show heteroatoms with their hydrogens (`OH`, `NH2`), placing the H on the side away from the bonds.
- Draw explicitly mapped hydrogens with their bond.
- Show all formal charges. Show lone pairs as two dots on atoms where an arrow starts at a lone pair. An option `show_lone_pairs: "all"` at the top level of the JSON shows them everywhere.
- Never show map numbers in the output.
- Style: 0.6 pt lines, 10 pt Arial or Helvetica labels, wedge and hashed bonds from the SMILES stereochemistry.

### Curved arrows

- Cubic Bézier curves.
- An arrow from a lone pair starts at its dots. An arrow from a bond starts at the bond's midpoint.
- An arrow to an atom ends just outside its label. An arrow to an existing bond ends at its midpoint. An arrow to a new bond ends near the atom being attacked, if that is the atom that did not supply the electrons, otherwise between the two atoms.
- Try both sides and several heights for each curve. Score them by overlap with atoms, labels, bonds and other arrows, and use the best one.
- Pick lone pair positions that are free of bonds and, where possible, point towards the arrow's target.
- `electrons: 1` gives a one-sided fishhook head.

### Page

- Order: reactants with their curved arrows, then the reaction arrow, then the next state. The products of step n and the reactants of step n+1 are drawn **once** when they are the same. New reagents are added next to them with a `+`.
- Break into a new row when a line would be wider than about 700 pt. The row break must be clearly readable.
- `resonance` steps use a double-headed arrow, `equilibrium` steps use two half arrows.
- Nothing may overlap or be cut off.

### Scene

`layout.py` returns plain data classes: molecules (atoms, bonds), labels, electron dots, curved arrows, reaction arrows, plus signs and text, all with final positions in pt. Both writers use only this.

## 7. SVG output

- One self-contained file with a correct `viewBox`, no scripts and no external fonts or files.
- White background by default, with a `--transparent` option.
- Curved arrows in one accent colour, everything else black. `--mono` makes everything black.
- Draw arrowheads as paths, not SVG `<marker>` elements, because some viewers show markers incorrectly.
- Include `<title>` and give elements useful classes (`atom`, `bond`, `curved-arrow`, `step-1`).
- Turn formulas in conditions into proper subscripts (`H2O`, `H2SO4`) without changing ordinary numbers such as `25 °C` or `2 equiv`.

## 8. CDXML output

The goal is a file that opens in ChemDraw with **editable structures**, not a picture.

- Molecules: `<fragment>` with `<n>` (atoms) and `<b>` (bonds).
  - Atoms: `id`, `p="x y"`, `Element`, `NumHydrogens`, `Charge`, `Radical`. Atoms with visible labels also have a `<t>` label.
  - Bonds: `B`, `E`, `Order`, and `Display` for stereo (`WedgeBegin`, `WedgedHashBegin`).
- Curved arrows: `<curve>` with `CurvePoints` and arrowhead attributes (`ArrowheadHead="Full"`, or `HalfLeft` / `HalfRight` for fishhooks).
- Reaction arrows: `<arrow>`.
- Conditions, plus signs and step labels: `<t>` with styled `<s>` runs.
- Lone pairs: small dots as graphics, or ChemDraw's own lone pair symbols if these prove reliable. Charges must always be stored on the atom, not only drawn.
- Document settings follow the ACS 1996 style: `BondLength="14.40"`, `LineWidth="0.60"`, `BoldWidth="2.00"`, `ChainAngle="120"`, Arial 10 pt.
- All ids are unique. All text is XML-escaped.

This minimal structure was read correctly by RDKit (as `C[O-]`). ChemDraw itself has **not** been tested, so treat the curve and arrow attributes as a starting point:

```xml
<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE CDXML SYSTEM "http://www.cambridgesoft.com/xml/cdxml.dtd">
<CDXML BondLength="14.40" LineWidth="0.60" LabelFont="3" LabelSize="10">
  <fonttable><font id="3" charset="iso-8859-1" name="Arial"/></fonttable>
  <page id="1">
    <fragment id="2">
      <n id="3" p="100 100"/>
      <n id="4" p="112.47 107.2" Element="8" NumHydrogens="0" Charge="-1">
        <t p="109 110.7"><s font="3" size="10" face="96">O-</s></t>
      </n>
      <b id="5" B="3" E="4"/>
    </fragment>
    <curve id="9" Z="9" ArrowheadHead="Full" ArrowheadType="Solid"
           HeadSize="1000" ArrowheadCenterSize="875" ArrowheadWidth="250"
           CurvePoints="100 90 100 90 105 80 115 80 120 90 120 90"/>
  </page>
</CDXML>
```

If you are unsure how ChemDraw stores something, look for CDXML documentation or ask me for a sample file saved from ChemDraw. Do not guess silently.

## 9. The skill file

`SKILL.md` needs YAML frontmatter with `name: reaction-mechanisms` and a `description`. The description decides when the skill is used, so it should cover requests to show, draw, explain or create a reaction mechanism, electron-pushing or curved arrows, and ChemDraw or CDXML export, in English **and German** ("Reaktionsmechanismus", "Mechanismus zeichnen", "Elektronenpfeile").

Keep the body under about 150 lines and put details in `references/`. Workflow:

1. Check that RDKit can be imported. If not, install it with pip.
2. Work out the mechanism: all steps, proton transfers and intermediates.
3. Write the JSON. Read `references/format.md`, and use the closest example as a model.
4. Run `check`. Fix the chemistry until it passes. Never change the stated products just to make an error disappear.
5. Run `render`. Add `--cdxml` only if the user asked for a ChemDraw file.
6. Look at the rendered image and check for overlaps or misleading arrows before showing it.
7. Give the user the SVG with a short explanation of each step, in the user's language.

Rules to include:

- If the mechanism is uncertain or debated, say so.
- If the user's lecture material shows a different version, follow it and mention the difference.
- If the file cannot pass validation, tell the user instead of drawing something by hand.

## 10. Examples

Write these five as JSON in `examples/`. Each must pass validation:

1. **SN2**: hydroxide and bromomethane
2. **E1**: tert-butanol with acid to 2-methylpropene (protonation, loss of water, deprotonation)
3. **Aldol addition**: acetaldehyde with hydroxide (enolate formation, attack, protonation)
4. **Fischer esterification**: acetic acid and methanol with acid, including all proton transfers
5. **Electrophilic aromatic substitution**: nitration of benzene, including formation of the nitronium ion and the resonance forms of the arenium ion

Also put a small radical mechanism in `tests/`: addition of a bromine atom to ethene, using fishhook arrows.

## 11. Tests

- All examples and the radical mechanism pass validation.
- Broken copies fail with the correct message: a missing arrow, a wrong charge, a five-bond carbon, a `new_bond` that already exists, a wrong product, a changed atom between steps.
- Mapped hydrogens survive parsing.
- The two Kekulé forms of benzene count as equal.
- Every SVG is well-formed XML, everything lies inside the `viewBox`, and no labels overlap.
- Every CDXML is well-formed, and `Chem.MolsFromCDXML` reads back the same molecules with the same charges.
- The number of curved arrows in the SVG and in the CDXML equals the number in the JSON.

Automated tests cannot judge appearance. Convert every example to PNG and look at it yourself.

## 12. Build order

Finish, test and commit each milestone before starting the next.

1. **Format and validator**, with the five examples and the failing cases
2. **Layout and SVG**, starting with SN2, then the others
3. **Skill files**: `SKILL.md`, references and the zip builder
4. **CDXML writer**

Stop after milestone 2 and show me the rendered examples. Stop after milestone 4 so that I can open the files in ChemDraw.

## 13. Done when

- All tests pass.
- All five examples are correct, readable and free of overlaps in SVG.
- I have confirmed that the CDXML files open in ChemDraw with editable structures and correctly placed arrows.
- `dist/reaction-mechanisms.zip` contains the skill folder and works on its own.
- A mechanism that is not among the examples, such as the Claisen condensation, works from a plain request.
