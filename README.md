# arrowpush

A Claude skill that draws organic reaction mechanisms with curved electron-pushing
arrows. You ask for a mechanism in plain words and get a drawing whose electron
bookkeeping has been checked.

![Aldol addition of acetaldehyde](docs/aldol.svg)

- **Checked:** the arrows are applied to the starting materials, and the result must
  match the stated products. A missing arrow or a wrong charge is an error.
- **SVG:** always created, in the style of ChemDraw.
- **ChemDraw:** on request also a `.cdxml` file with editable structures, not a picture.
- **Clear layout:** the main molecule stays on the line. Reagents enter above the reaction
  arrow, with the conditions below them, and what leaves is under the arrow. Simple
  one-step reactions are drawn on one line.
- **Many kinds of steps:** ionic and radical mechanisms, equilibria, resonance structures,
  aromatic rings and stereo bonds.

## What the check does not prove

A mechanism that passes has consistent electron bookkeeping. This does **not** prove
that it is the real pathway. The check also says nothing about stereochemistry,
selectivity or rates.

## Install the skill

You need [uv](https://docs.astral.sh/uv/) to build the skill.

```
git clone https://github.com/enricoengelbrecht3-spec/arrowpush.git
cd arrowpush/mechanism-skill
uv sync
uv run python tools/build_skill.py
```

This creates `mechanism-skill/dist/reaction-mechanisms.zip`. Add it to Claude:

1. Click **Plugins** in the sidebar, or go to [claude.ai/plugins](https://claude.ai/plugins).
2. Click **Add**, then select **Upload plugin**.
3. Upload `reaction-mechanisms.zip`. You don't need to unpack it.

The skill then appears under **Your plugins**. If the menus look different, see
[Use Skills in Claude](https://support.claude.com/en/articles/12512180-use-skills-in-claude).

To update the skill, build the zip again and replace the old version.

In Claude Code you can install it from GitHub instead, without building anything:

```
/plugin marketplace add enricoengelbrecht3-spec/arrowpush
/plugin install reaction-mechanisms@arrowpush
```

The skill needs Python 3.10 or newer and [RDKit](https://www.rdkit.org/). If RDKit is
missing, the skill tells Claude to install it with pip, together with
[resvg-py](https://pypi.org/project/resvg-py/) for PNG files. After that it works offline.

## Use it in Claude

Just ask, in English or German:

- "Show me the mechanism of the Claisen condensation."
- "Draw the nitration of benzene and give me a ChemDraw file as well."
- "Zeichne mir den Mechanismus der Fischer-Veresterung."

You can also ask for:

| Wish | Default |
|---|---|
| A title above the drawing | off |
| Step names above the reaction arrows | off |
| Compound numbers below the structures | off |
| Lone pairs in the SVG, as lines or dots, all or only where an arrow starts | off |
| Red electron arrows in the SVG | black |
| Transparent background in the SVG | white |

## How it works

Claude writes only the chemistry. Code does all the geometry.

```
Claude -> mechanism.json -> check -> layout -+-> SVG    (always)
                                             +-> CDXML  (on request)
```

1. Claude describes each step as JSON: reactants, arrows and products.
2. The **check** applies the arrows, recalculates all charges and compares the result
   with the products. It also checks that atoms carry over correctly between steps. If
   anything is wrong, nothing is drawn, and Claude gets an error it can act on.
3. The **layout** places the molecules, picks the clearest path for every arrow and breaks
   long mechanisms into rows that fit on one page width.
4. Two **writers** turn the layout into files.

## Use it from the command line

Run these in `mechanism-skill/`:

```
uv run python reaction-mechanisms/scripts/mechanism.py check  in.json
uv run python reaction-mechanisms/scripts/mechanism.py render in.json -o out.svg --cdxml out.cdxml
```

| Option of `render` | Meaning |
|---|---|
| `-o OUT.svg` | Output file, required |
| `--png OUT.png` | Also write a PNG, needs `resvg-py` |
| `--cdxml OUT.cdxml` | Also write a ChemDraw file |
| `--transparent` | No white background in the SVG |
| `--red` | Red electron arrows in the SVG |

`render` always runs the check first. The exit code is 0 on success and 1 if the
mechanism is wrong or a file cannot be written.

### A complete example

This is the S<sub>N</sub>2 reaction of bromomethane with hydroxide:

```json
{
  "title": "SN2 reaction of bromomethane with hydroxide",
  "steps": [
    {
      "label": "Backside attack",
      "reactants": ["[OH-:1]", "[CH3:2][Br:3]"],
      "arrows": [
        {"from": {"lone_pair": 1}, "to": {"new_bond": [1, 2]}},
        {"from": {"bond": [2, 3]}, "to": {"atom": 3}}
      ],
      "products": ["[OH:1][CH3:2]", "[Br-:3]"],
      "conditions": {"above": "NaOH", "below": "H2O"}
    }
  ]
}
```

![SN2 reaction of bromomethane with hydroxide](docs/sn2.svg)

The condition `NaOH` is not drawn, because hydroxide already stands above the arrow.

Molecules are SMILES in which every atom has a number, and the arrows refer to these
numbers. Without the second arrow, the check reports:

```
ERROR    Step 1, arrow 1: atom C2 would have 10 electrons (maximum 8).
  Likely cause: a bond to C2 is formed but no bond to it is broken.
```

The full format, including compound numbers and drawing options, is in
[format.md](mechanism-skill/reaction-mechanisms/references/format.md). The rules for the
arrows are in
[arrow-conventions.md](mechanism-skill/reaction-mechanisms/references/arrow-conventions.md).

### Included examples

The files are in
[`reaction-mechanisms/examples/`](mechanism-skill/reaction-mechanisms/examples).

| File | Mechanism |
|---|---|
| `sn2.json` | Bromomethane with hydroxide |
| `e1.json` | tert-Butanol to 2-methylpropene |
| `aldol.json` | Aldol addition of acetaldehyde, with compound numbers |
| `fischer.json` | Acetic acid and methanol, with all proton transfers |
| `nitration.json` | Nitration of benzene, with resonance structures |

![Nitration of benzene](docs/nitration.svg)

## ChemDraw files

Atoms, bonds, charges, arrows and text can all be edited in ChemDraw. The SVG looks the
same: black electron arrows and circled charges. Lone pairs are only possible in the SVG.
Condensed labels such as EtO contain their atoms in the file.

Bond length, line width and font follow the ACS 1996 style. The format was worked out
with files from ChemDraw 25; other versions have not been tried.

## Current limits

- Small molecules at the reaction arrow are condensed (EtOH, Ph<sub>3</sub>P=O), but groups such
  as Ph on the main molecule are always drawn out.
- Brackets, dashed partial bonds and metal complexes are
  not supported yet.
- There is no import of ChemDraw files and no prediction of reactions.

## Development

```
arrowpush/
├── README.md
├── .claude-plugin/               marketplace.json, for installing from GitHub
├── docs/                         images for this README
└── mechanism-skill/
    ├── reaction-mechanisms/      the skill; this folder goes into the zip
    │   ├── .claude-plugin/       plugin.json with name and version
    │   ├── SKILL.md              instructions for Claude
    │   ├── references/           JSON format and arrow rules
    │   ├── examples/             example mechanisms
    │   └── scripts/
    │       ├── mechanism.py      command line
    │       ├── model.py          loads the JSON, reports format errors
    │       ├── validate.py       electron bookkeeping
    │       ├── layout.py         all positions
    │       ├── condense.py       condensed formulas at the reaction arrow
    │       ├── to_svg.py         SVG writer
    │       └── to_cdxml.py       ChemDraw writer
    ├── tests/
    └── tools/                    preview and zip builder
```

Run these in `mechanism-skill/`:

```
uv sync                              # set up the environment
uv run pytest                        # all tests
uv run python tools/preview.py       # draw all examples into out/
uv run python tools/build_skill.py   # write dist/reaction-mechanisms.zip
```

`preview.py` writes an SVG, a PNG and a CDXML file for each example. Check important changes
in ChemDraw itself.

For a release, raise the version in `plugin.json` and `pyproject.toml`. Claude Code only offers
an update if the version has changed.

Tests cannot judge how a drawing looks. After changing the layout, look at the examples.
To update the images in `docs/`, render the examples again with `-o ../docs/NAME.svg`.
