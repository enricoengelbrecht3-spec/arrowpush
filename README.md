# arrowpush

[![Tests](https://github.com/enricoengelbrecht3-spec/arrowpush/actions/workflows/tests.yml/badge.svg)](https://github.com/enricoengelbrecht3-spec/arrowpush/actions/workflows/tests.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

A Claude skill that draws organic reaction mechanisms with curved electron-pushing arrows.
Describe a reaction in plain words and get a publication-style drawing whose electron
bookkeeping has been checked.

![Aldol addition of acetaldehyde](docs/aldol.svg)

## Features

- **Validated arrows.** The arrows are applied to the starting materials, and the result must
  match the stated products. A missing arrow or a wrong charge is reported as an error.
- **SVG, PNG and ChemDraw output.** CDXML files contain editable structures, not pictures.
- **Automatic layout.** Reagents enter above the reaction arrow, by-products leave below it,
  and long mechanisms are split into rows.
- **Broad coverage.** Ionic and radical mechanisms, equilibria, resonance structures, aromatic
  rings and stereo bonds.

> **Note:** Passing the check means that the electron bookkeeping is consistent. It does not
> prove that a mechanism is the real pathway, and it says nothing about stereochemistry,
> selectivity or rates.

## Installation

### Claude Code

```
/plugin marketplace add enricoengelbrecht3-spec/arrowpush
/plugin install reaction-mechanisms@arrowpush
```

### Claude app

1. Download `reaction-mechanisms.zip` from the
   [latest release](https://github.com/enricoengelbrecht3-spec/arrowpush/releases/latest).
2. Open [claude.ai/plugins](https://claude.ai/plugins), click **Add** and select **Upload plugin**.
3. Upload the zip file without unpacking it.

To build the zip yourself, see [Development](#development).

### Requirements

Python 3.10 or newer and [RDKit](https://www.rdkit.org/).
[resvg-py](https://pypi.org/project/resvg-py/) is needed only for PNG output. The skill tells
Claude to install missing packages with pip; after that it works offline.

## Usage

Ask Claude for a mechanism:

- "Show me the mechanism of the Claisen condensation."
- "Draw the nitration of benzene and give me a ChemDraw file as well."
- "Draw the Fischer esterification and number the intermediates."

The following can be changed on request:

| Option | Default |
|---|---|
| Title above the drawing | off |
| Step names above the reaction arrows | off |
| Compound numbers below the structures | off |
| Lone pairs as lines or dots (SVG and PNG only) | off |
| Red electron arrows (SVG and PNG only) | black |
| Transparent background (SVG and PNG only) | white |

## How it works

Claude writes only the chemistry. Code does all the geometry.

```
Claude -> mechanism.json -> check -> layout -+-> SVG / PNG
                                             +-> CDXML
```

1. Claude describes each step as JSON: reactants, arrows and products.
2. The **check** applies the arrows, recalculates all charges and compares the result with the
   products. It also verifies that atoms carry over correctly between steps. If anything is
   wrong, nothing is drawn and Claude receives an error it can act on.
3. The **layout** places the molecules and finds a clear path for every arrow.
4. The **writers** turn the layout into files.

## Command line

The scripts also work without Claude. With [uv](https://docs.astral.sh/uv/) installed:

```
git clone https://github.com/enricoengelbrecht3-spec/arrowpush.git
cd arrowpush/mechanism-skill
uv run python reaction-mechanisms/scripts/mechanism.py check in.json
uv run python reaction-mechanisms/scripts/mechanism.py render in.json -o out.svg --cdxml out.cdxml
```

| Option of `render` | Meaning |
|---|---|
| `-o OUT.svg` | Output file, required |
| `--png OUT.png` | Also write a PNG |
| `--cdxml OUT.cdxml` | Also write a ChemDraw file |
| `--transparent` | No white background |
| `--red` | Red electron arrows |

`render` always runs the check first. The exit code is 0 on success and 1 if the mechanism is
wrong or a file cannot be written.

### Example

The S<sub>N</sub>2 reaction of bromomethane with hydroxide:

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

`NaOH` is not drawn because hydroxide already stands above the arrow.

Molecules are SMILES in which every atom has a number, and the arrows refer to these numbers.
Without the second arrow, the check reports:

```
ERROR    Step 1, arrow 1: atom C2 would have 10 electrons (maximum 8).
  Likely cause: a bond to C2 is formed but no bond to it is broken.
```

See the [format reference](mechanism-skill/reaction-mechanisms/references/format.md) and the
[arrow conventions](mechanism-skill/reaction-mechanisms/references/arrow-conventions.md) for
details.

### Included examples

| File | Mechanism |
|---|---|
| [`sn2.json`](mechanism-skill/reaction-mechanisms/examples/sn2.json) | Bromomethane with hydroxide |
| [`e1.json`](mechanism-skill/reaction-mechanisms/examples/e1.json) | tert-Butanol to 2-methylpropene |
| [`aldol.json`](mechanism-skill/reaction-mechanisms/examples/aldol.json) | Aldol addition of acetaldehyde |
| [`fischer.json`](mechanism-skill/reaction-mechanisms/examples/fischer.json) | Fischer esterification of acetic acid with methanol |
| [`nitration.json`](mechanism-skill/reaction-mechanisms/examples/nitration.json) | Nitration of benzene, with resonance structures |

![Nitration of benzene](docs/nitration.svg)

## Limitations

- Brackets, dashed partial bonds and metal complexes are not supported.
- Small molecules at the reaction arrow are condensed (EtOH, Ph<sub>3</sub>P=O), but groups such
  as Ph on the main molecule are always drawn out.
- ChemDraw files follow the ACS 1996 style and were tested with ChemDraw 25 only. They do not
  contain lone pairs.
- ChemDraw files cannot be imported, and reactions are not predicted.

## Development

Run these in `mechanism-skill/`:

```
uv sync                              # set up the environment
uv run pytest                        # run all tests
uv run python tools/preview.py       # draw all examples into out/
uv run python tools/build_skill.py   # write dist/reaction-mechanisms.zip
```

The skill itself is in `mechanism-skill/reaction-mechanisms/`. Tests cannot judge how a drawing
looks, so inspect the examples after changing the layout, and check important changes in
ChemDraw. The images in `docs/` are rendered from the examples.

For a release, raise the version in both `plugin.json` and `pyproject.toml`. Claude Code only
offers an update if the version has changed.

## License

Released under the [MIT License](LICENSE).

This is an independent project. It is not affiliated with or endorsed by Anthropic or by
Revvity Signals, the maker of ChemDraw.
