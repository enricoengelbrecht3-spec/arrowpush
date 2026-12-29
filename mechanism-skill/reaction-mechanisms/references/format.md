# Mechanism format

A mechanism is one JSON object.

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

## Top level

| Field | Meaning |
|---|---|
| `steps` | Required list of steps, in order. |
| `title` | Name of the mechanism. Drawn as a heading only with `"show_title": true`. |
| `show_step_names` | `true` draws each step's `label` above its reaction arrow. Default `false`. |
| `compounds` | Optional compound numbers, see below. |
| `show_lone_pairs` | `"arrows"` (default): on atoms where an arrow starts at a lone pair. `"all"`: everywhere. |
| `lone_pair_style` | `"lines"` (default), `"dots"` or `"none"`. ChemDraw files never contain lone pairs. |

## Step

| Field | Meaning |
|---|---|
| `reactants`, `products` | Required. One SMILES per molecule, in left-to-right drawing order. |
| `arrows` | Required. All curved arrows of this step; they act together. |
| `type` | `"forward"` (default), `"equilibrium"` or `"resonance"`. |
| `label` | Step name. Drawn only with `"show_step_names": true`. |
| `conditions` | Optional `{"above": "...", "below": "..."}`. Write formulas plainly: `H2SO4` gets its subscripts automatically. |

## Species

- **Every written atom has a map number**: `[CH3:1][Br:2]`, never `C[Br:2]`. All
  atoms are therefore in brackets, so the hydrogen count must be written:
  `[CH3:1]`, `[OH:2]`, `[NH2:3]`. `[C:1]` means a carbon without hydrogens.
- Map numbers are unique within a step and mean the same atom in all steps.
- **A hydrogen that an arrow touches is its own mapped atom**, `[H:2]`, on both
  sides of the step. All others stay in the count.
- Between steps a hydrogen may change from one form to the other. If a methyl
  hydrogen reacts only in step 3, write `[CH3:4]` in steps 1 and 2 and
  `[H:9][CH2:4]` in step 3. A mapped hydrogen must not jump to another atom.
- Charges are written in the bracket: `[O-:5]`, `[OH2+:7]`, `[NH4+:1]`.
- Radicals have no special symbol, only a missing hydrogen: `[CH3:1]` alone is the
  methyl radical, `[Br:1]` alone a bromine atom, `[CH2:3]` at the end of a chain a
  radical centre. If you did not mean a radical, the hydrogen count is wrong.
- One molecule per list entry. Write counterions as their own entry, or leave
  spectator ions out completely and name the salt in `conditions`.
- Write rings whose bonds are used by an arrow in Kekulé form. The double bonds stay
  exactly where you write them.
- Nitro groups and similar are written charge-separated: `[N+:2](=[O:3])[O-:1]`.
- Stereochemistry (`@`, `@@`, `/`, `\`) is drawn, but the arrows cannot prove it.

## Compound numbers

`compounds` maps each number to plain SMILES **without** map numbers:

```json
"compounds": {"1": "CC=O", "2": "C=C[O-]", "3a": "CC(O)CC=O"}
```

The number is drawn in bold below every occurrence of that molecule. Charges must
match the step. Number the organic species that the text refers to, not water, acids
or bases.

## Arrows

| Part | Form | Use |
|---|---|---|
| `from` | `{"lone_pair": a}` | lone pair on atom a |
| | `{"bond": [a, b]}` | electrons of the bond a-b (the pi electrons first) |
| | `{"radical": a}` | unpaired electron on a, only with `"electrons": 1` |
| `to` | `{"new_bond": [a, b]}` | forms a bond between atoms that are not bonded |
| | `{"bond": [a, b]}` | raises the order of an existing bond |
| | `{"atom": a}` | becomes a lone pair (or unpaired electron) on a |
| `electrons` | `2` (default) or `1` | full arrow or fishhook |

Source and target must touch: a lone pair moves into a bond of its own atom, a bond
moves to one of its own atoms or to a bond that shares an atom.

## Between steps

- A species that is carried over must look exactly like its last known form.
- A molecule made only of new map numbers is an added reagent. A second equivalent
  of the same reagent needs new numbers.
- Products that the next step does not use can be left out there. They are drawn
  once, next to the following state.
- A `resonance` step only moves pi electrons and lone pairs.

## Reading the errors

| Message | Usual cause |
|---|---|
| `would have 10 electrons (maximum 8)` | A bond is formed but the arrow that breaks the old one is missing. |
| `'new_bond' target ... already exists` | Use `bond` to turn a single into a double bond. |
| `has no lone pair` | Wrong atom, or a missing negative charge in the SMILES. |
| `total charge is ...` | A charge is missing in the products. |
| `the arrows do not give the stated products` | Compare the listed charges and bond orders atom by atom. |
| `changed since step n` | Species copied incorrectly, or numbers reused for a new molecule. |
| `would have order 0.5` | A fishhook arrow is missing its partner. |
