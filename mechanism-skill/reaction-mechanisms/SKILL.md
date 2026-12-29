---
name: reaction-mechanisms
description: >-
  Create, check and draw organic reaction mechanisms with curved electron-pushing
  arrows as SVG, and on request as an editable ChemDraw file (CDXML). Use whenever
  the user wants to see, draw, explain or create a reaction mechanism, asks for
  curved arrows, electron-pushing arrows, arrow pushing, fishhook arrows or
  resonance structures of an organic reaction (for example "show me the mechanism
  of the Claisen condensation"), or wants a mechanism for ChemDraw or as CDXML.
  Auch auf Deutsch verwenden: Reaktionsmechanismus, Mechanismus zeichnen,
  Mechanismus erklären, Elektronenpfeile, Elektronenfluss, Pfeilschreibweise,
  mesomere Grenzstrukturen, ChemDraw-Datei.
---

# Reaction mechanisms

You write only the chemistry, as `mechanism.json`. The scripts check the electron
bookkeeping and do all the geometry. Never write coordinates, SVG or CDXML by hand.

Paths below are relative to this skill folder. Save the user's files in the
working or output folder, not in here.

## Workflow

1. **Check the packages.** `python -c "import rdkit, resvg_py"`. If that fails:
   `python -m pip install rdkit resvg-py`. RDKit is required, resvg-py only for `--png`.
2. **Work out the mechanism** before writing JSON: every step, every proton
   transfer, every intermediate, and what happens to each by-product.
3. **Write the JSON.** Read `references/format.md` first. Start from the closest file in
   `examples/`:

   | File | Shows |
   |---|---|
   | `sn2.json` | substitution in one step |
   | `e1.json` | carbocation, loss of a leaving group, a hydrogen mapped only when it reacts |
   | `aldol.json` | enolate chemistry, attack on C=O |
   | `fischer.json` | acid catalysis, proton transfers, tetrahedral intermediate |
   | `nitration.json` | aromatic ring, resonance steps |

   Read `references/arrow-conventions.md` if an arrow is not obvious, and for
   radicals.
4. **Render.** `python scripts/mechanism.py render mechanism.json -o mechanism.svg --png mechanism.png`
   This checks the mechanism first and draws nothing if it is wrong, so a separate
   `check` is not needed. Each error names the step, arrow and atoms. Fix the chemistry
   and render again until it passes.
   Never change the stated products just to make an error disappear: first decide
   which of the two, arrows or products, is chemically wrong. Read warnings too;
   they mark things the check cannot prove.
   Add `--cdxml mechanism.cdxml` only if the user asked for a ChemDraw file.
   Other options: `--transparent` (no background), `--red` (red electron arrows).
5. **Look at the PNG** before showing the drawing. If resvg-py cannot be installed, leave
   out `--png` and view the SVG. Check for overlaps and for arrows that seem to start or end at the
   wrong place. If the wrong molecule is on the line, check that the main product is
   the first product of the last step. If a step is crowded, split it.
6. **Give the user the SVG** with a short explanation of each step, in the user's
   language. Write `title`, `label` and `conditions` in that language as well.
   The drawing shows no title and no step names, so name the steps in your text.

## Rules

- If the mechanism is uncertain or debated, say so, and say which version you drew.
- If the user's lecture material shows a different version, follow it and mention
  the difference.
- If the file cannot pass the check, tell the user what is wrong. Do not draw
  something by hand instead.
- Passing the check means that the electron bookkeeping is consistent. It does
  **not** prove that this is the real pathway, and it says nothing about
  stereochemistry, selectivity or rates. Do not present it as proof.
- The main molecule stays on the line. Everything that enters is drawn above the reaction
  arrow, everything that leaves below it, small molecules as condensed formulas (EtO⁻, EtOH).
  The scripts do this by themselves; write every molecule into `reactants` and `products`.
- If the first steps only make a reagent (NO2⁺ for the nitration), set `"new_part": true` on the
  step where the actual substrate comes in.
- List the main product **first** in the last step (of each part). It decides which molecule is on the line.
- Lone pairs are not drawn. If the user wants them, set `"lone_pair_style": "lines"` (or
  `"dots"`) for those that start an arrow, and also `"show_lone_pairs": "all"` for every one.
- Always fill in `title` and `label`, but they are only drawn with `"show_title": true` or
  `"show_step_names": true`. Set these if the user asks for them.
- Add compound numbers (`compounds`) if the user wants them or if your explanation has to
  refer to several intermediates.
- SVG and ChemDraw files look the same: black arrows and circled charges. Use `--red` only if
  the user wants coloured arrows. ChemDraw files never contain lone pairs.
- The scripts work offline once the packages are installed.
