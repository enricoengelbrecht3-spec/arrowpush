# Arrow-pushing conventions

An arrow shows where **electrons** go, never where atoms go. It starts at electrons (a
lone pair, a bond or an unpaired electron) and ends where they are afterwards.

## Common moves

| Move | Arrows |
|---|---|
| Nucleophile Nu attacks C, leaving group X leaves | `lone_pair Nu -> new_bond [Nu, C]`, `bond [C, X] -> atom X` |
| Nucleophile attacks a carbonyl group | `lone_pair Nu -> new_bond [Nu, C]`, `bond [C, O] -> atom O` |
| Tetrahedral intermediate collapses | `lone_pair O -> bond [C, O]`, `bond [C, X] -> atom X` |
| Base B removes H from A | `lone_pair B -> new_bond [B, H]`, `bond [A, H] -> atom A` |
| E2 | `lone_pair B -> new_bond [B, H]`, `bond [H, Ca] -> bond [Ca, Cb]`, `bond [Cb, X] -> atom X` |
| Alkene attacks electrophile E | `bond [C1, C2] -> new_bond [C2, E]`, plus the bond E loses |
| Enolate attacks through carbon | `lone_pair O -> bond [O, C]`, `bond [C, Ca] -> new_bond [Ca, E]`, plus the bond E loses |
| 1,2-shift of R from Ca to a cation Cb | `bond [Ca, R] -> new_bond [R, Cb]` |
| Ionization | `bond [C, X] -> atom X` |
| Allyl cation resonance | `bond [C1, C2] -> bond [C2, C3]` |

## Radicals

Use `"electrons": 1`. Electrons must pair up:

| Move | Arrows (each one electron) |
|---|---|
| Homolysis of A-B | `bond [A, B] -> atom A`, `bond [A, B] -> atom B` |
| Recombination | `radical A -> new_bond [A, B]`, `radical B -> new_bond [A, B]` |
| Addition to C1=C2 | `radical R -> new_bond [R, C1]`, `bond [C1, C2] -> new_bond [R, C1]`, `bond [C1, C2] -> atom C2` |
| H abstraction from C-H | `radical X -> new_bond [X, H]`, `bond [C, H] -> new_bond [X, H]`, `bond [C, H] -> atom C` |

## Common mistakes

- **Arrow from H+ or from a positive charge.** Electrons come from the nucleophile or
  base, so the arrow points to the acid.
- **Five bonds to carbon.** Every new bond to a full octet needs a bond that breaks.
- **Free H+ in solution.** Use `H3O+`, a protonated solvent molecule or the acid itself.
- **Wrong medium.** No strong base (`RO-`, `HO-`) as an intermediate in acid, and no strongly
  acidic cation (`ROH2+`) in base. In acid, protonate the leaving group and the
  carbonyl group first; water or alcohol acts as the base.
- **Skipped proton transfers.** Attack of a neutral nucleophile gives a cation that must
  lose its proton in a step of its own.
- **Intramolecular proton transfer** through a four-membered ring is usually wrong. Let the
  solvent take the proton and another molecule give one back.
- **Resonance drawn as reaction.** Sigma bonds and atom positions do not change in
  resonance; use type `resonance`.
- **Forgotten driving step.** For example, the Claisen condensation ends with the
  deprotonation of the 1,3-dicarbonyl product, followed by acidic work-up.
- **Catalyst not returned.** An acid or base catalyst must be regenerated at the end.
