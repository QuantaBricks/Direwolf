[中文](../../cn/modules/basis_sets.md)

# Basis sets

The basis set determines how finely electronic orbitals are represented. Larger basis sets are more accurate and slower.

## Most common: choose a basis set

```
&molecule
 functional = 'B3LYP'
 baselabel  = 'def2svp'
&end
```

If omitted, the default is `def2svp`.

## Which one should I choose?

| Purpose | Recommendation |
|---|---|
| Geometry optimization, frequencies | `def2svp` |
| More accurate energies | `def2tzvp`; larger: `def2qzvp` |
| Anions, weak interactions, excited states | `def2tzvpd`, or `augccpvdz` |
| Compare with Pople basis-set results in the literature | `6-31G*`, `6-311+G**`, etc. |
| Compare with Dunning basis-set results | `ccpvdz`, `ccpvtz`, `augccpvdz` |
| A one-step choice with fixed basis and dispersion | use a `-3c` method directly, such as `functional = 'R2SCAN-3c'`, see below |

Names are case-insensitive and accept common spellings: `'6-31G*'` is the same as `'631gs'`, and `'def2-SVP'` is the same as `'def2svp'`.

## All built-in basis sets

| Name | Description |
|---|---|
| `6-31g` `631gs` `631gdp` `631pgs` `631pgss` | 6-31G, 6-31G*, 6-31G**, 6-31+G*, 6-31+G** |
| `6311g` `6311gs` `6311gdp` `6311pgss` `6311ppgss` | 6-311G series; `6311gs` has no Sc–Zn, `6311ppgss` has no He |
| `321g` | 3-21G |
| `ccpvdz` `ccpvtz` `ccpvqz` | cc-pVxZ |
| `augccpvdz` `augccpvtz` | aug-cc-pVxZ |
| `def2svp` `def2tzvp` `def2tzvpp` `def2tzvpd` `def2qzvp` | def2 series. Heavy elements (Rb–Rn) automatically get ECPs, see [Heavy-element molecules](ecp.md) |
| `lanl2dz` `sdd` | basis sets with their own ECPs, see [Heavy-element molecules](ecp.md) |

If a basis set is not built in, import it from the Basis Set Exchange with `scripts/import_basis.py`. If an element/basis-set combination is not in the library, the program stops at startup with an error; it does not silently substitute another basis set.

## Different basis sets for different atoms

For example, use a large basis set on a metal and a small one on the rest. Add a basis-set name as an extra column at the end of the atom line:

```
&molecule
 baselabel = '6-31g'
&end
&atoms
 Fe   0.0000   0.0000   0.0000   def2tzvp
 O    2.0000   0.0000   0.0000
 H    2.5877   0.0000   0.7591
&end
```

Atoms without their own basis-set column use the global `baselabel`.

## The one-step -3c methods

The -3c methods with fixed basis and dispersion (`R2SCAN-3c`, `B97-3c`, `WB97X-3c`, `B3LYP-3c`) are described in [Composite methods (-3c)](composite_3c.md). Do not write `baselabel` with them.

## Spherical or Cartesian

The default is `spherical = .true.` (spherical harmonics), matching the definition of def2 and Dunning basis sets. To compare energies with another program, both sides must use the same setting; in Psi4 this corresponds to `puream true`. Pople basis sets are Cartesian by definition, and this switch does not affect them.

## Auxiliary basis sets for acceleration

By default RIJCOSX chooses the auxiliary basis automatically; normally you do not need to set it. To change it, use `ri_aux_basis = 'def2universaljkfit'` (covers H–Rn and is the recommended match for def2 sets); also available are `ccpvdzjkfit`, `ccpvtzjkfit`, and `ccpvqzjkfit`.

## Examples in this chapter

The examples are in `examples/05_basis_sets/`. Enter that directory and run `Direwolf <file>`. A blank result means this example is a larger system and was not rerun.

| File | Contents | Result |
|---|---|---|
| `water_631gs.inp` | B3LYP / 631gs | E = -76.406909314 Ha |
| `water_ccpvdz.inp` | B3LYP / ccpvdz | E = -76.420419810 Ha |
| `water_def2svp.inp` | B3LYP / def2svp | E = -76.358254380 Ha |
| `water_def2tzvp.inp` | B3LYP / def2tzvp | E = -76.463048545 Ha |
| `water_per_atom_basis.inp` | B3LYP / def2svp | E = -76.457590929 Ha |
| `water_r2scan3c.inp` | R2SCAN-3c | E = -76.418896247 Ha |
