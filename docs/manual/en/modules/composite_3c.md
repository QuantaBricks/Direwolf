[中文](../../cn/modules/composite_3c.md)

# Composite methods (-3c)

A -3c method fixes the functional, basis set, dispersion correction and basis-set-error correction as one unit, so the input needs only a name. The aim is to get usable structures, relative energies and weak interactions for drug-sized molecules with a very small basis. The methods come from the Grimme group.

**Note**: the total energy of a -3c method is not meant to be more accurate. The methods are meant to give sensible structures and relative quantities (conformer energies, binding energies, reaction energies). Do not compare their total energies directly with those of other methods.

## Most common

```
&molecule
 functional = 'R2SCAN-3c'
&end
```

Write only `functional`. Do not write `baselabel`, and do not add a `-D3` or `-D4` suffix.

## The four methods

| Method | Functional | Basis | Dispersion | Basis-set-error correction | Notes |
|---|---|---|---|---|---|
| `R2SCAN-3c` | r2SCAN | def2-mTZVPP | D4 | gCP | example: `examples/01_geometry_optimization/paracetamol_opt.inp` |
| `B97-3c` | B97 | def2-mTZVP | D3(BJ) | SRB | |
| `WB97X-3c` | ωB97X-V (without VV10) | vDZP | D4 | none | no fluorine |
| `B3LYP-3c` | B3LYP (VWN5 form) | def2-mSVP | D3(BJ) with the three-body term | gCP | basis covers H, Li–Ne, Na–Ar, K, Ca, Ga–Kr; not He and Sc–Zn |

- **gCP** corrects the basis-set superposition error of a small basis; **SRB** corrects the lengthening of covalent bonds caused by a small basis.
- The definition of B3LYP-3c is from Pracht, Grant and Grimme, *J. Chem. Theory Comput.* 2020, 16, 7044: B3LYP-D3(BJ)ATM-gCP/def2-mSVP, with gCP taken as `dft/sv(p)`.
- With `functional = 'B3LYP'` the program uses VWN (consistent with Psi4), while B3LYP-3c uses VWN5 by the definition of the method. Do not mix the two.

## What is fixed and what can be changed

- **Fixed**: functional, basis set, dispersion, basis-set-error correction. A `baselabel` you write is overridden, and the program prints a line `[Notice] ... is a fixed-basis composite method`.
- **Can be changed**: the J and K algorithms (`'exact'`, `'RI'`, `'cosx'`), charge, multiplicity, convergence, and run settings such as geometry optimization.

## What has been checked

- The functional-plus-basis part, without the 3c corrections, was compared with PySCF on the same small molecule with exact J/K and fine grids: PBE and r2SCAN (def2-mTZVPP) differ by 1.8e-6 Ha, B3LYP5 (def2-mSVP) by 6.2e-7 Ha.
- The B97-3c functional and the vDZP basis of wB97X-3c are not in PySCF, so this check was not done for them.
- The correction terms (D3, D4, gCP) are linked from the libraries of the Grimme group.

## Examples in this chapter

The examples are in `examples/06_functionals/`. Enter that directory and run `Direwolf <file>`. A blank result means this example is a larger system and was not rerun.

| File | Contents | Result |
|---|---|---|
| `water_b3lyp3c.inp` | B3LYP-3C / msvp | E = -76.346787366 Ha |
| `water_b973c.inp` | B97-3C / mtzvp | E = -76.397605432 Ha |
| `water_r2scan3c.inp` | R2SCAN-3C / mtzvpp | E = -76.418312435 Ha |
| `water_wb97x3c.inp` | WB97X-3C / vdzp | E = -17.270919775 Ha |
| `drug_molecules/caffeine_wb97x3c.inp` | WB97X-3C / vdzp |  |
