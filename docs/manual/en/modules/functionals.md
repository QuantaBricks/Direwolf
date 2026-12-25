[中文](../../cn/modules/functionals.md)

# Functionals and accuracy

The functional determines the calculation method. Write one name. **An unrecognized name silently falls back to PBE**, so check your spelling against the table below.

## Most common

```
&molecule
 functional = 'B3LYP'
 baselabel  = 'def2svp'
&end
```

## Which one should I choose?

| Purpose | Recommendation |
|---|---|
| General organic structures and energies | `B3LYP`, `PBE0` |
| Faster calculations | `PBE`, `BP86` (pure functionals, fastest) |
| Reaction barriers, noncovalent interactions, transition metals | `R2SCAN0`, `M06-2X`, `WB97X-D` |
| UV absorption, charge-transfer excitations | `CAM-B3LYP`, `WB97X`, `WB97M-V` |
| A reasonable structure quickly | `R2SCAN-3c` (basis set and dispersion included, see [Basis sets](basis_sets.md)) |
| Reference without density-functional error | `HF` |

## All available functionals

| Type | Names |
|---|---|
| Hartree-Fock | `HF` |
| LDA | `LDA` |
| GGA (pure functionals) | `BLYP`, `BP86`, `PBE` |
| Hybrid | `PBE0`, `B3LYP` |
| Range-separated hybrid | `CAM-B3LYP`, `WB97X`, `WB97X-D` |
| meta-GGA | `TPSS`, `R2SCAN`, `M06-L`, `MN15-L` |
| Hybrid meta-GGA | `R2SCAN0`, `M06`, `M06-2X`, `M05-2X`, `MN15` |
| With VV10 nonlocal correlation | `VV10`, `B97M-V`, `WB97X-V`, `WB97M-V` |
| Composite methods | `B97-3c`, `R2SCAN-3c`, `WB97X-3c`, `B3LYP-3c`, see [Composite methods (-3c)](composite_3c.md) |

Energies, forces, and frequencies are available for all of the above. B3LYP uses VWN (consistent with Psi4), not VWN5; compared with a program using VWN5, the energy differs by a fixed amount. `B3LYP-3c` is the exception: by the definition of that method it uses VWN5.

## Adding a dispersion correction

Append a suffix to the name:

```
 functional = 'B3LYP-D3BJ'
```

Available suffixes are `-D2`, `-D3`, and `-D3BJ`. The -3c methods include dispersion already and cannot take another suffix.

## Charge and unpaired electrons

```
&molecule
 icharge = -1       ! 总电荷
 imult   = 2        ! 自旋多重度,2S+1
&end
```

Unpaired electrons automatically trigger an unrestricted calculation. To force unrestricted orbitals for a closed-shell molecule, write `uks = .true.`.

## Going faster or more accurate

The default is RIJCOSX: the Coulomb term uses density fitting and the exchange term uses the COSX approximation. It is fast and accurate, and the difference is largest for large molecules.

| Want | Syntax |
|---|---|
| Unapproximated reference (slow) | `J = 'exact'`, `K = 'exact'` |
| Density fitting for everything (RIJK) | `J = 'RI'`, `K = 'RI'` |
| Default (RIJCOSX) | omit |

Note: `K = 'RI'` cannot be used for frequencies.

## SCF convergence

```
 scf_conv = 'tight'
```

| Level | Energy-change threshold | Use |
|---|---|---|
| `'regular'` (default) | 1e-6 | general single points |
| `'fine'` | 1e-8 | optimizations and frequencies set this automatically |
| `'tight'` | 1e-9 | very accurate energy differences and properties |

## Other common settings

| Setting | Purpose |
|---|---|
| `n_threads = 8` | number of parallel threads |
| `calc_force = .false.` | single point: energy only, no forces |
| `mem_cap_gb = 32` | memory budget (GB); 0 means automatic |
| `verbose = 2` | more debug output |
| `cube = 'den, esp'` (inside `&output`) | write electron-density and electrostatic-potential cube files for plotting |
| `write_molden = .false.` (`&output`) | a `<input>.molden` orbital file is written by default; turn it off if not needed |
| `guess = 'read'` | use orbitals from a `.molden` file with the same base name as the initial guess; greatly reduces SCF cycles on restarts; set the filename with `guess_file` |
| `runtype` | `'energy'`, `'opt'`, `'freq'`, `'irc'`, `'polar'`, `'nmr'`, or a combination such as `'opt, freq'` |

Comparison data with Psi4 and pyscf are in `docs/VALIDATION.md`.

## Examples in this chapter

The examples are in `examples/06_functionals/`. Enter that directory and run `Direwolf <file>`. A blank result means this example is a larger system and was not rerun.

| File | Contents | Result |
|---|---|---|
| `c8h18.inp` | B3LYP / 6-31g |  |
| `c8h18_rijk.inp` | B3LYP / 6-31g |  |
| `he2_vv10.inp` | VV10 / aug-cc-pVDZ | E = -5.819769053 Ha |
| `sh2.inp` | PBE_PBE / 6-31g | E = -398.588537988 Ha |
| `sh2_rijk.inp` | PBE_PBE / 6-31g | E = -398.587380149 Ha |
| `water_b3lyp3c.inp` | B3LYP-3C / msvp | E = -76.346787366 Ha |
| `water_b973c.inp` | B97-3C / mtzvp | E = -76.397605432 Ha |
| `water_blyp.inp` | BLYP / 6-31g | E = -76.364807053 Ha |
| `water_bp86.inp` | BP86 / 6-31g | E = -76.385142001 Ha |
| `water_camb3lyp.inp` | CAM-B3LYP / 6-31g | E = -76.355682478 Ha |
| `water_camb3lyp_exact.inp` | CAM-B3LYP / 6-31g | E = -76.355584928 Ha |
| `water_lda.inp` | LDA / 6-31g | E = -76.013440647 Ha |
| `water_m052x.inp` | M05-2X / 6-31g | E = -76.368593537 Ha |
| `water_m06.inp` | M06 / 6-31g | E = -76.351295567 Ha |
| `water_m062x.inp` | M06-2X / 6-31g | E = -76.348984042 Ha |
| `water_m06l.inp` | M06L / 6-31g | E = -76.377328536 Ha |
| `water_mn15.inp` | MN15 / 6-31g | E = -76.302043112 Ha |
| `water_mn15l.inp` | MN15L / 6-31g | E = -76.300320386 Ha |
| `water_pbe0.inp` | PBE0 / 6-31g | E = -76.301111028 Ha |
| `water_pbe0_d3.inp` | PBE0-D3 / 6-31g | E = -76.301115426 Ha |
| `water_pbe0_d3bj.inp` | PBE0-D3BJ / 6-31g | E = -76.301387892 Ha |
| `water_r2scan3c.inp` | R2SCAN-3C / mtzvpp | E = -76.418312435 Ha |
| `water_rijk.inp` | PBE_PBE / 6-31g | E = -76.298234128 Ha |
| `water_tpss.inp` | TPSS / 6-31g | E = -76.388208279 Ha |
| `water_wb97mv.inp` | WB97M-V / 6-311G* | E = -76.400266349 Ha |
| `water_wb97x3c.inp` | WB97X-3C / vdzp | E = -17.270919775 Ha |
| `water_wb97xd.inp` | WB97X-D / 6-31g | E = -76.362551097 Ha |
| `drug_molecules/aspirin.inp` | B3LYP / 6311gs |  |
| `drug_molecules/atorvastatin.inp` | B3LYP / 6311gs |  |
| `drug_molecules/caffeine.inp` | B3LYP / 6311gs |  |
| `drug_molecules/caffeine_wb97x3c.inp` | WB97X-3C / vdzp |  |
| `drug_molecules/fluoxetine.inp` | B3LYP / 6311gs |  |
| `drug_molecules/ibuprofen.inp` | WB97M-V |  |
| `drug_molecules/imatinib.inp` | B3LYP / 6311gs |  |
| `drug_molecules/imatinib_vv10.inp` | WB97M-V / 6-31g |  |
| `drug_molecules/omeprazole.inp` | B3LYP / 6311gs |  |
| `drug_molecules/paracetamol.inp` | B3LYP / 6311gs |  |
| `drug_molecules/remdesivir.inp` | B3LYP / 6311gs |  |
