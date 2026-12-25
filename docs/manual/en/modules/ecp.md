[中文](../../cn/modules/ecp.md)

# Heavy-element molecules (pseudopotentials)

Elements in the fifth period and beyond (Pd, Pt, I, Sn, Ag, ...) have many core electrons and relativistic effects. An effective core potential (ECP, pseudopotential) replaces the core electrons with a potential; this is fast and includes the main relativistic effects. Molecules with ECPs can be used for energies, forces, frequencies, optimization, transition states, and IRC, including open-shell systems.

## Most common: use a def2 basis set and let the ECP be added automatically

```
&molecule
 functional = 'PBE0'
 baselabel  = 'def2tzvp'
&end
&atoms
 Pd  0.0  0.0  0.0
 ...
&end
```

For Rb(37) through Rn(86), the def2 basis sets (`def2svp`, `def2tzvp`, `def2qzvp`, `def2tzvpd`) automatically assign the def2 ECP to these atoms; no extra setting is needed. For `def2tzvpp`, explicitly write `ecplabel = 'def2tzvpp'`.

**How to check that the ECP is active**: if the total energy of a heavy atom is on the all-electron scale (for heavy elements such as iodine, the energy is unusually large), the ECP was not applied; check the basis-set name first.

## Using LANL2DZ or SDD

```
&molecule
 baselabel = '6-31g'
&end
&atoms
 Pd   0.0000   0.0000   0.0000   lanl2dz   lanl2dz
 O    2.0000   0.0000   0.0000
 H    2.5877   0.0000   0.7591
 ...
&end
```

At the end of a heavy-atom line write two columns, "basis set" and "pseudopotential", both `lanl2dz`. The other atoms use the global 6-31G. **Do not** set the global `baselabel` to `lanl2dz`; then O and H would also use the smaller LANL2DZ main-group basis set.

To leave one column unchanged, write `-`: `O 2.0 0.0 0.0 - lanl2dz` means O uses the global basis set but gets the LANL2DZ pseudopotential.

Examples: `pd_hydrate_lanl2dz.inp`, `fe_hydrate_lanl2dz.inp`, and `pt_hydrate_lanl2dz.inp` under `examples/05_basis_sets/`.

## Which ECP to choose

| Name | Elements covered | Notes |
|---|---|---|
| def2 (automatic) | Rb–Rn | paired with def2 valence basis sets; easiest |
| `lanl2dz` | H, Li–Bi (no lanthanides Ce–Lu), plus U, Np, Pu | classic choice with a small basis set |
| `sdd` | K–Lr | covers lanthanides and actinides |

## Choosing the valence basis set and ECP separately

`baselabel` selects the valence basis set and `ecplabel` selects the ECP; they can have different names. If `ecplabel` is omitted, the ECP has the same name as the basis set.

## Notes

- For atoms with an ECP, `cube` files contain only the valence electron density;
- open-shell atoms with degenerate p holes, such as iodine, can have a divergent Hessian at a linear geometry (unrestricted CPHF response); check at a nonlinear geometry first;

## Examples in this chapter

The examples are in `examples/08_ecp/`. Enter that directory and run `Direwolf <file>`. A blank result means this example is a larger system and was not rerun.

| File | Contents | Result |
|---|---|---|
| `fe3_bare_lanl2dz.inp` | HF / lanl2dz | E = -120.750321918 Ha |
| `fe_bare_lanl2dz.inp` | HF / lanl2dz | E = -122.544857662 Ha |
| `fe_hydrate_lanl2dz.inp` | HF / def2tzvp |  |
| `fe_plus_farH.inp` | HF / def2tzvp | E = -121.632800574 Ha |
| `pd_bare_lanl2dz.inp` | HF / lanl2dz | E = -125.865189218 Ha |
| `pd_hydrate_lanl2dz.inp` | HF / def2tzvp | E = -429.541787270 Ha |
| `pd_plus_farH.inp` | HF / def2tzvp | E = -126.362207084 Ha |
| `pt_bare_lanl2dz.inp` | HF / lanl2dz | E = -118.227148739 Ha |
| `pt_hydrate_lanl2dz.inp` | HF / def2tzvp | E = -421.930513746 Ha |
