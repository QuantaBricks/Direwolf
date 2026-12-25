[中文](../../cn/examples/02_opt.md)

# Geometry optimization (OPT)

Optimize an initial structure to the lowest-energy position (a local minimum).

## Most common: optimize a molecule

```
&molecule
 functional = 'B3LYP'
 baselabel  = 'def2svp'
 runtype    = 'opt'
&end
&atoms
 O    0.0000    0.0000    0.1500
 H    0.0000    0.7700   -0.4800
 H    0.0000   -0.7700   -0.4800
&end
```

**What you get**

- `[FINAL GEOMETRY]` at the end of the output file: the optimized structure;
- `<output>.opt.xyz`: the structure at every step, viewable in any molecular editor;
- the energy and forces of every step are printed in the output.

The initial structure does not have to be in `&atoms`; use `xyzfile = 'start.xyz'` to read an xyz file instead.

## Optimize and then compute frequencies

```
 runtype = 'opt, freq'
```

This computes frequencies at the optimized structure to confirm it is a true minimum. See [Frequencies](05_freq_thermo.md).

## Resuming an interrupted optimization

Run the same input again. The program continues from the last frame of `<output>.opt.xyz`. To start from scratch, delete `.opt.xyz` and `.opt.hess` first.

## Freezing some atoms

```
&opt
 constraints = 'atoms 1-6 9 12'
&end
```

Atom numbering starts at 1. These atoms are held fixed and all other atoms are optimized. You can also put `F` at the end of an `&atoms` line for the same effect.

## Constraining a bond length, bond angle, or dihedral

```
&opt                                       ! 下面四行任选一行
 constraints = 'bond 1 2'                  ! 保持起始键长
 constraints = 'bond 1 2 1.10'             ! 把键长拉到 1.10 Å 并保持
 constraints = 'angle 3 1 2 109.5'         ! 键角,度
 constraints = 'dihedral 4 3 1 2 60'       ! 二面角,度
&end
```

Separate multiple constraints with semicolons. They can be mixed with `atoms`: `'atoms 1-3; bond 4 5 1.2'`.

## Scanning a bond length

```
&opt
 constraints = 'bond 1 2 0.90 1.30 5'
&end
```

This scans the O–H bond from 0.90 Å to 1.30 Å in 5 points (both ends included), re-optimizing everything else at each point.

**What you get**: a table of energy versus bond length, and `<output>_scan.xyz` (one frame per point). Angles and dihedrals use the same syntax. Only one coordinate can be scanned at a time. Scans are often used to find a starting point for a [transition-state search](03_transition_state.md).

## Tighter convergence

```
&opt
 convergence = 'tight'
&end
```

This lowers the maximum-force threshold from 4.5e-4 to 1.5e-5 Hartree/bohr and also sets SCF to tight. Use it when frequencies will be computed later, or for very flat structures. Write `'loose'` for a looser criterion.

## Too many optimization steps: seeding a better Hessian

Give the optimizer a better starting Hessian:

| Syntax | What it does | When to use it |
|---|---|---|
| omit (default) | empirical model Hessian | ordinary molecules; total time is usually shortest |
| `hessian = 'calc'` | compute a true Hessian once at the first step | flexible molecules where you want fewer steps |
| `hessian = 'xtb'` | call xtb to compute the Hessian | requires xtb on the machine; inexpensive and suitable for transition states |
| `hessian = 'read'` + `hessian_file = 'file'` | read an existing Hessian | when an `xtb --hess` result already exists |

## More options (`&opt`)

| Option | Default | Purpose |
|---|---|---|
| `max_steps` | 100 | maximum number of optimization steps |
| `max_step_size` | 0.3 | maximum displacement per step, bohr |
| `coord` | `'ric'` | `'cart'` switches to Cartesian coordinates; try it when an ion-molecule complex is stuck |
| `recomp_hess` | off | `N` recomputes the Hessian every N steps; `all` recomputes every step |
| `max_force`, `rms_force` | | set force thresholds individually, Hartree/bohr |
| `max_disp`, `rms_disp` | | set displacement thresholds individually, bohr |
| `energy_change` | | set the energy-change threshold individually, Hartree |
| `xtb_method` | `'gfn2'` | xtb Hamiltonian: `gfn1`, `gfn0`, `gfnff` |
| `xtb_args` | | extra arguments passed to xtb, e.g. `'--alpb water'` |


## Examples in this chapter

The examples are in `examples/01_geometry_optimization/`. Enter that directory and run `Direwolf <file>`. A blank result means this example is a larger system and was not rerun.

| File | Contents | Result |
|---|---|---|
| `paracetamol_opt.inp` | r2scan-3c ; runtype=opt, &opt |  |
| `water_bond_constraint.inp` | PBE / 6-31g ; runtype=opt, &opt | E = -76.291799832 Ha |
| `water_freeze.inp` | PBE / 6-31g ; runtype=opt, &opt | E = -76.299790761 Ha |
| `water_freeze_bond.inp` | PBE / 6-31g ; runtype=opt, &opt | E = -76.297012436 Ha |
| `water_freeze_flag.inp` | PBE / 6-31g ; runtype=opt, &opt | E = -76.299790761 Ha |
| `water_freeze_xyzfile.inp` | PBE / 6-31g ; runtype=opt, &opt | E = -76.299790761 Ha |
| `water_opt.inp` | PBE / 6-31g ; runtype=opt, &opt | E = -76.299855946 Ha |
| `water_opt_calcall.inp` | PBE / 6-31g ; runtype=opt, &opt | E = -76.299854206 Ha |
| `water_opt_calcfc.inp` | PBE / 6-31g ; runtype=opt, &opt | E = -76.299856022 Ha |
| `water_opt_cart.inp` | PBE / 6-31g ; runtype=opt, &opt | E = -76.299855830 Ha |
| `water_opt_recalc.inp` | PBE / 6-31g ; runtype=opt, &opt | E = -76.299856022 Ha |
| `water_opt_recalc_xtb.inp` | PBE / 6-31g ; runtype=opt, &opt | E = -76.299855934 Ha |
| `water_opt_thresholds.inp` | PBE / 6-31g ; runtype=opt, &opt | E = -76.299855946 Ha |
| `water_opt_tight.inp` | B3LYP / def2svp ; runtype=opt, &opt | E = -76.358408025 Ha |
| `water_opt_xtb.inp` | PBE / 6-31g ; runtype=opt, &opt | E = -76.299855934 Ha |
| `water_opt_xtbhess.inp` | PBE / 6-31g ; runtype=opt, &opt | E = -76.299855946 Ha |
| `water_scan.inp` | PBE / 6-31g ; &opt | E = -76.258787714 Ha |
