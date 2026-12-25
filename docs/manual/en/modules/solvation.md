[中文](../../cn/modules/solvation.md)

# Calculations in solvent

A continuum model treats the solvent as a medium with a dielectric constant, without placing actual solvent molecules. Energies, geometry optimization, transition states, IRC, frequencies, and absorption spectra can all be computed in solvent.

## Most common: a molecule in water

Add a `&cosmo` block at the end of the input file and give the solvent name:

```
&molecule
 functional = 'B3LYP'
 baselabel  = 'def2svp'
&end
&atoms
 O   0.0000   0.0000   0.0000
 H   0.7584   0.0000   0.5861
 H  -0.7584   0.0000   0.5861
&end
&cosmo
 solvent = 'water'
&end
```

Without a `&cosmo` block the calculation is in the gas phase. Common solvent names: `water`, `methanol`, `dmso`, `toluene`, `hexane`, and others.

**What you get**: the total energy including solvent polarization. Subtract the gas-phase energy to obtain the solvation contribution to the energy.

## More accurate solvation free energy (SMD)

```
&cosmo
 solvent = 'toluene'
 smd     = .true.
&end
```

This adds cavity, dispersion, and solvent-structure corrections on top of electrostatics: the SMD model. SMD requires a solvent name.

## Matching other programs

The default convention is COSMO (Klamt). To compare with C-PCM results from programs such as Gaussian or Psi4:

```
&cosmo
 solvent    = 'water'
 convention = 'cpcm'
&end
```

For 8 small molecules in water, the solvation energies differ from other programs by about 0.05%.

## Everything you can do in solvent

| Task | Syntax | Notes |
|---|---|---|
| Optimize a structure | add `runtype='opt'` | analytic forces are available |
| Transition state, IRC | same | example: `examples/03_irc/sn2_cosmo_irc.inp` (Cl⁻+CH3Cl in water) |
| Frequencies and free energy | add `runtype='freq'` | IR main-peak intensities are accurate to about 10% |
| Absorption spectra | add a `&tddft` block (`nroots = 5`) | see [Excited states](../examples/04_excited_states.md); excitations use a vertical (non-equilibrium) treatment |
| Polarizability, point charges | not supported | rejected |

## More options (`&cosmo`)

| Option | Default | Purpose |
|---|---|---|
| `epsilon` | 78.4 | directly set the dielectric constant (ignored if `solvent` is given) |
| `radii_scale` | 1.2 | scale factor for atomic radii, controls cavity size |
| `avg_area` | 0.3 | area of a surface patch, Å²; smaller is finer |
| `rsolv` | 0 | solvent probe radius |
| `on` | on | write `.false.` to turn off the solvent temporarily |

## Examples in this chapter

The examples are in `examples/04_solvation/`. Enter that directory and run `Direwolf <file>`. A blank result means this example is a larger system and was not rerun.

| File | Contents | Result |
|---|---|---|
| `water_cosmo.inp` | B3LYP / 6-31g ; &cosmo | E = -76.396917226 Ha |
| `water_smd_toluene.inp` | B3LYP / 6-31g ; &cosmo | E = -76.390000113 Ha |
