[中文](../../cn/modules/input_files.md)

# Input file format

## What it does

Write the method, basis set, and task in the `&molecule` block, and atomic coordinates in the `&atoms` block; other features each use their own block. Coordinates can be written directly, one atom per line, or read from an external `.xyz` file with `xyzfile`. Per-atom basis sets or pseudopotentials and external point charges are also set here.

## Most common: one atom per line

```
&molecule
 functional = 'PBE_PBE'
 baselabel  = '6-31g'
 verbose    = 1
&end
&atoms
O    0.0000    0.0000    0.0000
H    0.7584    0.0000    0.5861
H   -0.7584    0.0000    0.5861
&end
```

(`examples/15_input_files/water_gau.inp`)

An input file consists of `&molecule`, `&atoms`, and optional blocks such as `&opt`, `&cosmo`, `&pointcharges`, and `&output`. See [Input option reference](options.md) for block options. Each line in `&atoms` gives one atom as `element x y z`. The default length unit is Å.

## Options

Options in `&molecule` related to reading coordinates:

| Option | Default | Purpose |
|---|---|---|
| `unit` | `'angstrom'` | coordinate unit: `'angstrom'` or `'bohr'`; applies only to coordinates in `&atoms` |
| `xyzfile` | — | read coordinates from a standard `.xyz` file instead of `&atoms` |

`&pointcharges` block:

| Option | Default | Purpose |
|---|---|---|
| `npc` | — | number of external point charges |
| `pc_q` | — | charge of each point charge (e), comma-separated |
| `pc_x`, `pc_y`, `pc_z` | — | coordinates of each point charge (Å), comma-separated |

## Coordinate formats

### Reading from an external xyz file

```
&molecule
 functional = 'PBE_PBE'
 baselabel  = '6-31g'
 verbose    = 1
 xyzfile    = 'water.xyz'
&end
```

(`examples/15_input_files/water_xyz.inp`)

No `&atoms` block is written. `water.xyz` is in standard format: atom count on the first line, a comment on the second, then one `element x y z` line per atom:

```
3
PBE_PBE 6-31g
O    0.0000    0.0000    0.0000
H    0.7584    0.0000    0.5861
H   -0.7584    0.0000    0.5861
```

At the beginning of the output it prints:

```
[XYZ] Read            3  atoms from water.xyz
```

### Using Bohr as the unit

Write `unit = 'bohr'` in `&molecule`:

```
&molecule
 imult      = 1
 icharge    = 0
 functional = 'PBE_PBE'
 baselabel  = '6-31g'
 verbose    = 1
 unit       = 'bohr'
&end
```

(`examples/15_input_files/water_bohr.inp`)

The coordinates are converted to Å after reading, and the output starts with:

```
[Input] Coordinates converted from Bohr to Angstrom
```

`examples/15_input_files/water_hybrid.inp` shows another syntax: write the three keys `charge`, `mult`, and `unit` directly at the beginning of `&atoms`. The example writes `charge = 0`, `mult = 1`, `unit = bohr`; the output converts coordinates the same way and shows `Charge: 0 Multiplicity: 1`.

### Per-atom basis sets

Add a basis-set name as an extra column after `z` on the atom line. Lines without a basis-set column use the global `baselabel`:

```
&molecule
 functional = 'B3LYP'
 baselabel  = '6-31g'
&end

&atoms
O    0.000000   0.000000   0.117790   def2tzvp
H    0.000000   0.755450  -0.471160
H    0.000000  -0.755450  -0.471160
&end
```

(`examples/15_input_files/water_per_atom_basis.inp`)

`[SYSTEM]` shows the basis set actually used by each atom:

```
  O       0.000000      0.000000      0.117790   basis=def2tzvp   ecp=(= basis, if any)
  H       0.000000      0.755450     -0.471160   basis=(global: 6-31g)   ecp=(= basis, if any)
  H       0.000000     -0.755450     -0.471160   basis=(global: 6-31g)   ecp=(= basis, if any)
```

### Per-atom basis sets and pseudopotentials

Add a second column after `z` for the pseudopotential name:

```
&molecule
 functional = 'HF'
 baselabel  = '6-31g'
&end

&atoms
Pd   0.000000   0.000000   0.000000   lanl2dz   lanl2dz
H    0.000000   0.000000   1.500000
H    0.000000   1.200000  -0.900000
&end
```

(`examples/15_input_files/pdh2_per_atom_ecp.inp`)

The Pd line in the output shows both basis set and pseudopotential:

```
  Pd      0.000000      0.000000      0.000000   basis=lanl2dz   ecp=lanl2dz
```

### External point charges

```
&pointcharges
 npc = 2
 pc_q = 0.5, -0.5
 pc_x = 3.0, -3.0
 pc_y = 0.0,  0.0
 pc_z = 2.0,  0.0
&end
```

(`examples/15_input_files/water_pc.inp`)

This is a water molecule plus two point charges: +0.5 e at `(3.0, 0.0, 2.0)` Å and -0.5 e at `(-3.0, 0.0, 0.0)` Å. The energy for the same geometry is `-76.298303632` Ha without point charges and `-76.296832329` Ha with them.

## What you get

The `[SYSTEM]` section at the start of the output lists the coordinates, actual basis set, and pseudopotential of every atom, along with the method, charge, multiplicity, and number of basis functions. Coordinate-conversion and xyz-read messages are also at the start. The total energy is on the `Total Energy (Hartree)` line of `[RESULTS]`. `<name>.json` stores the atoms, coordinates, and results.

## Limitations

- `unit` applies only to coordinates in `&atoms`. `pc_x`, `pc_y`, `pc_z` in `&pointcharges` are always in Å.
- `xyzfile` requires standard `.xyz` format: atom count first, comment second, then one atom per line.
- Per-atom basis-set and pseudopotential names must exist in the built-in basis library. An element/basis-set combination that is not in the library stops at startup with an error and does not substitute another basis set.
- External point charges cannot be used together with `freq`.


## Examples in this chapter

The examples are in `examples/15_input_files/`. Enter that directory and run `Direwolf <file>`. A blank result means this example is a larger system and was not rerun.

| File | Contents | Result |
|---|---|---|
| `water_bohr.inp` | PBE_PBE / 6-31g | E = -76.298305980 Ha |
| `water_element.inp` | PBE_PBE / 6-31g | E = -76.298303632 Ha |
| `water_gau.inp` | PBE_PBE / 6-31g | E = -76.298303632 Ha |
| `water_hybrid.inp` | PBE_PBE / 6-31g | E = -76.298305980 Ha |
| `water_pc.inp` | PBE_PBE / 6-31g ; &pointcharges | E = -76.296832329 Ha |
| `water_xyz.inp` | PBE_PBE / 6-31g | E = -76.298303632 Ha |
| `water_per_atom_basis.inp` | B3LYP / 6-31g ; &atoms | E = -76.453909504 Ha |
| `pdh2_per_atom_ecp.inp` | HF / 6-31g ; &atoms | E = -126.896742711 Ha |
