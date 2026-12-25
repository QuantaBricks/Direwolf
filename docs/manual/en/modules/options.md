[中文](../../cn/modules/options.md)

# Input option reference

An input file is made of several blocks. Every option in a block is optional; if omitted, the default is used (shown in parentheses).

| Block | Purpose | Chapter |
|---|---|---|
| `&molecule` | system, basis set, method, SCF, task, run, and output | all |
| `&atoms` | atomic coordinates | all |
| `&opt` | geometry optimization, transition states | 01, 02 |
| `&irc` | reaction path | 03 |
| `&cosmo` | solvent | 04 |
| `&freq` | thermochemistry conditions | 07 |
| `&nmr` | spin-spin coupling, NICS | 11 |
| `&tddft` | excited states | 09 |
| `&pointcharges` | external point charges (QM/MM) | |
| `&checkpoint` | checkpoint read/write | |
| `&output` | RESP charges, cube, Molden files | 13 |
| `&professional` | advanced performance and debugging options | |

## &molecule

### System
| Option | Meaning |
|---|---|
| `ncenters` | number of atoms |
| `imult` (1) | spin multiplicity 2S+1 |
| `icharge` (0) | total charge |
| `unit` | coordinate unit |
| `xyzfile` | read coordinates from an xyz file instead of `&atoms` |

### Basis sets (05, 08)
| Option | Meaning |
|---|---|
| `baselabel` | global basis set |
| `ecplabel` | global ECP; if omitted, same name as the basis set |
| `basedir` | basis-set data directory |
| `spherical` | spherical (true) or Cartesian (false) Gaussian functions |

### Method (06)
| Option | Meaning |
|---|---|
| `functional` | functional, e.g. `'B3LYP'`, `'WB97M-V'`, `'R2SCAN-3c'`, `'HF'` |
| `J` | Coulomb term: `'exact'` or `'RI'` |
| `K` | exchange term: `'exact'`, `'RI'`, `'cosx'` (`J='RI' K='cosx'` is RIJCOSX) |
| `ri_aux_basis` | RI auxiliary basis set; if omitted, generated automatically |
| `uks` | unrestricted method for open-shell systems |
| `vv10_nonself` | evaluate VV10 nonlocal correlation once after SCF |
| `polar_omega` | frequency of the dynamic polarizability, e.g. `'0.05, 589nm'` |

### SCF and accuracy (06)
| Option | Meaning |
|---|---|
| `scf_conv` (`'regular'`) | convergence level: `regular` (dE 1e-6), `fine` (1e-8), `tight` (1e-9). Calculations with forces default to at least `fine` |
| `guess` (`'harris'`) | SCF initial guess: `harris` (superposition of atomic densities, default), `gwh`, `read` (read orbitals from a Molden file) |
| `guess_file` | file read when `guess = 'read'`; if omitted, input file prefix plus `.molden` |
| `newton_cg` | starting cycle for Newton-CG finishing: omitted means automatic (cycle 64); 0 disables it |
| `stability` | wavefunction stability: 0 off, 1 check and report, 2 check and follow to a lower solution |

### Task
| Option | Meaning |
|---|---|
| `runtype` | task; may be combined, e.g. `'opt, freq'`, `'nmr'`, `'irc'` |
| `calc_force` | also compute the analytic nuclear gradient |

### Run and output
| Option | Meaning |
|---|---|
| `n_threads` | number of threads; omitted means single-core |
| `mem_cap_gb` | memory budget in GB; 0 means automatic |
| `estimate_only` | estimate memory only, no calculation |
| `verbose` (1) | 0 results only; 1 log written to the output file; 2 debug, including timing of each part |

## &opt (01, 02)

| Option | Meaning |
|---|---|
| `max_steps` (100) | maximum number of steps |
| `convergence` (0) | convergence level: -1 loose, 0 normal, 1 tight |
| `max_force`, `rms_force`, `max_disp`, `rms_disp`, `energy_change` | individual convergence thresholds; when set, replace the level values |
| `max_step_size` (0.3) | initial trust radius, bohr |
| `coord` (`'ric'`) | coordinate type |
| `restart` (on) | continue when `<name>.opt.xyz` exists |
| `write_ric` | write internal coordinates to `<name>.ric` |
| `constraints` | constrain or scan: `'bond 1 2; angle 3 1 2 109.5; dihedral 4 3 1 2 60'` |
| `hessian` (`'model'`) | initial Hessian: `model`, `calc` (analytic), `read`, `xtb` |
| `hessian_file` | initial Hessian file to read |
| `recomp_hess` (0) | recompute Hessian: `first`, `all`, or every N steps |
| `hess_recalc` | source for recomputation: `calc` or `xtb` |
| `xtb_method` (`'gfn2'`), `xtb_cmd`, `xtb_args` | xtb method, executable, and extra arguments |
| `ts` | transition-state search |
| `ts_hess_every` | Hessian recomputation interval for transition-state searches |
| `ts_follow` | mode to climb for a transition state, e.g. `'bond 1 2; bond 3 4'` |
| `fragment`, `embed`, `prerelax`, `frag_charges`, `frag_mults` | optimization of multi-fragment systems |

## &irc (03)

| Option | Meaning |
|---|---|
| `direction` (`'both'`) | `both`, `forward`, `backward` |
| `step` (0.10) | arc length per point, amu^½ bohr |
| `max_points` (50) | points per direction |
| `recomp_hess` (5) | analytic Hessian every N points; 0 means only at the transition state |
| `max_force` (3e-4) | stop when the maximum gradient component falls below this |
| `bond_order_change`, `corrector` | bond-order change criterion; corrector step on/off |

## &cosmo (04; giving this block turns the solvent on)

| Option | Meaning |
|---|---|
| `solvent` | solvent name |
| `epsilon` (78.4) | dielectric constant; ignored if `solvent` is given |
| `smd` | use SMD |
| `convention` (`'cosmo'`) | `cosmo` or `cpcm` |
| `radii_scale` (1.2) | cavity radius scale factor |
| `avg_area` | surface patch area, Å² (default 0.3; 0.1 for NMR) |
| `sigma_rav`, `cavity_type`, `rsolv`, `ks_nseg`, `ks_nface` | cavity and σ-averaging details |
| `on` | write `on = .false.` to turn the solvent off |

## &freq (07; giving this block runs a frequency calculation)

| Option | Meaning |
|---|---|
| `temperature` (298.15) | temperature, K |
| `pressure` (1) | pressure, atm |
| `concentration` | concentration, mol/L; replaces pressure and uses that concentration's standard state |

## &nmr

| Option | Meaning |
|---|---|
| `jcoupling` | spin-spin coupling constants |
| `jcoupling_terms` (`'all'`) | coupling terms to compute |
| `jcoupling_atoms` (`'all'`) | atom pairs to compute |
| `nics` | nucleus-independent chemical shifts: `'rings'` (all rings) or `'x y z; x y z'` (probe points, Å) |

## &tddft (09; excited-state options all go here)
`nroots` (5), `triplets`, `tda`, `robust`, `eps_opt` (1.78), `cube`, `nto`, `nto_cube`.

## &pointcharges
`npc`, `pc_q`, `pc_x`, `pc_y`, `pc_z`.

## &checkpoint
`chk_read`, `chk_write`, `chk_file`.

## &output

| Option | Meaning |
|---|---|
| `resp_charges_on` (on) | output RESP charges |
| `cube` | write cube files: `'den, esp, diff:1, hole:1'` |
| `write_molden` (on) | write a Molden file (orbitals); write `.false.` to turn it off |
| `molden_file` | output path; if omitted, input file name plus `.molden` |

## &professional (advanced; defaults are used when omitted)

Algorithm options:

| Option | Meaning |
|---|---|
| `diis_window` (10; 15 for elements 57–80, 89–112) | DIIS history length |
| `canonical` (1) | after the Newton finish, re-diagonalize so orbitals are eigenvectors of the Fock matrix. Write 0 to disable; with it disabled, Hessian and TDDFT results are wrong |
| `level_shift` | level shift, Ha |
| `incremental_fock` | incremental Fock on/off |
| `xc_grid_tier` | XC grid tier: `'LO'`, `'REGULAR'`, `'HIGH'` |
| `p86_vwn` | P86 correlation part uses the VWN convention |

Performance options: `grid_cache`, `xc_shellpair`, `xc_pscreen`, `xc_incr`, `force_df_direct`, `force_df_store`, `force_df_force_direct`, `vv10_radial`, `vv10_angular`, `vv10_rcut`, `vv10_rhocut`, `cosx_hi_level`, `cosx_md_level`, `cosx_lo_level` (COSX three grid levels: 1 coarser, 2 default, 3 finer).

