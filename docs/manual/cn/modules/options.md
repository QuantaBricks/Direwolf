[English](../../en/modules/options.md)

# 输入选项一览

输入文件由几个块组成。每个块里的选项都是可选的，不写就用默认值（写在括号里）。

| 块 | 用途 | 对应章节 |
|---|---|---|
| `&molecule` | 体系、基组、方法、SCF、任务、运行与输出 | 全部 |
| `&atoms` | 原子坐标 | 全部 |
| `&opt` | 几何优化、过渡态 | 01、02 |
| `&irc` | 反应路径 | 03 |
| `&cosmo` | 溶剂 | 04 |
| `&freq` | 热化学条件 | 07 |
| `&nmr` | 自旋-自旋耦合、NICS | 11 |
| `&tddft` | 激发态 | 09 |
| `&pointcharges` | 外加点电荷（QM/MM） | |
| `&checkpoint` | 检查点读写 | |
| `&output` | RESP 电荷、cube、Molden 文件 | 13 |
| `&professional` | 高级性能与调试选项 | |

## &molecule

### 体系
| 选项 | 含义 |
|---|---|
| `ncenters` | 原子数 |
| `imult` (1) | 自旋多重度 2S+1 |
| `icharge` (0) | 总电荷 |
| `unit` | 坐标单位 |
| `xyzfile` | 从 xyz 文件读坐标，代替 `&atoms` |

### 基组（05、08）
| 选项 | 含义 |
|---|---|
| `baselabel` | 全局基组 |
| `ecplabel` | 全局赝势，不写则与基组同名 |
| `basedir` | 基组数据目录 |
| `spherical` | 球谐（真）或笛卡尔（假）基函数 |

### 方法（06）
| 选项 | 含义 |
|---|---|
| `functional` | 泛函，如 `'B3LYP'`、`'WB97M-V'`、`'R2SCAN-3c'`、`'HF'` |
| `J` | 库仑项：`'exact'` 或 `'RI'` |
| `K` | 交换项：`'exact'`、`'RI'`、`'cosx'`（`J='RI' K='cosx'` 即 RIJCOSX） |
| `ri_aux_basis` | RI 辅助基组，不写则自动生成 |
| `uks` | 开壳层用非限制方法 |
| `vv10_nonself` | VV10 非局域相关放在 SCF 之后算一次 |
| `polar_omega` | 动态极化率的频率，如 `'0.05, 589nm'` |

### SCF 与精度（06）
| 选项 | 含义 |
|---|---|
| `scf_conv` (`'regular'`) | 收敛档：`regular`（dE 1e-6）、`fine`（1e-8）、`tight`（1e-9）。带力的计算默认至少 `fine` |
| `guess` (`'harris'`) | SCF 初猜：`harris`（原子密度叠加，默认）、`gwh`、`read`（读 Molden 文件里的轨道） |
| `guess_file` | `guess = 'read'` 时读的文件，不写则是输入文件前缀加 `.molden` |
| `newton_cg` | 牛顿-CG 收尾的起始圈数：不写为自动（第 64 圈），0 为不用 |
| `stability` | 波函数稳定性：0 关，1 检查并报告，2 检查并跟随到更低解 |

### 任务
| 选项 | 含义 |
|---|---|
| `runtype` | 任务，可组合，如 `'opt, freq'`、`'nmr'`、`'irc'` |
| `calc_force` | 同时算解析核梯度 |

### 运行与输出
| 选项 | 含义 |
|---|---|
| `n_threads` | 线程数，不写为单核 |
| `mem_cap_gb` | 内存预算 GB，0 为自动 |
| `estimate_only` | 只估内存，不算 |
| `verbose` (1) | 0 只写结果；1 日志写进输出文件；2 调试，含各部分计时 |

## &opt（01、02）

| 选项 | 含义 |
|---|---|
| `max_steps` (100) | 最大步数 |
| `convergence` (0) | 收敛档：-1 宽、0 正常、1 严 |
| `max_force`、`rms_force`、`max_disp`、`rms_disp`、`energy_change` | 单项收敛阈值，写了就代替档位值 |
| `max_step_size` (0.3) | 初始信赖半径，bohr |
| `coord` (`'ric'`) | 坐标类型 |
| `restart` (开) | 存在 `<名>.opt.xyz` 时续算 |
| `write_ric` | 把内坐标写成 `<名>.ric` |
| `constraints` | 固定或扫描：`'bond 1 2; angle 3 1 2 109.5; dihedral 4 3 1 2 60'` |
| `hessian` (`'model'`) | 初始 Hessian：`model`、`calc`（解析）、`read`、`xtb` |
| `hessian_file` | 读入的初始 Hessian 文件 |
| `recomp_hess` (0) | 重算 Hessian：`first`、`all` 或每 N 步 |
| `hess_recalc` | 重算用的来源：`calc` 或 `xtb` |
| `xtb_method` (`'gfn2'`)、`xtb_cmd`、`xtb_args` | xtb 的方法、可执行文件、附加参数 |
| `ts` | 过渡态搜索 |
| `ts_hess_every` | 过渡态的 Hessian 重算间隔 |
| `ts_follow` | 过渡态要爬的运动，如 `'bond 1 2; bond 3 4'` |
| `fragment`、`embed`、`prerelax`、`frag_charges`、`frag_mults` | 多片段体系的优化 |

## &irc（03）

| 选项 | 含义 |
|---|---|
| `direction` (`'both'`) | `both`、`forward`、`backward` |
| `step` (0.10) | 每点弧长，amu^½ bohr |
| `max_points` (50) | 每个方向的点数 |
| `recomp_hess` (5) | 每 N 个点算一次解析 Hessian，0 为只在过渡态算 |
| `max_force` (3e-4) | 梯度最大值低于它就停 |
| `bond_order_change`、`corrector` | 键级变化判据；校正步开关 |

## &cosmo（04，写了这个块就开溶剂）

| 选项 | 含义 |
|---|---|
| `solvent` | 溶剂名 |
| `epsilon` (78.4) | 介电常数，写了 `solvent` 则忽略 |
| `smd` | 用 SMD |
| `convention` (`'cosmo'`) | `cosmo` 或 `cpcm` |
| `radii_scale` (1.2) | 空腔半径系数 |
| `avg_area` | 表面小块面积 Å²（默认 0.3；核磁默认 0.1） |
| `sigma_rav`、`cavity_type`、`rsolv`、`ks_nseg`、`ks_nface` | 空腔与 σ 平均的细节 |
| `on` | 写 `on = .false.` 可关掉溶剂 |

## &freq（07，写了这个块就做频率计算）

| 选项 | 含义 |
|---|---|
| `temperature` (298.15) | 温度 K |
| `pressure` (1) | 压强 atm |
| `concentration` | 浓度 mol/L，写了就代替压强，取该浓度的标准态 |

## &nmr

| 选项 | 含义 |
|---|---|
| `jcoupling` | 自旋-自旋耦合常数 |
| `jcoupling_terms`(`'all'`) | 要算的耦合项 |
| `jcoupling_atoms`(`'all'`) | 要算的原子对 |
| `nics` | 核独立化学位移：`'rings'`（所有环）或 `'x y z; x y z'`（探针点，Å） |

## &tddft（09，激发态的选项都写在这里）
`nroots` (5)、`triplets`、`tda`、`robust`、`eps_opt` (1.78)、`cube`、`nto`、`nto_cube`。

## &pointcharges
`npc`、`pc_q`、`pc_x`、`pc_y`、`pc_z`。

## &checkpoint
`chk_read`、`chk_write`、`chk_file`。

## &output

| 选项 | 含义 |
|---|---|
| `resp_charges_on` (开) | 输出 RESP 电荷 |
| `cube` | 输出 cube：`'den, esp, diff:1, hole:1'` |
| `write_molden` (开) | 写 Molden 文件（轨道），写 `.false.` 关掉 |
| `molden_file` | 写入的路径，不写则用输入文件名加 `.molden` |

## &professional（高级，不写就用默认）

算法选项：

| 选项 | 含义 |
|---|---|
| `diis_window` (10；含 57–80、89–112 号元素时 15) | DIIS 历史个数 |
| `canonical` (1) | 牛顿收尾后重新对角化，使轨道成为 Fock 矩阵的本征向量。写 0 关闭；关闭后 Hessian 和 TDDFT 的结果会错 |
| `level_shift` | 能级移动，Ha |
| `incremental_fock` | 增量 Fock 开关 |
| `xc_grid_tier` | XC 格点档：`'LO'`、`'REGULAR'`、`'HIGH'` |
| `p86_vwn` | P86 的相关部分用 VWN 约定 |

性能选项：`grid_cache`、`xc_shellpair`、`xc_pscreen`、`xc_incr`、`force_df_direct`、`force_df_store`、`force_df_force_direct`、`vv10_radial`、`vv10_angular`、`vv10_rcut`、`vv10_rhocut`、`cosx_hi_level`、`cosx_md_level`、`cosx_lo_level`（COSX 三档格点，1 更粗、2 默认、3 更细）。

