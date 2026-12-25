[English](../../en/modules/functionals.md)

# 泛函与精度

泛函决定计算方法。写一个名字即可。**不认识的名字会悄悄当成 PBE 算**,所以拼写要对照下表。

## 最常用

```
&molecule
 functional = 'B3LYP'
 baselabel  = 'def2svp'
&end
```

## 该选哪个

| 目的 | 推荐 |
|---|---|
| 通用的有机分子结构和能量 | `B3LYP`、`PBE0` |
| 想要更快 | `PBE`、`BP86`(纯泛函,最快) |
| 反应能垒、非共价作用、过渡金属 | `R2SCAN0`、`M06-2X`、`WB97X-D` |
| 紫外吸收,电荷转移激发 | `CAM-B3LYP`、`WB97X`、`WB97M-V` |
| 只想快速得到合理结构 | `R2SCAN-3c`(基组和色散都配好,见[基组](basis_sets.md)) |
| 参照,没有密度泛函误差 | `HF` |

## 全部可用泛函

| 类型 | 名称 |
|---|---|
| Hartree-Fock | `HF` |
| LDA | `LDA` |
| GGA(纯泛函) | `BLYP`、`BP86`、`PBE` |
| 杂化 | `PBE0`、`B3LYP` |
| 长程校正杂化 | `CAM-B3LYP`、`WB97X`、`WB97X-D` |
| meta-GGA | `TPSS`、`R2SCAN`、`M06-L`、`MN15-L` |
| 杂化 meta-GGA | `R2SCAN0`、`M06`、`M06-2X`、`M05-2X`、`MN15` |
| 含 VV10 非局域相关 | `VV10`、`B97M-V`、`WB97X-V`、`WB97M-V` |
| 组合方法 | `B97-3c`、`R2SCAN-3c`、`WB97X-3c`、`B3LYP-3c`,见[组合方法(-3c)](composite_3c.md) |

能量、力、频率对以上都可用。B3LYP 用的是 VWN(与 Psi4 一致),不是 VWN5,和用 VWN5 的程序比能量会差一个固定的量。`B3LYP-3c` 例外:它按方法的定义用 VWN5。

## 加色散校正

在名字后面加后缀:

```
 functional = 'B3LYP-D3BJ'
```

可用 `-D2`、`-D3`、`-D3BJ`。-3c 方法已自带,不能再加。

## 带电荷、有未配对电子

```
&molecule
 icharge = -1       ! 总电荷
 imult   = 2        ! 自旋多重度,2S+1
&end
```

有未配对电子自动用非限制计算。闭壳层分子想强制用非限制轨道,写 `uks = .true.`。

## 想算得更快还是更准

默认就是 RIJCOSX:库仑项用密度拟合,交换项用 COSX 近似,又快又准,大分子差别最明显。

| 想要 | 写法 |
|---|---|
| 无近似参照(慢) | `J = 'exact'`、`K = 'exact'` |
| 全部用密度拟合(RIJK) | `J = 'RI'`、`K = 'RI'` |
| 默认(RIJCOSX) | 不写 |

注意:算频率时不能用 `K = 'RI'`。

## SCF 收敛

```
 scf_conv = 'tight'
```

| 档位 | 能量变化阈值 | 用途 |
|---|---|---|
| `'regular'`(默认) | 1e-6 | 一般单点 |
| `'fine'` | 1e-8 | 优化、频率会自动用 |
| `'tight'` | 1e-9 | 要很精确的能量差、性质 |

## 其他常用设置

| 设置 | 作用 |
|---|---|
| `n_threads = 8` | 并行线程数 |
| `calc_force = .false.` | 单点只要能量,不算力 |
| `mem_cap_gb = 32` | 限制使用的内存(GB),0 为自动 |
| `verbose = 2` | 输出更多调试信息 |
| `cube = 'den, esp'`(写在 `&output` 里) | 输出电子密度和静电势的 cube 文件,用来画图 |
| `write_molden = .false.`(`&output`) | 默认会写 `<输入名>.molden`(轨道),不需要就关掉 |
| `guess = 'read'` | 用同名 `.molden` 里的轨道做初猜,续算时 SCF 圈数大幅减少;文件名用 `guess_file` 指定 |
| `runtype` | `'energy'`、`'opt'`、`'freq'`、`'irc'`、`'polar'`、`'nmr'`,可写 `'opt, freq'` |

和 Psi4、pyscf 的对比数据见 `docs/VALIDATION.md`。

## 本章示例

示例都在 `examples/06_functionals/`，进入该目录后运行 `Direwolf <文件>`。留空的结果表示这个示例体系较大，没有重跑。

| 文件 | 内容 | 结果 |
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
