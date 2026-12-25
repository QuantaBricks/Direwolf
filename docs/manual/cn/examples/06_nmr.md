[English](../../en/examples/06_nmr.md)

# 核磁计算

## 能做什么

用规范包含原子轨道(GIAO)算每个原子核的磁屏蔽张量,得到各向同性屏蔽、各向异性和抗磁、顺磁部分。算分子环或指定点的核独立化学位移(NICS)。算原子核之间的间接自旋-自旋耦合常数 J 和约化耦合 K。

## 最常用:算水的核磁屏蔽

```
&molecule
 functional = 'HF'
 baselabel  = 'def2-svp'
 runtype    = 'nmr'
&end

&atoms
O    0.0000    0.0000    0.1173
H    0.0000    0.7572   -0.4692
H    0.0000   -0.7572   -0.4692
&end
```

(`examples/11_nmr/water_nmr.inp`)

## 选项

`runtype = 'nmr'` 打开核磁计算。选项写在 `&nmr` 块里,只写要改的项。

| 选项 | 默认 | 作用 |
|---|---|---|
| `jcoupling` | — | 写 `.true.` 时同时算自旋-自旋耦合 |
| `jcoupling_terms` | `'all'` | 要算的耦合项;`'all'` 或 `fc`、`sd`、`pso`、`dso` 用逗号隔开(不加空格)的组合 |
| `jcoupling_atoms` | `'all'` | 参与耦合的原子;`'all'` 或原子编号和范围,如 `'2,3'`、`'1,3-5'` |
| `nics` | — | `'rings'` 算每个环;或 `'x y z; x y z'` 给探针点坐标,Å |

只算指定两个核之间的 `fc` 项:

```
&nmr
 jcoupling       = .true.
 jcoupling_terms = 'fc'
 jcoupling_atoms = '2,3'
&end
```

(`examples/11_nmr/water_jcoupling_terms.inp`)

指定点上的 NICS:

```
&nmr
 nics = '0.0 0.0 1.0'
&end
```

(`examples/11_nmr/water_nics_point.inp`)

## 得到什么

输出文件 `<名字>.out` 里的 `[NMR]` 给出每个原子一行,单位 ppm:

```
[NMR]
  Magnetic shielding tensors (ppm), GIAO; sigma_ab = d2E/dB_a dm_b

  atom  elem   isotropic   anisotropy   diamagnetic   paramagnetic
       1    O       347.679       37.724      379.853      -32.173
       2    H        31.180       20.153       31.161        0.019
       3    H        31.180       20.153       31.161        0.019
```

`isotropic` 是各向同性屏蔽,`anisotropy` 是各向异性(按绝对值排序的主值算 `sigma_3 - (sigma_1 + sigma_2)/2`),`diamagnetic` 和 `paramagnetic` 是各向同性值的抗磁和顺磁部分。`<名字>.json` 的 `nmr.atoms` 里存了每个原子的完整张量。

化学位移等于参照物的屏蔽减去目标核的屏蔽,两者用同一方法和基组算。

写了 `jcoupling = .true.` 时多出 `[JCOUPLING]`。下面是 `water_jcoupling_terms.inp` 只选 `fc` 项、只选 2、3 号原子的结果:

```
[JCOUPLING]
  Indirect spin-spin coupling, Ramsey terms: FC Fermi contact, SD spin-dipole,
  PSO paramagnetic spin-orbit, DSO diamagnetic spin-orbit
  Terms included: fc
  Nuclei taking part: 2 (jcoupling_atoms = 2,3)
  Isotopes: 1H 13C 15N 17O 19F 29Si 31P 33S 35Cl and 7Li; J in Hz, K reduced, 1e19 T^2/J
  Response iterations (triplet, singlet): 10

  atom  atom   elem  elem   J_total  K_reduced        FC        SD       PSO       DSO
       2     3    H     H     -16.340     -1.360   -16.340    -0.000    -0.000     0.000
[JCOUPLINGEND]
```

默认 `jcoupling_terms = 'all'` 包含 FC(费米接触)、SD(自旋-偶极)、PSO(顺磁自旋-轨道)和 DSO(抗磁自旋-轨道)四项。`J_total` 和 `K_reduced` 是总和,单位分别是 Hz 和 1e19 T²/J。只列出同位素表里有旋磁比的原子对:`1H`、`13C`、`15N`、`17O`、`19F`、`29Si`、`31P`、`33S`、`35Cl`、`7Li`。`<名字>.json` 的 `nmr.jcoupling.pairs` 有同样内容。

写了 `nics` 时多出 `[NICS]`。`nics = 'rings'` 对每个环在环心取 NICS(0),在环平面上、下各 1 Å 取 NICS(+1) 和 NICS(-1),并给出平均和沿环法向的 zz 分量。下面是苯环的结果:

```
[NICS]
  Nucleus-independent chemical shifts, NICS = -sigma (ppm); zz along the ring normal (lab z for a point)

  ring  size  atoms                      NICS(0)  NICS(0)zz   NICS(+1)   NICS(-1)  NICS(1)avg  NICS(1)zz
       1     6  1 2 3 4 5 6                  -8.872    -13.185    -11.239    -11.239    -11.239    -29.501
[NICSEND]
```

NICS = -屏蔽(ppm)。芳香环上方为负,反芳香环上方为正。`nics = 'rings'` 按共价半径找 3 到 8 元环。探针点写法按坐标给点和沿实验室 z 轴的 `NICS_zz`:

```
[NICS]
  Nucleus-independent chemical shifts, NICS = -sigma (ppm); zz along the ring normal (lab z for a point)

  point       x         y         z (Angstrom)       NICS      NICS_zz
        1    0.0000    0.0000    1.0000     -10.891     -34.288
[NICSEND]
```

`<名字>.json` 的 `nmr.nics.probes` 有同样内容。

## 限制

- `runtype = 'nmr'` 不能和 `opt`、`freq`、`polar`、`irc` 写在同一个 `runtype` 里。
- `jcoupling = .true.` 只支持闭壳层。开壳层或 `uks = .true.` 时程序报错。
- 用 Hartree-Fock 算多重键(如乙烯的 C=C)的耦合会遇到三线态不稳定,程序报错停止。把 `functional` 换成 `PBE0` 或 `B3LYP` 可以算。
- `nics = 'rings'` 用在没有 3 到 8 元环的分子上会报错停止。
- 屏蔽和耦合默认用 RIJCOSX;也支持 `J = 'exact'`、`K = 'exact'`。其他 `J`、`K` 写法会被改成精确积分并打印一条 `[Notice]`。
- 要比较定量耦合常数,基组用 `def2tzvp`、`ccpvtz` 或更大。本章示例的 `def2-svp` 只用于演示写法。

## 本章示例

示例都在 `examples/11_nmr/`，进入该目录后运行 `Direwolf <文件>`。留空的结果表示这个示例体系较大，没有重跑。

| 文件 | 内容 | 结果 |
|---|---|---|
| `benzene_nics.inp` | PBE0 / def2-svp ; runtype=nmr, &nmr | E = -231.802217434 Ha |
| `ethylene_jcoupling.inp` | PBE0 / def2-svp ; runtype=nmr, &nmr | E = -78.425324173 Ha |
| `water_nmr.inp` | HF / def2-svp ; runtype=nmr | E = -75.961092483 Ha |
| `water_jcoupling_terms.inp` | HF / def2-svp ; runtype=nmr, &nmr | E = -75.961092483 Ha |
| `water_nics_point.inp` | HF / def2-svp ; runtype=nmr, &nmr | E = -75.961092483 Ha |
