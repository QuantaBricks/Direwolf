[English](../../en/examples/01_energy.md)

# 能量计算

## 能做什么

给一个固定结构算单点能量,不移动原子。输出总能量和各项分量,用来比较不同方法、基组或构型在同一结构上的能量。

## 最常用:算一个水分子的能量

```
&molecule
 functional = 'PBE0'
 baselabel  = 'def2-svp'
&end

&atoms
O    0.0000    0.0000    0.1173
H    0.0000    0.7572   -0.4692
H    0.0000   -0.7572   -0.4692
&end
```

(`examples/01_energy/water_energy.inp`)

`runtype` 不写就是单点能量。

## 选项

| 选项 | 默认 | 作用 |
|---|---|---|
| `functional` | `'PBE_PBE'` | 泛函;见[泛函与精度](../modules/functionals.md) |
| `baselabel` | `'def2svp'` | 基组;见[基组](../modules/basis_sets.md) |
| `icharge` | 0 | 体系总电荷 |
| `imult` | 1 | 自旋多重度 2S+1 |
| `runtype` | `'energy'` | 单点能量;不写就是这个 |

带一个正电荷、一个未配对电子的水阳离子:

```
&molecule
 functional = 'PBE0'
 baselabel  = 'def2-svp'
 icharge    = 1
 imult      = 2
&end

&atoms
O    0.0000    0.0000    0.1173
H    0.0000    0.7572   -0.4692
H    0.0000   -0.7572   -0.4692
&end
```

(`examples/01_energy/water_cation.inp`)

## 得到什么

输出文件 `<名字>.out` 的 `[SCF]` 段给出每圈的能量。收敛后打印:

```
  Convergence: dE=-1.397E-09 Hartree, dP= 2.399E-06
  SCF converged
```

`[RESULTS]` 给出总能量和各分量:

```
  converged            = Yes
  Total Energy (Hartree)  =        -76.276358283
  Hcore trace (Hartree)   =       -123.085077998
  Ecoul (Hartree)         =         46.894355256
  Exact exchange (Hartree)=         -2.239415794
  Exc (Hartree)           =         -7.035753510
  Nuclear repulsion (Ha)  =          9.189533763
```

`Total Energy (Hartree)` 就是单点总能量。`<名字>.json` 里有同样的结果。

水阳离子的输出开头显示电荷和多重度:

```
  Charge:            1   Multiplicity:            2
```

它的总能量是 `-75.824462575` Ha。

## 限制

- 单点只在给定结构上算能量,不优化结构。要优化结构见[结构优化](02_opt.md)。
- 默认不算力。要算力或做优化,用对应任务或写 `calc_force`。
- 比较不同结构或方法的能量时,方法和基组要保持一致。

## 本章示例

示例都在 `examples/01_energy/`，进入该目录后运行 `Direwolf <文件>`。留空的结果表示这个示例体系较大，没有重跑。

| 文件 | 内容 | 结果 |
|---|---|---|
| `water_energy.inp` | PBE0 / def2-svp | E = -76.276358283 Ha |
| `water_cation.inp` | PBE0 / def2-svp ; icharge=1, imult=2 | E = -75.824462575 Ha |
