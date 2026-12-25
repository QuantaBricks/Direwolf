[English](../../en/modules/input_files.md)

# 输入文件格式

## 能做什么

把方法、基组、任务写在 `&molecule` 块里,把原子坐标写在 `&atoms` 块里;其他功能各用一个块。坐标可以一行一个原子直接写,也可以用 `xyzfile` 从外部 `.xyz` 读。按原子换基组或赝势、加外加点电荷也在这里设置。

## 最常用:一行一个原子的输入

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

输入由 `&molecule`、`&atoms` 和需要时加的 `&opt`、`&cosmo`、`&pointcharges`、`&output` 等块组成。块的选项见[输入选项一览](options.md)。`&atoms` 里一行写一个原子:`元素 x y z`。默认长度单位 Å。

## 选项

`&molecule` 块里和坐标读入有关的选项:

| 选项 | 默认 | 作用 |
|---|---|---|
| `unit` | `'angstrom'` | 坐标单位:`'angstrom'` 或 `'bohr'`;只作用于 `&atoms` 的坐标 |
| `xyzfile` | — | 从标准 `.xyz` 文件读坐标,代替 `&atoms` |

`&pointcharges` 块:

| 选项 | 默认 | 作用 |
|---|---|---|
| `npc` | — | 外加点电荷的个数 |
| `pc_q` | — | 每个点电荷的电荷(e),逗号分隔 |
| `pc_x`、`pc_y`、`pc_z` | — | 每个点电荷的坐标(Å),逗号分隔 |

## 坐标的几种写法

### 从外部 xyz 文件读

```
&molecule
 functional = 'PBE_PBE'
 baselabel  = '6-31g'
 verbose    = 1
 xyzfile    = 'water.xyz'
&end
```

(`examples/15_input_files/water_xyz.inp`)

此时不写 `&atoms`。`water.xyz` 是标准格式:第一行原子数,第二行注释,后面每个原子一行 `元素 x y z`:

```
3
PBE_PBE 6-31g
O    0.0000    0.0000    0.0000
H    0.7584    0.0000    0.5861
H   -0.7584    0.0000    0.5861
```

输出开头会打印:

```
[XYZ] Read            3  atoms from water.xyz
```

### 用 Bohr 作单位

`&molecule` 里写 `unit = 'bohr'`:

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

程序读入后转成 Å,输出开头打印:

```
[Input] Coordinates converted from Bohr to Angstrom
```

`examples/15_input_files/water_hybrid.inp` 展示了另一种写法:在 `&atoms` 开头直接写 `charge`、`mult`、`unit` 三个键。示例里写的是 `charge = 0`、`mult = 1`、`unit = bohr`,输出里同样转换坐标,并显示 `Charge: 0 Multiplicity: 1`。

### 按原子指定基组

在原子行的 `z` 后面加一列基组名。没写基组列的行用全局 `baselabel`:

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

`[SYSTEM]` 里能看到每个原子实际用的基组:

```
  O       0.000000      0.000000      0.117790   basis=def2tzvp   ecp=(= basis, if any)
  H       0.000000      0.755450     -0.471160   basis=(global: 6-31g)   ecp=(= basis, if any)
  H       0.000000     -0.755450     -0.471160   basis=(global: 6-31g)   ecp=(= basis, if any)
```

### 按原子指定基组和赝势

原子行 `z` 后面再跟第二列赝势名:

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

输出里的 Pd 行同时显示基组和赝势:

```
  Pd      0.000000      0.000000      0.000000   basis=lanl2dz   ecp=lanl2dz
```

### 外加点电荷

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

这是水分子加上位于 `(3.0, 0.0, 2.0)` Å 的 +0.5 e 和 `(-3.0, 0.0, 0.0)` Å 的 -0.5 e 两个点电荷。同一几何不加点电荷的能量是 `-76.298303632` Ha,加点电荷后是 `-76.296832329` Ha。

## 得到什么

输出开头的 `[SYSTEM]` 列出每个原子的坐标、实际用的基组和赝势,以及方法、电荷、多重度和基函数个数。坐标换算、从 xyz 读入的提示也在开头。总能量在 `[RESULTS]` 的 `Total Energy (Hartree)` 行。`<名字>.json` 里存有原子、坐标和结果。

## 限制

- `unit` 只作用于 `&atoms` 里的坐标。`&pointcharges` 的 `pc_x`、`pc_y`、`pc_z` 一律按 Å 写。
- `xyzfile` 要用标准 `.xyz` 格式:第一行原子数,第二行注释,后面一行一个原子。
- 按原子指定的基组名和赝势名必须在内置基组库里。库里没有的元素与基组组合会在启动时报错,不会自动换基组。
- 外加点电荷不能和 `freq` 一起用。


## 本章示例

示例都在 `examples/15_input_files/`，进入该目录后运行 `Direwolf <文件>`。留空的结果表示这个示例体系较大，没有重跑。

| 文件 | 内容 | 结果 |
|---|---|---|
| `water_bohr.inp` | PBE_PBE / 6-31g | E = -76.298305980 Ha |
| `water_element.inp` | PBE_PBE / 6-31g | E = -76.298303632 Ha |
| `water_gau.inp` | PBE_PBE / 6-31g | E = -76.298303632 Ha |
| `water_hybrid.inp` | PBE_PBE / 6-31g | E = -76.298305980 Ha |
| `water_pc.inp` | PBE_PBE / 6-31g ; &pointcharges | E = -76.296832329 Ha |
| `water_xyz.inp` | PBE_PBE / 6-31g | E = -76.298303632 Ha |
| `water_per_atom_basis.inp` | B3LYP / 6-31g ; &atoms | E = -76.453909504 Ha |
| `pdh2_per_atom_ecp.inp` | HF / 6-31g ; &atoms | E = -126.896742711 Ha |
