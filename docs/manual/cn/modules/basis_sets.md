[English](../../en/modules/basis_sets.md)

# 基组

基组决定电子轨道的精细程度。基组越大越准,也越慢。

## 最常用:选一个基组

```
&molecule
 functional = 'B3LYP'
 baselabel  = 'def2svp'
&end
```

不写默认 `def2svp`。

## 该选哪个

| 目的 | 推荐 |
|---|---|
| 优化结构、算频率 | `def2svp` |
| 要更准的能量 | `def2tzvp`;更高 `def2qzvp` |
| 阴离子、弱相互作用、激发态 | `def2tzvpd`,或 `augccpvdz` |
| 和文献里的 Pople 基组结果比 | `6-31G*`、`6-311+G**` 等 |
| 和 Dunning 基组结果比 | `ccpvdz`、`ccpvtz`、`augccpvdz` |
| 又快又准的一步到位 | 直接用 `functional = 'R2SCAN-3c'` 等 -3c 方法,见下 |

名字不区分大小写,写法灵活:`'6-31G*'` 和 `'631gs'` 一样,`'def2-SVP'` 和 `'def2svp'` 一样。

## 全部内置基组

| 名字 | 说明 |
|---|---|
| `6-31g` `631gs` `631gdp` `631pgs` `631pgss` | 6-31G、6-31G*、6-31G**、6-31+G*、6-31+G** |
| `6311g` `6311gs` `6311gdp` `6311pgss` `6311ppgss` | 6-311G 系列;`6311gs` 没有 Sc–Zn,`6311ppgss` 没有 He |
| `321g` | 3-21G |
| `ccpvdz` `ccpvtz` `ccpvqz` | cc-pVxZ |
| `augccpvdz` `augccpvtz` | aug-cc-pVxZ |
| `def2svp` `def2tzvp` `def2tzvpp` `def2tzvpd` `def2qzvp` | def2 系列。重元素(Rb–Rn)自动配赝势,见[含重元素分子](ecp.md) |
| `lanl2dz` `sdd` | 自带赝势的基组,见[含重元素分子](ecp.md) |

要用的基组没内置,可以用 `scripts/import_basis.py` 从 Basis Set Exchange 导入。元素和基组的组合不在库里时,程序启动就报错,不会悄悄换基组。

## 让不同原子用不同基组

比如金属用大基组,其余用小基组。在原子行末尾加一列基组名:

```
&molecule
 baselabel = '6-31g'
&end
&atoms
 Fe   0.0000   0.0000   0.0000   def2tzvp
 O    2.0000   0.0000   0.0000
 H    2.5877   0.0000   0.7591
&end
```

没有写的原子用全局的 `baselabel`。

## 一步到位的 -3c 方法

基组、色散都固定好的 -3c 方法(`R2SCAN-3c`、`B97-3c`、`WB97X-3c`、`B3LYP-3c`)见[组合方法(-3c)](composite_3c.md)。用它们时不要再写 `baselabel`。

## 球谐还是笛卡尔

默认 `spherical = .true.`(球谐),和 def2、Dunning 基组的定义一致。要和别的程序比较能量,两边要用同样的设置;Psi4 里对应 `puream true`。Pople 基组本来就是笛卡尔,这个开关不影响它们。

## 加速用的辅助基组

默认的 RIJCOSX 自动选辅助基组,一般不用管。要换的话:`ri_aux_basis = 'def2universaljkfit'`(H–Rn 都有,对 def2 系列是推荐搭配),另有 `ccpvdzjkfit`、`ccpvtzjkfit`、`ccpvqzjkfit`。

## 本章示例

示例都在 `examples/05_basis_sets/`，进入该目录后运行 `Direwolf <文件>`。留空的结果表示这个示例体系较大，没有重跑。

| 文件 | 内容 | 结果 |
|---|---|---|
| `water_631gs.inp` | B3LYP / 631gs | E = -76.406909314 Ha |
| `water_ccpvdz.inp` | B3LYP / ccpvdz | E = -76.420419810 Ha |
| `water_def2svp.inp` | B3LYP / def2svp | E = -76.358254380 Ha |
| `water_def2tzvp.inp` | B3LYP / def2tzvp | E = -76.463048545 Ha |
| `water_per_atom_basis.inp` | B3LYP / def2svp | E = -76.457590929 Ha |
| `water_r2scan3c.inp` | R2SCAN-3c | E = -76.418896247 Ha |
