[English](../../en/examples/02_opt.md)

# 结构优化(OPT)

把一个初始结构优化到能量最低的位置(极小点)。

## 最常用:优化一个分子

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

**得到什么**

- 输出文件末尾的 `[FINAL GEOMETRY]`:优化后的结构;
- `<输出名>.opt.xyz`:每一步的结构,可以用任何分子软件看优化过程;
- 每一步的能量和力打印在输出里。

初始结构可以不写在 `&atoms` 里,改用 `xyzfile = 'start.xyz'` 读 xyz 文件。

## 优化完直接算频率

```
 runtype = 'opt, freq'
```

在优化后的结构上接着算频率,确认它是真正的极小点,见[频率](05_freq_thermo.md)。

## 优化中断了,想接着跑

直接重新运行同一个输入。程序会从 `<输出名>.opt.xyz` 的最后一帧接着优化。想从头开始,先删掉 `.opt.xyz` 和 `.opt.hess`。

## 固定一部分原子

```
&opt
 constraints = 'atoms 1-6 9 12'
&end
```

编号从 1 开始。这些原子不动,其余原子优化。也可以在 `&atoms` 的行末写 `F`,效果一样。

## 固定一个键长、键角或二面角

```
&opt                                       ! 下面四行任选一行
 constraints = 'bond 1 2'                  ! 保持起始键长
 constraints = 'bond 1 2 1.10'             ! 把键长拉到 1.10 Å 并保持
 constraints = 'angle 3 1 2 109.5'         ! 键角,度
 constraints = 'dihedral 4 3 1 2 60'       ! 二面角,度
&end
```

多个约束用分号隔开,可以和 `atoms` 混用:`'atoms 1-3; bond 4 5 1.2'`。

## 沿一个键扫描能量曲线

```
&opt
 constraints = 'bond 1 2 0.90 1.30 5'
&end
```

意思是:O–H 键长从 0.90 Å 扫到 1.30 Å,取 5 个点(两端都算),每个点上其余部分都重新优化。

**得到什么**:一张能量对键长的表,和 `<输出名>_scan.xyz`(每个点一帧)。角度和二面角同样写法。一次只能扫一个坐标。扫描常用来给[过渡态搜索](03_transition_state.md)找起点。

## 想要更严的收敛

```
&opt
 convergence = 'tight'
&end
```

最大力的阈值从 4.5e-4 降到 1.5e-5 Hartree/bohr,SCF 也自动调到 tight。用于后面要算频率、或者结构非常平坦的体系。想放松就写 `'loose'`。

## 优化步数太多,想加速

给优化器一个更好的起始 Hessian:

| 写法 | 做什么 | 什么时候用 |
|---|---|---|
| 不写(默认) | 经验模型 Hessian | 普通分子,总时间通常最短 |
| `hessian = 'calc'` | 第一步算一次真 Hessian | 柔性体系,想少走几步 |
| `hessian = 'xtb'` | 调用 xtb 算 Hessian | 需要机器上有 xtb;便宜,适合过渡态 |
| `hessian = 'read'` + `hessian_file = '文件'` | 读已有的 Hessian | 已经有 `xtb --hess` 的结果 |

## 更多选项(`&opt`)

| 选项 | 默认 | 作用 |
|---|---|---|
| `max_steps` | 100 | 最多优化多少步 |
| `max_step_size` | 0.3 | 每步最大移动,bohr |
| `coord` | `'ric'` | `'cart'` 改用笛卡尔坐标;离子-分子复合物卡住时试这个 |
| `recomp_hess` | 不重算 | `N` 每 N 步重算 Hessian,`all` 每步重算 |
| `max_force`、`rms_force` | | 单独设力的阈值,Hartree/bohr |
| `max_disp`、`rms_disp` | | 单独设位移阈值,bohr |
| `energy_change` | | 单独设能量变化阈值,Hartree |
| `xtb_method` | `'gfn2'` | xtb 的哈密顿量:`gfn1`、`gfn0`、`gfnff` |
| `xtb_args` | | 传给 xtb 的额外参数,如 `'--alpb water'` |


## 本章示例

示例都在 `examples/01_geometry_optimization/`，进入该目录后运行 `Direwolf <文件>`。留空的结果表示这个示例体系较大，没有重跑。

| 文件 | 内容 | 结果 |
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
