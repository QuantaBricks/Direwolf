[English](../../en/examples/05_freq_thermo.md)

# 频率与热力学计算

算分子的振动频率。用途有三个:

1. 验证优化得到的结构确实是极小点(没有虚频),或过渡态(正好一个虚频);
2. 得到红外光谱;
3. 得到零点能、焓、熵、自由能这些热力学量。

## 最常用:优化后接着算频率

```
&molecule
 functional = 'B3LYP'
 baselabel  = 'def2-svp'
 runtype    = 'opt, freq'
&end
&atoms
 O    0.0000    0.0000    0.1500
 H    0.0000    0.7700   -0.4800
 H    0.0000   -0.7700   -0.4800
&end
```

只想在已有结构上算频率:`runtype = 'freq'`。**结构必须已经优化好**,否则频率没有意义。

## 得到什么

输出文件里:

| 块 | 看什么 |
|---|---|
| `[FREQUENCIES]` | 所有频率,cm⁻¹。**负数是虚频**。前面 6 个(线性分子 5 个)是平动和转动,接近 0 |
| `[NORMALMODES]` | 每个振动的频率、红外强度(km/mol)和各原子的位移方向 |
| `[IR]` | 红外光谱的峰位和强度 |
| `[THERMO]` | 零点能、热校正(E、H、G)、熵 |

还有三个文件,名字跟输出文件一致(`water.out` 得到 `water.*`):

- `water.freq.molden`:用 Molden、Jmol、Avogadro 看振动动画;
- `water.hess`:Hessian 矩阵;
- `water.modes.csv`:每个振动、每个原子的位移。

## 怎么看结果

| 看到 | 说明 |
|---|---|
| 没有虚频 | 极小点,可以用 |
| 一个很小的虚频(几十 cm⁻¹) | 通常是没优化到位。用 `convergence = 'tight'` 重新[优化](02_opt.md)再算 |
| 一个大虚频 | 如果你在找过渡态,这是对的;如果在找极小点,说明掉到鞍点上,沿虚频方向扰动结构重新优化 |
| 多个虚频 | 不是想要的结构 |

## 算自由能

输出的 `[THERMO]` 默认是 298.15 K、1 atm。

**要溶液里的反应自由能**:加溶剂,并把标准态改成 1 mol/L:

```
&freq
 concentration = 1.0
&end
&cosmo
 solvent = 'water'
&end
```

1 mol/L 的自由能比 1 atm 的高 1.894 kcal/mol(298.15 K)。

**改温度**:

```
&freq
 temperature = 350.0
&end
```

振动熵用 quasi-RRHO 处理(低频按 100 cm⁻¹ 做平滑),转动对称数自动识别。虚频和 ≤ 1 cm⁻¹ 的模式不进入振动求和,输出会列出它们。

## 限制

- 不能用 `K = 'RI'`,用默认的 `cosx` 或 `'exact'`;
- 不能加外加点电荷;
- 溶剂中的红外强度,主峰精度约 10%。


## 本章示例

示例都在 `examples/07_freq_thermo/`，进入该目录后运行 `Direwolf <文件>`。留空的结果表示这个示例体系较大，没有重跑。

| 文件 | 内容 | 结果 |
|---|---|---|
| `water_freq.inp` | B3LYP / def2-svp ; runtype=freq |  |
| `water_opt_freq.inp` | B3LYP / def2-svp ; runtype=opt, freq | E = -76.358408006 Ha |
