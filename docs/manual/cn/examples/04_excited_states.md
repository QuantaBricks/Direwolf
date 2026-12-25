[English](../../en/examples/04_excited_states.md)

# 激发态计算

算分子吸收哪些波长的光,每个吸收有多强,电子是从哪里跳到哪里。方法是含时密度泛函(TDDFT)。

## 最常用:算前 5 个吸收峰

```
&molecule
 functional   = 'PBE0'
 baselabel    = 'def2-svp'
&end
&tddft
 nroots = 5
&end
&atoms
 C    0.0000    0.0000    0.0000
 O    0.0000    0.0000    1.2050
 H    0.0000    0.9387   -0.5871
 H    0.0000   -0.9387   -0.5871
&end
```

结构应该事先[优化](02_opt.md)好。想一步完成:`runtype = 'opt'` 加 `&tddft` 块,优化阶段不算 TDDFT,优化完在最终结构上算激发态(`examples/09_excited_states/formaldehyde_opt_uv.inp`)。

## 得到什么

输出里的 `[TDDFT]` 块,每个激发态一行:

| 列 | 意思 |
|---|---|
| 激发能 | eV 和 Hartree |
| 波长 | nm,也就是吸收峰的位置 |
| 振子强度 f | 吸收有多强。**f 接近 0 的是暗态,谱上看不到** |
| 主要跃迁 | 电子主要从哪个占据轨道跳到哪个空轨道 |

`<名字>.json` 里有同样的内容。

甲醛的例子(PBE0/def2-SVP,气相):

| 态 | 激发能 | 波长 | f |
|---|---|---|---|
| 1 | 4.0040 eV | 309.65 nm | 0.0000(n→π*,对称禁阻) |
| 2 | 8.5191 eV | 145.54 nm | 0.1516 |
| 3 | 9.1641 eV | 135.29 nm | 0.0013 |

输出的是每个态的位置和强度(棒状谱)。要得到连续的谱线,用你的绘图工具给每个态加一个高斯或洛伦兹展宽,高度正比于 f。

## 溶液里的吸收谱

```
&cosmo
 solvent    = 'water'
 convention = 'cpcm'
&end
```

加在输入文件末尾。甲醛的 n→π* 在水里移到 4.1049 eV,蓝移约 0.10 eV。`convention = 'cpcm'` 让结果和其他程序的 C-PCM 约定一致,激发能与 pyscf 相差在 1e-3 eV 以内。

## 看电子从哪跳到哪

输出里每个单重态都有一行「空穴-电子」分析:

| 量 | 意思 |
|---|---|
| `D_CT` | 电子转移的距离,Å。大说明是电荷转移激发 |
| `q_CT` | 转移的电荷量 |
| `sigma_h`、`sigma_e` | 空穴、电子分布的范围 |
| `Lambda` | 空穴和电子的重叠,越大越像局域激发 |

想把它们画出来:

```
&tddft
 cube = 'diff:1, hole:2, elec:2'
&end
```

得到 `<名字>.s1.diff.cube`(态 1 的电子减空穴)、`.s2.hole.cube`、`.s2.elec.cube`。用任何能显示 cube 的软件画等值面。

更干净的画法是自然跃迁轨道(NTO):

```
&tddft
 nto = '1, 3'
&end
```

每个态得到一个 `<名字>.s<态>.nto.molden`,里面是空穴轨道 H1、H2…和粒子轨道 P1、P2…,占据数就是这一对轨道的权重。权重也列在输出的 `[NTO]` 块里。权重 ≥ 0.01 的轨道对另有 cube 文件。

## 要三重态,要更多根,要更快

| 想要 | 写法 |
|---|---|
| 三重态(闭壳层参考) | `triplets = .true.` |
| Tamm-Dancoff 近似 | `tda = .true.` |
| 防止漏掉态,多算几个备用根 | `robust = .true.` |
| 溶剂光学介电常数(默认 1.78) | `eps_opt = 1.78` |

以上都写在 `&tddft` 块里。


## 本章示例

示例都在 `examples/09_excited_states/`，进入该目录后运行 `Direwolf <文件>`。留空的结果表示这个示例体系较大，没有重跑。

| 文件 | 内容 | 结果 |
|---|---|---|
| `formaldehyde_hole_electron.inp` | PBE0 / def2-svp ; &tddft | E = -114.283696607 Ha |
| `formaldehyde_nto.inp` | PBE0 / def2svp ; &tddft | E = -114.283549840 Ha |
| `formaldehyde_opt_uv.inp` | PBE0 / def2-svp ; runtype=opt, &tddft, &output | E = -114.283986246 Ha |
| `formaldehyde_uv.inp` | PBE0 / def2-svp ; &tddft | E = -114.283696607 Ha |
| `formaldehyde_uv_water.inp` | PBE0 / def2-svp ; &tddft, &cosmo | E = -114.289556695 Ha |
