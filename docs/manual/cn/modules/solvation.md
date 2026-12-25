[English](../../en/modules/solvation.md)

# 在溶剂中计算

用连续介质模型把溶剂当作一个有介电常数的环境,不用放真实的溶剂分子。能量、结构优化、过渡态、IRC、频率、吸收谱都可以在溶剂中做。

## 最常用:水中的分子

在输入文件末尾加一个 `&cosmo` 块,写上溶剂名:

```
&molecule
 functional = 'B3LYP'
 baselabel  = 'def2svp'
&end
&atoms
 O   0.0000   0.0000   0.0000
 H   0.7584   0.0000   0.5861
 H  -0.7584   0.0000   0.5861
&end
&cosmo
 solvent = 'water'
&end
```

没有 `&cosmo` 块就是气相。常用溶剂名:`water`、`methanol`、`dmso`、`toluene`、`hexane` 等。

**得到什么**:包含溶剂极化的总能量。用它减去气相能量,就是溶剂化对能量的贡献。

## 想要更准的溶剂化自由能(SMD)

```
&cosmo
 solvent = 'toluene'
 smd     = .true.
&end
```

在静电之外加上空腔、色散和溶剂结构的校正项,这是 SMD 模型。SMD 必须指明溶剂名。

## 和其他程序对齐

默认约定是 COSMO(Klamt)。想和 Gaussian、Psi4 这类程序的 C-PCM 结果可比:

```
&cosmo
 solvent    = 'water'
 convention = 'cpcm'
&end
```

8 个小分子在水中的溶剂化能与其他程序相差约 0.05%。

## 溶剂里做什么都行

| 想做的事 | 写法 | 说明 |
|---|---|---|
| 优化结构 | 加 `runtype='opt'` | 有解析力 |
| 过渡态、IRC | 同上 | 例:`examples/03_irc/sn2_cosmo_irc.inp`(Cl⁻+CH3Cl,水中) |
| 频率与自由能 | 加 `runtype='freq'` | 红外强度的主峰精度约 10% |
| 吸收谱 | 加 `&tddft` 块(`nroots = 5`) | 见[吸收谱](../examples/04_excited_states.md);激发按垂直(非平衡)处理 |
| 极化率、点电荷 | 不支持 | 会被拒绝 |

## 更多选项(`&cosmo`)

| 选项 | 默认 | 作用 |
|---|---|---|
| `epsilon` | 78.4 | 直接给介电常数(给了 `solvent` 就忽略) |
| `radii_scale` | 1.2 | 原子半径的倍数,控制空腔大小 |
| `avg_area` | 0.3 | 空腔表面小块的面积,Å²,越小越精细 |
| `rsolv` | 0 | 溶剂探针半径 |
| `on` | 开 | 写 `.false.` 临时关掉溶剂 |

## 本章示例

示例都在 `examples/04_solvation/`，进入该目录后运行 `Direwolf <文件>`。留空的结果表示这个示例体系较大，没有重跑。

| 文件 | 内容 | 结果 |
|---|---|---|
| `water_cosmo.inp` | B3LYP / 6-31g ; &cosmo | E = -76.396917226 Ha |
| `water_smd_toluene.inp` | B3LYP / 6-31g ; &cosmo | E = -76.390000113 Ha |
