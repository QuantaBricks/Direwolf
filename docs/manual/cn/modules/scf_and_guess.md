[English](../../en/modules/scf_and_guess.md)

# SCF:收敛、初猜与稳定性

## 能做什么

调整 SCF 的收敛档和初猜。换初猜加速收敛。用牛顿-CG 做 SCF 收尾。检查收敛波函数的稳定性,并在不稳定时跟随不稳定方向重算。用 `&professional` 调 DIIS 窗口、能级移动、增量 Fock 和轨道正则化。

## 最常用:默认设置算水

```
&molecule
 functional = 'B3LYP'
 baselabel  = 'def2svp'
&end

&atoms
O  0.000000  0.000000  0.117790
H  0.000000  0.755450 -0.471160
H  0.000000 -0.755450 -0.471160
&end
```

(`examples/14_scf_and_guess/water_scf.inp`)

默认 `guess = 'harris'`、`scf_conv = 'regular'`。

## 选项

`&molecule` 块:

| 选项 | 默认 | 作用 |
|---|---|---|
| `scf_conv` | `'regular'` | 收敛档:`'regular'`、`'fine'`、`'tight'`;带力的计算默认至少 `'fine'` |
| `guess` | `'harris'` | SCF 初猜:`'harris'`(原子密度叠加)、`'gwh'`、`'read'`(读 Molden 文件里的轨道) |
| `guess_file` | 输入文件前缀加 `.molden` | `guess = 'read'` 时读的文件 |
| `newton_cg` | 自动(第 64 圈) | 牛顿-CG 收尾的起始圈数;写 0 不用 |
| `stability` | 不写关闭 | 波函数稳定性:0 关,1 检查并报告,2 检查并跟随到更低解 |

收敛档写 `'tight'`:

```
&molecule
 functional = 'B3LYP'
 baselabel  = 'def2svp'
 scf_conv   = 'tight'
&end
```

(`examples/14_scf_and_guess/water_scf_tight.inp`)

换 `gwh` 初猜:

```
&molecule
 functional = 'B3LYP'
 baselabel  = 'def2svp'
 guess      = 'gwh'
&end
```

(`examples/14_scf_and_guess/water_guess_gwh.inp`)

从已有的 Molden 轨道读初猜:

```
&molecule
 functional = 'B3LYP'
 baselabel  = 'def2svp'
 guess      = 'read'
 guess_file = 'water_scf.molden'
&end
```

(`examples/14_scf_and_guess/water_guess_read.inp`)

这个示例要先运行 `water_scf.inp`。它默认写出 `water_scf.molden`,再从这里读轨道。

让牛顿-CG 从第 4 圈起参与 SCF:

```
&molecule
 functional = 'B3LYP'
 baselabel  = 'def2svp'
 newton_cg  = 4
&end
```

(`examples/14_scf_and_guess/water_newton_cg.inp`)

检查波函数稳定性:

```
&molecule
 functional = 'B3LYP'
 baselabel  = 'def2svp'
 stability  = 1
&end
```

(`examples/14_scf_and_guess/water_stability.inp`)

不稳定的参考态,让程序跟随到更低解:

```
&molecule
 functional = 'PBE0'
 baselabel  = 'def2-svp'
 stability  = 2
&end
```

(`examples/14_scf_and_guess/h2_stability2.inp`)

`&professional` 块(高级选项):

| 选项 | 默认 | 作用 |
|---|---|---|
| `diis_window` | 10(含 57–80、89–112 号元素时 15) | DIIS 历史个数 |
| `level_shift` | — | 能级移动,Ha |
| `incremental_fock` | — | 增量 Fock 开关 |
| `canonical` | 1 | 牛顿收尾后重新对角化,使轨道成为 Fock 矩阵的本征向量;写 0 关闭,关闭后 Hessian 和 TDDFT 的结果会错 |

```
&professional
 diis_window      = 6
 level_shift      = 0.3
 incremental_fock = 1
 canonical        = 1
&end
```

(`examples/14_scf_and_guess/water_professional.inp`)

## 得到什么

输出文件里的 `[SCF]` 块给出每圈的密度变化、能量变化、总能量和交换相关能。收敛时打印 `Convergence:` 和 `SCF converged`。默认档的结尾:

```
  Convergence: dE=-8.713E-10 Hartree, dP= 1.588E-06
  SCF converged
```

`scf_conv = 'tight'` 的结尾:

```
  Convergence: dE= 2.416E-13 Hartree, dP= 4.612E-10
  SCF converged
```

`dE` 是相邻两圈的能量变化(Hartree),`dP` 是密度变化。收敛后的总能量在 `[RESULTS]` 的 `Total Energy (Hartree)` 行。

初猜只影响 SCF 走多少圈,不改变收敛结果。三种初猜的第一圈:

| 输入 | 第 1 圈 `Density_change` | 第 1 圈 `Total Energy (Hartree)` |
|---|---|---|
| `water_scf.inp`(默认 `'harris'`) | `0.072525451` | `-76.217758715` |
| `water_guess_gwh.inp` | `0.112529435` | `-76.302210308` |
| `water_guess_read.inp` | `0.000000508` | `-76.358336472` |

三者最终都是 `Total Energy (Hartree) = -76.358254380`。用 `guess = 'read'` 时,`[SCF]` 开头打印:

```
[SCF]
  Checkpoint-file warm-start initial guess
```

这是程序在 Molden 初猜路径上沿用的提示文字。

`newton_cg = 4` 的输出多一行:

```
  Newton-CG orbital optimization from cycle   4 (second-order SCF)
```

`stability = 1` 在 SCF 收敛后检查,水的结果:

```
  STABILITY: lowest orbital-Hessian eigenvalue =  2.902E-01  ( 40 Lanczos steps)
  STABILITY: wavefunction is stable
```

以及闭壳层到非限制参考态的三线态检查:

```
  STABILITY (RKS -> UKS, triplet-type): lowest eigenvalue of A+B =  2.409E-01  ( 4 Davidson steps)
  STABILITY (RKS -> UKS): stable
```

`h2_stability2.inp` 是拉伸到 2.0 Å 的 H2。程序发现限制性解不稳定,改用非限制重算并沿不稳定方向重收敛:

```
  Restricted solution unstable toward an unrestricted one (lowest triplet-type eigenvalue of A+B =-9.394E-02): restarting as an unrestricted (UKS) calculation
```

```
  STABILITY: lowest orbital-Hessian eigenvalue = -9.402E-02  (  9 Lanczos steps)
  STABILITY: wavefunction is UNSTABLE (negative eigenvalue)
  STABILITY: rotated orbitals along the unstable mode, re-converging SCF
```

最终收敛到 `Total Energy (Hartree) = -1.011204077`,稳定性检查通过:

```
  STABILITY: lowest orbital-Hessian eigenvalue =  1.409E-01  ( 12 Lanczos steps)
  STABILITY: wavefunction is stable
```

`&professional` 里 `diis_window = 6` 会在输出里显示:

```
  DIIS window size:           6
```

其他三个选项没有单独的输出行,结果同样收敛到 `Total Energy (Hartree) = -76.358254380`。

## 限制

- `scf_conv` 只认 `'regular'`、`'fine'`、`'tight'`。优化、频率、核磁和极化率计算会自动把 SCF 至少提到 `'fine'`。
- `guess` 只认 `'harris'`、`'gwh'`、`'read'`。其他值报错停止。
- `guess = 'read'` 时 `guess_file` 不存在会报错停止。文件存在但与当前基组不匹配时,读入失败并退回默认初猜。
- `newton_cg` 写 0 完全不用牛顿-CG;不写时第 64 圈起自动尝试。
- `stability = 2` 最多跟随 3 轮。开壳层不做 `RKS -> UKS` 这一项检查;开溶剂时也不做这一项检查。
- `&professional` 的 `canonical` 不要随便写 0。写 0 后 Hessian 和 TDDFT 的结果会错。

## 本章示例

示例都在 `examples/14_scf_and_guess/`，进入该目录后运行 `Direwolf <文件>`。留空的结果表示这个示例体系较大，没有重跑。`water_guess_read.inp` 要先运行 `water_scf.inp`：后者写出 `water_scf.molden`，前者从它读轨道；文件不存在时程序报错退出。

| 文件 | 内容 | 结果 |
|---|---|---|
| `water_guess_gwh.inp` | B3LYP / def2svp ; guess=gwh | E = -76.358254380 Ha |
| `water_guess_read.inp` | B3LYP / def2svp ; guess=read | E = -76.358254380 Ha |
| `water_scf.inp` | B3LYP / def2svp | E = -76.358254380 Ha |
| `water_scf_tight.inp` | B3LYP / def2svp | E = -76.358254380 Ha |
| `h2_stability2.inp` | PBE0 / def2-svp ; stability=2 | E = -1.011204077 Ha |
| `water_newton_cg.inp` | B3LYP / def2svp ; newton_cg=4 | E = -76.358254380 Ha |
| `water_professional.inp` | B3LYP / def2svp ; &professional | E = -76.358254380 Ha |
| `water_stability.inp` | B3LYP / def2svp ; stability=1 | E = -76.358254380 Ha |
