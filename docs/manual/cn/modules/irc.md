[English](../../en/modules/irc.md)

# 反应路径(IRC)

从过渡态出发,沿能量下降最快的路径向两边走,一直走到反应物和产物。用来确认这个过渡态连的是你想要的那两个分子,并得到反应的能量曲线。

**前提**:输入结构必须是过渡态(恰好一个虚频)。先用[找过渡态](../examples/03_transition_state.md)得到它。

## 最常用

```
&molecule
 runtype    = 'irc'
 functional = 'PBE0'
 baselabel  = 'def2-svp'
&end
&irc
 step       = 0.10
 max_points = 40
&end
&atoms
 N  -0.000003093  -0.000010744   0.133432833
 H   1.002847340   0.000019346   0.133518868
 H  -0.501408573   0.868493101   0.132825291
 H  -0.501435674  -0.868501703   0.133515457
&end
```

(`examples/03_irc/nh3_irc.inp`)

`irc` 不能和 `opt`、`freq` 写在同一个 `runtype` 里。

**得到什么**

| 文件 | 内容 |
|---|---|
| `<名字>.irc.xyz` | 整条路径,从反应物端经过渡态到产物端,可用分子软件播放 |
| `<名字>.irc.dat` | 每个点的路径长度、能量、相对过渡态的能量(kcal/mol)、力 |

画图:`python3 examples/03_irc/plot_irc.py <名字>`,得到能量曲线和变化最大的几个距离。

输出文件里的 `[IRCRESULT]` 说明每个方向为什么停下来。

## 只走一边

```
&irc
 direction = 'forward'     ! 或 'backward'
&end
```

## 路径没走到底

程序在键级不再变化时就会停,这时分子已经能认出是反应物或产物,但还不是严格的极小点。要拿到极小点,对终点结构再做一次[优化](../examples/02_opt.md)。路径不够长时调大 `max_points`。

## 更多选项(`&irc`)

| 选项 | 默认 | 作用 |
|---|---|---|
| `step` | 0.10 | 每个点走多远(amu^1/2·bohr)。走得粗就调大,要精细就调小 |
| `max_points` | 50 | 每个方向最多多少个点 |
| `recomp_hess` | 5 | 每 N 个点重算一次 Hessian;0 表示只在过渡态算一次 |
| `max_force` | 3e-4 | 力低于它就停,Hartree/bohr |
| `bond_order_change` | 0.01 | 最近 3 个点键级变化都小于它就停;0 关闭 |
| `corrector` | 开 | 每步做一次修正,不增加计算量 |

## 已验证能用的情形

开壳层体系、含 ECP 的重原子、水溶剂中的反应都可以做,例子在 `examples/03_irc/`:氨翻转、HCN↔HNC、H+H2、Pd+H2、Cl⁻+CH3Cl(水中)、I⁻+CH3I、SnH3+C2H4。

## 本章示例

示例都在 `examples/03_irc/`，进入该目录后运行 `Direwolf <文件>`。留空的结果表示这个示例体系较大，没有重跑。

| 文件 | 内容 | 结果 |
|---|---|---|
| `h3_irc.inp` | PBE0 / def2-svp ; runtype=irc, &irc |  |
| `hcn_hnc_irc.inp` | PBE0 / def2-svp ; runtype=irc, &irc |  |
| `nh3_irc.inp` | PBE0 / def2-svp ; runtype=irc, &irc |  |
| `pd_h2_irc.inp` | PBE0 / def2-svp ; runtype=irc, &irc |  |
| `pd_pme3_h2_irc.inp` | PBE0 / def2-svp ; runtype=irc, &irc |  |
| `sn2_cosmo_irc.inp` | PBE0 / def2-svp ; runtype=irc, &irc, &cosmo |  |
| `sn2_iodide_irc.inp` | PBE0 / def2-svp ; runtype=irc, &irc |  |
| `snh3_c2h4_irc.inp` | PBE0 / def2-svp ; runtype=irc, &irc |  |
