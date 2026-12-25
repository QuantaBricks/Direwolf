[English](../../en/examples/03_transition_state.md)

# 过渡态搜索

找反应路径上能量最高的那个点(能垒顶)。得到它之后可以算活化能,也可以用[反应路径 IRC](../modules/irc.md) 验证它连着哪两个分子。

## 最常用:从一个接近过渡态的结构出发

```
&molecule
 runtype    = 'opt'
 functional = 'PBE0'
 baselabel  = 'def2-svp'
&end
&opt
 ts = .true.
&end
&freq
&end
&atoms
 N  0.00000000  0.00000000  0.00000000
 H  0.99931222  0.00000000  0.17776415
 H -0.49965611  0.86542977  0.17776415
 H -0.49965611 -0.86542977  0.17776415
&end
```

这是氨翻转的过渡态(`examples/02_transition_state/nh3_ts.inp`)。`&freq` 块让程序在最后算一次频率来检查。

**得到什么**

- 收敛后的过渡态结构;
- 程序会检查结构,并打印其中一句:
  - `one imaginary mode - a transition state`:找对了,正好一个虚频;
  - 一条 WARNING 加虚频个数:没找对,是极小点或高阶鞍点。**这种结构不能用来做 IRC。**

## 起始结构不好,怎么找

过渡态搜索对起点很敏感。起点离真过渡态太远,常常掉进极小点。可靠的办法是先扫描再搜索:

1. 沿你猜的反应坐标做一次[扫描](02_opt.md),比如 `constraints = 'bond 4 5 1.0 1.6 7'`;
2. 找到能量最高的那个点;
3. 把这个点的结构当起点,写 `ts = .true.` 搜索。

## 程序爬错了方向

默认沿起点最软的振动方向爬。如果那不是你要的反应坐标,告诉程序你要的反应涉及哪些原子:

```
&opt
 ts        = .true.
 ts_follow = 'bond 1 2'
&end
```

| 写法 | 意思 |
|---|---|
| `'bond 1 2'` | 选择让 1、2 号原子之间的键长变化最大的那个振动 |
| `'angle 1 2 3'` | 同理,键角 |
| `'dihedral 1 2 3 4'` | 同理,二面角 |
| `'atoms 1-3 7'` | 选择让这些原子动得最多的振动 |

多项用分号隔开。

## 搜索跑到一半不收敛

- 让程序更常重算真 Hessian:`recomp_hess = 3`(每 3 步重算一次);
- 用 xtb 的 Hessian 起步:`hessian = 'xtb'`,便宜,而且保留它的负曲率;
- 离子加分子的松散复合物,试 `coord = 'cart'`。

起始 Hessian 默认就是真 Hessian(过渡态搜索必须有负曲率),不用额外设置。

## 下一步:反应路径(IRC)

找到过渡态之后,从它出发向两边走,确认它连着你想要的反应物和产物:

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
```

原子坐标写过渡态的结构(恰好一个虚频)。输出 `<名字>.irc.xyz`(整条路径)和 `<名字>.irc.dat`(每个点的能量和力)。步长、单向走、Hessian 重算等选项见[反应路径 IRC](../modules/irc.md),例子在 `examples/03_irc/`。

## 本章示例

示例都在 `examples/02_transition_state/`，进入该目录后运行 `Direwolf <文件>`。留空的结果表示这个示例体系较大，没有重跑。

| 文件 | 内容 | 结果 |
|---|---|---|
| `nh3_ts.inp` | PBE0 / def2-svp ; runtype=opt, &opt, &freq | E = -56.431620316 Ha |
| `nh3_ts_follow.inp` | PBE0 / def2-svp ; runtype=opt, &opt, &freq | E = -56.431620316 Ha |
| `nh3_ts_xtb.inp` | PBE0 / def2-svp ; runtype=opt, &opt, &freq | E = -56.431620307 Ha |
| `sn2_cl_ts_recalc.inp` | PBE0 / def2-svp ; runtype=opt, &opt, &freq | E = -959.672134531 Ha |
