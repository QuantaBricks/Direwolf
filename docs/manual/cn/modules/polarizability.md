[English](../../en/modules/polarizability.md)

# 极化率

## 能做什么

算闭壳层分子的静态偶极极化率张量。再加 `polar_omega`,还算指定频率下的动态极化率。

## 最常用:算水的静态极化率

```
&molecule
 functional = 'PBE0'
 baselabel  = 'def2-svp'
 J          = 'RI'
 K          = 'cosx'
 runtype    = 'polar'
&end

&atoms
O    0.0000    0.0000    0.1173
H    0.0000    0.7572   -0.4692
H    0.0000   -0.7572   -0.4692
&end
```

(`examples/12_polarizability/water_polar.inp`)

## 选项

| 选项 | 默认 | 作用 |
|---|---|---|
| `runtype` | — | 写 `'polar'` 算极化率 |
| `polar_omega` | — | 动态极化率的频率;数字按 a.u.,或带单位如 `'589nm'`,多个用逗号隔开 |

同时算静态和两个频率的动态极化率:

```
&molecule
 functional  = 'PBE0'
 baselabel   = 'def2-svp'
 J           = 'RI'
 K           = 'cosx'
 runtype     = 'polar'
 polar_omega = '0.05, 589nm'
&end
```

(`examples/12_polarizability/water_polar_dynamic.inp`)

溶剂中算极化率,在输入里加 `&cosmo` 块:

```
&cosmo
 solvent = 'water'
&end
```

(`examples/12_polarizability/water_polar_cosmo.inp`)

## 得到什么

输出文件 `<名字>.out` 里多出 `[POLARIZABILITY]` 块。它给出 3×3 张量 `alpha_ij = -d²E/dF_i dF_j`(a.u.)、各向同性值 `(xx+yy+zz)/3` 和各向异性,后两者同时以 a.u. 和 Å³ 给出。水的静态结果:

```
[POLARIZABILITY]
  Static dipole polarizability (a.u.), alpha_ij = -d2E/dF_i dF_j
                      x             y             z
      x        3.1332       -0.0000       -0.0000
      y       -0.0000        7.0267        0.0000
      z       -0.0000        0.0000        5.2605
  Isotropic   (xx+yy+zz)/3 =       5.1401 a.u. =       0.7617 A^3
  Anisotropy               =       3.3767 a.u. =       0.5004 A^3
  Coupled-perturbed iterations: 24
```

`<名字>.json` 的 `polarizability` 里也有同样的张量和各向同性值。

写了 `polar_omega` 时,静态结果下面按每个频率再给一段动态张量。`water_polar_dynamic.inp` 的第一个频率 `0.05` a.u. 的结果:

```
  Dynamic dipole polarizability (a.u.) at omega =   0.050000 a.u. =    1.3606 eV =     911.27 nm
                      x             y             z
      x        3.1568       -0.0000       -0.0000
      y       -0.0000        7.0705        0.0000
      z       -0.0000        0.0000        5.3005
  Isotropic   (xx+yy+zz)/3 =       5.1759 a.u. =       0.7670 A^3
  Anisotropy               =       3.3945 a.u. =       0.5030 A^3
```

同一输入的第二个频率 `589nm` 对应 `0.077357` a.u.、`2.1050` eV、`589.00 nm`,各向同性值 `5.2279 a.u. = 0.7747 A^3`,各向异性 `3.4190 a.u. = 0.5066 A^3`。动态结果也在 `<名字>.json` 的 `polarizability.dynamic` 里。

溶剂中的水(`water_polar_cosmo.inp`)在各向同性值后面多一行 `Solvent: equilibrium (static eps) for the static tensor`,静态各向同性值为 `5.4804 a.u. = 0.8121 A^3`。

## 限制

- 只支持闭壳层。开壳层参考态会报错 `polarizability: open-shell references are not implemented`。
- `runtype = 'polar'` 不能和 `'opt'` 写在一起。先优化结构,再在优化好的结构上单独算极化率。
- 动态频率太高、进入第一激发能区域时程序报错停止(水 PBE0/def2-svp 在 `omega = 0.30` a.u. 报错 `dynamic polarizability: omega beyond the first excitation (resonance region)`)。
- 极化率响应在 SCF 格点上求解。带 VV10 非局域相关的泛函,响应里不含 VV10 非局域核,输出末尾会打印一条 `Note`。

## 本章示例

示例都在 `examples/12_polarizability/`，进入该目录后运行 `Direwolf <文件>`。留空的结果表示这个示例体系较大，没有重跑。

| 文件 | 内容 | 结果 |
|---|---|---|
| `water_polar.inp` | PBE0 / def2-svp ; runtype=polar | E = -76.276358283 Ha |
| `water_polar_cosmo.inp` | PBE0 / def2-svp ; runtype=polar, &cosmo | E = -76.284707371 Ha |
| `water_polar_dynamic.inp` | PBE0 / def2-svp ; runtype=polar, polar_omega | E = -76.276358283 Ha |
