[English](../../en/modules/ecp.md)

# 含重元素分子(赝势)

第五周期及以后的元素(Pd、Pt、I、Sn、Ag……)内层电子很多,而且有相对论效应。用「有效核势」(赝势,ECP)把内层电子换成一个势,既快又包含相对论的主要效应。含 ECP 的分子都可以算能量、力、频率、优化、过渡态和 IRC,开壳层也可以。

## 最常用:用 def2 基组,赝势自动加上

```
&molecule
 functional = 'PBE0'
 baselabel  = 'def2tzvp'
&end
&atoms
 Pd  0.0  0.0  0.0
 ...
&end
```

对 Rb(37)到 Rn(86),def2 系列基组(`def2svp`、`def2tzvp`、`def2qzvp`、`def2tzvpd`)自动给这些原子配上 def2 赝势,不用另外写。`def2tzvpp` 建议明确写 `ecplabel = 'def2tzvpp'`。

**怎么确认赝势生效了**:重原子的总能量如果是全电子的量级(碘原子这类重元素的能量异常大),说明赝势没加上,先检查基组名字。

## 用 LANL2DZ 或 SDD

```
&molecule
 baselabel = '6-31g'
&end
&atoms
 Pd   0.0000   0.0000   0.0000   lanl2dz   lanl2dz
 O    2.0000   0.0000   0.0000
 H    2.5877   0.0000   0.7591
 ...
&end
```

重原子行末尾写两列「基组 赝势」,都写 `lanl2dz`。其余原子用全局的 6-31G。**不要**把全局 `baselabel` 设成 `lanl2dz`,那样 O、H 也会用 LANL2DZ 的较小的主族基组。

某一列不想改就写 `-`:`O 2.0 0.0 0.0 - lanl2dz` 表示 O 用全局基组,但加上 LANL2DZ 赝势。

例子:`examples/05_basis_sets/` 下的 `pd_hydrate_lanl2dz.inp`、`fe_hydrate_lanl2dz.inp`、`pt_hydrate_lanl2dz.inp`。

## 选哪套赝势

| 名字 | 覆盖的元素 | 说明 |
|---|---|---|
| def2(自动) | Rb–Rn | 配 def2 价层基组,最省事 |
| `lanl2dz` | H、Li–Bi(没有镧系 Ce–Lu),另有 U、Np、Pu | 经典选择,基组较小 |
| `sdd` | K–Lr | 覆盖镧系和锕系 |

## 价层基组和赝势分开选

`baselabel` 选价层基组,`ecplabel` 选赝势,两个可以不同名。不写 `ecplabel` 时赝势就跟基组同名。

## 注意

- 带赝势的原子,`cube` 文件里只含价电子密度;
- 碘这类带简并 p 空穴的开壳层原子,在线性几何下做 Hessian 可能发散(非限制 CPHF 响应);先在非线性几何上检查;

## 本章示例

示例都在 `examples/08_ecp/`，进入该目录后运行 `Direwolf <文件>`。留空的结果表示这个示例体系较大，没有重跑。

| 文件 | 内容 | 结果 |
|---|---|---|
| `fe3_bare_lanl2dz.inp` | HF / lanl2dz | E = -120.750321918 Ha |
| `fe_bare_lanl2dz.inp` | HF / lanl2dz | E = -122.544857662 Ha |
| `fe_hydrate_lanl2dz.inp` | HF / def2tzvp |  |
| `fe_plus_farH.inp` | HF / def2tzvp | E = -121.632800574 Ha |
| `pd_bare_lanl2dz.inp` | HF / lanl2dz | E = -125.865189218 Ha |
| `pd_hydrate_lanl2dz.inp` | HF / def2tzvp | E = -429.541787270 Ha |
| `pd_plus_farH.inp` | HF / def2tzvp | E = -126.362207084 Ha |
| `pt_bare_lanl2dz.inp` | HF / lanl2dz | E = -118.227148739 Ha |
| `pt_hydrate_lanl2dz.inp` | HF / def2tzvp | E = -421.930513746 Ha |
