[English](../../en/modules/composite_3c.md)

# 组合方法(-3c)

-3c 方法把泛函、基组、色散校正和基组误差校正配成一个固定的整体,输入里只写一个名字。目的是用很小的基组,在药物大小的分子上得到够用的结构、相对能量和弱相互作用。它们是 Grimme 组提出的方法。

**注意**:-3c 的总能量不是为了"更准",而是为了让相对量(构象能、结合能、反应能)和结构合理。不要拿它的总能量和别的方法的总能量直接比。

## 最常用

```
&molecule
 functional = 'R2SCAN-3c'
&end
```

只写 `functional`。不要写 `baselabel`,也不要加 `-D3`、`-D4` 之类后缀。

## 四个方法

| 方法 | 泛函 | 基组 | 色散 | 基组误差校正 | 说明 |
|---|---|---|---|---|---|
| `R2SCAN-3c` | r2SCAN | def2-mTZVPP | D4 | gCP | 例:`examples/01_geometry_optimization/paracetamol_opt.inp` |
| `B97-3c` | B97 | def2-mTZVP | D3(BJ) | SRB | |
| `WB97X-3c` | ωB97X-V(不含 VV10) | vDZP | D4 | 无 | 不含氟 |
| `B3LYP-3c` | B3LYP(VWN5 形式) | def2-mSVP | D3(BJ),含三体项 | gCP | 基组含 H、Li–Ne、Na–Ar、K、Ca、Ga–Kr;He、Sc–Zn 暂无 |

- **gCP** 校正小基组带来的基组叠加误差;**SRB** 校正小基组让共价键变长的误差。
- B3LYP-3c 的定义来自 Pracht、Grant、Grimme,*J. Chem. Theory Comput.* 2020, 16, 7044:B3LYP-D3(BJ)ATM-gCP/def2-mSVP,gCP 取 `dft/sv(p)`。
- B3LYP 在 `functional = 'B3LYP'` 时用 VWN(与 Psi4 一致),而 B3LYP-3c 按方法定义用 VWN5,两者不要混。

## 哪些固定,哪些可以改

- **固定**:泛函、基组、色散、基组误差校正。写了 `baselabel` 会被覆盖,程序打印一行 `[Notice] ... is a fixed-basis composite method`。
- **可以改**:J 和 K 的算法(`'exact'`、`'RI'`、`'cosx'`)、电荷、多重度、收敛、几何优化等运行设置。

## 核对情况

- 泛函加基组这一部分,没有 3c 校正时,在同一个小分子上用精确 J/K、精细格点和 PySCF 比:PBE 和 r2SCAN(def2-mTZVPP)差 1.8e-6 Ha,B3LYP5(def2-mSVP)差 6.2e-7 Ha。
- B97-3c 的泛函和 wB97X-3c 的 vDZP 基组在 PySCF 里没有,没有做这个核对。
- 校正项(D3、D4、gCP)是直接链接 Grimme 组的库。

## 本章示例

示例都在 `examples/06_functionals/`，进入该目录后运行 `Direwolf <文件>`。留空的结果表示这个示例体系较大，没有重跑。

| 文件 | 内容 | 结果 |
|---|---|---|
| `water_b3lyp3c.inp` | B3LYP-3C / msvp | E = -76.346787366 Ha |
| `water_b973c.inp` | B97-3C / mtzvp | E = -76.397605432 Ha |
| `water_r2scan3c.inp` | R2SCAN-3C / mtzvpp | E = -76.418312435 Ha |
| `water_wb97x3c.inp` | WB97X-3C / vdzp | E = -17.270919775 Ha |
| `drug_molecules/caffeine_wb97x3c.inp` | WB97X-3C / vdzp |  |
