[English](../../en/modules/output_files.md)

# 输出文件:RESP 电荷、cube、Molden、检查点

## 能做什么

输出默认就有的 RESP 电荷、Molden 轨道文件,按需要输出电子密度和静电势的 cube 文件,以及保存和读取检查点用来续算。

## 最常用:输出 RESP 电荷

```
&molecule
 functional = 'PBE0'
 baselabel  = 'def2-svp'
&end

&atoms
O    0.0000    0.0000    0.1173
H    0.0000    0.7572   -0.4692
H    0.0000   -0.7572   -0.4692
&end
```

(`examples/13_output_files/water_resp.inp`)

RESP 电荷默认就开,不用写选项。

## 选项

`&output` 块:

| 选项 | 默认 | 作用 |
|---|---|---|
| `resp_charges_on` | 开 | 拟合和输出 RESP 电荷,原子表多出 `RESP_q` 列;写 `.false.` 不算 |
| `cube` | 不写不输出 | 输出 cube 文件;本章写 `'den, esp'` 同时输出密度和静电势 |
| `write_molden` | 开 | 写 Molden 轨道文件;写 `.false.` 不写 |
| `molden_file` | 输入文件名前缀加 `.molden` | 写入的 Molden 文件名 |

同时输出密度和静电势 cube,并关掉 RESP 电荷和 Molden 文件:

```
&output
 cube           = 'den, esp'
 resp_charges_on = .false.
 write_molden   = .false.
&end
```

(`examples/13_output_files/water_cube.inp`)

改 Molden 文件名:

```
&output
 molden_file = 'water_orbitals.molden'
&end
```

(`examples/13_output_files/water_molden.inp`)

`&checkpoint` 块:

| 选项 | 默认 | 作用 |
|---|---|---|
| `chk_read` | 关 | 从 `chk_file` 读密度矩阵做 SCF 初猜 |
| `chk_write` | 关 | SCF 收敛后把密度矩阵写到 `chk_file` |
| `chk_file` | — | 检查点文件名 |

写检查点:

```
&checkpoint
 chk_write = .true.
 chk_file = 'water.chk'
&end
```

(`examples/13_output_files/water_chkwrite.inp`)

读检查点:

```
&checkpoint
 chk_read = .true.
 chk_file = 'water.chk'
&end
```

(`examples/13_output_files/water_chkread.inp`)

要先用 `water_chkwrite.inp` 生成 `water.chk`,再运行 `water_chkread.inp`。

## 得到什么

每次运行写 `<名字>.out`,还写 `<名字>.json`(机器可读结果)和 `<名字>.bib`(引用信息)。

### RESP 电荷

默认的原子表在 `[RESULTS]` 里多一列 `RESP_q`:

```
  Atom    Z  Mulliken_q    Lowdin_q      RESP_q
       1    8   -0.305362   -0.143682   -0.728047
       2    1    0.152681    0.071841    0.364024
       3    1    0.152681    0.071841    0.364024
```

这是两阶段 RESP 拟合。输出在 `[RESULTS]` 之前还打印拟合网格点数等摘要。写 `resp_charges_on = .false.` 后原子表只剩 `Mulliken_q` 和 `Lowdin_q` 两列。

### cube 文件

`cube = 'den, esp'` 写两个 cube 文件:

- `<名字>.den.cube`:电子密度,单位 e/bohr³;
- `<名字>.esp.cube`:静电势,单位 Eh/e。

输出文件里的提示:

```
  cube file written: water_cube.den.cube, 301950 points, spacing 0.200 bohr
```

```
  cube potential from the RI-J fitted density; against the exact density at 512 grid points:
  max |dV|  2.60E-03 rms  8.94E-04 Eh/e
```

```
  cube file written: water_cube.esp.cube, 301950 points, spacing 0.200 bohr
```

默认的 RI-J 打开时,`esp` 用拟合密度算电势,输出会打印它与精确密度电势在 512 个点上的最大和均方根差。cube 文件开头标明格点和单位:

```
Direwolf cube: electron density (e/bohr^3)
grid 301950 points: 75 61 66 spacing  0.200 bohr
```

```
Direwolf cube: electrostatic potential (Eh/e)
```

格点盒在分子外留 6 bohr,默认步长 0.2 bohr。分子较大时步长自动变粗,总点数上限约 3×10⁶。

### Molden 文件

Molden 文件默认就写,文件名是 `<名字>.molden`。`molden_file` 可以改路径,示例写出 `water_orbitals.molden`。文件开头:

```
[Molden Format]
[Atoms] AU
O     1    8        0.0000000000        0.0000000000        0.0000000000
```

里面含 `[GTO]` 基组和 `[MO]` 轨道,用支持 Molden 格式的分子查看软件打开。写 `write_molden = .false.` 后不生成这个文件。

### 检查点

`chk_write = .true.` 把收敛的密度矩阵写到 `chk_file`。下一次用 `chk_read = .true.` 读同一个文件做初猜。读检查点的输出在 `[SCF]` 开头多一行:

```
[SCF]
  Checkpoint-file warm-start initial guess
```

这次示例从第 1 圈就在收敛能量上:

```
  Convergence: dE=-2.842E-14 Hartree, dP= 2.084E-08
  SCF converged
```

读检查点只改变初猜,仍然照常跑 SCF。检查点保存的是密度矩阵,不是轨道。

## 限制

- 检查点文件是未格式化的二进制密度矩阵。换了基组或分子后尺寸对不上,程序会退回默认初猜,不报错。`chk_file` 文件不存在时也退回默认初猜,不报错。
- `write_molden = .false.` 时不写 Molden 文件;此时再写 `molden_file` 不产生文件。
- `cube` 只在单点计算里写收敛波函数的 cube;在优化或 IRC 里写最后一步的 cube。
- 对带赝势的原子,`den` 和 `esp` 的核只用有效电荷,密度只含价电子。


## 本章示例

示例都在 `examples/13_output_files/`，进入该目录后运行 `Direwolf <文件>`。留空的结果表示这个示例体系较大，没有重跑。`water_chkread.inp` 要先运行 `water_chkwrite.inp` 生成 `water.chk`。

| 文件 | 内容 | 结果 |
|---|---|---|
| `ibuprofen_resp.inp` | Two-stage RESP (restrained ESP-fit) charges on ibuprofen, matching — B3LYP / def2svp ; &output |  |
| `water_chkread.inp` | PBE_PBE / 6-31g ; &checkpoint | E = -76.298303632 Ha |
| `water_chkwrite.inp` | PBE_PBE / 6-31g ; &checkpoint | E = -76.298303632 Ha |
| `water_cube.inp` | PBE_PBE / 6-31g ; &output cube | E = -76.298303632 Ha |
| `water_molden.inp` | PBE_PBE / 6-31g ; &output molden_file | E = -76.298303632 Ha |
| `water_resp.inp` | PBE0 / def2-svp ; &output | E = -76.276358283 Ha |
