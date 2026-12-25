[English](../en/README.md)

# Direwolf 用户手册

先找到你想做的事,再打开那一章。实例章节按任务给出输入文件、输出和选项;技术模块章节说明各功能模块和输入参考。每章都是同一个顺序:先说能做什么,再给能直接用的输入,再说会得到什么文件和数,最后才是可调选项。

## 实例

| 我想…… | 看这一章 |
|---|---|
| 算一个固定结构的单点能量 | [能量计算](examples/01_energy.md) |
| 把分子结构优化到能量最低 | [结构优化(OPT)](examples/02_opt.md) |
| 固定某个键长或角度,或沿一个键扫描能量曲线 | [结构优化(OPT)](examples/02_opt.md) |
| 找一个反应的过渡态(能垒最高点) | [过渡态搜索](examples/03_transition_state.md) |
| 算紫外可见吸收谱,看电子从哪到哪 | [激发态计算](examples/04_excited_states.md) |
| 算红外光谱、验证结构是极小点、算自由能和零点能 | [频率与热力学计算](examples/05_freq_thermo.md) |
| 算核磁屏蔽、NICS、自旋耦合 | [核磁计算](examples/06_nmr.md) |

## 技术模块

| 我想…… | 看这一章 |
|---|---|
| 选基组,或让不同原子用不同基组 | [基组](modules/basis_sets.md) |
| 选泛函,加色散校正,设精度和收敛 | [泛函与精度](modules/functionals.md) |
| 用一个名字配好泛函、基组和色散(R2SCAN-3c 等) | [组合方法(-3c)](modules/composite_3c.md) |
| 算溶液里的能量、结构、光谱 | [在溶剂中计算](modules/solvation.md) |
| 算含 Pd、Pt、Fe、I 等重元素的分子 | [含重元素分子(赝势)](modules/ecp.md) |
| 确认过渡态连着哪两个分子,画反应路径 | [反应路径 IRC](modules/irc.md) |
| 算极化率 | [极化率](modules/polarizability.md) |
| 要 RESP 电荷、cube、Molden,或保存检查点续算 | [输出文件](modules/output_files.md) |
| SCF 不收敛、换初猜、查稳定性 | [SCF 与初猜](modules/scf_and_guess.md) |
| 输入文件怎么写,坐标有哪几种写法 | [输入文件格式](modules/input_files.md) |
| 查某个输入选项怎么写、默认值是多少 | [输入选项一览](modules/options.md) |

## 运行方式

```
./Direwolf 输入文件.inp [输出文件.out]
```

- 长度默认 Å,能量 Hartree,力 Hartree/bohr。
- 输入文件的最小写法:`&molecule` 里写泛函和基组,`&atoms` 里一行一个原子 `元素 x y z`。
- 多核运行:`&molecule` 里写 `n_threads = 8`。不写就是单核。
- 示例输入都在仓库的 `examples/` 下,从仓库根目录运行。

