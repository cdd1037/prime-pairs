# 孪生素数与强哥德巴赫猜想

**两项猜想均未证明。** 本仓库研究能否在指定的差或和上，同时控制两个位置的素性。已整理出一套共同归约，逐目标的独立下界仍然缺失。

| 问题 | 必须覆盖的目标 | 现有平均估计的局限 |
|---|---|---|
| 孪生素数 | 在无界尺度上出现差恰为 2 的素数对 | 其他差值上的配对可以掩盖差 2 的缺失 |
| 强哥德巴赫 | 每个大于 2 的偶数都能写成两个素数之和 | 几乎所有偶数的结果仍允许有例外 |

## 方向 A · 独立论文初稿

[奇素数移位的真素因子闭合与幂次上界](notes/papers/shifted-closure/README.md) · [六页 PDF](notes/papers/shifted-closure/shifted-closure.pdf) · [LaTeX 源码](notes/papers/shifted-closure/shifted-closure.tex)

讨论稿 0.1 从闭合集本身出发，比较只看 $p+2$ 与同时看 $p\pm2$ 的差别。主定理、固定目标推论和模 35 的有限计算可独立阅读，证明待外部复核。

[后续研究 · 一般有限移位](notes/current/general_shifts.md)把规则推广到任意固定有限组非零整数移位。若目标素数不整除所有移位的最大公因数，漏点集有幂次节省与共同终点集有幂次节省等价。新推导用辅助素数替代模 35 的特殊估计，尚待独立复核。

## 现在研究什么

当前重点是差 2。[多个差值的比较](notes/current/fixed_gaps.md)证明了 $30,60,\ldots,2100$ 中至少有一个固定差出现无穷多次，仍未确定具体是哪一个。[清空差 2 的对照](notes/current/gap_relocation.md)用合数补点后保持区块内的同余计数，并定位相邻间距的变化。[完整性检验](notes/current/gap_cover.md)能发现这些补点，但最小误差仍由原有孪生对数决定。

[闭合集合的幂次上界](notes/current/closure_power.md)比较两种下降规则。对固定奇素数 $q$，双侧取真素因子时，到不了 $q$ 的根数可压到 $O_q(x^{1-c_q})$，其中 $c_q>0$。单侧有这种上界当且仅当孪生起点也有某个这样的上界。推导待外部复核，未得到孪生对的独立下界。

[终点截断与逆向检验](notes/current/terminal_cutoff.md)给出了终点范围随窗口增长时的估计。单侧漏掉 3 且 $p+2$ 为合数的根，若沿无界序列达到 $x/(\log x)^3$ 量级，就已要求某个固定的 $t,t+2,mt-2$ 三素数模式达到同阶下界。停止沿这一估计反推孪生对。

暂停单靠调整筛点和筛权、压低同类尾部常数、增加乘积等式长度来求配对下界。保留这些方法在估计误收和构造反例时的用途。各项判断仅适用于相应的输入和推法。

## 阅读入口

| 想了解什么 | 从这里开始 |
|---|---|
| 两题各差哪条估计，下一步如何取舍 | [研究总纲](RESEARCH.md) · [统一归约](notes/core/unified_pairs.md) |
| 怎样检验一个新想法 | [当前研究与对照样本](notes/current/position_tests.md) · [反例与相位](notes/README.md#反例与相位) |
| 哪些路线暂停了，什么证据值得重开 | [按障碍查归档](notes/archive/README.md) · [乘法结构](notes/archive/multiplication.md) · [数值门槛](notes/archive/thresholds.md) |
| 找原稿、程序或数据 | [全部稿件](notes/README.md) · [校验与样本](checks/README.md) |

## 复算

在仓库根目录使用 Python 3.10 或以上版本，只需标准库。

~~~sh
python -B checks/validate_docs.py
python -B checks/run_all.py current
python -B checks/run_all.py --list
python -B checks/run_all.py
~~~

依次检查文档与索引、复算当前用到的对照、列出分组、运行全部有限校验。加 `-v` 可看计算过程。脚本不能验证渐近估计、外部论文或两项猜想。
