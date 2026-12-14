# 孪生素数与强哥德巴赫猜想

**两项猜想均未证明。** 本仓库研究能否在指定的差或和上，同时控制两个位置的素性。已整理出一套共同归约，逐目标的独立下界仍然缺失。

| 问题 | 必须覆盖的目标 | 现有平均估计的局限 |
|---|---|---|
| 孪生素数 | 在无界尺度上出现差恰为 2 的素数对 | 其他差值上的配对可以掩盖差 2 的缺失 |
| 强哥德巴赫 | 每个大于 2 的偶数都能写成两个素数之和 | 几乎所有偶数的结果仍允许有例外 |

## 现在研究什么

当前重点是差 2。[近邻标记](notes/current/nearby_offsets.md)对有界权的影响有独立上界。[远距离等和式与一条乘积等式](notes/current/window_rigidity.md)则足以唯一恢复窗口内的整数位置，但删去所有孪生起点后仍能恢复剩余位置。下一步要找出依赖起点为全体素数的定量约束，并检查它在删点后究竟损失多少。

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
