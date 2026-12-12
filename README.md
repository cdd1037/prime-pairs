# 固定配对中的素数与奇偶性障碍

**阶段结项 · 2026 年 12 月 12 日**　[研究总纲](RESEARCH.md) · [逐条路线判定](notes/review/route_limits.md) · [复算说明](checks/README.md)

本项目研究固定差 2 的孪生素数，并以固定偶数的哥德巴赫表示作对照。**两项猜想仍未在本项目中得到证明。** 现阶段最有用的成果是明确了需要证明的单侧下界，并找出多组即使同时成立也无法保证指定配对的统计条件。

## 先读这三点

1. **保留一个主问题。** 在真实素数权的 Vaughan 分解中，显式主项为 $C_2X$。要沿无界尺度独立证明长项没有把它全部抵消。[基础推导 §1–3](notes/core/twin_prime_research.md#3-无条件核心归约及证明)
2. **把相位研究作为检验。** 已对中间素因子的奇偶符号和带对数权的大素因子统计得到抵消估计。去掉对数权、保留全部因子的奇偶性时，联合估计仍缺失。[最新推导 §1–4](notes/phases/large_divisor_phase.md)
3. **暂停逐层追加弱条件。** 在允许首端为合数的模型中，前面一批层可以同时抵消，而其余层仍保留完整偏差。以后若重启，先指出哪一步用到了模型无法提供的真实素性。[反例及适用范围 §5](notes/phases/large_divisor_phase.md#5-反例中一整段增长阶数也能同时抵消)

[研究总纲](RESEARCH.md)统一了符号、精度和路线优先级。各专题保留原推导和当时的建议。若建议有出入，以总纲的阶段判断为准。网站与预印本按各稿注明的版本记录。项目内部推导尚未经过独立同行评审或形式化验收。

## 专题索引

| 读者要查的问题 | 推导与记录 |
|---|---|
| 哪个不等式足以推出孪生素数无穷多？ | [基础报告](notes/core/twin_prime_research.md) · [29 节原始审计](notes/core/parity_route_audit.md) |
| 网站解决了哪些子问题？哪些旧方向值得重开？ | [Goldbach Research 对照](notes/review/goldbach_tech_comparison.md) · [阶段复核](notes/review/route_reassessment.md) · [逐条判定与修正](notes/review/route_limits.md) |
| 为什么半素数上界不能直接给出孪生下界？ | [切换带常数](notes/sieve/switch_band.md) · [深筛与模 11 分裂](notes/sieve/deep_split.md) · [素数行的同号边界](notes/sieve/prime_rows.md) |
| 没有指定配对时，还能保留哪些统计？ | [联合反例](notes/models/joint_obstruction.md) · [内部审查及补证](notes/models/joint_obstruction_review.md) · [多段检验](notes/models/joint_obstruction_stress.md) · [增长阶约数矩](notes/models/growing_moments.md) |
| 从乘法函数比较到完整奇偶符号还差什么？ | [Hughes 的参数与相位判据](notes/phases/hughes_window.md) · [中间段与协方差](notes/phases/phase_split.md) · [大约数和增长层数](notes/phases/large_divisor_phase.md) |

## 复算

在项目根目录运行下列命令。仅需 Python 标准库。

~~~powershell
python checks/run_all.py
~~~

[9 个程序](checks/README.md)核验有限恒等式、有理数界、反例和小尺度样本。程序通过不代表渐近估计成立。
