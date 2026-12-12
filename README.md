# 孪生素数与强哥德巴赫猜想

[研究总纲](RESEARCH.md) · [同一批候选的判据](notes/sieve/joint_sieve.md) · [复算指南](checks/README.md)

给定素数 $p$，研究 $m=p+2$ 或 $m=N-p$ 何时也是素数。**两项猜想均未证明。** 项目主线是把李嘉旻、刘建亚的加权筛与更深的筛选用在同一批候选上，比较候选下界和其中半素数的上界。

## 主线读法

| 顺序 | 稿件 | 要核对的问题 |
|---|---|---|
| 1 | [联合筛选](notes/sieve/joint_sieve.md) | 两种限制是否落在同一窗口、同一批整数上？ |
| 2 | [固定筛权](notes/sieve/li_liu_cutoff.md) | 提高筛点要扣多少？为什么只移动筛点无法改善最终下界？ |
| 3 | [分带上界](notes/sieve/switch_band.md) → [联合配权](notes/sieve/joint_weights.md) | 改变分项估计后，哪一侧能受益？ |
| 4 | [孪生侧从头重算](notes/sieve/refit.md) | 从 $x^{1/9}$ 起筛还能留下多少候选？哪些解析输入尚待核定？ |

在各稿假设下，孪生侧筛点可取 $x^{1/9}$，哥德巴赫侧可取 $N^{0.075485}$，两侧都有“素数或受限半素数”的合计正下界。**仍缺单独的素数正下界。** 本阶段暂停于筛余项复核之前。不同窗口、权重和数值的含义见[研究总纲](RESEARCH.md)。

## 复算

在仓库根目录用 Python 3.10+ 标准库运行。第一条只核对上述主线，第二条运行全部有限核验。脚本不能验证外部预印本的证明或无穷尺度上的误差估计。

~~~powershell
python checks/run_all.py mainline
python checks/run_all.py
~~~

## 专题与历史稿

| 专题 | 稿件 |
|---|---|
| 深筛的其他条件 | [逐因子分裂](notes/sieve/deep_split.md) · [素数行](notes/sieve/prime_rows.md) |
| 连续指数模型 | [专题结论与适用条件](notes/sieve/model_summary.md) · [全部因子层](notes/sieve/full_model.md) · [减少精确筛项](notes/sieve/reduced_inputs.md) · [显式约数权重](notes/sieve/visible_weights.md) |
| 模型中的替换与分层 | [跨带替换](notes/sieve/band_exchange.md) · [三因子区域](notes/sieve/triple_regions.md) · [四因子](notes/sieve/factor_pairs.md) · [五因子](notes/sieve/five_factors.md) · [六因子](notes/sieve/six_factors.md) · [七因子](notes/sieve/seven_factors.md) |
| 配对 | [统一归约](notes/core/unified_pairs.md) → [精确反演](notes/core/reflection_transfer.md) → [正负抵消](notes/core/reflection_errors.md) → [单位权与半素数补位](notes/core/unit_support.md) |
| 相位 | [相位判据](notes/phases/hughes_window.md) → [协方差](notes/phases/phase_split.md) → [大约数分层](notes/phases/large_divisor_phase.md) → [大素因子审计](notes/phases/large_prime_audit.md) |
| 替代模型 | [联合模型](notes/models/joint_obstruction.md) → [补证](notes/models/joint_obstruction_review.md) → [多段检验](notes/models/joint_obstruction_stress.md) → [增长阶约数矩](notes/models/growing_moments.md) |
| 历史稿 | [早期长稿](notes/archive/twin_prime_research.md) · [原始审计](notes/archive/parity_route_audit.md) · [网站核对](notes/archive/goldbach_tech_comparison.md) · [阶段复核](notes/archive/route_reassessment.md) · [逐条判定](notes/archive/route_limits.md) |

历史稿中的研究建议按当时的条件保留。主线与暂停理由以[研究总纲](RESEARCH.md)为准。
