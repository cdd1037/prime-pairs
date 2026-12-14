# 孪生素数与强哥德巴赫猜想

**两项猜想均未证明。** 孪生素数无穷性只要求在任意大的范围之外仍能找到一对相差 2 的素数。仓库尚未得到保证这一点的独立下界，暂停用现有输入直接攻关。

[研究原则](RESEARCH.md#研究原则) · [研究总纲](RESEARCH.md) · [全部稿件](notes/README.md) · [按障碍查归档](notes/archive/README.md) · [复算指南](checks/README.md)

评估新方法时，先说明它能独立证明什么。若它适用于一组已知含有无穷多配对的差值，先检验它能否在这组差值中检出配对，再说明哪一步能单独锁定差 2。

## 差 2 研究到了哪里

[各路线的证明强度](RESEARCH.md#各路线实际要求多少对)差别很大。原试除上界若成立，会在一列窗口中给出 $X/(\log X)^2$ 量级的下界。零点公式能分辨单对，但用来估计它的连续模型在已知存在配对的对照中也会漏掉信号。

| 问题 | 已有结果 | 仍然缺什么 |
|---|---|---|
| 零点能否检出单个配对 | [零点和推导](notes/current/zero_pairs.md)把公式误差压到窗口中央一对的权重以下 | [原频段内的对照](notes/current/zero_sine_stop.md#31-原频段内的固定差对照)表明正弦核模型至少漏掉一个固定差的信号，差 2 的修正量仍未知 |
| 假设有最后一对，能否推出跨尺度矛盾 | [整除检查](notes/current/global_marks.md)能限制合数补点，漏检量有二次上界 | 清空差 2 的代价是否为正仍取决于真实配对数 |
| 能否从其他差值推出差 2 | [平移组构造](notes/current/fixed_gaps.md)把一个无穷次出现的素数差限定在 $30,60,\ldots,2100$ 中 | 未确定是哪一个差，也没有传到差 2 |
| 能否靠位置关系找到孪生对 | [位置重建](notes/current/window_rigidity.md)能在给定关系下恢复整数位置 | 删去所有孪生起点对应的元素，剩余位置仍能恢复 |
| 能否从合数对的抵消推出下界 | [双截点推导](notes/current/twin_band.md)控制了一组很大的正负贡献之差 | [改权对照](notes/current/twin_transfer_stop.md)通过向右的检验及部分反向检验，目标和仍可改变一个主项量级 |
| 保留两个截点的全部二次项是否足够 | [整数证书](notes/current/twin_gram.md#41-一个只用单端计数的整数证书)在一个有限窗口给出至少 76 对 | [九个相关的检验](notes/current/twin_gram.md#2-零配对值通过全部二次矩检验)表明，在稿件的渐近截点下，汇总矩的非负性仍允许零配对值 |

以上是仓库内的推导，待独立复核。孪生素数直接攻关暂时休眠。有限窗口的证书没有给出无界尺度上的下界。每个对照只约束它所保留的假设，不能据此判定筛法或其他数学方法整体失效。

## 乘法函数方法的独立研究

[射影直线与根计数](notes/phases/projective_roots.md)给出小模数闭路径的换根误差。[大模数路径的后续推导](notes/phases/prime_reentry.md)在进入高阶矩前删去少量边权，控制频繁重新换入旧素数的路径。多数步都换入全新素数时，整数路径的带符号和仍未知，整体的 $1/2$ 限制尚未突破。

## 从哪里读起

| 想查的内容 | 入口 |
|---|---|
| 无穷性与定量下界有什么区别 | [研究目标](RESEARCH.md#无穷性需要什么) · [两题的共同归约](notes/core/unified_pairs.md) |
| 哪些尝试已停止，什么条件下可以重开 | [失败原因与重开条件](RESEARCH.md#失败原因与重开条件) · [历史判定](notes/archive/route_limits.md) |
| 如何检查一个新想法 | [候选检验](RESEARCH.md#如何判断一条路线是否值得重开) · [对照模型](notes/README.md#反例与相位) |
| 强哥德巴赫 | [指定和的充分条件](RESEARCH.md#先看需要证明的估计) · [平均与反演的限制](notes/README.md#指定目标与反演) |
| 方向 A · 移位素因子闭合，已暂存 | [研究笔记](notes/closure/README.md) · [讨论稿与源码](notes/papers/shifted-closure/README.md) · [暂停原因](notes/papers/shifted-closure/status.md) |

## 复算

在仓库根目录用 Python 3.10 或以上版本运行，只需标准库。

~~~sh
python -B checks/validate_docs.py
python -B checks/run_all.py current
~~~

第一条检查文档和索引，第二条复算差 2 相关样本。将 `current` 换成 `closure` 可复算方向 A，省略组名可运行全部校验。有限计算不验证渐近证明或外部定理。
