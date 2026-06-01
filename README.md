# GE 溢出的 Reduced-Form 估计：Leave-Out Mean 方法包

把**一般均衡（GE）溢出**写进 reduced-form 回归的标准做法——在回归里除了"自己的处理 `x_i`"，再放一个**剔除自身的组内留一均值 `x̄_{g(i)}`**：前者系数是直接效应 β，后者系数就是溢出效应 γ。

本仓库把两篇论文对上号并抽象成可复用流程：
- **Huber (2023, *RFS*)** — 讲透计量原理与三类机械偏误（`ref/hhac057.pdf`）
- **Lerche (2025, *AER*)** — 教科书式标准应用 + 复现包（`ref/AER2025-*`、`ref/lerche_prog/`）

## 三个文件，按需取用

| 文件 | 用途 | 读者 |
|---|---|---|
| [`GE_spillover_leave_out_mean.md`](GE_spillover_leave_out_mean.md) | **方法论笔记**：全部公式、Huber↔Lerche 逐符号对照、三类偏误、六步通用流程、场景地图 | 想搞懂原理、写论文方法部分 |
| [`leave_out_mean_template.do`](leave_out_mean_template.do) | **Stata 模板**：改第 0 节 globals 即可跑——构造留一均值、主回归、多重溢出、安慰剂、IV、量级 | 要动手做估计 |
| [`AGENT_PLAYBOOK.md`](AGENT_PLAYBOOK.md) | **Agent 操作手册**：决策树、速查表、填空清单、三大坑自检 | 后续 agent 快速上手 |

## 60 秒上手

1. 读 [`AGENT_PLAYBOOK.md`](AGENT_PLAYBOOK.md) 的决策树，确认你的论文适用。
2. 复制 [`leave_out_mean_template.do`](leave_out_mean_template.do)，改第 0 节 globals。
3. 跑第 2 节（主回归）+ **第 4 节（安慰剂检验，最重要）** + 第 7 节（量级）。
4. 需要原理/公式/审稿应对时查 [`GE_spillover_leave_out_mean.md`](GE_spillover_leave_out_mean.md)。

> 一句话记住：**剔除自身、固定前期、组层面聚类、必做安慰剂。**
