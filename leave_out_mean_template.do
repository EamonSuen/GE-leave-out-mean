*===============================================================================
* leave_out_mean_template.do
*-------------------------------------------------------------------------------
* 用 leave-out mean 在 reduced form 里直接估计一般均衡（GE）溢出的通用模板。
*
* 原理见 GE_spillover_leave_out_mean.md（Huber 2023 RFS）；范本见 Lerche 2025 AER
* 复现包 ref/lerche_prog/prog/AFID/{4c,4i,4j,4l}*.do。
*
* 用法：只改第 0 节的 globals，其余各节按需取用。每一节都是独立可跑的积木。
*   - 直接处理 x_i 的系数 = 直接效应 beta
*   - 留一均值 \bar{x}_{g(i)} 的系数 = 溢出效应 gamma（区域）/ lambda（行业）...
*
* 设计原则：脚本应快（无 wboot/无重抽样默认重复）；FE 与聚类用 reghdfe/xtreg。
*===============================================================================

clear all
set more off
* ssc install reghdfe, replace      // 如未安装
* ssc install ftools,  replace
* ssc install estout,  replace

*===============================================================================
* 0. 配置：把下面的占位符换成你的数据
*===============================================================================
use "your_panel.dta", clear         // 一行 = 一个 unit × 一个 period

* --- 标识与时间 ---
global unit     "firm_id"           // 个体（直接处理单元）id
global time     "year"              // 时间变量
global base     1998                // 改革/冲击前的基准期（暴露度固定于此）
global post     "post"              // 处理后虚拟变量（DiD 用；下面会生成）

* --- 处理与结果 ---
global D        "elig"              // 个体层面直接处理 x_i（0/1 资格 或 连续强度）
global y        "ln_emp"            // 结果变量 y_i

* --- 溢出组（可多个；时间不变的组成员身份，取基准期取值）---
global g_r      "county"            // 区域组 r(i)：县/通勤区/...
global g_s      "ind4"             // 行业组 s(i)：4 位行业/产品市场（可留空）

* --- 活动权重（式 6）；不加权填 1 ---
global w        "emp_base"          // 例：基准期就业人数。设 `gen byte one=1` 后用 one 即可

* --- 标准误聚类层（溢出在组内相关 → 在组层面聚类）---
global cluster  "$g_r"

* --- 控制与固定效应（按你的设计填）---
*   Lerche 基准：i.year i.ind##i.year i.state##i.year + 前期趋势
global FE       "i.$time i.$g_s##i.$time"     // reghdfe 的 absorb()
global controls ""                            // 额外连续控制（可与 i.year 交互）

* 生成 post 虚拟变量
capture drop $post
gen byte $post = ($time > $base)

* （重要）确保组成员身份时间不变：用基准期取值回填到该个体所有期。
*   组 id 须为数值型。若你的 g_r/g_s 本就时间不变，可直接 `gen county_fix = $g_r`。
capture drop ${g_r}_fix
bysort $unit: egen double ${g_r}_fix = total(cond($time==$base, $g_r, .)), missing
if "$g_s" != "" {
    capture drop ${g_s}_fix
    bysort $unit: egen double ${g_s}_fix = total(cond($time==$base, $g_s, .)), missing
}
* 之后统一用 ${g_r}_fix / ${g_s}_fix 作为组 id（下面的构造已引用）

xtset $unit $time


*===============================================================================
* 1. 构造 leave-out mean（剔除自身、固定在基准期）
*-------------------------------------------------------------------------------
* 提供两版：
*   (A) 活动加权份额版（Huber 式 6；Lerche 用的就是这版）—— 推荐
*   (B) 简单计数均值版（Huber 式 5）—— 当不需要加权时
* 两版都：只用基准期数据计算、并把"本个体的全部贡献"从组总量里剔除。
*===============================================================================

* 基准期指示与基准期取值（非基准期行取 0，便于 egen total 求组基准总量）
capture drop _base
gen byte _base = ($time == $base)

*------------------------- (A) 活动加权份额版 --------------------------------
* lom = ( 组内"被处理活动量" − 本个体被处理活动量 ) / ( 组内"总活动量" − 本个体总活动量 )
* 对二元资格 D：被处理活动量 = w * 1[D==1]；对连续强度 D：= w * D
capture drop _w_b _wt_b
gen double _w_b  = $w * _base                 // 基准期活动量
gen double _wt_b = $w * $D * _base            // 基准期"被处理"活动量（D 为 0/1 或连续）

* 本个体自身的基准期贡献（广播到该个体所有期）
capture drop _own_w _own_wt
bysort $unit ($time): egen double _own_w  = total(_w_b)
bysort $unit ($time): egen double _own_wt = total(_wt_b)

* --- 区域留一均值 gamma ---
capture drop _Wtot_r _Wtrt_r lom_r
bysort ${g_r}_fix: egen double _Wtot_r = total(_w_b)
bysort ${g_r}_fix: egen double _Wtrt_r = total(_wt_b)
gen double lom_r = (_Wtrt_r - _own_wt) / (_Wtot_r - _own_w)
label var lom_r "区域留一均值 \bar{x}_{r(i)}（剔除自身、基准期、活动加权）"

* --- 行业留一均值 lambda（若设了 g_s）---
capture drop _Wtot_s _Wtrt_s lom_s
if "$g_s" != "" {
    bysort ${g_s}_fix: egen double _Wtot_s = total(_w_b)
    bysort ${g_s}_fix: egen double _Wtrt_s = total(_wt_b)
    gen double lom_s = (_Wtrt_s - _own_wt) / (_Wtot_s - _own_w)
    label var lom_s "行业留一均值 \bar{x}_{s(i)}（剔除自身、基准期、活动加权）"
}

*------------------------- (B) 简单计数均值版（可选）-------------------------
* lom = ( 组内处理之和 − 本个体处理 ) / ( 组内个体数 − 1 )
capture drop _t_b _own_t _Sr _Nr lom_r_cnt
gen double _t_b = $D * _base
bysort $unit ($time): egen double _own_t = total(_t_b)
bysort ${g_r}_fix: egen double _Sr = total(_t_b)
bysort ${g_r}_fix: egen double _Nr = total(_base)
gen double lom_r_cnt = (_Sr - _own_t) / (_Nr - 1)
label var lom_r_cnt "区域留一均值（简单计数版，式 5）"

* 清理中间变量
drop _w_b _wt_b _own_w _own_wt _Wtot_r _Wtrt_r _t_b _own_t _Sr _Nr
capture drop _Wtot_s _Wtrt_s


*===============================================================================
* 2. 主回归：同一式子里估直接效应 beta 与溢出 gamma（清单步骤 1）
*-------------------------------------------------------------------------------
* beta = x_i 系数；gamma = 区域留一均值系数；lambda = 行业留一均值系数。
* 在组层面聚类标准误。
*===============================================================================

* 行业溢出项（若未设 g_s 则自动留空），定义一次、各回归复用
local sterm     = cond("$g_s"!="", "lom_s", "")
local sterm_did = cond("$g_s"!="", "i.$post##c.lom_s", "")

*----------- 2A. 横截面形态（Huber 基准式 4）------------------------------
* y_i = beta*x_i + gamma*lom_r + lambda*lom_s + FE + e
reghdfe $y $D lom_r `sterm' $controls, ///
    absorb($FE) vce(cluster $cluster)
estimates store m_main_cs

*----------- 2B. 双重差分形态（Lerche 式：与 post 交互）-------------------
* y_it = beta*(post#D) + gamma*(post#lom_r) + lambda*(post#lom_s) + FE + e
*   直接效应 beta   = _b[1.$post#1.$D]    （D 为二元时）或 _b[1.$post#c.$D]（连续时）
*   区域溢出 gamma  = _b[1.$post#c.lom_r]
reghdfe $y i.$post##c.$D i.$post##c.lom_r `sterm_did' ///
    $controls, absorb(i.$unit $FE) vce(cluster $cluster)
estimates store m_main_did

* 若 D 是 0/1 资格，用 i.$post##i.$D 更直观（系数在 1.$post#1.$D）：
* reghdfe $y i.$post##i.$D i.$post##c.lom_r ..., absorb(i.$unit $FE) vce(cluster $cluster)


*===============================================================================
* 3. 稳健性 A：多重溢出（清单步骤 3a）—— 解偏误一
*-------------------------------------------------------------------------------
* 把所有可能的组溢出同时放进回归。即使两个留一均值零相关，遗漏一个也会
* 机械地污染另一个（Huber §4）。看 gamma 在加入 lambda、IO 渠道后是否稳健。
*===============================================================================

* 3.1 区域 + 行业同时进入（Lerche 4l_…_prodmkt.do）。`sterm_did' 在未设 g_s 时自动留空。
reghdfe $y i.$post##c.$D i.$post##c.lom_r `sterm_did' $controls, ///
    absorb(i.$unit $FE) vce(cluster $cluster)
estimates store m_multi

* 3.2 （进阶）投入产出 / 劳动力共享渠道
*   构造方法同第 1 节，但权重换成"国家级 IO 系数 / 职业相似度"：
*   对下游渠道：lom_down = sum_{j≠i in group} (downstream_share_{ind(i),ind(j)} * w_j * D_j) / 归一化
*   Lerche 的 sh_downw / sh_upw / sh_jtjw 即此类。占位示例：
* reghdfe $y i.$post##c.$D i.$post##c.(lom_down lom_up lom_labor) $controls, ///
*     absorb(i.$unit $FE) vce(cluster $cluster)
* test 1.$post#c.lom_down = 1.$post#c.lom_up      // 检验渠道差异


*===============================================================================
* 4. 稳健性 B：异质性 / 安慰剂检验（清单步骤 2）—— 查全部三类偏误【最重要】
*-------------------------------------------------------------------------------
* 用理论挑一组"本不该有溢出"的个体（safe==1），检验其 gamma 是否≈0。
* 机械偏误对所有子群同等出现；真实溢出只在理论预测的子群出现。
*   例：本地需求溢出 → 可贸易品企业 safe==1；产品市场溢出 → 高市场势力 safe==1；
*       区域溢出 → 用未被政策覆盖的对照地区（Lerche 用西德制造业做安慰剂）。
*===============================================================================
global safe "tradable"   // 1 = 理论预测零溢出的子群

* 4.1 分样本：预测受影响组应显著、安慰剂组应≈0
reghdfe $y i.$post##c.$D i.$post##c.lom_r $controls if $safe==0, ///
    absorb(i.$unit $FE) vce(cluster $cluster)
estimates store m_affected
reghdfe $y i.$post##c.$D i.$post##c.lom_r $controls if $safe==1, ///
    absorb(i.$unit $FE) vce(cluster $cluster)
estimates store m_placebo

* 4.2 交互式：直接检验两组溢出之差
reghdfe $y i.$post##c.$D i.$post##c.lom_r##i.$safe $controls, ///
    absorb(i.$unit $FE) vce(cluster $cluster)
* H0: 安慰剂组的溢出 = 0
lincom 1.$post#c.lom_r + 1.$post#1.$safe#c.lom_r

* 4.3 组内分解：同组同产业 vs 异产业（Lerche 4j：集聚 vs 本地需求）
*   先按第 1 节方法分别构造 lom_r_same（同 g_s）与 lom_r_other（异 g_s），再：
* reghdfe $y i.$post##c.$D i.$post##c.(lom_r_same lom_r_other) $controls, ///
*     absorb(i.$unit $FE) vce(cluster $cluster)
* test 1.$post#c.lom_r_same = 1.$post#c.lom_r_other


*===============================================================================
* 5. 稳健性 C：灵活函数形式（清单步骤 3c）—— 解偏误三（非线性直接效应）
*-------------------------------------------------------------------------------
* 若直接效应可能非线性（如只有撞约束的企业才反应），线性 x_i 会把直接效应
* 漏装进溢出系数。用处理分箱替代线性项。
*===============================================================================
* 仅当 D 为连续强度时适用；二元资格可跳过
capture drop Dbin
xtile Dbin = $D if _base, n(5)
bysort $unit (Dbin): replace Dbin = Dbin[1]      // 锁定基准期分箱
reghdfe $y i.$post##i.Dbin i.$post##c.lom_r $controls, ///
    absorb(i.$unit $FE) vce(cluster $cluster)
estimates store m_flex


*===============================================================================
* 6. 稳健性 D：工具变量（清单步骤 3d）—— 兜底解全部三类偏误
*-------------------------------------------------------------------------------
* 找一个与个体处理 x_i 相关、但与同组他人处理无关的工具 z_i（式 7 的 z_i），
* 或对留一均值用组层面 shift-share / 历史结构工具。
*===============================================================================
* ssc install ivreghdfe
global Z "z_instrument"    // 个体层面工具，或组层面 shift-share
* ivreghdfe $y $D (lom_r = $Z) $controls, absorb($FE) cluster($cluster)


*===============================================================================
* 7. 量级、占比与政策乘数（清单 + 方法笔记 §2）
*-------------------------------------------------------------------------------
* 区域总效应 = beta + gamma；溢出占比 = gamma/(beta+gamma)；乘数 = (beta+gamma)/M。
* 注意：beta 与 gamma 必须同量纲才能相加。当 x_i 与留一均值都是"处理份额"时直接相加；
* 当 x_i 是 0/1 资格、留一均值是份额时，需先换到可比单位（在平均处理份额处评估，
* 或用下方分箱法把百分比效应换成绝对量，见 Huber 式 9-10）。
*===============================================================================
estimates restore m_main_did

* 7.1 总效应与占比（D 与 lom_r 同量纲的情形）
*   连续 D：beta=_b[1.$post#c.$D]；二元 D：用 _b[1.$post#1.$D]
lincom 1.$post#c.$D + 1.$post#c.lom_r              // beta + gamma = 区域总效应
nlcom (share_spillover: _b[1.$post#c.lom_r] / (_b[1.$post#c.$D] + _b[1.$post#c.lom_r]))

* 7.2 百分比 → 绝对量（岗位/美元）：按规模分箱加权（式 9-10）
*   思路：分 K 个规模箱，记录各箱平均直接处理 dXbar^k、平均留一均值 dLOM^k、
*   箱内前期均值 ybar^k、箱占比 w^k；
*   Total = sum_k (beta*dXbar^k + gamma*dLOM^k) * ybar^k * w^k
*   Direct= sum_k (beta*dXbar^k)               * ybar^k * w^k
*   实现时对每个规模箱 summarize 上述均值后按上式手算/collapse。

* 导出主结果表（keep 里的 lom_s 若不存在会被自动忽略）
cap mkdir output
esttab m_main_did m_multi m_affected m_placebo using "output/spillover_results.csv", ///
    replace b(3) se(3) keep(1.$post#c.$D 1.$post#c.lom_r 1.$post#c.lom_s) ///
    star(* 0.1 ** 0.05 *** 0.01) label nogaps

*===============================================================================
* 注意事项（读完再跑）
*-------------------------------------------------------------------------------
* [1] 外生性是两层的：x_i 外生 + 同组他人处理（→留一均值）外生。靠 FE 结构、
*     前期固定、前期趋势控制、安慰剂、IV 来捍卫。标准平衡/平行趋势检验查不出 §3 偏误。
* [2] 留一均值务必"剔除自身"且"固定在基准期"。否则机械相关 / 内生反馈。
* [3] 在组层面聚类（$cluster = 区域组）。组数太少时用 wild bootstrap（boottest）。
* [4] 多层单元（企业=多机构）：先把本个体全部子单元从组总量剔除，再活动加权聚合。
* [5] 第 4 节（异质性/安慰剂）是判定"真溢出 vs 机械偏误"的核心，务必做。
*===============================================================================
