# 已知问题与技术债

本文件记录**已验证不通过**或**尚未完成**的项目，避免"看起来实现了但其实不可信"。

---

## 1. ✅ 已解决：LTE 速率匹配（v0.3.2）

三项现在都与 LTE Toolbox **逐比特一致**：

| 模块 | 验证 |
|---|---|
| `lte_seg_info` / `lte_segment` / `lte_desegment` | B=40/1000/6144/6145/10000/40000/75376 全对 |
| `lte_rate_match_turbo` | K=132/3072/6144 × rv=0/1/2/3，**0/38076** |
| `lte_rate_match_conv` | 8 组用例（K=6…309，E=12…800），**0/420** |
| `turbo_encode`（既有模块） | K=40/6144 对 `lteTurboEncode` 全对 |

**定位过程中确定的四条非直觉规则**（全部由二进制签名探针反推，非文档推断）：

1. **`<NULL>` 哑元补在缓冲区前端**（`y_k = NULL, k < N_D`），不是末尾。
2. **Turbo**：子块 0/1 同索引，子块 2 索引 **+1**（0/0/+1，不是 0/+1/+2）。
3. **Turbo**：`k0` 必须在**未压缩**缓冲区（`K_w = 3·K_Π`）上计算，读时跳过 NULL 自然压缩。
4. **卷积**：列置换是 `P[j] XOR 1`（翻转最低位），**不是** ±1 加减；且比特收集为**顺序**（v0→v1→v2），Turbo 则是奇偶流**交织**。

**方法论沉淀**（后续同类问题可直接复用）：
- 单位脉冲探针只能给出"1 的位置"，在随机数据上歧义大；改用**二进制签名探针**（第 r 次运行令 `in[i] = i 的第 r 位`）可唯一识别每个源比特。
- 签名位宽必须覆盖输入长度：3072 个位置需 **12 位**，用 11 位会按 `mod 2048` 混叠。
- 探针本身要自检：修好后应满足「探针推得的映射 × 参考数据 = 0 失配」。

工具：`tools/probe_lte_rm_binary.m`、`tools/probe_lte_rm_conv.m`、`tools/probe_lte_rm_conv_big.m`

---

## 2. ✅ 已解决：LTE 上行 DM-RS 循环移位跳变 n_PRS（v0.4.8）

**原来的状态**：用 `n_cs = n1_DMRS + n2_DMRS`，缺少 `n_PRS` 跳变。

**解开过程**：
1. 用 `ltePUSCHDRS` 的 `info.NCS` 对 90 个小区 ID 提取 n_PRS（CyclicShift/DynCyclicShift=0 时 NCS 就是 n_PRS）。
2. 发现 `c_init = floor(N_ID/30)·2^5 + (N_ID mod 30)`（36.211 5.5.1.5 的公式）**完全正确**——slot 0 的 n_PRS 对全部 90 个 ID 都吻合，只有 slot 1 不对。
3. 搜 slot 1 的比特窗口，偏移是 **56** 而不是 8。再用 subframe=1（绝对时隙 2、3）验证，得到 **112、168**。

**规律**：伪随机序列每时隙前进 **56 比特**（= 8 × 7，即 8 比特 × 每时隙 7 个符号），而不是字面读 36.211 5.5.1.5 得到的 `8·n_s`。已用 **120 个 (小区 ID, 时隙) 组合**验证，全部命中。

**另一处修正**：`n1_DMRS` 必须查 TS 36.211 Table 5.5.2.1.1-1（`0,2,3,4,6,8,9,10`），不能直接用 CyclicShift 字段值。

**验证结果**：`lte_pusch_dmrs` 对 6 组参考配置中 **5 组完全一致**（0 失配），覆盖：
- 纯循环移位跳变（nid=42, cs=0/1/3）
- 序列跳变（nid=500, cs=5, N_RB=15）
- 大带宽（nid=7, cs=2, N_RB=25）

**剩余**：~~group hopping~~ **已解决（v0.4.10）**。

**根因**：group hopping 的伪随机序列初始化是 **`c_init = floor(N_ID/30)`**，不是序列跳变/循环移位跳变用的 `floor(N_ID/30)·2^5 + f_ss`。三个跳变各有不同的 c_init 与比特索引：

| 跳变 | c_init | 比特索引 |
|---|---|---|
| group hopping `f_gh` | `floor(N_ID/30)` | `8·n_s` |
| sequence hopping `v` | `floor(N_ID/30)·2^5 + f_ss` | `n_s` |
| cyclic shift `n_PRS` | `floor(N_ID/30)·2^5 + f_ss` | `8·N_symb·n_s`（= 56·n_s） |

（之前"56 比特步进"的发现其实对应 `n_PRS` 的 `8·N_symb·n_s`，我误把它套到了 group hopping 上；group hopping 的步进是 `8·n_s`。）

**验证**：`lte_pusch_dmrs` 对全部 6 组参考配置 **0 失配**（含 Hopping=Group 与 Sequence）。74 tests 全绿。

---

## 3. ✅ 已解决：LTE PBCH 资源映射（v0.4.6）

**当初的疑点**：`lteBCH` 输出 1920 比特、`ltePBCH` 输出 960 符号，而 `ltePBCHIndices` 只给 240 个 RE（4:1）。

**解开方式**：检查编码比特的周期性，发现 **1920 比特是 120 比特卷积码的 16 次完整重复**（周期 120 位置 100% 相同）。因此物理层实际只需 240 RE × 2 = **480 比特**（120 的 4 次重复），不存在矛盾——1920 只是速率匹配给的冗余长度。

**映射规律**（`lte_pbch_indices`，**与 `ltePBCHIndices` 0 失配**，4 组配置）：
- 4 个符号：常规 CP 为 l = 7,8,9,10（子帧 0 的时隙 1）
- 中心 72 个子载波（6 RB）
- **排除 4 端口的全部 CRS 位置**（UE 此时还不知道端口数）：在含 CRS 的符号（l=7,8）里，`k ≡ N_ID mod 3` 的子载波被剔除 → 72−24 = 48；l=9,10 无 CRS → 72
- 合计 48+48+72+72 = **240** ✓
- `ltePBCHIndices` 返回的是 `NRE × CellRefP` 矩阵（每端口一列），端口数为 1/2/4 时分别是 240/480/960 行

---

## 4. ✅ 已解决：LTE PHICH 全组（v0.5.4）

**原来的判断是错的**，而且错得很有意思。

**真相**：PHICH 的 12 个符号**只依赖 (n_seq, hi, N_ID, n_s)，与组索引无关**。组索引只决定这 12 个符号映射到哪 3 个 REG，不改变符号本身。

```
50 RB（NGroups=2）实测：
g=0 s=0 hi=1 → 索引 0..11  = [0,1,0,1,1,1,0,0,0,1,0,0]
g=1 s=0 hi=1 → 索引 12..23 = [0,1,0,1,1,1,0,0,0,1,0,0]   ← 完全相同
```

**我之前为什么误判**：在 25 RB 下测"组 1"，但 `ltePHICHInfo` 显示 **25 RB 只有 NGroups=1**——组 1 根本不存在，MATLAB 返回的是越界后的默认值（恒定 `(-1-j)/√2`）。我把"不存在的组"的输出当成了"公式错误"。

**验证**：50 RB 下 g ∈ {0,1} × s ∈ {0,1} × hi=1 共 4 组，符号块与 `ltePHICH` **完全一致**。

**教训**：测边界之前先确认边界有效。`ltePHICHInfo` 的 `NGroups`/`NSequences` 就是干这个的。

---

## 5. ✅ 已解决：PDCCH 的 REG 集合与子块交织器（v0.7.3）

**状态**：✅ 已实现并对齐参考数据
**实现**：`phy::lte::lte_pdcch_reg_indices`（36.211 §6.8.5 + §6.7.4 + §6.9.5 + 36.212 Table 5.1.4-2）

**解开的三个关键口径**（此前"均匀间隔公式"全部猜错）：
1. **PCFICH（§6.7.4）**：4 个 REG 锚点是 **6 的倍数**，`k̄_j = (6·(N_ID mod 2·N_RB) + ⌊j·N_RB/2⌋·6) mod (12·N_RB)`。不是 v_shift 偏移、也不是均匀间隔。
2. **PHICH（§6.9.5）**：在"**排除 PCFICH 后**的 symbol-0 REG 列表"里计数（`n0 = 2·N_RB − 4`），`n̄_i = (N_ID + m + ⌊i·n0/3⌋) mod n0`。此前的均匀间隔 `⌊j·n_reg/3⌋` 用的是"含 PCFICH"的全量 REG 编号，口径就错了。
3. **Ng 组数**：`N_group = ceil(Ng·N_RB/8)`，Ng=1/6 时 25RB 只有 **1 个组**（`ceil(25/48)=1`，3 个 REG），不是 `ceil(N_RB/8)=4`。

**验证**：`lte_pdcch_reg_mapping_matches_matlab` 对参考子载波位置（PCFICH 25/103/175/253、PHICH 73/169/277）**0 失配**；free REG 数 43（= 172 RE）与 `lte_pdcch_reg_ref.txt` 一致。

---

## 6. M0-M4 遗留问题总表

### 6.1 影响正确性/一致性的（应优先处理）

| # | 问题 | 所属 | 说明 |
|---|---|---|---|
| 1 | ~~PDCCH REG 集合与交织器~~ ✅ 已解决（v0.7.3） | M3(NR)+M4(LTE) | LTE 侧集合算术、PCFICH/PHICH 归属、32 列交织器均已实现并对齐参考；NR 侧交织映射也已补上（见 #5） |
| 2 | ~~QAM 位映射顺序未锁定~~ ✅ 已解决 | M0 | 默认改为 `kInterleaved`（符合 38.211 §5.1：偶数位→I、奇数位→Q），加标准向量测试 `qam_matches_38_211_table` 锁定 |
| 3 | ~~TDL-A 抽头数值未核验~~ ✅ 已解决 | M1 | 对照 38.901 Table 7.7.2-1 修正功率向量（原功率全错，正确为 {-13.4, 0, -2.2, -4, ...}），加测试 `tdl_a_profile_matches_38_901_table` |
| 4 | ~~PDSCH/PUSCH 均衡不一致~~ ✅ 已解决 | M3/M4 | `link_pdsch.cpp` / `link_pdsch_coded.cpp` 的有偏 MMSE 已改为无偏 ZF（`conj(h)*rx/h2` + `noise_var/h2`），与 SSB/LTE 路径一致 |

### 6.2 未实现的功能（非阻塞）

| # | 问题 | 所属 | 说明 |
|---|---|---|---|
| 5 | ~~NR PDCCH REG 交织映射~~ ✅ 已解决 | M3 | `pdcch_re_indices` 增加 `interleaved`/`L`/`R`/`n_shift` 参数，按 38.211 §7.3.2.2 实现 REG bundle 交织，加测试 `pdcch_interleaved_mapping_matches_38_211` |
| 6 | ~~NR PUCCH format 0/1~~ ✅ 已解决（format 3/4 已补全） | M3 | format 0/1 低 PAPR 基序列 + 循环移位 + OCC 已实现；format 3/4（DFT-s-OFDM）已补：`pucch3_sequence`/`pucch4_sequence` + `pucch34_scramble`(c_init=n_RNTI*2^15+n_ID) + `pucch4_occ`（Table 6.3.2.6.3-1/2），加测试 |
| 7 | ~~UCI 分段（A ≥ 360）~~ ✅ 已解决 | M3 | `uci_encode`/`uci_decode` 支持 A≥1013 或 (A≥360 且 E≥1088) 时的 2 段分段（每段 CRC11），加测试 `uci_segmentation_roundtrip` |
| 8 | ~~PRACH 限制集~~ ✅ 已解决 | M3 | 实现 38.211 §6.3.3.1 限制集 type A/B（d_u、d_start、n_group_RA、n_shift_RA、n_shift_bar_RA），`prach_cyclic_shifts` 返回 C_v 列表，`prach_format` 加 `restricted` 参数，加测试 |
| 9 | ~~LTE PRACH 逻辑根序列索引表~~ ✅ 已解决 | M4 | 嵌入 36.211 Table 5.7.2-4（838 项）为 `lte_prach_physical_root`，N_CS 表（Table 5.7.2-2，含 3 列）为 `lte_prach_ncs`，加测试 |
| 10 | ~~NR PDCCH / PBCH 的 DM-RS 精确 c_init~~ ✅ 已解决 | M3 | `pdcch_dmrs_symbol`/`pdcch_dmrs` 用 38.211 7.4.1.3.1 精确 c_init（2^17*(N_symb*n_sf+l+1)*(2N_ID+1)+2N_ID）；PBCH DM-RS c_init 本已正确（7.4.1.4.1），加测试锁定 |
| 11 | ~~LTE PBCH 端到端链路~~ ✅ 已解决 | M4 | 新增 `link_pbch.cpp`：BCH 编码→加扰(c_init=N_ID)→QPSK→映射→CRS 信道估计→均衡→BCH 译码→BLER；加 `lte_pbch_scramble`；接入 `phy_sim --sim pbch` |
| 12 | ~~PCFICH / PHICH 未接入链路仿真~~ ✅ 已解决 | M4 | PHICH 链路仿真已加（`link_phich`，多信道 + Ng/duration 参数化），见 commit c00417a |

### 6.3 影响性能的（不影响正确性）

| # | 问题 | 说明 |
|---|---|---|
| 13 | ~~Polar 只有 SC，无 SCL~~ ✅ 已解决 | `polar_decode_scl` 已实现（list 译码 + PM 剪枝），约 0.5~1 dB 增益潜力；默认链路仍用 SC，CA-SCL 可选 |
| 14 | ~~仿真单线程~~ ✅ 已解决 | 10 条链路的帧循环全部用 `std::thread` 并行（`include/phy/sim/parallel.h`，每时隙独立派生种子 `seed + slot*golden_ratio`，结果与线程数无关）；`--threads N` / JSON `threads`，0 = 全核。4 线程约 3x 加速，移除多余的 `-fopenmp` 以免引入 libgomp DLL |
| 15 | ~~无 AVX2/AVX512 向量化~~ ✅ 已解决 | `qam_llr` 改为编译期星座模板 + 按 bit 预分组 levels，内层为无分支 FMA+min，GCC `-march=native` 生成 256-bit AVX2（`vminps`/`vmulps`）；micro-benchmark 提速 4.7~11.8x（256QAM 70→14ms/1M 符号），加 `qam_llr_matches_reference_maxlog` 锁定与参考实现一致 |

### 6.4 工程层面

| # | 问题 | 说明 |
|---|---|---|
| 16 | ~~`build.ps1` 无头文件依赖跟踪~~ ✅ 已解决 | `g++ -MMD -MF` 生成 `.d`，任一被包含头文件比 `.o` 新即重编（验证：touch `common/types.h` 精准重编 34/36），无需再手动 `-Clean` |
| 17 | ~~大表重生成依赖本地 MATLAB~~ ✅ 已解决 | 源数据全部固化到 `tools/data/*.csv`（新增 `polar_reliability.csv`、`ssb_base_sequences.csv`）；3 个 Python 生成器改为仓库相对路径 + 离线输入 + `--check` 校验模式，重生成只需 Python 3；构建/测试完全不需要 MATLAB，`tools/*.m` 仅为历史参考脚本 |
| 18 | ~~无 CMake~~ ✅ 已解决 | 新增 `CMakeLists.txt`：静态库 + `phy_sim` + `phy_tests` + CTest，与 `build.ps1` 并存；支持 GCC/Clang/MSVC，Release 在 x86 上保持 `-march=native` 并在 MinGW 静态链接运行库 |

### 6.5 验收层面的空白

| # | 问题 | 说明 |
|---|---|---|
| 19 | ~~无 38.141 / 36.141 RMC/FRC 权威参考曲线~~ ✅ 部分解决 | 已内置两条公开可核验的单点门限（TS 38.101-4 / TS 36.101）并提供 `--anchor` 模式；完整 38.141/36.141 BLER 曲线仍需授权原文或仪表数据（见 `docs/CONFORMANCE.md`） |
| 20 | ~~无吞吐/实时性基准~~ ✅ 已解决 | `tools/bench.py` + `SweepResult::throughput_mbps` 提供三组固定链路的墙钟时间和仿真吞吐回归指标 |

### 6.6 M5 已知边界

| # | 问题 | 说明 |
|---|---|---|
| 21 | ~~码本不是完整 38.214 Type I 全表~~ ✅ 已解决 | 已实现 Type I 单面板双极化 codebookMode 1（1/2/4/8 端口、1–4 层、i1/i2 PMI、4x1/2x2 面板）；DFT 基线保留为 `dft_*` 对照 |
| 22 | ~~多端口 DM-RS 信道估计未实现~~ ✅ 已解决 | `pdsch_mimo` 默认使用 1/2/4/8 端口 Type 1 DM-RS + 参数化 LS 估计；`--csi ideal` 可对照。边界：单符号 DM-RS、四抽头信道模型 |

### 6.7 M7/M8 已知边界

| # | 问题 | 说明 |
|---|---|---|
| 23 | Web 仪表盘无鉴权 | `phy_web` 面向本地/可信网络，仅做路径穿越防护；公网部署需加认证与 TLS |
| 24 | AI-PHY 无 ONNX/CNN 后端 | 当前只有纯 C++ MLP 和合成数据任务；`tools/ai/export_channel_est.py` 仅为外部训练流程参考，未做真实 ONNX 推理 |
| 25 | FRC 参考为单点门限而非完整曲线 | `nr_fr1_pdsch_frc_anchors.csv` / `lte_pdsch_frc_anchors.csv` 使用公开引用的协议表格数值；正式一致性验收需导入授权原文中的完整 RMC/FRC 曲线 |

