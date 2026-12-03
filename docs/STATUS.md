# 阶段盘点（v1.1.0）

> 最后更新：本项目 119 个测试全绿、31 个版本标签、46 个库源文件 + 3 个工具入口 + 1 个测试入口。

---

## 一、已完成并可验证的部分

### M0 工程骨架 ✅
- 零依赖 C++20 构建（`build.ps1`，g++ / MSYS2 UCRT64）
- FFT（radix-2 + 朴素 DFT 回退）、CP-OFDM、QAM（QPSK/16/64/256）、Gold/ZC 序列
- 自研 JSON 解析、CSV/JSON/HTML 报告

### M1 参考信号与信道 ✅
- DM-RS、EPA/EVA/ETU/TDL-A 衰落信道（FIR + 分数时延 + 每抽头和速率多普勒）
- LS 估计 / 频域平滑 / 插值 / MMSE 均衡

### M2 信道编码族 ✅（全部逐比特对齐 MATLAB）
| 模块 | 验证 |
|---|---|
| CRC 6 种（CRC6/11/16/24A/24B/24C） | 30 组对照 |
| NR LDPC 编/译（layered min-sum）/速率匹配 | 对齐 `nr5g.internal.ldpc` |
| NR 码块分段 | 对齐 `getCBSInfo` |
| NR Polar（CA + PC，SC 译码） | 对齐内部 polar 函数 |
| LTE Turbo（QPP + max-log-MAP） | 对齐 `lteTurboEncode` |
| LTE 卷积码（咬尾 + Viterbi） | 对齐 `lteConvolutionalEncode` |

**M3 期间修掉的 Polar 译码器三个 bug**：补 g 函数、打孔位改擦除、f 节点改精确式 —— 合计约 **15 dB**。

### M3 NR 物理信道 ✅（主线完成）
| 组件 | 关键验证 |
|---|---|
| PDSCH 编码链路 + HARQ | BLER 曲线；8 次 RV 软合并 |
| PUSCH（DFT-s-OFDM） | 7.5 dB BLER 0.51 vs PDSCH 0.62 |
| PSS/SSS + SSB 小区搜索 | 127 长序列对齐；-8 dB 全对 |
| PBCH/BCH + SSB 全链路 | payload 逐比特对齐；MIB 解码阈值 -3 dB |
| PDCCH + 盲检 | DCI 掩码 CRC 对齐；0 dB 全对 |
| PUCCH format 2 + UCI 编码 | 三角交织双射性验证 |
| PRACH | 频域相关 + TA 估计（窗口 ±n_cs/2） |

### M4 LTE（绝大部分完成）
| 组件 | 状态 | 验证方式 |
|---|---|---|
| 码块分段 | ✅ | 7 组 B vs `lteCodeBlockSegment` |
| Turbo 速率匹配 | ✅ | **0/38076** vs `lteRateMatchTurbo` |
| 卷积速率匹配 | ✅ | **0/420**（8 组） |
| LTE 帧结构 + CP-OFDM | ✅ | 12 组配置 vs `lteOFDMInfo` |
| SC-FDMA | ✅ | Nfft 映射 + 回环 |
| CRS | ✅ | 索引+符号 vs `lteCellRS` |
| PDSCH 链路 | ✅ | AWGN 2 dB 起 BLER 0 |
| PUSCH 链路 | ✅ | AWGN 4 dB 起 BLER 0 |
| 上行 DM-RS（含三种 hopping） | ✅ | **0/1536** vs `ltePUSCHDRS` |
| DCI / PDCCH 链路 + 盲检 | ✅ | DCI 逐比特对齐；BLER 曲线 |
| PCFICH | ✅ | 码字 + 16 符号 vs `ltePCFICH` |
| PBCH 传输信道 | ✅ | **0/1920** × 3 端口 |
| PBCH 资源映射 | ✅ | 240 RE vs `ltePBCHIndices`（4 组） |
| PHICH（全组） | ✅ | vs `ltePHICH`（50 RB 两组） |
| PRACH 前导 + 检测 | ✅ | 格式表 + 检测 |

### M5 MIMO + 链路自适应 ✅（v1.1.0 升级）
- `include/phy/mimo/` + `src/mimo/`：复数矩阵原语、层映射/预编码、容量驱动的 PMI/RI/CQI、CQI→MCS AMC、快照干扰模型。
- **38.214 Type I 单面板双极化码本**：1/2/4/8 端口、1–4 层、i1/i2 PMI 解码、4x1/2x2 面板；DFT 基线保留为 `dft_*` 对照。
- **多端口 DM-RS 非理想 CSI**：1/2/4/8 端口 Type 1 单符号导频、CDM/OCC 分离、参数化四抽头 LS 估计；默认启用，`--csi ideal` 对照，报告含 `dmrs_mse`。
- `phy_sim --sim pdsch_mimo`：2×2/4×4/8×8 编码空间复用链路，四抽头频率相关 Rayleigh / AWGN 信道，ZF 接收 + 逐层有效噪声 LLR，LDPC 端到端 BLER。
- 验证：20 dB 2×2 DM-RS CSI 的 MSE≈0.0016、BLER=0；4T4R/8T8R PMI 自动搜索链路冒烟通过；共 119 cases 全绿。
- 边界：DM-RS 限定单符号 type 1、四抽头信道模型；Type I 限定单面板 codebookMode 1、1–4 层。

### M6 一致性与性能基准 ✅（v1.1.0 升级）
- `phy/conformance/compare.h` + `phy_conformance`：CSV/JSON 曲线读取、对数线性插值、`SNR gap = sim - ref`、BLER 最大偏差、容差判定与 JSON 汇总（CI 友好退出码）。
- **FRC 单点门限模式 `--anchor`**：内置 TS 38.101-4 Table 5.2.2.1.1-3（NR FR1 QPSK R=0.30 / TDLC300-100 @0.2 dB）与 TS 36.101 Table 8.2.1.4.2-2（LTE R.11 2×2 / ETU70 @14.3 dB），70% 吞吐映射为 BLER≤0.30；CSV 中保留来源与免责声明。
- 内置数学锚定基线 `tools/data/conformance/awgn_qpsk_theory.csv`（`Pb = Q(sqrt(SNR))`），由 `tools/gen_awgn_theory_ref.py --check` 离线校验。
- 吞吐/实时性基准 `tools/bench.py`：三组固定链路，输出 `benchmark.json` / `benchmark.md`；`SweepResult::throughput_mbps` 已在全部关键链路填充。
- 验证：端到端 `ofdm_awgn` vs 理论曲线在目标 BER=1e-3 处 gap = **+0.015 dB**；`phy_conformance --anchor` 端到端 PASS。
- 边界：内置的是公开引用的**单点门限**，不是完整 38.141/36.141 BLER 曲线；详见 `docs/CONFORMANCE.md`。

### M7 Web 仪表盘 ✅（v1.0.0）
- `phy/web/http_server.h` + `src/web/http_server.cpp`：零依赖 HTTP 服务器，WinSock/POSIX 条件编译，静态资源与 `/api/results`、`/api/result` JSON API；路径穿越防护已验证（400）。
- `apps/phy_web.cpp` + `web/{index.html,app.js,style.css}`：浅色单页，多结果叠加 SVG 曲线与结果表格，5 秒自动刷新。
- 两套构建均已加入 `phy_web` 目标；Windows 自动链接 `ws2_32`。
- 验证：本地启动后 `/`、`/app.js` 返回 200，`/api/results` 返回报告列表，穿越请求返回 400。

### M8 AI-PHY ✅（v1.0.0）
- `phy/ai`：统一 `Module` 接口、`Tensor` 容器、零依赖 MLP（Dense + ReLU + SGD + 文本序列化）。
- 首个任务 `NeuralChannelEstimator`：从导频 LS 输入估计全带信道，生成合成训练数据；测试验证训练后 MSE 低于线性插值基线。
- `tools/ai/export_channel_est.py` 提供权重/向量 CSV 导出，作为外部 PyTorch/ONNX 流程的参考接口。
- 验证：2 个新测试（MLP 前向与持久化、神经信道估计优于线性插值）。

### M9 打包与发布 ✅（v1.0.0）
- `LICENSE`（MIT）、`Dockerfile`（多阶段：CMake 构建 + CTest + 最小运行时）、`.dockerignore`。
- `docs/USER_GUIDE.md`、`docs/API.md`、`docs/RELEASE.md`：用户手册、API 参考与发布流程。
- CMake 支持 4 个目标（`phy_sim`、`phy_conformance`、`phy_web`、`phy_tests`），与 `build.ps1` 并存。

---

## 二、剩余工作

### A. M4 收尾（✅ 已全部完成）

| # | 项 | 进度 |
|---|---|---|
| A1 | **PDCCH REG 集合 + 交织器** | ✅ 已解决（v0.7.3） |

**已解出的全部内容**（25RB/CFI=1/NID=42/1端口）：
1. **集合算术完全验证**：`300 − 100(4端口CRS) − 16(PCFICH) − 12(PHICH) = 172 RE = 43 REG` ✓
2. **PCFICH 精确位置（36.211 §6.7.4）**：锚点 `k̄_j = (6·(N_ID mod 2·N_RB) + ⌊j·N_RB/2⌋·6) mod (12·N_RB)`，j=0..3 → 起始子载波 **25, 103, 175, 253**（REG 编号 4, 17, 29, 42）。
3. **PHICH 精确位置（36.211 §6.9.5，normal duration）**：`n0 = 2·N_RB − 4`，group m 的 3 个 REG = `(N_ID + m + ⌊i·n0/3⌋) mod n0`（在"排除 PCFICH 后"的 symbol-0 REG 里计数）→ 起始子载波 **73, 169, 277**（REG 编号 12, 28, 46）。
4. **32 列子块交织器（36.212 Table 5.1.4-2，P(0)=1）+ N_cell_id 循环移位**（36.211 §6.8.5）。

**关键突破点**：此前"均匀间隔公式"猜错，是因为把 `Ng` 组数算成了 `ceil(N_RB/8)`，实际应为 `ceil(Ng·N_RB/8) = ceil(N_RB/48)`（Ng=1/6 时 25RB 只有 1 个 PHICH 组，3 个 REG）。PCFICH 锚点是 **6 的倍数**（不是 v_shift 偏移），PHICH 在"排除 PCFICH 后的 REG 列表"里计数——这两个口径统一后，7 个 REG 的精确位置全部对齐参考数据。

**验证**：新增单元测试 `lte_pdcch_reg_mapping_matches_matlab`，对 `ltePCFICHIndices`/`ltePHICHIndices` 的参考子载波位置 **0 失配**；78 tests 全绿。

### B. 更高里程碑（M5 已完成）

| 里程碑 | 内容 | 量级 |
|---|---|---|
| **M5 MIMO + 链路自适应** ✅ | 层映射/预编码、DFT 码本、2×2 编码链路、ZF 接收、CQI→MCS AMC、干扰与功率控制（详见上方 M5 小节） | 大 |
| **M6 一致性基准** ✅ | 曲线对比框架 + 解析 AWGN 基线 + 吞吐/实时性基准；RMC/FRC 权威曲线仍待外部提供（见 `docs/CONFORMANCE.md`） | 中 |
| **M7 Web 仪表盘** ✅ | 内置 HTTP + 原生 JS 多曲线对比页；API 与路径穿越防护已验证 | 中 |
| **M8 AI-PHY** ✅ | `ai::Module` + Tensor + MLP + 神经信道估计；ONNX 后端留作可选扩展点 | 大 |
| **M9 打包发布** ✅ | CMake 多平台、MIT 许可证、Docker、用户手册、API 与发布文档 | 小 |

---

## 三、当前存在的问题（技术债）

### 1. 阻塞验收的
| # | 问题 | 影响 |
|---|---|---|
| 1.1 | ~~无 38.141/36.141 RMC/FRC 一致性验证~~ ✅ 部分解决 | 已内置公开引用的 FRC 单点门限与 `--anchor` 对比；完整 RMC/FRC BLER 曲线仍需授权数据 |
| 1.2 | ~~PDCCH 用的是简化 REG 映射~~ ✅ 已解决（NR 交织 + LTE 精确 REG 均对齐） | PDCCH 链路 BLER 有效，但资源位置不对应真实基站 |

### 2. 明确影响"与真实设备一致性"的
| # | 问题 | 范围 |
|---|---|---|
| 2.1 | ~~PUCCH 未实现~~ ✅ format 0/1/2/3/4 全部实现 | 上行控制信道序列部分已可仿真 |
| 2.2 | ~~PDCCH DM-RS（NR 侧）用自洽 Gold 序列~~ ✅ 已改为 38.211 7.4.1.3.1 精确 c_init | NR PDCCH 与真实 gNB 一致 |
| 2.3 | ~~LTE PBCH 未接物理链路~~ ✅ 已接成端到端 BLER 仿真（`link_pbch`） | 有 PBCH BLER 曲线 |
| 2.4 | ~~PRACH 缺逻辑根序列索引表（Table 5.7.2-4）与 N_CS 配置表~~ ✅ 已补全（`lte_prach_physical_root`/`lte_prach_ncs`） | 可从逻辑索引直接得根 u |
| 2.5 | ~~PRACH 限制集（restricted set type A/B）~~ ✅ 已实现（NR `prach_cyclic_shifts`） | 高速场景可仿真 |

### 3. 影响"最优性能"的（不影响正确性）
| # | 问题 | 代价 |
|---|---|---|
| 3.1 | ~~PDSCH/PUSCH 均衡仍是"有偏 MMSE + ZF 方差"~~ ✅ 已改为无偏 ZF | 低 SNR 下 LLR 偏乐观（已消除） |
| 3.2 | ~~Polar 只有 SC，无 SCL~~ ✅ 已实现 SCL（`polar_decode_scl`） | 约 0.5~1 dB（已可选用） |
| 3.3 | ~~TDL-A 抽头数值未对 38.901 Table 7.7.2-1 核验~~ ✅ 已修正并对齐 | 衰落曲线可能有偏差（已消除） |
| 3.4 | ~~QAM 位映射顺序（kBlockI vs interleaved）未用标准向量锁定~~ ✅ 已锁定为 interleaved | 可能与标准不一致（已消除） |

### 4. 工程层面
| # | 问题 | 影响 |
|---|---|---|
| 4.1 | ~~仿真单线程~~ ✅ 已解决 | 10 条链路帧循环用 `std::thread` 并行，每时隙独立派生种子保证结果与线程数无关；`--threads N`（0=全核），4 线程约 3x 加速 |
| 4.2 | ~~`build.ps1` 无头文件依赖跟踪~~ ✅ 已解决 | `-MMD` 生成 `.d`，头文件变更自动触发对应源文件重编 |
| 4.3 | ~~重生成大表依赖本地 MATLAB~~ ✅ 已解决 | 3 个 Python 生成器（相对路径 + 仓库内 CSV + `--check`）即可离线重生成全部大表；产物已提交，构建/测试无需 MATLAB 或 Python |
| 4.4 | ~~无跨平台构建（CMake）~~ ✅ 已解决 | `CMakeLists.txt` 提供 `phy` 静态库、`phy_sim`、`phy_tests` 与 CTest；与 `build.ps1` 并存，支持 GCC/Clang/MSVC |

---

## 四、方法论沉淀（本阶段最有价值的产出）

### 核心结论
> **靠扩大实测数据反查的全部解开；靠猜规范字面的全部失败。**

### 反面案例（我按记忆写错，都被"逐比特/逐符号对照"抓到）
| 错误 | 后果 |
|---|---|
| CRC24C 多项式写成 `0xB2B9CB`（应为 `0xB2B117`） | PBCH/PDCCH 的 CRC 与标准不符 |
| CRS 序列漏 `m′ = m + 110 − N_RB` 偏移 | RE 位置对、序列值全错 |
| PCFICH 复用 PDCCH 的加扰 c_init | 码字对、符号全错 |
| group hopping 用了 `floor·2^5 + f_ss` | 应为 `floor(N_ID/30)` |
| `n1_DMRS` 直接用 CyclicShift 字段 | 应查 Table 5.5.2.1.1-1 |
| 在 25 RB 下测 PHICH 组 1 | **组 1 根本不存在**（NGroups=1），把越界默认值当成"公式错误" |

### 正面方法（每次突破都来自这些）
1. **二进制签名探针**：第 r 次令 `in[i] = i 的第 r 位`，一次读出整个置换（用于 LTE 交织）
2. **建完整表再反查**：`f_gh(floor)` 的 17 项表 → 发现 c_init 就是 floor 本身
3. **先消除干扰变量**：先在无填充场景定位结构，再单独处理填充
4. **探针自检**：修好后应满足「探针映射 × 参考数据 = 0 失配」（11 位签名 `mod 2048` 混叠白排查了一轮）
5. **测边界前先查有效范围**（PHICH 组数、N_SEQ 等）

### 测试策略
- 119 个模块级单元测试（含 20+ 个 MATLAB 逐比特对照，参考数据已提交、离线可跑）
- **回环测试只能证明自洽**，不能证明符合标准 —— 必须对照外部权威
- 未通过的项降级为"诊断"并记入 `docs/KNOWN_ISSUES.md`，**不伪造通过**
