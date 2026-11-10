# 阶段盘点（v0.5.6）

> 最后更新：本项目 76 个测试全绿、31 个版本标签、75 个源文件 / 约 412 KB 代码。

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

---

## 二、剩余工作

### A. M4 收尾（只剩 1 项）

| # | 项 | 进度 |
|---|---|---|
| A1 | **PDCCH REG 集合 + 交织器** | 🔶 集合与位置已解，差归属判定 + 交织器 |

**已解出的部分**（25RB/CFI=1/NID=42/1端口）：
1. **集合算术完全验证**：`300 − 100(4端口CRS) − 16(PCFICH) − 12(PHICH) = 172 RE = 43 REG` ✓
2. **7 个 PCFICH/PHICH REG 的精确子载波位置**：`25|28`、`73|76`、`103|106`、`169|172`、`175|178`、`253|256`、`277|280`（每个被 CRS 打断成两段）
3. 它们在可用 REG 序列中的编号：**4, 12, 17, 28, 29, 42, 46**（共 50 个可用 REG）

**未解出**：
- 这 7 个 REG 中哪 4 个是 PCFICH、哪 3 个是 PHICH。均匀间隔公式（PCFICH `⌊j·50/4⌋` = 0/12/25/37、PHICH `⌊j·50/3⌋` = 0/16/33）只与实测的 12、17 吻合，其余不符
- 36.211 6.8.5.2 的 32 列子块交织器

**注意**：PDCCH 链路本身（`--sim lte_pdcch`）是可用的——DCI 编码逐比特对齐、盲检曲线合理；只是资源位置用的是简化的连续 CCE→REG 映射，与真实基站不对应。

### B. 更高里程碑（未开始）

| 里程碑 | 内容 | 量级 |
|---|---|---|
| **M5 MIMO + 链路自适应** | 层映射（1-4 层）、Type I 码本（8 端口）、CSI 反馈、AMC、功率控制、多用户/多小区快照干扰 | 大 |
| **M6 一致性基准** | 38.141 / 36.141 RMC/FRC 全链路 BLER，误差 ≤0.3 dB；吞吐/实时性基准；OpenMP + AVX2 向量化 | 中 |
| **M7 Web 仪表盘** | C++ 内置 HTTP + 原生 JS 单页，配置/实时曲线/结果对比 | 中 |
| **M8 AI-PHY** | `ai::Module` 接口、纯 C++ NN 内核、ONNX 后端、**首个任务：神经信道估计** | 大 |
| **M9 打包发布** | CMake 多平台、许可证、用户手册 | 小 |

---

## 三、当前存在的问题（技术债）

### 1. 阻塞验收的
| # | 问题 | 影响 |
|---|---|---|
| 1.1 | 无 38.141/36.141 RMC/FRC 一致性验证 | **M6 的核心验收指标尚未建立** |
| 1.2 | PDCCH 用的是简化 REG 映射 | PDCCH 链路 BLER 有效，但资源位置不对应真实基站 |

### 2. 明确影响"与真实设备一致性"的
| # | 问题 | 范围 |
|---|---|---|
| 2.1 | PUCCH 未实现 | 无法做上行控制信道链路 |
| 2.2 | PDCCH DM-RS（NR 侧）用自洽 Gold 序列，非 38.211 7.4.1.3.2 精确 c_init | NR PDCCH 与真实 gNB 不一致 |
| 2.3 | LTE PBCH 未接物理链路（只有编码 + 映射，未做端到端仿真） | 无 PBCH BLER 曲线 |
| 2.4 | PRACH 缺逻辑根序列索引表（Table 5.7.2-4）与 N_CS 配置表 | 只能直接给根索引 u |

### 3. 影响"最优性能"的（不影响正确性）
| # | 问题 | 代价 |
|---|---|---|
| 3.1 | PDSCH/PUSCH 均衡仍是"有偏 MMSE + ZF 方差" | 低 SNR 下 LLR 偏乐观（SSB 路径已修正） |
| 3.2 | Polar 只有 SC，无 SCL | 约 0.5~1 dB |
| 3.3 | TDL-A 抽头数值未对 38.901 Table 7.7.2-1 核验 | 衰落曲线可能有偏差 |
| 3.4 | QAM 位映射顺序（kBlockI vs interleaved）未用标准向量锁定 | 可能与标准不一致 |

### 4. 工程层面
| # | 问题 | 影响 |
|---|---|---|
| 4.1 | 仿真单线程 | 大扫描慢（M6 计划加 OpenMP） |
| 4.2 | `build.ps1` 无头文件依赖跟踪 | 改共享头文件后必须 `-Clean` |
| 4.3 | 依赖本地 MATLAB + `tools/data/*.csv` 才能重新生成大表 | 换机器需重装 MATLAB |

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
- 40+ 个模块级单元测试 + 20+ 个 MATLAB 逐比特对照
- **回环测试只能证明自洽**，不能证明符合标准 —— 必须对照外部权威
- 未通过的项降级为"诊断"并记入 `docs/KNOWN_ISSUES.md`，**不伪造通过**
