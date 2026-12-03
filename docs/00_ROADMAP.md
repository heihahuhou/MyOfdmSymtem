# PHYSim 路线图（Roadmap）

3GPP LTE / NR 物理层链路级仿真平台（C++，先零依赖可运行，可选挂 Eigen/FFTW/MKL/ONNX）。

节奏：**每 2 周一个可运行里程碑**，每个里程碑结束都有「可执行产物 + 单元测试 + 一致性证据」。

---

## M0 ✅ 工程骨架 + 可运行纵切面（本周，已完成）

**目标**：证明「构建系统 / DSP 内核 / 波形 / 调制 / 加扰 / 报告」六个基元正确，并把 CI 式测试与 HTML 报告铺通。

**已完成**：
- 零依赖构建脚本 `build.ps1`（g++ C++20，Release 带 `-O3 -march=native -fopenmp`）。
- 自带 FFT（radix-2 + naive 回退）、QPSK/16/64/256QAM（Gray + max-log LLR）、Gold 序列（38.211 5.2.1）、ZC 序列、CP-OFDM（numerology/CP 长度按 38.211 5.3.1）。
- 端到端链路：比特→加扰→调制→RE 网格→CP-OFDM→AWGN→解调→LLR→硬判决→BER 扫描。
- 结果导出 CSV/JSON/HTML（内置 SVG 曲线，零前端依赖）。
- 16 个单元测试全绿，含一个「时域↔RE 噪声标定」回归测试（防止 BER 恒 0.5 的坑复发）。

**一致性证据**：16QAM 无编码 AWGN，BER(sim) 与理论曲线全区间吻合（见 `results/nr_cpofdm_awgn_16qam.*`）。

---

## M1 📌 NR 参考信号 + 信道估计 + TDL 信道（本周，✅ 已完成）

**目标**：把"无信道估计的 AWGN 理想解调"升级为"真实参考信号 + LS/MMSE 信道估计 + 频域均衡"。

**已完成**：
- DMRS（PDSCH 配置类型 1 / comb-2 / 单端口），38.211 6.4.1.1.1。
- 信道模型：Tapped Delay Line 引擎（分数时延线性插值 + 每径 sum-of-sinusoids 多普勒），内置 LTE EPA/EVA/ETU（36.101）、NR TDL-A（38.901，待 M6 校验数值）、任意抽头表。
- 接收链：DMRS 导频 LS → 频域平滑（移动平均，可调窗）→ 线性插值 → 1-tap MMSE 均衡（每 RE 有效噪声方差送 LLR）。
- 新链路 `pdsch_tdl`：`phy_sim --sim pdsch_tdl --channel epa|eva|etu|tdl_a|awgn`。
- 关键工程结论（有回归测试兜底）：
  - 时域↔RE 噪声换算（加噪需除以 N_fft），否则 BER 恒 0.5。
  - Jakes 角度公式 θ_m=2π(m-0.5)/M 会产生重复频率、平均功率损失 ~14%，改用随机角度。
  - 原始 LS 估计较完美 CSI 约 -3dB（导频噪声全共享），频域平滑可显著恢复（AWGN 下 smooth=15 仅差 ~0.4dB）。
- 23 个单元测试全绿。

**一致性证据**：`channel=awgn` 时接收链 BER 贴住理论曲线（平滑后可到 ~0.4dB 内）；EPA/EVA/ETU 衰落链路曲线光滑单调。

---

## M2 🧬 信道编码族（✅ 已完成，本项目最大的一块）

- **CRC 族**：CRC24A/24B/24C、CRC16、CRC11、CRC6、CRC8。
- **NR LDPC**：BG1/BG2（8 组移位集，从 5G Toolbox 磁盘文件提取）、编码 + layered min-sum 译码 + 速率匹配/恢复（循环缓冲 + RV）。
- **码块分段/反分段**（38.212 5.2.2，含 BG2 的 Kb 随 B 变化规则）。
- **NR Polar**：CA-Polar + PC-Polar，SC 译码，含输入交织/子块交织/速率匹配。
- **LTE Turbo**：QPP 交织（f1/f2 表从 lteTurboEncode 反解）+ max-log-MAP 译码。
- **LTE 卷积码 + Viterbi**（尾咬合 K=7）。
- **一致性**：LDPC/Polar/Turbo/卷积码编码器均与 MATLAB 逐比特对齐；译码器回环 0 错误。

---

## M3 📡 NR 物理信道（✅ 主线完成）

- ✅ **PDSCH 编码链路**：TB→CRC24A→分段→LDPC→速率匹配→加扰→QAM→DMRS→OFDM→信道→估计→软解调→逆过程→BLER（AWGN + EPA 验证）。
- ✅ **HARQ 增量冗余软合并**：多 RV + LLR 累积 + 早期终止。
- ✅ **PUSCH**（DFT-s-OFDM transform precoding：QAM→DFT→子载波，接收 IDFT 后软解调；全子载波 DMRS）。
- ✅ **PSS/SSS + SSB 小区搜索**：127 长序列、SSB 网格映射、相关检测 (N_ID1,N_ID2)，检测失败率曲线（AWGN/EPA）。
- ✅ **PBCH / BCH**：32bit payload → 交织 → 加扰 → CRC24C → Polar(56,E=864) → 速率匹配；接收端 SC + CRC → MIB。payload 与 MATLAB 逐比特对齐。
- ✅ **SSB 全链路**（`ssb_full`）：PSS+SSS+PBCH+DMRS 组装 → OFDM → 小区搜索 → PBCH 均衡 → MIB 解码（阈值 -3 dB）。
- ✅ **PDCCH**（`pdcch`）：DCI → 掩码 CRC + Polar + 速率匹配 → 加扰 → QPSK → REG/CCE 映射（9 数据 + 3 DMRS RE/REG）→ 盲检 AL{1,2,4,8}（miss 0% @0dB，误检 0%）。
- ✅ **PUCCH format 2 + UCI 编码**：CRC6/11 + Polar（nMax=10, iIL=false）+ 速率匹配 + 三角交织；PUCCH 加扰与 DM-RS。
- ✅ **PRACH**：ZC 前导（839/139）、频域相关检测、TA 估计（窗口 ±n_cs/2）。

**余下可选项（非阻塞）**：
- ⏳ PUCCH format 0/1（ZC 序列选择）、format 3/4（DFT-s-OFDM + 正交覆盖码）
- ⏳ UCI 分段路径（A≥360）、PRACH 限制集（高速）
- ⏳ PDCCH REG 交织（32 列子块交织器）与 PDCCH DM-RS 精确 c_init
- ⏳ Polar SCL 译码（当前 SC，约 0.5~1 dB 潜力）

---

## M4 📱 LTE 全信道

- LTE 帧结构（10ms/20 时隙）、SC-FDMA（上行 DFT-spread）、Turbo 链路。
- PDSCH/PDCCH/PHICH/PCFICH/PBCH/PUSCH/PUCCH/PRACH。
- 与 NR 共享：加扰、Turbo/LDPC、调制、信道、均衡、报告。

---

## M5 ✅ MIMO + 链路自适应（v1.1.0 升级）

- ✅ 层映射/预编码：`include/phy/mimo/`；38.214 Type I 单面板双极化码本（1/2/4/8 端口、1–4 层、i1/i2、4x1/2x2 面板），DFT 基线保留为 `dft_*`。
- ✅ CSI 反馈（容量最大化的 PMI/RI + CQI）、CQI→MCS 映射、AMC、标量功率控制。
- ✅ 多用户/多小区快照干扰（叠加式）。
- ✅ 多端口 DM-RS 非理想 CSI：Type 1 单符号 1/2/4/8 端口、CDM/OCC 分离、参数化四抽头 LS 估计；`--csi ideal` 可对照。
- ✅ 2×2/4×4/8×8 LDPC 编码空间复用链路：`phy_sim --sim pdsch_mimo`；ZF 接收 + 逐层有效噪声 LLR，AWGN/频率相关 Rayleigh 可跑。
- 边界：DM-RS 限单符号与四抽头模型；Type I 限单面板 codebookMode 1、1–4 层。

---

## M6 ✅ 一致性 & 性能基准（v1.1.0 升级）

- ✅ 曲线对比框架 `phy_conformance`：CSV/JSON、对数线性插值、SNR gap、容差判定、CI 退出码。
- ✅ FRC 单点门限模式 `--anchor`：内置 TS 38.101-4 / TS 36.101 两条公开引用的 70% 吞吐门限，CSV 带来源与免责声明。
- ✅ 内置解析 AWGN QPSK 基线（gap +0.015 dB @ BER=1e-3）与离线生成器；外部完整 RMC/FRC CSV 可直接接入。
- ✅ 吞吐/实时性基准 `tools/bench.py`，输出 JSON + Markdown；`std::thread` 并行与 AVX2 已作为既有优化保留。
- 剩余：完整 38.141/36.141 RMC/FRC BLER 曲线需授权原文或仪表数据；详见 `docs/CONFORMANCE.md`。

---

## M7 ✅ Web 仪表盘（C++ 内置 HTTP）

- ✅ `phy_web`：轻量 HTTP server + 原生 JS 单页，支持结果列表、SVG 多曲线对比与表格。
- ✅ 结果直接使用 `results/*.json`（无数据库依赖）；`/api/results` 每 5 秒刷新。
- 边界：仅本地/可信网络使用，无鉴权；SQLite 历史库未实现。

---

## M8 ✅ AI-PHY 框架

- ✅ 统一 `ai::Module` 接口（forward/load/save）+ `Tensor` 容器。
- ✅ 内置纯 C++ MLP（Dense + ReLU + SGD + 文本序列化），零依赖可跑；CNN 内核未实现。
- ✅ 首个任务 **神经信道估计**：合成数据生成、MLP 训练、推理与线性插值基线对比；测试验证 MSE 改善。
- 边界：ONNX Runtime 后端与 PyTorch 训练链仅预留导出脚本，未做真实 ONNX 推理。

---

## M9 ✅ 打包、文档、发布

- ✅ CMake 多目标（4 个可执行文件）与 `build.ps1` 并存；MIT LICENSE、Dockerfile、`.dockerignore`。
- ✅ `docs/USER_GUIDE.md`、`docs/API.md`、`docs/RELEASE.md` 与 `docs/CONFORMANCE.md` 已补齐。
