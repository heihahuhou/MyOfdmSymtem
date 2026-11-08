# PHYSim 架构（Architecture）

## 1. 分层与目录

```
include/phy/           公共头文件（稳定 API）
  common/              类型、数学、随机、JSON
  dsp/                 FFT 等数值内核（后端可替换）
  nr/                  5G NR 波形/序列/调制/信道（按 38.xxx）
  lte/                 LTE（按 36.xxx）
  channel/             AWGN、TDL/CDL、EPA/EVA/ETU
  est/                 信道估计/均衡/检测
  coding/              CRC/分段/LDPC/Polar/Turbo/卷积码/HARQ
  mimo/                层映射/预编码/CSI
  ai/                  AI 模块接口 + 内置 NN 内核 + ONNX 后端
  sim/                 链路仿真、调度、报告
  web/                 HTTP server（M7）
apps/                  命令行入口 phy_sim
tests/                 单元/一致性测试
configs/               JSON 仿真配置
docs/                  文档
results/               输出（不入库）
```

## 2. 关键设计约定

### 2.1 数据类型
- `phy::cf = std::complex<float>`：仿真主数据类型。
- `phy::bvec = std::vector<uint8_t>`：比特缓冲（1 bit/byte）。
- 容器统一 `std::vector`；未来把 `la::`（线性代数）抽象成接口，替换为 Eigen 时不改上层代码。

### 2.2 能量/噪声标定（重要，已踩坑）
- 星座能量归一化为 `E[|s|^2] = 1`，故 RE 上 `SNR(dB) -> 复噪声方差 = 10^(-SNR/10)`。
- OFDM 调制用带 `1/N` 的 IFFT、解调用未归一化 FFT，因此**时域加噪方差 = RE 噪声方差 / N_fft**（见 `channel/awgn.h` 的 `time_noise_from_re_noise`）。

### 2.3 可复现性
- 所有随机源用 `phy::rnd::Rng`（MT19937-64），seed 进入配置并写回结果 JSON。

### 2.4 后端替换点（零依赖 ↔ 加速库）
- FFT：`dsp::Fft` 是唯一入口，后续挂 FFTW/MKL 不改调用方。
- 线性代数：预留 `la::` 命名空间，后续映射 Eigen。
- AI：`ai::Module` 抽象，内置纯 C++ 内核 + ONNX Runtime 后端（编译开关）。

### 2.5 配置与报告
- 输入：JSON 配置（`json::Value` 自研解析器）。
- 输出：CSV（复算/绘图）、JSON（机读摘要）、HTML（内置 SVG 曲线，零前端依赖）。

## 3. 信道编码层（coding/，M2 起）

- 大表（NR LDPC 基矩阵、Polar 可靠度序列、LTE Turbo QPP 参数）由 `tools/` 脚本从本机 5G/LTE Toolbox 提取并**生成提交**为 `include/phy/coding/nr_tables.h`、`lte_qpp.h`（自动生成头文件，禁止手改）。
- 编码器一律用「逐比特对齐 MATLAB」做验收；译码器用「编→信道→译 回环 0 错误」验证。
- 关键约定：
  - LDPC 编码器输出**完整码字**（含前 2Zc 打孔位），打孔/选择交给速率匹配。
  - RV 循环（k0 起始位）与 HARQ 软合并 LLR 累积在 `sim/` 层完成，`coding/` 只提供 `ldpc_rate_match/recover` 原语。
  - 卷积码 / Turbo 的尾比特交错映射通过多输入程序化求解后固化为常量。

## 4. 单元测试策略
- 自研微型框架（`tests/test_main.cpp`），`TEST`/`CHECK`/`CHECK_NEAR` 宏，后续可换 Catch2/GoogleTest。
- 四类测试：(a) 基元正确性（FFT/调制/序列/CP 长度）；(b) 逐比特一致性（对照 `tools/data/*_ref/` 的 MATLAB 参考）；(c) 端到端回环（编→信道→译）；(d) 数据表完整性。
- 参考文件由 `tools/gen_*_ref.m` 生成并提交，测试只读不写。

## 5. 里程碑接口稳定性与版本回退
- `nr::OfdmGrid`、`nr::qam_*`、`nr::GoldSequence`、`sim::SweepResult`、`coding::ldpc_*`/`polar_*`/`turbo_*`/`conv_*` 为跨里程碑稳定接口。
- 每个里程碑新增信道前，先在 `docs/` 写接口草稿，再编码。
- 版本与回退：每个里程碑完成打一个 git tag（见 `CHANGELOG.md`），可 `git checkout <tag>` 回退。
