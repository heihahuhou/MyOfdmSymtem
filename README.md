# PHYSim

3GPP LTE (Rel-8/10) + NR (Rel-15/16) 物理层链路级仿真平台（C++）。

- 覆盖所有物理层信道（PDSCH/PUSCH/PDCCH/PUCCH/PBCH/SSB/PRACH + LTE 全信道 + 参考信号）。
- 传统算法（Turbo/LDPC/Polar、LS/MMSE 信道估计、均衡、MIMO 预编码、HARQ、链路自适应）。
- AI-PHY 框架（神经信道估计等，纯 C++ MLP + PyTorch/ONNX 导出接口预留）。
- CPU 多核 `std::thread` 并行 + AVX2 向量化，零外部依赖即可构建。

## 当前状态：M0–M9 主线完成（v1.1.0）

- **M0** 工程骨架：CP-OFDM、QAM、Gold 序列、FFT、AWGN 链路、CSV/JSON/HTML 报告。
- **M1** DM-RS + 信道估计 + TDL 信道（EPA/EVA/ETU/TDL-A）。
- **M2** 信道编码族：CRC、LDPC（编/译/速率匹配）、Polar、Turbo、卷积码/Viterbi、码块分段。
- **M3** NR 物理信道：PDSCH（BLER + HARQ）、PUSCH（DFT-s-OFDM）、PDCCH、PUCCH format 2、PBCH/SSB、PRACH。
- **M4** LTE 全信道：帧结构/CP-OFDM、SC-FDMA、CRS、PDSCH/PUSCH/PDCCH/PCFICH/PBCH/PHICH/PUCCH1/PRACH。
- **M5** MIMO + 链路自适应：层映射/预编码、38.214 Type I 双极化码本（保留 DFT 基线）、多端口 DM-RS 非理想 CSI、2×2/4×4/8×8 编码链路、ZF 接收、CQI→MCS AMC、干扰与功率控制。
- **M6** 一致性与性能基准：`phy_conformance` 曲线对比 + 3GPP FRC 单点门限（anchor）模式、解析 AWGN 基线、`tools/bench.py` 吞吐基准。
- **M7** Web 仪表盘：`phy_web` 内置 HTTP + 原生 JS 多曲线对比。
- **M8** AI-PHY：`ai::Module`/Tensor/MLP + 神经信道估计示例。
- **M9** 打包发布：CMake 多目标、MIT LICENSE、Docker、用户手册与 API 文档。
- **119 个单元测试全绿**，信道编码逐比特对齐 MATLAB 参考数据（数据已提交，测试离线可跑，无需安装 MATLAB）。

> 收尾项与技术债见 `docs/STATUS.md` 与 `docs/KNOWN_ISSUES.md`。

## 构建与运行

Windows 快速路径：MSYS2 UCRT64 的 `g++`（≥ 13，本机 14.2.0）。跨平台路径：CMake 3.16+ 与 C++20 编译器（GCC/Clang/MSVC）。无需 Eigen/FFTW/MATLAB。

```powershell
.\build.ps1 -All        # 构建（-Clean 全量重建，-Tests 只构建测试）
.\bin\phy_tests.exe     # 单元测试

# M0: 无编码 AWGN 链路
.\bin\phy_sim.exe --config configs\nr_cpofdm_awgn_16qam.json --out results

# M1: DM-RS + 衰落 + 信道估计 + MMSE
.\bin\phy_sim.exe --sim pdsch_tdl --config configs\nr_pdsch_dmrs_tdl_epa_16qam.json --out results

# M3: 编码 PDSCH 链路（BLER）
.\bin\phy_sim.exe --sim pdsch_coded --config configs\nr_pdsch_coded_awgn_16qam.json --out results

# M3: PDSCH + HARQ（1 次重传软合并）
.\bin\phy_sim.exe --sim pdsch_coded --qam 16qam --mu 1 --rb 25 --snr 6:8:0.5 --code-rate 0.5 --max-retx 1 --out results

# 浏览器打开 results\<name>.html 查看曲线

# 多线程：--threads 4（0 = 使用全部核心），结果与线程数无关
.\bin\phy_sim.exe --sim pdsch_tdl --snr 0:6:1 --threads 4 --out results

# M5: 2x2 MIMO + AMC（Rayleigh 块衰落，CQI 驱动的 MCS）
.\bin\phy_sim.exe --sim pdsch_mimo --config configs\nr_pdsch_mimo_2x2.json --out results
```

### CMake（可选，多平台）

`build.ps1` 仍是 Windows 默认脚本；CMake 与它并存，不改现有产物布局逻辑。

```powershell
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
.\build\bin\phy_sim.exe --config configs\nr_cpofdm_awgn_16qam.json --out results
```

Linux / macOS 把最后一行换成 `./build/bin/phy_sim --config configs/nr_cpofdm_awgn_16qam.json --out results`；生成器与平台无关。可用 `-DPHY_BUILD_TESTS=OFF` 只构建 CLI，或 `-DPHY_BUILD_APP=OFF` 只构建测试目标。

### 一致性、基准与仪表盘

```powershell
# M6：与参考曲线比较（详见 docs/CONFORMANCE.md）
.\bin\phy_conformance.exe --sim results\nr_ofdm_awgn_qpsk.json --ref tools\data\conformance\awgn_qpsk_theory.csv --target 0.001 --tol 0.3
# 3GPP FRC 单点门限（70% 吞吐 → BLER≤0.30）
.\bin\phy_conformance.exe --sim results\my_frc.json --ref tools\data\conformance\nr_fr1_pdsch_frc_anchors.csv --anchor --tol 0.3
python tools\bench.py --exe bin\phy_sim.exe --out results\benchmark --repeat 3 --threads 0

# M7：启动 Web 仪表盘，然后浏览器打开 http://127.0.0.1:8080
.\bin\phy_web.exe --port 8080 --web-root web
```

### 离线重生成数据表（仅需 Python 3，无需 MATLAB）

源数据（`tools\data\*.csv`）与生成的头文件均已提交，正常构建/测试不需要执行以下步骤：

```powershell
python tools\gen_nr_tables.py --check    # 校验头文件与 CSV 是否一致
python tools\gen_ssb_tables.py --check
python tools\gen_lte_qpp.py --check
# 去掉 --check 即从 CSV 重新生成头文件（相对路径，可从任意目录调用）
```

`tools\*.m` 是历史 MATLAB 参考脚本，仅用于重新生成对照数据，不参与构建。

## 目录

```
CMakeLists.txt 跨平台构建（库 + CLI + CTest）
build.ps1     Windows / MSYS2 零依赖构建脚本
include/phy/  公共头文件（common/dsp/nr/channel/est/coding/sim）
src/          实现（对应头文件分层）
apps/         CLI 入口（phy_sim / phy_conformance / phy_web）
tests/        单元测试（自研微型框架）
configs/      JSON 仿真配置
tools/        Python 生成器、基准脚本、AI 导出脚本与离线参考数据
web/          M7 单页仪表盘（零外部 JS 依赖）
docs/         路线图、架构、用户手册、API 与发布文档
results/      仿真输出（不入库）
```

详见 `docs/00_ROADMAP.md`、`docs/01_ARCHITECTURE.md`、`CHANGELOG.md`。
