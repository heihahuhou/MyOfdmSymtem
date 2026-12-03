# PHYSim 用户手册

面向第一次使用 PHYSim 的读者。PHYSim 是一个零外部依赖的 C++20 物理层链路级仿真平台，覆盖 3GPP LTE（Rel-8/10）与 NR（Rel-15/16）的主要物理信道、编码族、MIMO 与链路自适应。当前版本 **1.1.0（M0–M9 主线完成 + MIMO/CSI 升级）**。

> 功能边界与技术债见 `docs/STATUS.md`、`docs/KNOWN_ISSUES.md`；API 见 `docs/API.md`；发布流程见 `docs/RELEASE.md`。

---

## 1. 环境要求

| 路径 | 要求 |
|---|---|
| Windows 快速路径 | MSYS2 UCRT64 的 `g++`（≥ 13，开发机为 14.2.0）加入 `PATH` |
| 跨平台路径 | CMake 3.16+ 与 C++20 编译器（GCC / Clang / MSVC） |
| 运行仿真 | 无需 MATLAB、Python、Eigen、FFTW、OpenMP |
| 离线重生成数据表 | 可选，仅需 Python 3（见第 7 节） |

将所有命令在仓库根目录执行。

---

## 2. 构建

### 2.1 Windows：`build.ps1`（默认路径）

```powershell
.\build.ps1 -All        # 构建 phy_sim + phy_conformance + phy_web + phy_tests
.\bin\phy_tests.exe     # 运行单元测试（v1.1.0 基线 119 项，新增测试以实际输出为准）

.\build.ps1             # 只构建 phy_sim
.\build.ps1 -Tests      # 只构建 phy_tests
.\build.ps1 -Run        # 构建后用默认配置跑一次仿真
.\build.ps1 -Clean      # 清空 bin\ 全量重建
.\build.ps1 -Cfg Debug  # Debug + ASan
```

脚本直接调用 `g++`，产物在 `bin\`；带头文件依赖跟踪（`-MMD`），改头文件后不必手动 `-Clean`。

### 2.2 跨平台：CMake

```powershell
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
.\build\bin\phy_sim.exe --config configs\nr_cpofdm_awgn_16qam.json --out results
```

Linux / macOS 将最后一行换成：

```bash
./build/bin/phy_sim --config configs/nr_cpofdm_awgn_16qam.json --out results
```

常用开关：

```bash
cmake -S . -B build -DPHY_BUILD_TESTS=OFF   # 只构建 CLI
cmake -S . -B build -DPHY_BUILD_APP=OFF     # 只构建测试
cmake -S . -B build -DPHY_NATIVE_ARCH=OFF   # 关闭 -march=native（容器/跨机器分发）
```

### 2.3 Docker（可选）

```bash
docker build -t physim:1.1.0 .
docker run --rm physim:1.1.0 --help
docker run --rm -v "$PWD/results:/work/results" physim:1.1.0 \
  --config /opt/physim/configs/nr_cpofdm_awgn_16qam.json --out /work/results
```

镜像为多阶段构建：构建阶段跑完 CTest，最终阶段只包含 `phy_sim`、`configs/` 和 `web/`。

---

## 3. CLI 仿真

查看版本、编译信息与完整帮助：

```powershell
.\bin\phy_sim.exe --info
.\bin\phy_sim.exe --help
```

`--sim` 支持：`ofdm_awgn`（默认）、`pdsch_tdl`、`pdsch_coded`、`ssb_search`、`ssb_full`、`pdcch`、`lte_pdsch`、`lte_pusch`、`lte_pdcch`、`phich`、`pbch`、`pdsch_mimo`。

### 3.1 常用链路

```powershell
# M0：无编码 AWGN 基线
.\bin\phy_sim.exe --config configs\nr_cpofdm_awgn_16qam.json --out results

# M1：DM-RS + TDL 衰落 + LS/MMSE 信道估计
.\bin\phy_sim.exe --sim pdsch_tdl --config configs\nr_pdsch_dmrs_tdl_epa_16qam.json --out results

# M3：LDPC 编码 PDSCH（BLER）
.\bin\phy_sim.exe --sim pdsch_coded --config configs\nr_pdsch_coded_awgn_16qam.json --out results

# M3：PDSCH + HARQ（1 次重传软合并）
.\bin\phy_sim.exe --sim pdsch_coded --qam 16qam --mu 1 --rb 25 --snr 6:8:0.5 --code-rate 0.5 --max-retx 1 --out results

# M3：SSB 小区搜索 / 完整 SS/PBCH
.\bin\phy_sim.exe --sim ssb_search --config configs\nr_ssb_cell_search_awgn.json --out results
.\bin\phy_sim.exe --sim ssb_full --ncellid 499 --snr -10:6:2 --out results

# M3/M4：PDCCH、PBCH、PHICH
.\bin\phy_sim.exe --sim pdcch --dci-len 40 --snr -6:10:2 --out results
.\bin\phy_sim.exe --sim pbch --config configs\lte_pbch_awgn.json --out results
.\bin\phy_sim.exe --sim phich --config configs\lte_1t1r_awgn_phich.json --out results

# M4：LTE PDSCH / PUSCH / PDCCH
.\bin\phy_sim.exe --sim lte_pdsch --config configs\lte_pdsch_awgn_16qam.json --out results
.\bin\phy_sim.exe --sim lte_pusch --tbs 2216 --snr 0:12:2 --out results
.\bin\phy_sim.exe --sim lte_pdcch --dci-len 27 --true-al 4 --snr -6:10:2 --out results
```

### 3.2 M5：2×2 MIMO + 链路自适应

```powershell
# 使用自带配置（Rayleigh、2Tx2Rx、2 层、自动 PMI、AMC 开启）
.\bin\phy_sim.exe --sim pdsch_mimo --config configs\nr_pdsch_mimo_2x2.json --out results

# 全部用命令行覆盖：固定 PMI、关闭 AMC、加干扰、功率回退
.\bin\phy_sim.exe --sim pdsch_mimo --n-tx 2 --n-rx 2 --layers 2 --pmi 0 --amc 0 `
  --channel rayleigh --sir-db 20 --tx-power-db -3 --qam 16qam --code-rate 0.5 `
  --snr 0:20:2 --out results
```

MIMO 相关参数：

| 参数 | 含义 |
|---|---|
| `--n-tx` / `--n-rx` / `--layers` | 发射端口数 / 接收端口数 / 层数（rank ≤ min(n_tx, n_rx)） |
| `--pmi` | 预编码索引；`-1` 表示由容量搜索自动选择 |
| `--amc` | `1`/`0`：是否按有效 SINR 反馈的 CQI 自适应 MCS |
| `--sir-db` | 干扰强度；`≥ 90` 视为关闭干扰模型 |
| `--tx-power-db` | 所有发射端口的标量功率控制 |
| `--channel` | `rayleigh`（四抽头频率相关衰落）或 `awgn`（单位 H） |
| `--csi` | `dmrs`（默认，多端口 DM-RS 非理想估计）或 `ideal`（理想 CSI 对照） |
| `--n-id` | DM-RS 加扰身份 N_ID，默认 0 |

**边界**：默认码本为 38.214 Type I 单面板双极化（1/2/4/8 端口、1–4 层），DFT 基线保留作对照；DM-RS 限单符号 type 1 与四抽头信道模型，详见 `docs/KNOWN_ISSUES.md` 6.6 节。

### 3.3 公共参数

| 参数 | 含义 |
|---|---|
| `--config <file>` | 读取 JSON 配置；命令行同名项覆盖它 |
| `--out <dir>` | 输出目录，默认 `results` |
| `--name <str>` | 运行名，决定输出文件名 |
| `--qam` | `qpsk` / `16qam` / `64qam` / `256qam` |
| `--mu` | 参数集 0..4（15/30/60/120/240 kHz） |
| `--rb` / `--fft` / `--sym` | 占用 RB 数 / FFT 点数（0 = 自动）/ 每时隙符号数 |
| `--bit-order` | `interleaved`（3GPP 默认）或 `block_i`（历史别名） |
| `--snr <起:止:步长>` | SNR 扫描范围，单位 dB |
| `--max-bits` / `--min-slots` | 每点最大比特数 / 最少时隙数 |
| `--seed` / `--rnti` | 随机种子 / 加扰 RNTI |
| `--threads` | 蒙特卡洛线程数：`0` = 全部核心，结果与之无关 |
| `--channel` / `--doppler` / `--ds` / `--dmrs-l0` | `pdsch_tdl`/`pdsch_coded` 的信道与 DM-RS 设置 |
| `--code-rate` / `--ldpc-iter` / `--max-retx` | `pdsch_coded` / `pdsch_mimo` 的编码与 HARQ 设置 |

环境变量 `PHY_SIM_THREADS`（>0）可覆盖命令行的 `--threads`，便于脚本固定并发度。

---

## 4. JSON 配置

配置是纯 JSON（自研解析器，不支持注释）。`configs/` 下已有 9 份可直接使用的样例。字段按需填写，未填项使用代码默认值。

```json
{
  "name": "nr_pdsch_mimo_2x2",
  "ofdm": { "mu": 1, "n_rb": 25, "n_fft": 0, "n_sym": 14 },
  "modulation": { "qam": "qpsk", "bit_order": "interleaved" },
  "sweep": { "snr_start_db": 0, "snr_stop_db": 20, "snr_step_db": 2 },
  "stop": { "target_errors": 200, "max_bits": 20000000, "min_slots": 200 },
  "seed": 20240501,
  "rnti": 4660,
  "threads": 0,
  "code_rate": 0.5,
  "mimo": {
    "n_tx": 2, "n_rx": 2, "layers": 2, "pmi": -1, "amc": true,
    "channel": "rayleigh", "dmrs_l0": 2, "ldpc_iter": 20,
    "sir_db": 90, "tx_power_db": 0
  }
}
```

字段分组说明：

| 分组 | 关键字段 |
|---|---|
| `ofdm` | `mu`、`n_rb`、`n_fft`（0 = 自动）、`n_sym`、`extended_cp` |
| `modulation` | `qam`、`bit_order` |
| `sweep` | `snr_start_db` / `snr_stop_db` / `snr_step_db` |
| `stop` | `target_errors`、`max_bits`、`min_slots` |
| 顶层 | `name`、`seed`、`rnti`、`threads`、`code_rate`、`dmrs_l0` |
| `channel`（`pdsch_tdl`） | `type`（awgn/epa/eva/etu/tdl_a）、`doppler_hz`、`delay_spread_ns`、`fade_mode` |
| `mimo`（`pdsch_mimo`） | 见上表 |

注意：`--sim` 需要显式指定（`ofdm_awgn` 除外，它是默认值）。配置里的 `sim.type` 字段目前不参与分派。

---

## 5. 报告输出

每次仿真在 `--out` 目录下写出三个同名文件（`<name>.csv` / `.html` / `.json`），并在终端打印表格与耗时。

```powershell
.\bin\phy_sim.exe --sim pdsch_tdl --config configs\nr_pdsch_dmrs_tdl_epa_16qam.json --out results
# outputs: results\nr_pdsch_dmrs_tdl_epa_16qam.csv
#          results\nr_pdsch_dmrs_tdl_epa_16qam.html
#          results\nr_pdsch_dmrs_tdl_epa_16qam.json
```

- `.csv`：首行为 `# sim_type=...,name=...` 元信息，随后是 `snr_db,ber_sim,ber_theory,errors,bits`，便于重新绘图或二次计算。
- `.html`：内嵌 SVG 曲线的单文件报告，浏览器直接打开即可，无前端依赖。
- `.json`：机器可读汇总；`metrics` 对象含 MCS/CQI/PMI/RI 等扩展字段（如 `--sim pdsch_mimo`）。

`results/` 不入库（见 `.gitignore`）。

### 5.1 曲线对比工具（M6）

`phy_conformance` 把仿真报告与外部参考 CSV 对比，默认目标 BLER 0.1、容差 0.3 dB，退出码 0 = 通过、1 = 不通过、2 = 参数错误：

```powershell
.\bin\phy_conformance.exe --sim results\nr_pdsch_coded_awgn_16qam.json --ref tools\data\conformance\awgn_qpsk_theory.csv --target 0.1 --tol 0.3 --out results\compare.json
```

参考曲线格式为 `snr_db,bler`（注释与表头会被忽略）。当前内置的是解析 AWGN QPSK 基线；外部完整 RMC/FRC 曲线 CSV 可直接接入。

对于 3GPP 性能表中的**单点门限**，使用 `--anchor` 模式（70% 吞吐按 BLER≤0.30 比较）：

```powershell
.\bin\phy_conformance.exe --sim results\my_frc.json `
  --ref tools\data\conformance\nr_fr1_pdsch_frc_anchors.csv `
  --anchor --tol 0.3 --out results\frc_anchor.json
```

仓库自带的 NR/LTE FRC 门限 CSV 带公开来源与免责声明；正式一致性仍以授权的 ETSI/3GPP 原文为准。详见 `docs/CONFORMANCE.md`。

---

## 6. Web 仪表盘

`phy_web` 是零依赖的 C++ 内置 HTTP 服务 + 原生 JS 单页，提供结果列表、SVG 多曲线对比与表格。

```powershell
.\bin\phy_web.exe --port 8080 --web-root web
# 浏览器打开 http://127.0.0.1:8080
```

- `/api/results` 读取 `results/*.json`，前端每 5 秒自动刷新。
- `/api/result?name=<file>` 只允许读取 `results/` 下的 `.json`，路径穿越请求返回 400。
- 仪表盘没有鉴权，请仅在本地或可信网络内使用。

---

## 7. 离线重生成数据表（可选）

构建与测试**不需要** Python 或 MATLAB；源 CSV 与生成的头文件都已提交。只有在改动表格源数据时才需要重生成：

```powershell
python tools\gen_nr_tables.py --check    # 校验生成的头文件与 CSV 是否一致
python tools\gen_ssb_tables.py --check
python tools\gen_lte_qpp.py --check
# 去掉 --check 即从仓库内 CSV 重新生成对应头文件
python tools\gen_nr_tables.py
```

三个生成器使用仓库相对路径，可从任意目录调用。`tools\*.m` 是历史 MATLAB 参考脚本，仅用于重新生成对照数据，不参与构建。

---

## 8. 常见问题

**Q：PowerShell 提示 `g++ not found`。**
A：安装 MSYS2 UCRT64，把 `D:\msys64\ucrt64\bin` 加入 `PATH`（g++ ≥ 13），重开终端。

**Q：报 `occupied subcarriers exceed FFT size`。**
A：`--fft` 小于 `12 × --rb`。把 `--fft` 设为 0 自动取下一个 2 的幂，或减小 `--rb`。

**Q：仿真太慢。**
A：加 `--threads 4`（或 `--threads 0` 用全部核心）。每个时隙独立派生种子，结果与线程数无关；也可用 `PHY_SIM_THREADS=4` 固定并发。

**Q：相同参数两次运行的结果不一致？**
A：检查是否显式固定了 `--seed`；默认种子为 20240501，但不同配置/CLI 覆盖会得到不同结果。线程数不会改变结果。

**Q：曲线在高 SNR 处只有十几个点，统计不可靠。**
A：这是提前停止条件（达到 `target_errors` 或 `max_bits`）的正常表现；增大 `stop.max_bits` / `stop.min_slots` 可让每点积累更多样本。衰落信道下尤其注意 `min_slots`。

**Q：没有 MATLAB 能跑测试吗？能重生成表吗？**
A：都能。参考数据是提交的 CSV 文本文件，测试离线可跑；表重生成只需 Python 3（第 7 节）。

**Q：CMake 与 `build.ps1` 冲突吗？**
A：不冲突，二者并存。`build.ps1` 产物在 `bin\`，CMake 产物在 `build\bin\`。

**Q：某个标准细节看起来和真实基站不一致。**
A：先查 `docs/KNOWN_ISSUES.md`。例如 M5 的码本与 CSI 就是明确的已知边界；不要回环测试自洽就当作符合标准。
