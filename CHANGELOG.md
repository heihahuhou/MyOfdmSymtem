# Changelog

所有对用户可见的变更都记录在此。版本号遵循 `主.次.修订`：里程碑完成升"次"位，同一里程碑内的修复升"修订"位。每个版本对应一个 git tag，便于回退。

## [1.1.0] — 2026-12-03（M5/M6 升级：多端口 DM-RS CSI、38.214 Type I 码本、FRC 门限 ✅）

### 新增
- **多端口 DM-RS 非理想 CSI**：`phy/mimo/dmrs_est.h`，1/2/4/8 端口 Type 1 单符号 DM-RS 导频、CDM/OCC 分离、参数化四抽头 LS 信道估计；`pdsch_mimo` 默认走 DM-RS 估计，`--csi ideal` 保留理想 CSI 对照，报告新增 `dmrs_mse`。
- **38.214 Type I 单面板双极化码本**：支持 1/2/4/8 端口、1–4 层、i1/i2 PMI 解码与 4x1/2x2 面板；默认 CSI/预编码切换到 Type I，原 DFT 码本保留为 `dft_*`。
- **FRC 单点门限**：`phy_conformance --anchor` 与两份带来源标注的 CSV（TS 38.101-4 Table 5.2.2.1.1-3、TS 36.101 Table 8.2.1.4.2-2）；明确区分“权威单点门限”和“完整曲线”。
- `configs/nr_pdsch_mimo_2x2.json` 增加 `csi`/`n_id`，并新增 `nr_pdsch_mimo_2x2_ideal_csi.json` 对照配置。

### 修复
- MIMO Rayleigh 信道从逐子载波独立改为四抽头频率相关模型，使 DM-RS 的 RB/抽头估计假设成立。
- 8 端口 DM-RS 的组内 OCC 索引映射修正，消除端口 4/5 与 0/1 的串扰。
- 2 端口 Type I rank-1/rank-2 码字按协议表修正；码本列范数统一为 1，与 `precode_symbol` 的 1/sqrt(layers) 约定一致。
- 新增 CSV 去除 UTF-8 BOM，避免参考曲线解析器把首行注释当数据。

### 验证
- **119 cases, 0 failed, 0 assertions failed**（新增 7 项：DM-RS 无噪/噪声/链路对照、Type I 2 端口码字/8 端口面板正交/PMI 解码、FRC anchor 文件与比较）。
- 4T4R/8T8R Type I PMI 自动搜索链路冒烟通过；20 dB 2×2 DM-RS CSI 的 MSE≈0.0016。
- `phy_conformance --anchor` 端到端 PASS，输出 JSON 摘要。

### 边界
- FRC 参考文件是公开可核验的**单点性能门限**，不是完整 RMC/FRC BLER 曲线；正式一致仍须以授权的 38.141/36.141/38.101-4/36.101 原文为准。
- DM-RS 估计限定 type 1 单符号、1/2/4/8 端口；Type I 码本限定单面板 codebookMode 1、1–4 层。

## [1.0.0] — 2026-12-03（M6–M9 完成：一致性基准、Web、AI-PHY、发布 ✅）

### 新增
- **M6**：`phy/conformance` + `phy_conformance` 曲线对比工具；解析 AWGN QPSK 参考 CSV 与离线生成器；`tools/bench.py` 吞吐/实时性基准；关键链路补齐 `throughput_mbps`。
- **M7**：零依赖 `phy_web` HTTP 服务器与原生 JS 单页仪表盘，支持 `results/*.json` 列表、SVG 多曲线对比、路径穿越防护；两套构建已加入 `phy_web` 目标。
- **M8**：`phy::ai` Module/Tensor/零依赖 MLP + 神经信道估计任务；合成数据训练与线性插值基线对比；CSV 导出脚本。
- **M9**：MIT `LICENSE`、多阶段 `Dockerfile`、`.dockerignore`、`docs/USER_GUIDE.md`、`docs/API.md`、`docs/RELEASE.md`、`docs/CONFORMANCE.md`。
- `SweepResult::metrics` 扩展字段进入 JSON 报告，供仪表盘与一致性工具复用。

### 修复
- MinGW 下 `file_time_type` 与 `system_clock` epoch 不兼容导致 Web 模块编译失败：改用双时钟“现在”锚点换算。
- Windows 链接增加 `ws2_32`，保证 HTTP 服务器与所有工具可执行文件正常链接。
- AI 任务包装器的 `Mlp` 成员改为构造期初始化，消除默认构造函数错误。

### 验证
- `build.ps1 -All` 与 CMake/MinGW Makefiles 两条路径均构建成功；CTest 全绿。
- **112 cases, 0 failed, 0 assertions failed**。
- `ofdm_awgn` vs 解析 QPSK 基线：目标 BER=1e-3 处 SNR gap **+0.015 dB**。
- `phy_web` 本地冒烟：`/` 与 `/app.js` 返回 200，`/api/results` 返回报告列表，路径穿越请求返回 400。
- `tools/bench.py` 输出三组链路的 elapsed/throughput JSON 与 Markdown 报告。

### 边界
- RMC/FRC 权威参考曲线、完整 38.214 Type I 码本、多端口 DM-RS 非理想 CSI、Web 鉴权与 ONNX 后端尚未实现，详见 `docs/KNOWN_ISSUES.md`。

## [0.8.0] — 2026-12-03（M5：MIMO + 链路自适应 ✅）

### 新增
- `include/phy/mimo/` + `src/mimo/`：复数矩阵原语、DFT 基线码本、层映射/预编码、容量驱动的 PMI/RI/CQI、CQI→MCS AMC、快照干扰模型。
- `phy_sim --sim pdsch_mimo`：2×2 LDPC 编码空间复用链路（Rayleigh/AWGN、ZF 接收、逐层有效噪声 LLR），支持 `--n-tx/--n-rx/--layers/--pmi/--amc/--sir-db/--tx-power-db` 与 `configs/nr_pdsch_mimo_2x2.json`。
- `SweepResult::metrics`：机器可读的 MCS/CQI/PMI/RI 等扩展字段，已写入 JSON 报告。

### 验证
- 新增 7 个 M5 测试（矩阵求逆、码本正交、功率守恒、CSI/AMC 单调性、干扰可复现、AWGN 干净链路与线程无关、AMC 随 SNR 升阶）。
- **107 cases, 0 failed, 0 assertions failed**。

### 边界
- 当前码本为 DFT 基线，不是完整 38.214 Type I 双极化表；MIMO 接收端使用理想 CSI（多端口 DM-RS 估计待补），已记入 `docs/KNOWN_ISSUES.md`。

## [0.7.3] — 2026-11-24（M4 收尾：PDCCH REG 映射完全对齐 ✅）

### 新增
- **`lte_pdcch_reg_indices`**（36.211 §6.8.5 + §6.7.4 + §6.9.5）：完整的控制区 REG 映射。
  - REG 按 §6.2.4 构建（symbol 0 每 RB 2 个、含 CRS 的 6 子载波窗口；symbol 1+ 每 RB 3 个）。
  - PCFICH 4 个 REG 用 §6.7.4 精确锚点公式（6 的倍数）。
  - PHICH 3·N_group 个 REG 用 §6.9.5 精确公式（排除 PCFICH 后计数）。
  - 32 列子块交织器（Table 5.1.4-2，P(0)=1）+ N_cell_id 循环移位。
  - `--sim lte_pdcch` 链路改用真实映射（此前为简化连续 CCE→REG）。

### 修复（解开 M4 唯一遗留项）
- **PCFICH/PHICH 精确位置**：此前的"均匀间隔公式"猜错，根因是三个口径错误——PCFICH 锚点是 6 的倍数（非 v_shift 偏移）、PHICH 在"排除 PCFICH 后"的 REG 列表里计数、`N_group = ceil(Ng·N_RB/8)`（Ng=1/6 时 25RB 仅 1 组而非 4 组）。

### 验证
- 新增 `lte_pdcch_reg_mapping_matches_matlab`：对 `ltePCFICHIndices`/`ltePHICHIndices` 参考子载波位置 **0 失配**（PCFICH 25/103/175/253、PHICH 73/169/277）；free REG = 43（172 RE）与 `lte_pdcch_reg_ref.txt` 一致。
- **78 cases, 0 failed**。

## [0.7.2] — 2026-11-10（M4 收尾：PUCCH1 完成 + PDCCH REG 破解）

> 注：0.5.3 → 0.7.2 之间未按版本逐一记录条目，此处合并补录。

### 新增
- **LTE PUCCH format 1/1a/1b**（`phy::lte`，v0.6.1 / v0.6.2）：逐比特对齐 `ltePUCCH1`。
  - 每符号循环移位结构：`n_cs = (n1 × DeltaShift) mod 12`、`orth0 = floor(n1/12) mod 3`、`orth1 = floor(n1/4) mod 3`（抽样 144 组归纳，见 `docs/LTE_PUCCH_NOTES.md`）。
  - 小区专用循环移位：`c_init = N_ID`（v0.5.6 定位根因）。

### 破解（PDCCH REG 集合，v0.5.5 → v0.7.1）
- PHICH 多组缺口真相：组索引只决定 12 个符号映射到哪 3 个 REG，不改变符号本身（v0.5.4）。
- REG 集合算术验证：`300 − 100(4端口CRS) − 16(PCFICH) − 12(PHICH) = 172 RE = 43 REG`（v0.6.3）。
- PCFICH/PHICH 精确子载波位置与归属已从参考数据提取（v0.6.4 / v0.7.1）。
- **仍未解**：REG 编号口径与 32 列子块交织器（36.211 §6.8.5.2），是 M4 唯一遗留项。

### 文档
- `docs/STATUS.md`：M0–M4 遗留工作全量盘点（20 项 / 5 类，v0.7.0 / v0.7.2）。

## [0.5.2] — 2024（M4: LTE PRACH）

### 新增
- **LTE 随机接入前导**（`phy::lte`，36.211 5.7）：
  - `lte_prach_format`：格式 0-4 表（N_ZC = 839/139、波形长度、子帧数），**与 `ltePRACH` 上报的长度逐项对齐**（7680/15360/15360/23040/7680）
  - `lte_prach_preamble`：ZC 前导 `x_u(n) = exp(-jπu·n(n+1)/N_ZC)` + 循环移位
  - `lte_prach_detect`：频域相关检测（与 NR PRACH 同一套结构）

### 验证
- 格式表 5 项与 `ltePRACH` 一致
- 前导单位功率、检测对 cv ∈ {0,7,30,100} 全部正确
- 75 cases, 0 failed

### 未实现
- 逻辑根序列索引表（36.211 Table 5.7.2-4，838 项）与 N_CS 配置表：目前直接给定 ZC 根索引 u，未经逻辑索引查表
- 前导到 OFDM 栅格的映射（1.25 kHz 子载波间隔、6 RB 带宽）

## [0.5.1] — 2024（M4: PUCCH1 资源映射表）

- 抽样 144 组（DeltaShift 1/2/3 × ridx 0..47），归纳出 `n_cs = (n1×DeltaShift) mod 12`、`orth0 = floor(n1/12) mod 3`、`orth1 = floor(n1/4) mod 3`。未实现，详见 `docs/LTE_PUCCH_NOTES.md`。

## [0.5.0] — 2024（M4: PUCCH 设计笔记）

- 建立 PUCCH 侦察笔记与参考数据。

## [0.4.10] — 2024（M4: LTE group hopping 缺口解决）

### 修复
- **group hopping 的 c_init 用错**：应为 `c_init = floor(N_ID/30)`，我误用了序列跳变/循环移位跳变的 `floor(N_ID/30)·2^5 + f_ss`。
- 三个跳变各有不同 c_init 与比特索引，此前把 `n_PRS` 的 `8·N_symb·n_s` 步进误套到了 group hopping 上。

| 跳变 | c_init | 比特索引 |
|---|---|---|
| group hopping `f_gh` | `floor(N_ID/30)` | `8·n_s` |
| sequence hopping `v` | `floor(N_ID/30)·2^5 + f_ss` | `n_s` |
| cyclic shift `n_PRS` | `floor(N_ID/30)·2^5 + f_ss` | `8·N_symb·n_s`（= 56·n_s） |

### 验证
- **`lte_pusch_dmrs` 对全部 6 组参考配置 0 失配**（Hopping=Off/Group/Sequence，N_RB=6/15/25），对比 `ltePUSCHDRS`。
- 74 cases, 0 failed；PUSCH BLER 回归无变化（2dB 0.40 → 5dB 起 0）。

## [0.4.9] — 2024（M4: group hopping 范围缩小）

- 建出 `f_gh(floor(N_ID/30))` 完整 17 项表，确认 `f_gh` 与 `f_ss` 无关，排除规范字面公式。此阶段的排查结论在 0.4.10 中被彻底解决。

## [0.4.8] — 2024（M4: LTE 上行 n_PRS 循环移位跳变解决）

### 修复
- 用 90 个小区 ID 的 `info.NCS` 反查，发现 `c_init = floor(N_ID/30)·2^5 + f_ss` 正确、slot 0 全对；slot 1 的比特偏移为 **56**（= `8·N_symb·n_s`，N_symb=7），而非字面的 `8·n_s`。subframe=1（绝对时隙 2/3）验证得 112/168，共 **120 组**全部命中。
- `n1_DMRS` 须查 Table 5.5.2.1.1-1（`0,2,3,4,6,8,9,10`），不能直接用 CyclicShift 字段。

### 验证
- 6 组参考配置中 5 组 0 失配（当时 group hopping 尚未解决）。

## [0.4.7] — 2024（M4: PHICH 缺口范围缩小）

- 发现 group 1 输出恒定 `(-1-j)/√2`、不随 n_seq/hi 变化，据此**纠正了此前"组 1 公式错"的判断**：真实原因是 `ltePHICH(ENB, HISET)` 返回整个控制区全部 PHICH 资源的合并符号，单行 HISET 的其余资源停在默认值。正确用法需配合 `ltePHICHInfo` 取布局后切片。

## [0.4.6] — 2024（M4: PBCH 资源映射缺口解决）

### 修复
- **PBCH 资源映射的 4:1 疑点解开**：`lteBCH` 的 1920 比特其实是 **120 比特卷积码的 16 次完整重复**（检查周期性发现周期 120 处 100% 相同）。物理层只需 240 RE × 2 = 480 比特（4 次重复），与 `ltePBCHIndices` 的 240 RE 完全自洽。

### 新增
- **`lte_pbch_indices`**（36.211 6.6.4）：4 个符号（常规 CP 为 l=7..10）× 中心 72 子载波，**排除 4 端口的全部 CRS 位置**（UE 未知端口数）——含 CRS 的符号里 `k ≡ N_ID mod 3` 被剔除（72→48），无 CRS 的符号保留 72；合计 48+48+72+72 = 240。

### 验证
- **与 `ltePBCHIndices` 0 失配**：25RB/NID=42/1端口、25RB/NID=0/2端口、6RB/NID=7/1端口、50RB/NID=500/4端口 共 4 组。
- 顺带确认：`ltePBCHIndices` 返回 `NRE × CellRefP` 矩阵（1/2/4 端口 → 240/480/960 行）。
- 74 cases, 0 failed。

## [0.4.5] — 2024（M4: LTE PDCCH 完整链路 + 盲检）

### 新增
- **LTE PDCCH 链路**（`--sim lte_pdcch`）：DCI → CRC16+RNTI → 咬尾卷积码 → 速率匹配 → 加扰 → QPSK → REG 映射（控制区，排除 CRS）→ CP-OFDM → 信道 → CRS 估计/平滑/插值 → 均衡 → 软解调 → 解扰 → **跨聚合等级 {1,2,4,8} 盲检**。

### 验证
- 25 RB / CFI=2 / AL=4 / DCI 27 bit / 15 CCE：miss **100%(-6dB) → 42%(-3dB) → 0% (0dB)**。
- 74 cases, 0 failed。

### ⚠️ 映射简化（已记录）
- CCE→REG 用**连续映射**（CCE j 占 REG 9j..9j+8）。标准 36.211 6.8.5.2 还要过 32 列子块交织器，且 PDCCH 的资源集要排除 PCFICH/PHICH。
- 已取得精确参考 `lte_pdcch_reg_ref.txt`（25RB/CFI=1 → 172 RE = 43 REG）供后续对账。

## [0.4.4] — 2024（M4: LTE PHICH，组 0）

### 新增
- **PHICH 符号生成**（`lte_phich`，36.211 6.9）：HI → 3 次重复 → 加扰 → BPSK → 正交扩频（长度 4）。

### 验证
- **组 0 与 `ltePHICH` 完全一致**：hi=0/1 × n_seq=0/1/3 共 6 组配置，12 个符号全对。
- Table 6.9.3-1 的 4 个正交序列全部被覆盖验证。
- 73 cases, 0 failed。

### ⚠️ 限制
- **只支持 PHICH 组 0**。组 1 的符号穷举 `n_s × n_orth` 均无匹配，说明组索引还影响符号的相对位置（疑与 36.211 6.9.5 的资源组对齐有关）。`lte_phich` 对 `n_group != 0` **抛异常**而非返回错误序列。已记入 `KNOWN_ISSUES.md`。

## [0.4.3] — 2024（M4: LTE PBCH 传输信道）

### 新增
- **PBCH 传输信道处理**（`lte_bch_encode` / `lte_bch_decode`，36.212 5.3.1）：
  MIB(24) → CRC16（按天线端口掩码）→ 咬尾卷积码（1/3）→ 速率匹配到 1920 比特。
- `lte_bch_crc_mask`：端口 1/2/4 → 0x0000 / 0xFFFF / 0x5555（36.212 5.3.1.1）。

### 验证
- **与 `lteBCH` 逐比特一致：0/1920**，覆盖 1/2/4 天线端口三组配置。
- 编解码回环正确；**错误的天线端口假设必被掩码 CRC 拒绝**（这正是 UE 盲检端口数的机制）。
- 72 cases, 0 failed。

### ⚠️ 未解决
- **PBCH 物理层 RE 映射未对账**：`lteBCH` 的 1920 比特对应 `ltePBCH` 的 960 个 QPSK 符号，但 `ltePBCHIndices` 只给出 240 个 RE（4:1），无法直接映射。已记入 `KNOWN_ISSUES.md`，附排查方向。物理层映射暂不实现，避免做出可能错误的实现。

## [0.4.2] — 2024（M4: LTE PDCCH / DCI + PCFICH）

### 新增
- **DCI 处理**（`lte_dci_encode` / `lte_dci_decode`，36.212 5.3.3）：CRC16 + RNTI 掩码（MSB 优先）→ 咬尾卷积码（rate 1/3）→ 速率匹配到 `72·2^PDCCHFormat`。
- **PDCCH 加扰**（36.211 6.8.5）：`c_init = ⌊n_s/2⌋·2^9 + N_ID`。
- **PCFICH**（36.212 5.3.4 + 36.211 6.7）：CFI(1..3) → 32 bit 码字 → 加扰 → QPSK，16 个符号。

### 修复
- **PCFICH 加扰初始化与 PDCCH 不同**：应为 `c_init = (⌊n_s/2⌋+1)·(2·N_ID+1)·2^9 + N_ID`，我最初直接复用了 PDCCH 的公式。CFI 码字表是对的（`cwMism=0`），只有符号全错——又是"结构性正确、常量化错误"的一类。

### 验证
- **DCI 编码与 `lteDCIEncode` 逐比特一致**：5 组（K=12/20/27/43/55，RNTI=0/1/4660/12345/65535，OUTLEN=72/144/288/576）。
- **PCFICH 与 `ltePCFICH` 一致**：CFI=1/2/3 的 32 bit 码字与 16 个 QPSK 符号全对。
- DCI 编解码回环：正确 RNTI 还原、错误 RNTI 必被掩码 CRC 拒绝。
- 71 cases, 0 failed。

## [0.4.1] — 2024（M4: LTE 上行 SC-FDMA + PUSCH）

### 新增
- **LTE 上行（`phy::lte`）**：
  - `lte_scfdma_nfft`：`Nfft` = 最小 2 的幂 ≥ `12·N_RB/0.85`（带宽占用 ≤85%）
  - `lte_ul_sequence`：ZC 基序列 `q = ⌊N_ZC(u+1)/31 + 0.5⌋ + v`（**带四舍五入**）+ 循环移位
  - `lte_pusch_dmrs`：两时隙 DM-RS（`n1_DMRS` 取自 36.211 Table 5.5.2.1.1-1）
  - `lte_pusch_scramble` / 解扰
- **LTE PUSCH 链路**（`--sim lte_pusch`）：SC-FDMA（DFT 扩展）端到端，含 ZC DM-RS 估计、频域均衡 + IDFT 反扩展。

### 修复（重要，两条链路共同收益 2~7 dB）
- **信道估计缺频域平滑**。未平滑的 LS 估计每个 RE 都带满额估计噪声，在 16QAM 工作点代价极大：PUSCH 阈值从 ~10 dB 降到 ~3 dB，PDSCH 从 4 dB 降到 2 dB。

### 验证
- **ZC 基序列 + 循环移位与 `ltePUSCHDRS` 一致**：6 组配置（N_RB=6/15/25、含 group/sequence hopping 场景），以参考给出的 u/v/n_cs 直接喂入，0 失配。
- 67 cases, 0 failed。
- **PDSCH AWGN**（25RB 16QAM TBS=2216）：0 dB → 1.00，≥2 dB → 0（平滑前需 4 dB）。
- **PUSCH AWGN**：2 dB → 0.40，≥4 dB → 0。
- **PUSCH EPA**（5 Hz, 300 ns）：2/6 dB → 1.00，≥10 dB → 0。

### ⚠️ 未实现
- **循环移位跳变（n_PRS）**：反查发现其 c_init 与 `N_ID` 无简单关系（多候选），暂用 `n_cs = n1 + n2`。已记录于 `docs/KNOWN_ISSUES.md`。影响与真实基站的 DM-RS 一致性，不影响链路自身性能评估。

## [0.4.0] — 2024（M4: LTE 帧结构 + OFDM + PDSCH 端到端链路）

### 新增
- **LTE 帧结构 / CP-OFDM**（`phy::lte`）：15 kHz 单 numerology、带宽→FFT 映射（6/15/25/50/75/100 RB）、常规 CP（每时隙首符号 160，其余 144 采样）与扩展 CP（512）；资源栅格调制/解调。**与 `lteOFDMInfo` 全部 12 组配置逐项一致**（Nfft / 采样率 / CP 长度序列）。
- **CRS（小区专用参考信号，端口 0）**：位置与序列。**与 `lteCellRS` 完全一致**（索引 + 符号，5 组配置）。
- **PDSCH RE 映射**：排除控制区与 CRS；**PDSCH 加扰**（`c_init = n_RNTI·2^14 + q·2^13 + ⌊n_s/2⌋`）。
- **LTE PDSCH 端到端链路**（`--sim lte_pdsch`）：TB → CRC24A → 分段 → Turbo → 速率匹配 → 加扰 → QAM → RE 映射(+CRS) → CP-OFDM → 信道 → CRS 估计/插值 → 均衡 → 软解调 → 解扰 → 速率恢复 → Turbo 译码 → CRC → BLER。
- **`lte_rate_recover_turbo` / `lte_rate_recover_conv`**：速率匹配的严格逆过程（按同一缓冲区索引散列 LLR）。

### 修复
- **CRS 序列索引缺少 `m′ = m + N_RB^max,DL − N_RB^DL` 偏移**（36.211 6.10.1.2）。漏掉后 RE 位置仍然正确（因为位置只依赖 k），但序列值全错——这类"位置对、数值错"的 bug 很难靠端到端指标发现，必须逐符号对照。
- **Turbo 子块长度用错**：速率恢复与三路 LLR 数组应按 `K+4`（含 4 个尾比特）处理，误用 K 导致 BLER 恒为 1。

### 验证
- 65 cases, 0 failed（新增 LTE OFDM 参数、OFDM 回环、CRS 对照、PDSCH RE 映射 4 项）。
- **AWGN BLER**（25RB, 16QAM, TBS=2216, 码率≈0.50）：2 dB → 1.00，3 dB → 0.63，≥4 dB → 0。
- **EPA 衰落**（5 Hz, 300 ns）：4/8 dB → 1.00，≥12 dB → 0。

## [0.3.2] — 2024（M4: LTE 编码层全部逐比特对齐 ✅）

### 修复
**卷积码速率匹配**与 `lteRateMatchConvolutional` **0/420 比特差异**（8 组用例）。根因：卷积码的列置换是 **`P[j] XOR 1`**（翻转最低位），不是加减 1。之前的 ±1 假设只在 `P[j]` 为偶数时成立，导致一半的列错位。

定位方法：先用无填充场景（Kp=1024 = 32×32）做探针，排除填充干扰；提取每列的偏移剖面，发现 `delta` 恰好是 `+1,+1,...,+1,-1,...,-1` 两组各 16 个——对照 `P` 的前 16 项全偶、后 16 项全奇，立刻认出这是 LSB 翻转而非加法。

### 新增
- `turbo_encode` 对 `lteTurboEncode` 的逐比特验证（K=40/6144）。
- 卷积参考用例扩充到 8 组（K=6…309，E=12…800，含边界）。

### 验证
- **61 cases, 0 failed**
- LTE 编码层三项全部与 LTE Toolbox 逐比特一致：分段（7 组 B）、Turbo 速率匹配（0/38076）、卷积速率匹配（0/420）、Turbo 编码（K=40/6144）
- `docs/KNOWN_ISSUES.md` 更新：LTE 速率匹配一项标记为已解决，并沉淀探针方法论

## [0.3.1] — 2024（M4: LTE Turbo 速率匹配完全对齐 ✅）

### 修复（关键）
`lte_rate_match_turbo` 与 `lteRateMatchTurbo` **0/38076 比特差异**。三个根因，全部通过**二进制签名探针**（`tools/probe_lte_rm_binary.m`）反推确认，而非猜测：

1. **哑元 `<NULL>` 填充在缓冲区前端**（`y_k = <NULL> for k < N_D`），不是末尾。这是最大的一处偏差。
2. **子块 2 的索引 +1**（子块 0/1 相同），即 0/0/+1 —— 我最初猜的是 0/+1/+2。
3. **`k0` 必须在未压缩缓冲区（长度 `K_w = 3·K_Π`）上计算**，然后读数时跳过 `<NULL>` 自然压缩；直接压缩后再算 `k0` 会在有填充时错位。

探针方法：令输入 `in[i] = i 的第 r 位`，跑 12 次，从输出的 12 位签名唯一识别每个位置（注意 3072 位置需 12 位，最初用 11 位导致 `mod 2048` 混叠，浪费了一轮排查）。

### 验证
- `lte_segmentation_matches_matlab`：B=40/1000/6144/6145/10000/40000/75376 全对
- `lte_ratematch_turbo_matches_matlab`：K=132/3072/6144 × rv=0/1/2/3 **全部 0 失配**
- 60 cases, 0 failed

### ⚠️ 剩余缺口
- **卷积码速率匹配**仍未完全对齐（95/420 比特）。已确定：三流均 +1 偏移、比特收集为顺序（非交织）。剩余差异在尾部/边界，记录于 `docs/KNOWN_ISSUES.md`。
- 影响 LTE PBCH/PDCCH/PCFICH/PHICH，**不影响** PDSCH/PUSCH。

## [0.3.0] — 2024（M4 启动：LTE 码块分段 ✅ / 速率匹配 ❌ 未对齐）

### 新增
- **LTE 码块分段**（`lte_seg_info` / `lte_segment` / `lte_desegment`，36.212 5.1.2）：最大 6144、合法 K 表取自 `lte_qpp.h`、`C₋ = ⌊(C·K₊ − B′)/(K₊ − K₋)⌋`、K₋ 块在前、填充位（-1）仅在第 0 块、分段时每块追加 CRC24B。
- `tools/gen_lte_ref.m`：用已授权的 LTE Toolbox 生成 4 组参考数据（分段/速率匹配/卷积速率匹配/Turbo 编码）。
- **`docs/KNOWN_ISSUES.md`**：显式记录未通过验证的项，避免"看似实现实则不可信"。

### 验证
- **LTE 分段与 `lteCodeBlockSegment` 逐比特一致**：B=40/1000/6144/6145/10000/40000/75376，块数、块长、填充位位置、CRC24B 全部吻合；反解回环正确。
- 59 cases, 0 failed。

### ❌ 已知缺口（不阻塞提交，但阻塞 LTE 链路）
- **LTE Turbo/卷积速率匹配未与 MATLAB 对齐**（约 16% 比特不同）。已用单位脉冲反推出发射顺序，与实现相比差异呈 3~4 元素成组的规律，说明子块交织的读写顺序或填充位置仍有偏差。证据存于 `tools/data/lte_ref/impulse_full.txt`，分析过程记录在 KNOWN_ISSUES.md。
- 该测试已降级为**诊断**（只断言输出长度），不会伪造通过。

## [0.2.9] — 2024（M3: PRACH，M3 主线闭环）

### 新增
- **PRACH 前导与检测**（38.211 6.3.3）：长前导 L_RA=839（format 0-3）与短前导 L_RA=139（format A/B/C）；前导 = ZC 根序列的循环移位。
- **频域相关检测**：用参考**频谱**的共轭相乘再 IDFT，峰位置编码 (循环移位 − 定时偏移)；分解为 `cv_idx` + `ta_samples`。
- 新增 `prach_preamble` / `prach_detect` / `prach_format`。

### 修复
- 检测器最初用**时域** ZC 作为参考（应为参考频谱的共轭），完全无法出具峰值；修正后干净/含噪场景均 100% 正确。

### 验证
- 57 cases, 0 failed。
- 干净检测：cv_idx ∈ {0,1,2,5,17} 全对，ta≈0。
- 定时提前：cv_idx ∈ {0,3,11} × ta ∈ {0,4,7} 全对（**注意无模糊窗口为 ±n_cs/2 = ±7**，超出会与相邻移位置换——PRACH 固有性质，需 N_CS 大于小区最大往返时延）。
- 含噪检测：短前导 139、10 dB SNR、8/8 正确。

### 里程碑状态
- **M3 NR 物理信道主线完成**：PDSCH/PUSCH/PDCCH/PUCCH2/PBCH/SSB/PRACH 全部就位。
- 余下可选项：PUCCH format 0/1/3/4、UCI 分段、PRACH 限制集、PDCCH REG 交织、Polar SCL。

## [0.2.8] — 2024（M3: UCI 编码 + PUCCH format 2）

### 新增
- **UCI 编码/解码**（`nr::uci_encode` / `uci_decode`，38.212 6.3）：A≥12 的 Polar 路径——CRC6（A≤19）/CRC11、Polar（上行参数 nMax=10、iIL=false）、速率匹配 + **三角交织**（38.212 5.4.1.3，`triangular_perm`）。
- **PUCCH format 2**（`pucch2_scramble` / `pucch2_descramble_llr` / `pucch2_dmrs`）：`c_init = n_RNTI·2^16 + n_ID`（38.211 6.3.2.5.1），DM-RS 每 RB 4 个（RE 1,4,7,10）。
- 测试框架升级：`[run ]` 行 + fflush，崩溃时能定位到具体用例。

### 修复
- `triangular_perm` 内层循环自增写成了 `++j`（应为 `++i`），导致只读取三角缓冲的第 0 行、置换长度只有 T。**由 `triangular_perm` 的双射性单元测试直接抓到**（提取函数原文隔离复现后定位到字符级）。

### 验证
- 54 cases, 0 failed（新增 `uci_triangular_perm_is_bijection`、`uci_encode_decode_roundtrip`、`pucch2_scrambling_and_dmrs`）。
- 覆盖 A=12/20/32/64/100 与 E=108/216/288/552/864；且断言"成功译码必返回正确比特"（无误报）。

### 待补
- PUCCH format 0/1（ZC 序列、序列选择）、format 3/4（DFT-s-OFDM + 正交覆盖码）
- UCI 分段路径（A≥360）

## [0.2.7] — 2024（M3: PDCCH 完整链路 + 盲检）

### 新增
- **PDCCH 资源映射**（38.211 7.3.2.2）：CORESET 内 REG = 1 RB × 1 symbol（time-first），1 CCE = 6 REG；每 REG 9 个数据 RE（子载波 0,2,3,4,6,7,8,10,11）+ 3 个 DM-RS RE（1,5,9）→ E = 108 bit/CCE。
- **PDCCH DM-RS**（每 REG 3 个 QPSK）。
- **PDCCH 链路仿真**（`--sim pdcch`）：DCI → 掩码 CRC + Polar + 速率匹配 → 加扰 → QPSK → REG 映射 → CP-OFDM → 信道 → DM-RS 估计/均衡 → 软解调 → 解扰 → **跨聚合等级 {1,2,4,8} 盲检**。

### 验证
- 51 cases, 0 failed（新增 `pdcch_re_mapping_and_dmrs`：RE 计数、DM-RS 与数据 RE 不相交、DM-RS 单位功率）。
- 盲检性能（AL=4, DCI 40bit, 24RB×2sym CORESET）：miss 98%(-6dB) → 50%(-3dB) → **0% (0dB)**，误检率 0%。
- 与 PBCH 自洽：PDCCH 码率 0.148 vs PBCH 0.065，理论差 3.6dB，实测阈值差约 1.5dB，量级合理。
- 已知余量：SC（非 SCL）译码 + 1/4 密度导频估计，约 5~7dB 潜力。

## [0.2.6] — 2024（CRC24C 修正 + PDCCH/DCI）

### 修复（重要）
- **CRC24C 生成多项式错误**：原用 `0xB2B9CB`，正确为 **`0xB2B117`**（依据 5G Toolbox `nrCRCEncode.m` 的多项式表核对）。此前 PBCH/PDCCH 的 CRC 与自己一致、与标准不一致，回环测试发现不了。其余 5 个多项式（CRC6/11/16/24A/24B）核对无误。
- 新增 `crc_matches_matlab_reference` 测试：6 个多项式 × 5 种长度共 30 组，逐比特对齐 MATLAB（`tools/gen_crc_ref.m` 复刻其位运算算法）。

### 新增
- **PDCCH / DCI 处理**（`nr::dci_encode` / `dci_decode` / `pdcch_scramble` / `pdcch_descramble_llr`）：
  - CRC24C 覆盖 `[1×24, DCI]` 前缀构造 + RNTI 掩码（对齐 `nrDCIEncode`），再 Polar(9, iIL) + 速率匹配。
  - 解码侧 Polar SC → 掩码 CRC 校验（错误 RNTI 必被拒绝）。
  - PDCCH 加扰 `c_init = n_RNTI*2^16 + n_ID`（38.211 7.3.2.3）。
- `dci_crc_matches_matlab_reference`：掩码 CRC 逐比特对齐 MATLAB（5 组，含 RNTI=0/1/4660/12345/65519）。

### 验证
- 50 cases, 0 failed。
- 待补：PDCCH CCE/REG 交织、PDCCH DM-RS、多聚合等级盲检仿真。

## [0.2.5] — 2024（Polar 译码器三处正确性修复 + SSB 全链路）

### 新增
- **SSB 全链路仿真**（`--sim ssb_full`）：BCH(MIB) → PBCH 加扰/QPSK → PSS+SSS+PBCH+DMRS 组装 240×4 SSB 网格 → CP-OFDM → 信道 → 小区搜索 → PBCH DM-RS 估计/均衡 → MIB 解码。
- `nr::pbch_re_indices`（3GPP 精确的 432 数据 RE + 144 DMRS RE 映射）、`nr::ssb_build`、`nr::pbch_descramble_llr`。

### 修复（Polar SC 译码器，合计约 15 dB 提升）
1. **补上 g 函数**：SC 递归第二半原本只用自身 LLR，未结合已译出的前半与 `e1 = enc(u1)`，每层丢一半信息。
2. **打孔位改为擦除**：puncturing 位置原本置 LLR=+∞（当作已知 0），正确应为 0（擦除）；否则 g 节点会把擦除放大成硬判决。
3. **f 节点改用精确式** `2·atanh(tanh(x/2)·tanh(y/2))`：min-sum 的 `sign·min(|x|,|y|)` 在小 LLR 时高估约 20 倍。

### 验证
- 46 cases, 0 failed（新增 `ssb_pbch_baseband_chain` 基带隔离测试）。
- **MIB 解码阈值从 ~+12 dB 降到 -3 dB Es/N0**；小区搜索 -8 dB 全对，SSB 小区搜索无回归。

## [0.2.4] — 2024（构建健壮性）

- `build.ps1` 把 g++ 的 stderr 重定向到文件，仅以退出码判定成败。此前 GCC 的 `-Warray-bounds` 误报会让 PowerShell 在 `$ErrorActionPreference='Stop'` 下中断构建。

## [0.2.3] — 2024（M3: PBCH / BCH）

### 新增
- **BCH 处理链**（38.212 7.1）：24bit MIB → 32bit payload（SFN 4bit / HRF / SSB 索引）→ Table 7.1.1-1 交织 → 加扰（PBCH PRBS，v 由 SFN LSB 携带）→ CRC24C → Polar(56, E=864) → 速率匹配。
- **BCH 解码**：Polar SC → CRC24C 校验 → 去加扰（v 从非加扰位读取）→ 去交织 → MIB。
- **PBCH 加扰**（38.211 7.3.3.1）与 **PBCH DM-RS**（38.211 7.4.1.4.1，144 个 QPSK，cinit 含 ibar_SSB）。
- `GoldSequence::advance` 支持子序列提取。

### 验证
- 45 cases, 0 failed。
- **BCH payload 与 MATLAB 逐比特对齐**（`tools/gen_bch_ref.m` 生成 4 组参考，含 L=4/8/64、不同 SFN/HRF/idx）。
- BCH 编→Polar 完美 LLR→译 回环，MIB 还原且 CRC24C 通过。

## [0.2.2] — 2024（M3: PSS/SSS + SSB 小区搜索）

### 新增
- **PSS / SSS 序列**（38.211 7.4.2.2/7.4.2.3）：127 长 BPSK 基序列由 `tools/gen_ssb_tables.py` 从 5G Toolbox `nrPSS.m`/`nrSSS.m` 精确提取，生成 `include/phy/nr/ssb_tables.h`。
- **SSB 网格映射**：`ssb_place_pss_sss` 把 PSS（符号 0）/SSS（符号 2）放到 127 个子载波窗口。
- **小区搜索**：`ssb_detect_cell_id` 用相关检测恢复 (N_ID1, N_ID2) → Ncellid（3×336 = 1008 个候选）。
- **新链路 `ssb_search`**：SSB 波形 → CP-OFDM → 信道 → AWGN → PSS/SSS 提取 → 小区搜索 → 检测失败率 vs SNR。

### 验证
- 42 cases, 0 failed（新增 `ssb_pss_sss_structure`、`ssb_cell_search_awgn`）。
- 检测性能：AWGN 下 -14dB 失败率 0.62 → -6dB 降到 0；EPA 衰落下 3dB 归零（127 长相关积分 ~21dB 增益，符合理论）。

## [0.2.1] — 2024（M3: PUSCH DFT-s-OFDM）

### 新增
- **PUSCH transform precoding（DFT-s-OFDM）**：`--transform-precoding 1` 或在 JSON 里 `"transform_precoding": true`。
  - 发射：QAM 符号 → 每符号 DFT（1/sqrt(M) 归一化）→ 映射子载波；DMRS 覆盖全部子载波。
  - 接收：逐子载波 MMSE 均衡 → IDFT（酉变换）→ 软解调，噪声方差取子载波平均。
  - `res.sim_type` 记为 `pusch_coded`。

### 修复
- transform precoding 路径最初漏了频域平滑，信道估计噪声未抑制导致 ~3-4dB 损失（8dB 时 BLER 仍为 1）。补上 `moving_average_frequency` 后与 PDSCH 持平（7.5dB BLER 0.51 vs PDSCH 0.62，因全子载波导频更密而略优）。

### 验证
- 40 cases, 0 failed；PDSCH 无回归（8dB BLER=0）。

## [0.2.0] — 2024（M2 信道编码族 + M3 PDSCH 链路）

### 新增
- **信道编码族（M2，全部完成）**
  - CRC 族：CRC24A/24B/24C、CRC16、CRC11、CRC6、CRC8（38.212/36.212）
  - NR LDPC 编码器（BG1/BG2，8 组移位集，逐比特对齐 MATLAB）+ 译码器（layered min-sum BP）
  - NR LDPC 速率匹配 / 速率恢复（循环缓冲 + RV k0 + 交织，38.212 5.4.2）
  - 码块分段 / 反分段（38.212 5.2.2，含 BG2 的 Kb 随 B 变化规则）
  - NR Polar 编/译码（CA-Polar + PC-Polar，SC 译码，逐比特对齐 MATLAB）
  - LTE Turbo 编/译码（QPP 交织 + max-log-MAP BCJR，逐比特对齐 MATLAB）
  - LTE 卷积码 + Viterbi（尾咬合 K=7，G0=133/G1=171/G2=165）
- **M3 NR PDSCH 编码链路**（`--sim pdsch_coded`）
  - TB → CRC24A → 分段 → LDPC → 速率匹配 → 加扰 → QAM → DMRS → OFDM → 信道 → 估计 → 软解调 → 逆过程 → BLER
  - HARQ 增量冗余软合并（多 RV + LLR 累积 + 早期终止）
- **数据表生成工具**（`tools/`）：从本机 5G Toolbox 磁盘文件提取 NR LDPC 基矩阵 / Polar 可靠度序列，从 lteTurboEncode 反解 LTE QPP 表

### 验证
- 单元测试：40 cases, 0 failed（含逐比特 MATLAB 对照与回环）
- PDSCH 编码链路：AWGN 悬崖 ~7.5dB Es/N0（rate-1/2 LDPC），EPA 衰落曲线光滑
- HARQ：7.5dB 处 BLER 0.58（无 HARQ）→ 0（1 次重传，avg_tx=1.65）

## [0.1.0] — 2024（M1 参考信号 + 信道估计 + TDL）

### 新增
- DMRS（PDSCH 配置类型 1 / comb-2）、TDL 信道引擎（EPA/EVA/ETU/TDL-A + 任意抽头表）
- LS → 频域平滑 → 线性插值 → 1-tap MMSE 均衡
- 新链路 `pdsch_tdl`（`--sim pdsch_tdl`）

### 修复
- 时域↔RE 噪声换算（加噪需除以 N_fft）
- Jakes 角度公式重复频率导致功率损失 ~14%（改用随机角度）

## [0.0.1] — 2024（M0 工程骨架）

### 新增
- 零依赖构建脚本 `build.ps1`、自研 FFT、QPSK/16/64/256QAM、Gold 序列、CP-OFDM
- 端到端 AWGN 链路 `ofdm_awgn`、CSV/JSON/HTML 报告（内置 SVG）
- 16 个单元测试
