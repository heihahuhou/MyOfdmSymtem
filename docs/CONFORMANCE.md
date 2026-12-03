# M6 一致性与性能基准

## 当前范围

M6 已建立**可复用的曲线对比框架**和**吞吐/实时性基准脚本**，但尚未内置 38.141 / 36.141 的 RMC/FRC 权威 BLER 参考曲线。当前仓库自带的参考数据是：

- `tools/data/conformance/awgn_qpsk_theory.csv`
  - 解析式无编码 QPSK AWGN BER：`Pb = Q(sqrt(SNR)) = 0.5 * erfc(sqrt(SNR_lin / 2))`
  - 这是一个数学锚定的等价基线，**不是 3GPP RMC/FRC 曲线**。
  - 由 `tools/gen_awgn_theory_ref.py` 生成，`--check` 可离线校验。

外部 RMC/FRC 参考数据可直接以同格式 CSV 提供，无需改代码。

## 参考 CSV 格式

```csv
# 以 # 开头的行是注释
snr_db,bler
0.00,1.000000e+00
1.00,7.830000e-01
...
```

- `snr_db`：SNR 点（dB）
- `bler`：目标 BLER/BER（0 会被夹到 `1e-12`，1 会被夹到 `1-1e-12`）

## 曲线对比

```powershell
# 1) 生成仿真报告（示例：无编码 QPSK AWGN）
.\bin\phy_sim.exe --sim ofdm_awgn --qam qpsk --rb 25 --snr -2:10:1 --min-slots 200 --out results

# 2) 与参考曲线比较：在目标 BLER=1e-3 处计算所需 SNR 差
.\bin\phy_conformance.exe --sim results\nr_ofdm_awgn_qpsk.json `
  --ref tools\data\conformance\awgn_qpsk_theory.csv `
  --target 0.001 --tol 0.3 --out results\conformance.json
```

输出字段：

- `ref_snr_db` / `sim_snr_db`：参考/仿真达到目标 BLER 所需 SNR（对数线性插值）
- `gap_db = sim_snr_db - ref_snr_db`：正值表示仿真所需 SNR 更高（更差）
- `max_bler_delta`：参考 SNR 网格上最大 BLER 绝对差
- `ok`：`|gap_db| <= tol_db`

退出码：`0` 通过、`1` 超出容差、`2` 参数或文件错误，方便接入 CI。

## 吞吐 / 实时性基准

```powershell
python tools\bench.py --exe bin\phy_sim.exe --out results\benchmark --repeat 3 --threads 0
```

脚本运行三组固定配置：

1. `ofdm_awgn_qpsk`
2. `pdsch_coded_16qam`
3. `pdsch_mimo_2x2_amc`

输出：

- `results/benchmark/benchmark.json`：每次运行的 `elapsed_s` / `throughput_mbps`，以及均值/最小/最大
- `results/benchmark/benchmark.md`：便于提交到报告的 Markdown 表格

> 这里的 throughput 是“仿真处理的比特数 / 墙钟时间”，用于回归检测性能退化；不是空口吞吐或容量上界。

## 当前边界

- 38.141 / 36.141 RMC/FRC 配置与参考 BLER 曲线尚未内置；请提供权威 CSV 后按上述流程对比。
- 插值仅适用于单调 BLER 曲线；非单调曲线应在参考数据生成阶段平滑或分区域比较。
