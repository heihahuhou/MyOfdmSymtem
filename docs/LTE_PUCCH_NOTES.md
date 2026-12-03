# LTE PUCCH 实现笔记（历史记录）

本文件记录 PUCCH 实现过程中的实测数据与设计决策，供后续接续。**当前状态：format 0/1/2/3/4 已实现并纳入回归测试**；下文“剩余障碍/频率跳变”是小节形成时的历史待办，不代表当前代码状态。

---

## 已确认的结构（36.211 5.4.1，format 1/1a/1b）

`ltePUCCH1(UE, CHS, ACK)` 返回 **96 个符号**：

```
2 时隙 × 12 子载波 × 4 数据符号 = 96
```

即每时隙 1 个 RB（12 子载波）× 4 个数据符号（常规 CP 下 DMRS 占 3 个符号，数据占 4 个）。

---

## 已实测的推导参数

用 `ltePUCCH1(ue, chs, ack)` 的第二返回值可直接读出：
`Alpha` / `SeqGroup` / `SeqIdx` / `NResourceIdx` / `NCellCyclicShift` / `OrthSeqIdx` /
`OrthSeq` / `ScrambSeq`。

### 从 144 条抽样（DeltaShift ∈ {1,2,3} × ridx ∈ 0..47）得到的规律

DeltaShift=1 时的实测（`orth` = OrthSeqIdx 两时隙，`scr` = ScrambSeq 相位，0 表示 1+0i、1 表示 0+1i）：

```
ridx   0..3     orth=[0,0]  scr=[0,0]/[1,1] 交替
ridx   4..7     orth=[0,1]  scr=[0,0]/[1,1] 交替
ridx   8..11    orth=[0,2]  scr=[0,0]/[1,1] 交替
ridx  12..15    orth=[1,0]  scr=[0,1]/[1,0] 交替
```

由此归纳（DeltaShift=1）：
- `n_cs = (n1_pucch × DeltaShift) mod 12`
- `orth[0] = floor(n1_pucch / 12) mod 3`（时隙 0 的正交码）
- `orth[1] = floor(n1_pucch / 4) mod 3`（时隙 1 的正交码）

### ✅ 已确认：逐符号循环移位的完整结构

`ltePUCCH1` 的 `info` 给出 8 个 `Alpha`（4 数据符号 × 2 时隙）与 8 个 `NCellCyclicShift`，
两者关系**已验证**：

```
n_cs(sym) = ( NResourceIdx[slot] + NCellCyclicShift[sym] ) mod 12
alpha(sym) = 2π · n_cs(sym) / 12
```

以 N_ID=42、ridx=3、subframe 0 为例：
- `Alpha[0] = 4.7124 = 3π/2` → n_cs = 9
- `NResourceIdx[0] = 3`，`NCellCyclicShift[0] = 90`
- (3 + 90) mod 12 = 93 mod 12 = **9** ✓
- `Alpha[1] = 3.6652 = 7π/6` → n_cs = 7；(3 + 232) mod 12 = **7** ✓

`info` 其余字段：
- `OrthSeq`：4×2 矩阵（每时隙 4 个数据符号 × 2 时隙），即正交覆盖码
- `ScrambSeq`：每时隙 1 个值（1 或 1i）
- `NResourceIdx`：每时隙 1 个（与 ridx 相关：ridx=3 → [3, 11]）

**仍未确定**：~~`NCellCyclicShift` 的伪随机来源~~ **已解决（见下）**。

### ✅ 已解决：`NCellCyclicShift` 的伪随机来源

**`c_init = N_ID`**（36.211 5.4.1.1），比特索引为 `8·N_symb·n_s + 8·l`（N_symb = 7），其中
`l` 取 **PUCCH format 1 的数据符号位置 {0, 1, 5, 6}**（常规 CP 下 DMRS 占 2、3、4）。

以 N_ID=42、subframe 0 验证，8 个值**全部精确匹配**：

```
cinit=42:
  [0]=90/90   [1]=232/232  [2]=160/160  [3]=193/193
  [4]=18/18   [5]=63/63    [6]=63/63    [7]=189/189   mism=0
cinit=44（对照）: mism=8
cinit=0  （对照）: mism=8
```

**至此 PUCCH format 1a/1b 的全部参数来源都已确定**：

| 要素 | 来源 |
|---|---|
| 循环移位 `alpha` | `n_cs = (NResourceIdx[slot] + n_cs_cell) mod 12` |
| 单元特定跳变 `n_cs_cell` | `c_init = N_ID`，索引 `8·7·n_s + 8·l`，l ∈ {0,1,5,6} |
| 正交覆盖 `w` | `info.OrthSeq`（4×2 矩阵），索引来自 `OrthSeqIdx` |
| 加扰 | `info.ScrambSeq`（每时隙 1 个值） |
| 基序列 `u, v` | `u = N_ID mod 30`，`v = 0` |

**唯一剩余障碍**：`M_sc = 12` 时（1 RB），36.211 5.5.1.2 规定基序列取自 **Table 5.5.1.2-1**
（30 条长度 12 的固定序列），而不是 ZC 公式。需要这张表才能完成实现。

参考数据：
- `tools/data/lte_ref/lte_pucch1_ref.txt`（N_ID ∈ {0,42,500} × ridx ∈ {0,5,20}，96 符号 × 实/虚）
- `tools/data/lte_ref/lte_pucch1_map.txt`（144 行：DeltaShift, ridx, orth0, orth1, scr0, scr1）

---

## 实现状态（`src/lte/pucch.cpp`）

`phy::lte::lte_pucch1()` 已实现 format 1/1a/1b 的完整符号生成：
- 基序列：30 条长度 12 的表（`tools/gen_lte_pucch_base.m` 从 `ltePUCCH1DRS` 提取，生成
  `include/phy/lte/pucch_base_table.h`）
- 循环移位：`n_cs = (n1 + n_cs_cell) mod 12`，`c_init = N_ID`，索引 `8·7·n_s + 8·l`
- 正交覆盖：Table 5.4.1-2 的长度 4 序列
- 加扰相位、d(0) 的 BPSK/QPSK 映射

**验证结果**：`ridx = 5` 在 N_ID ∈ {0, 42, 500} 三组上 **0/96 完全匹配**。

### ⚠️ 剩余：时隙间频率跳变

`ltePUCCH1` 的 `NResourceIdx` 两时隙**不同**（36.211 5.4.1.2 的子帧内跳频）：

| n1_pucch | NResourceIdx |
|---|---|
| 0 | [0, 2] |
| 5 | [5, 17] |
| 20 | [20, 25] |

我的实现两个时隙都用 `n1_pucch`。这在前两者 mod 12 相等时恰好正确
（`17 mod 12 == 5 mod 12` → ridx=5 完美），否则时隙 1 的循环移位就错了
（ridx=0 → 40/96 失配，ridx=20 → 44/96 失配）。

**下一步**：实现 36.211 5.4.1.2 的资源索引跳频公式（依赖 `N_RB^UL` 与 PUCCH 区域配置）。

