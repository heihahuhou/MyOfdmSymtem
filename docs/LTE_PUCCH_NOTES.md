# LTE PUCCH 实现笔记（进行中）

本文件记录 PUCCH 实现的实测数据与设计决策，供后续接续。**当前状态：未实现**。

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

**仍未确定**：`NCellCyclicShift` 这 8 个值的伪随机来源。已排查：
- c_init ∈ [0,200) × 固定 8 比特步进：无匹配
- c_init ∈ [0,700) × 起始偏移 0..120 × 步进 {8, 56}：**全无匹配**

说明它的比特索引或 c_init 结构又与我假设的不同（可能是 36.211 5.4.1.1 里带 `N_symb` 的更复杂索引，或 c_init 与 `n_oc` 有关）。

**已确定**：
- `u = N_ID mod 30`（SeqGroup 两时隙相同，hopping 关闭）；`v = 0`
- `OrthSeqIdx` 与 `ScrambSeq` 只依赖 resource index，与 N_ID 无关

参考数据：
- `tools/data/lte_ref/lte_pucch1_ref.txt`（N_ID ∈ {0,42,500} × ridx ∈ {0,5,20}，96 符号 × 实/虚）
- `tools/data/lte_ref/lte_pucch1_map.txt`（144 行：DeltaShift, ridx, orth0, orth1, scr0, scr1）

---

## 待办

1. 确定 `NCellCyclicShift` 的伪随机来源（36.211 5.4.1.1）—— 这是最后一块拼图
2. 确认正交码表（Table 5.4.1-2，长度 4）与 `OrthSeqIdx` 的对应
3. 实现 `lte_pucch1` + 与参考逐符号对照
4. 扩展 format 2（CSI，20 比特编码）与 format 3
