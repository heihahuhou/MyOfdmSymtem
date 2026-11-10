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
- 加扰相位随时隙与 ridx 奇偶变化，规律待确认

**已确定**：
- `u = N_ID mod 30`（SeqGroup 两时隙相同，hopping 关闭）；`v = 0`
- `OrthSeqIdx` 与 `ScrambSeq` 只依赖 resource index，与 N_ID 无关

**未确定**：
- `ScrambSeq` 的逐符号取值（是否每符号一个，以及 c_init）
- 加扰相位与 `n_cs`/`n_oc` 的确切关系

参考数据：
- `tools/data/lte_ref/lte_pucch1_ref.txt`（N_ID ∈ {0,42,500} × ridx ∈ {0,5,20}，96 符号 × 实/虚）
- `tools/data/lte_ref/lte_pucch1_map.txt`（144 行：DeltaShift, ridx, orth0, orth1, scr0, scr1）

---

## 待办

1. 确认 `ScrambSeq` 的逐符号模式与 c_init（36.211 5.4.1.1）
2. 确认正交码表（Table 5.4.1-2，长度 4）
3. 实现 `lte_pucch1` + 与参考逐符号对照
4. 扩展 format 2（CSI，20 比特编码）与 format 3
