# PHYSim 发布流程

本文说明如何为 PHYSim 打版本、做验证、打 tag 并同步到远端。发布产物是 git 仓库本身（源码 + 文档 + 提交数据），不需要额外二进制分发包。

---

## 1. 版本约定

版本号遵循 `主.次.修订`：

- 一个**里程碑完成**升“次”位（M0→M9 对应 0.0→1.0）。
- 同一里程碑内的**修复**升“修订”位（如 0.7.2 → 0.7.3）。
- 每个正式版本对应一个 git tag，格式为 `vX.Y.Z`，便于回退与对照 CHANGELOG。

**当前版本：1.1.0（M0–M9 + MIMO/CSI 升级）**，发布日 2026-12-03。版本字符串位置：

| 位置 | 当前值 |
|---|---|
| `apps/phy_sim.cpp` 中 `kVersion` | `1.1.0 (M5/M6 upgrades: DM-RS CSI, Type I codebook, FRC anchors)` |
| `CHANGELOG.md` 顶部条目 | `[1.1.0] — 2026-12-03` |
| `docs/STATUS.md` 标题 | `阶段盘点（v1.1.0）` |
| `CMakeLists.txt` 中 `project(... VERSION ...)` | `1.1.0` |

---

## 2. 发布前检查清单

1. **确定版本号与范围**：按第 1 节规则选取 `X.Y.Z`，列出涉及的里程碑/修复。
2. **更新 `CHANGELOG.md`**：新增条目，分“新增 / 修复 / 验证 / 边界”记录；测试数写实际结果。
3. **统一版本字符串**：检查 `apps/phy_sim.cpp` 的 `kVersion`、`CMakeLists.txt` 的 `project(VERSION)`、`docs/STATUS.md` 标题。
4. **跑完整测试**（两种构建路径至少各一次）：

   ```powershell
   .\build.ps1 -All
   .\bin\phy_tests.exe
   ```

   ```bash
   cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
   cmake --build build --parallel
   ctest --test-dir build --output-on-failure
   ```

   v1.1.0 已记录的基线是 **119 cases, 0 failed, 0 assertions failed**；以终端实际输出为准。

5. **冒烟验证**：

   ```powershell
   .\bin\phy_sim.exe --sim pdsch_mimo --config configs\nr_pdsch_mimo_2x2.json --out results
   .\bin\phy_conformance.exe --sim results\nr_ofdm_awgn_qpsk.json --ref tools\data\conformance\awgn_qpsk_theory.csv --target 0.001 --tol 0.3
   .\bin\phy_web.exe --port 8080 --web-root web
   python tools\bench.py --exe bin\phy_sim.exe --out results\benchmark --repeat 1 --threads 0
   ```

6. **文档一致性**：`docs/STATUS.md`、`docs/KNOWN_ISSUES.md`、`docs/USER_GUIDE.md`、`docs/API.md` 与本次变更同步；未实现功能明确标注。
7. **检查工作区**：`git status --short` 不应有未提交的代码改动；`results/`、`bin/`、`build*/` 等产物不应入库。

---

## 3. 打 tag 与推送

```bash
git branch --show-current          # 预期 master
git status --short                 # 应为空
git fetch origin --tags --prune

git add CHANGELOG.md docs/ apps/phy_sim.cpp CMakeLists.txt
git commit -m "chore: release v1.1.0"
git tag -a v1.1.0 -m "PHYSim v1.1.0 (M0-M9 complete)"

git push origin master
git push origin v1.1.0
# 或：git push --follow-tags origin master
git ls-remote --tags origin v1.1.0
```

已推送的 tag 不要改写；修正应发布新修订版本。

---

## 4. 当前版本的已知边界

完整清单见 `docs/KNOWN_ISSUES.md`，发布说明必须如实列出：

- **FRC 参考仅为单点门限**：已内置 TS 38.101-4 / TS 36.101 两条公开引用的 70% 吞吐门限，完整 38.141/36.141 BLER 曲线仍需授权数据。
- **Type I 码本范围**：单面板 codebookMode 1（1/2/4/8 端口、1–4 层），不含多面板/Type II。
- **DM-RS CSI 范围**：单符号 type 1、四抽头频率相关信道模型；`--csi ideal` 可作对照。
- **Web 仪表盘无鉴权**：仅本地/可信网络使用，无 TLS。
- **AI-PHY 无 ONNX/CNN 后端**：当前只有纯 C++ MLP 和合成数据任务。

原则：回环测试自洽不等于符合标准。任何未逐比特/逐符号对照外部参考的项，都按“未验证”处理。

---

## 5. 远端同步说明

- 远端：`https://github.com/heihahuhou/MyOfdmSymtem.git`（`origin`），默认分支 `master`。
- 发布前先 `git fetch origin --tags --prune` 并确认 ahead/behind，避免基于过期 HEAD 打 tag。
- 本地若无 tag，先取回远端标签再对照；不要因为本地看不到 tag 就重新打同名 tag。
- 容器镜像不是发布主路径；可按仓库根目录 `Dockerfile` 本地构建（构建阶段会跑 CTest）：

  ```bash
  docker build -t physim:1.1.0 .
  ```
