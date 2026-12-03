#!/usr/bin/env python3
"""导出 M8 AI-PHY 信道估计网络的权重与参考测试向量（仅使用 Python 标准库）。

输入是 NeuralChannelEstimator::save() / Mlp::save() 写出的私有文本格式；
输出三个 CSV：
  weights.csv      每层权重，列：layer,in,out,row,col,weight
  biases.csv       每层偏置，列：layer,out,bias
  test_vectors.csv 参考测试向量，前 in_dim 列为输入、后 out_dim 列为本脚本
                   用纯 Python 复现 C++ forward 得到的参考输出。

这些 CSV 可直接被 PyTorch 训练脚本或 ONNX 导出流程读取；本脚本不依赖 ONNX，
也不调用任何第三方库。

用法：
  python tools/ai/export_channel_est.py --model results/channel_est.txt --out-dir results/ai_export
  python tools/ai/export_channel_est.py --model model.txt --input-csv pilots.csv --out-dir out
"""

import argparse
import csv
import math
import os
import sys


class ParseError(Exception):
    pass


def parse_model(path):
    """解析 MLP1 文本格式，返回 [(in, out, is_relu, W, b), ...]（W 为行优先二维列表）。"""
    with open(path, "r", encoding="utf-8") as f:
        tokens = f.read().split()

    try:
        start = tokens.index("MLP1")
    except ValueError:
        raise ParseError("未找到 MLP1 标记，模型文件格式不正确")

    pos = start + 1
    if pos + 2 > len(tokens) or tokens[pos] != "layers":
        raise ParseError("缺少 layers 声明")
    try:
        layer_count = int(tokens[pos + 1])
    except ValueError:
        raise ParseError("layers 数量无效")
    pos += 2
    if layer_count <= 0:
        raise ParseError("layers 数量必须大于 0")

    layers = []
    for li in range(layer_count):
        if pos + 4 > len(tokens) or tokens[pos] != "layer":
            raise ParseError("第 %d 层缺少 layer 声明" % li)
        try:
            in_dim = int(tokens[pos + 1])
            out_dim = int(tokens[pos + 2])
        except ValueError:
            raise ParseError("第 %d 层维度无效" % li)
        act = tokens[pos + 3]
        if act not in ("relu", "linear"):
            raise ParseError("第 %d 层激活函数无法识别: %s" % (li, act))
        if in_dim <= 0 or out_dim <= 0:
            raise ParseError("第 %d 层维度必须为正数" % li)
        if layers and in_dim != layers[-1][1]:
            raise ParseError("第 %d 层输入维度与上一层输出维度不一致" % li)
        pos += 4

        need_w = in_dim * out_dim
        if pos + need_w + 1 + out_dim > len(tokens):
            raise ParseError("第 %d 层的权重/偏置数据不完整" % li)
        try:
            values = [float(t) for t in tokens[pos:pos + need_w]]
        except ValueError:
            raise ParseError("第 %d 层包含非数值权重" % li)
        pos += need_w
        if tokens[pos] != "b":
            raise ParseError("第 %d 层缺少偏置标记 b" % li)
        pos += 1
        try:
            b = [float(t) for t in tokens[pos:pos + out_dim]]
        except ValueError:
            raise ParseError("第 %d 层包含非数值偏置" % li)
        pos += out_dim

        w = [values[o * in_dim:(o + 1) * in_dim] for o in range(out_dim)]
        layers.append((in_dim, out_dim, act == "relu", w, b))

    return layers


def forward(layers, x):
    """复现 C++ Mlp::forward 的单样本推理（Dense + ReLU，最后一层线性）。"""
    a = list(x)
    for in_dim, out_dim, is_relu, w, b in layers:
        nxt = [0.0] * out_dim
        for o in range(out_dim):
            acc = b[o]
            row = w[o]
            for i in range(in_dim):
                acc += row[i] * a[i]
            nxt[o] = acc if (not is_relu or acc > 0.0) else 0.0
        a = nxt
    return a


def read_input_csv(path, in_dim):
    """读取测试输入；每行必须是 in_dim 个数值，允许一行非数值表头。"""
    rows = []
    with open(path, "r", encoding="utf-8-sig", newline="") as f:
        for lineno, row in enumerate(csv.reader(f), start=1):
            if not row:
                continue
            try:
                values = [float(v) for v in row]
            except ValueError:
                if lineno == 1:
                    continue  # 表头
                raise ParseError("输入 CSV 第 %d 行包含非数值" % lineno)
            if len(values) != in_dim:
                raise ParseError("输入 CSV 第 %d 行应有 %d 列，实际 %d 列" % (lineno, in_dim, len(values)))
            rows.append(values)
    if not rows:
        raise ParseError("输入 CSV 中没有样本")
    return rows


def generate_inputs(count, in_dim, num_pilots):
    """无外部输入时生成确定性的合成导频向量（实部/虚部交织）。"""
    rows = []
    for s in range(count):
        row = []
        if in_dim == 2 * num_pilots:
            for p in range(num_pilots):
                theta = 2.0 * math.pi * (p + 1) / (num_pilots + 1) + 0.3 * s
                row.extend([1.0 + 0.15 * math.cos(theta), 0.15 * math.sin(theta)])
        else:
            for j in range(in_dim):
                row.append(math.sin(0.7 * (s + 1) * (j + 1)))
        rows.append(row)
    return rows


def write_csv(path, header, rows):
    with open(path, "w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        writer.writerows(rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description="导出 AI-PHY 信道估计网络权重与测试向量")
    parser.add_argument("--model", required=True, help="C++ save() 写出的模型文本路径")
    parser.add_argument("--out-dir", default="ai_export", help="CSV 输出目录")
    parser.add_argument("--num-samples", type=int, default=4, help="生成的测试样本数")
    parser.add_argument("--input-csv", default=None, help="可选：外部测试输入 CSV（每行 in_dim 个数值）")
    parser.add_argument("--num-pilots", type=int, default=8, help="合成导频向量使用的导频数")
    args = parser.parse_args(argv)

    try:
        layers = parse_model(args.model)
    except (OSError, ParseError) as exc:
        print("模型解析失败: %s" % exc, file=sys.stderr)
        return 1

    in_dim, out_dim = layers[0][0], layers[-1][1]
    os.makedirs(args.out_dir, exist_ok=True)

    weight_rows = []
    bias_rows = []
    for li, (i_dim, o_dim, _relu, w, b) in enumerate(layers):
        for o in range(o_dim):
            for i in range(i_dim):
                weight_rows.append([li, i_dim, o_dim, o, i, "%.9g" % w[o][i]])
            bias_rows.append([li, o, "%.9g" % b[o]])

    try:
        if args.input_csv:
            inputs = read_input_csv(args.input_csv, in_dim)
        else:
            inputs = generate_inputs(max(0, args.num_samples), in_dim, args.num_pilots)
    except (OSError, ParseError) as exc:
        print("测试输入读取失败: %s" % exc, file=sys.stderr)
        return 1

    test_rows = []
    for s, x in enumerate(inputs):
        y = forward(layers, x)
        test_rows.append([s] + ["%.9g" % v for v in x] + ["%.9g" % v for v in y])

    write_csv(os.path.join(args.out_dir, "weights.csv"),
              ["layer", "in", "out", "row", "col", "weight"], weight_rows)
    write_csv(os.path.join(args.out_dir, "biases.csv"), ["layer", "out", "bias"], bias_rows)
    write_csv(os.path.join(args.out_dir, "test_vectors.csv"),
              ["sample"] + ["x_%d" % i for i in range(in_dim)] + ["y_%d" % o for o in range(out_dim)],
              test_rows)

    print("已导出 %d 层、%d 个测试样本到 %s" % (len(layers), len(test_rows), args.out_dir))
    return 0


if __name__ == "__main__":
    sys.exit(main())
