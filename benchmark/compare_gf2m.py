#!/usr/bin/env python3
# benchmark/compare_gf2m.py — 联接 C++/Julia 两份 GF(2^m) 基准 CSV,校验 checksum、算比值、出报告
# 用法: python3 compare_gf2m.py results-gf2m-cpp.csv results-gf2m-julia.csv [report.md]
import csv, sys

def load(path):
    d = {}
    with open(path) as fh:
        for row in csv.DictReader(fh):
            d[row["workload"]] = row
    return d

def main():
    cpp_path = sys.argv[1] if len(sys.argv) > 1 else "results-gf2m-cpp.csv"
    jl_path  = sys.argv[2] if len(sys.argv) > 2 else "results-gf2m-julia.csv"
    report   = sys.argv[3] if len(sys.argv) > 3 else None
    cpp, jl = load(cpp_path), load(jl_path)

    # 顺序:按 m 分组,组内按操作
    order = []
    for m in (6, 66, 132):
        for op in ("gf2e_muladd", "gf2x_mul", "gf2x_mulmod", "gf2e_inv", "gf2e_pow2"):
            w = f"{op}_m{m}"
            if w in cpp and w in jl:
                order.append(w)

    mismatches = []
    rows = []
    for w in order:
        c, j = cpp[w], jl[w]
        cs_ok = c["checksum"] == j["checksum"]
        if not cs_ok:
            mismatches.append(w)
        cms, jms = float(c["ms"]), float(j["ms"])
        ratio = jms / cms if cms > 0 else float("inf")
        rows.append((w, c["backend"], cms, jms, ratio, cs_ok, c["checksum"]))

    # 控制台 + markdown
    lines = []
    lines.append("| 负载 | C++ NTL (ms) | NTL.jl (ms) | Julia/C++ | checksum |")
    lines.append("|---|---:|---:|---:|:--:|")
    for w, backend, cms, jms, ratio, cs_ok, cs in rows:
        op = w.rsplit("_m", 1)[0]
        m = w.rsplit("_m", 1)[1]
        lines.append(f"| {op} (m={m}) | {cms:.4f} | {jms:.4f} | {ratio:.2f}× | {'✓' if cs_ok else '✗ '+cs} |")
    table = "\n".join(lines)
    print(table)
    print()
    if mismatches:
        print("✗ checksum 不一致:", mismatches)
    else:
        print(f"✓ 全部 {len(rows)} 个负载 checksum 一致(C++ NTL 与 NTL.jl 计算结果完全相同)")

    if report:
        with open(report, "w") as fh:
            fh.write(table + "\n\n")
            fh.write(("✓ 全部 %d 个负载 checksum 一致" % len(rows)) if not mismatches
                     else "✗ checksum 不一致: %s" % mismatches)
            fh.write("\n")
        print("报告写入", report)

if __name__ == "__main__":
    main()