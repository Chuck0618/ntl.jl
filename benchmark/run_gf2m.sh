#!/usr/bin/env bash
# benchmark/run_gf2m.sh — 一键编译 C++ 侧、跑两侧基准、生成对比报告
# 依赖:g++、C++ NTL(含 gf2x)、julia(本仓库 --project=..)
# 用法: bash run_gf2m.sh
set -euo pipefail
cd "$(dirname "$0")"

echo "=== 1. 编译 C++ 侧 ==="
g++ -O3 -march=native -o gf2m_benchmark_cpp gf2m_benchmark.cpp -lntl -lgf2x
echo "编译完成: gf2m_benchmark_cpp"

echo "=== 2. 跑 C++ NTL 基准 ==="
./gf2m_benchmark_cpp results-gf2m-cpp.csv

echo "=== 3. 跑 NTL.jl 基准 ==="
export PATH="$HOME/.juliaup/bin:$PATH"
julia --project=.. gf2m_benchmark.jl results-gf2m-julia.csv

echo "=== 4. 对比 + 生成报告 ==="
python3 compare_gf2m.py results-gf2m-cpp.csv results-gf2m-julia.csv gf2m-comparison-table.md
echo "完成。报告: gf2m-comparison-table.md"