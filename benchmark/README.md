# benchmark/ — GF(2^m) 扩域基准(NTL.jl vs C++ NTL)

本目录把 **GF(2^m) 二进制扩域**(GF2E/GF2X)纳入 Julia vs C++ NTL 的正式对比——此前 ntl-benchmark 框架只覆盖素域/多项式/LLL,GF(2^m) 是空白(而它正是 Hu–Ma R21 验算脚本的负载)。

## 文件

| 文件 | 说明 |
|---|---|
| `gf2m_benchmark.cpp` | C++ 侧基准(NTL GF2E/GF2X),输出 CSV |
| `gf2m_benchmark.jl` | Julia 侧基准(NTL.jl),输出 CSV,与 C++ 侧负载一一对应 |
| `compare_gf2m.py` | 联接两份 CSV、校验 checksum、算 Julia/C++ 比值、出 markdown 表 |
| `run_gf2m.sh` | 一键:编译 C++ → 跑两侧 → 生成报告 |
| `gf2m-comparison.md` | 结果报告(环境/方法/结果表/解读) |
| `results-gf2m-cpp.csv` / `results-gf2m-julia.csv` | 原始结果 |

## 运行

```bash
bash run_gf2m.sh
```

依赖:g++、C++ NTL(含 gf2x,`-lntl -lgf2x`)、julia(本仓库 `--project=..`)。

## 设计要点

- **同一组硬编码不可约模多项式**(m=6/66/132;66/132 即 R21 验算的 h=1/h=2 扩域),两侧用同一组 → 结果可逐位对比。
- **checksum 跨实现校验**:结果元素按置位位置异或 `splitmix64(i)` 得 64 位哈希;两侧 15/15 一致 → 计算结果逐位相同。
- **沿用 ntl-benchmark 框架约定**:`measure` 取中位 ms、CSV 列 `workload,package,backend,ms,checksum,trials,note`。
- Julia 侧用**显式零参闭包**传 `record`(不用 do 块——本环境 do 块参数位置有歧义,显式闭包最稳妥)。
- `gf2e_muladd` 的 A 用**满次通用元**(而非生成元 x):避免 `c=c*A+B` 落入不动点(如 A=x,B=x+1 时 c=1→1)导致计时低估。

## 结果摘要

详见 `gf2m-comparison.md`。Julia/C++ 比值:m=132 时扩域乘加 6.77×、Frobenius 幂 7.48×、GF2X 无进位乘 22.5×、GF2X 模约化 23.7×、求逆 57.9×。checksum 15/15 一致。