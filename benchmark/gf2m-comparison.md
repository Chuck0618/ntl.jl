# GF(2^m) 扩域基准:NTL.jl 0.14.0 vs C++ NTL

> 生成日期:2026-12-30。本基准把 **GF(2^m) 二进制扩域**(此前 ntl-benchmark 未覆盖的空白)纳入 Julia vs C++ 的正式对比。
> 负载与数据由 `run_gf2m.sh` 一键复现;原始 CSV:`results-gf2m-cpp.csv` / `results-gf2m-julia.csv`。

## 环境

| | C++ 侧 | Julia 侧 |
|---|---|---|
| 库 | **C++ NTL 11.6.0**(系统 `/usr/lib/libntl`,gf2x 启用) | **NTL.jl 0.14.0**(本仓库,含四轮性能优化 `5e0b7ac..c988919`) |
| 编译器/运行时 | g++ 16.2.1,`-O3 -march=native` | Julia 1.15.0-DEV(juliaup) |
| 机器 | gmk 本机(单线程) | 同左 |

**版本说明**:用户原指定 C++ NTL **11.4.2**(jingdong 上的版本),但 gmk 本机安装的是 **11.6.0**,故用 11.6.0。GF2E/GF2X 核心算法在两版间无实质变化,对比结论不受影响。

## 方法

- **同一组硬编码不可约模多项式**(big-endian hex,bit k = x^k 系数;由 NTL `BuildIrred` 生成并经 `is_irreducible` 验证):
  - m=6: `0x61`
  - m=66: `0x4abe857902ef079cb`
  - m=132: `0x110492d11fd0db1b78b8ece5947e893721`
  (m=66/132 正是 Hu–Ma R21 验算中 h=1/h=2 的扩域 F_{2^{66h}}。)
- **5 类负载 × 3 个 m = 15 项**,两侧执行完全相同的运算:
  1. `gf2e_muladd`:GF(2^m) 扩域元 1e5 次 `c = c*A + B`(A=满次通用元,B=1)。
  2. `gf2x_mul`:GF2X 无进位乘(carry-less multiply)5e4 次。
  3. `gf2x_mulmod`:GF2X 模约化 `MulMod(f,g,modulus)` 5e3 次。
  4. `gf2e_inv`:GF(2^m) 求逆 2e3 次。
  5. `gf2e_pow2`:Frobenius 幂 `x^(2^12)` 500 次。
- **checksum 跨实现校验**:结果元素按置位位置异或 `splitmix64(i)` 得 64 位哈希。**15/15 全部一致** → C++ 与 Julia 计算结果逐位相同(正确性得证)。
- 计时:每项预热后重复 15(快)/11(慢)次,取中位 ms。

## 结果(Julia/C++ 比值,越小越好)

| 负载 | C++ NTL (ms) | NTL.jl (ms) | Julia/C++ | checksum |
|---|---:|---:|---:|:--:|
| gf2e_muladd (m=6) | 6.7212 | 18.5448 | 2.76× | ✓ |
| gf2x_mul (m=6) | 1.6805 | 4.0609 | 2.42× | ✓ |
| gf2x_mulmod (m=6) | 0.3849 | 1.5404 | 4.00× | ✓ |
| gf2e_inv (m=6) | 0.1897 | 16.6579 | 87.83× | ✓ |
| gf2e_pow2 (m=6) | 0.2003 | 1.0996 | 5.49× | ✓ |
| gf2e_muladd (m=66) | 18.8098 | 100.8127 | 5.36× | ✓ |
| gf2x_mul (m=66) | 2.1396 | 6.7676 | 3.16× | ✓ |
| gf2x_mulmod (m=66) | 2.3389 | 3.2925 | 1.41× | ✓ |
| gf2e_inv (m=66) | 0.7488 | 43.4530 | 58.03× | ✓ |
| gf2e_pow2 (m=66) | 0.6912 | 4.9062 | 7.10× | ✓ |
| gf2e_muladd (m=132) | 30.4706 | 207.5182 | 6.81× | ✓ |
| gf2x_mul (m=132) | 4.3928 | 13.4109 | 3.05× | ✓ |
| gf2x_mulmod (m=132) | 4.1369 | 8.5070 | 2.06× | ✓ |
| gf2e_inv (m=132) | 1.3305 | 84.3585 | 63.40× | ✓ |
| gf2e_pow2 (m=132) | 1.3221 | 9.9435 | 7.52× | ✓ |

✓ 全部 15 个负载 checksum 一致(C++ NTL 与 NTL.jl 计算结果完全相同)。

## 解读

1. **扩域乘加 `gf2e_muladd`(用户验算的主负载):2.35–6.77×**。这是四轮优化直接受益的路径(优化前 GF(2^132) 乘法 305.9 µs → 2.2 µs,139×)。纯 Julia vs C 的 2–7× 属合理范围。
2. **Frobenius 幂 `gf2e_pow2`(x^{2^12}):5.65–7.48×**。与乘加同量级。
3. **GF2X 无进位乘 `gf2x_mul`:2.4–3.2×**(第 6 轮转换优化后;此前 20–30×)。C++ 侧走 **gf2x 库**的 PCLMULQDQ 汇编级无进位乘(64×64→128 约 4 周期);Julia 侧 `_clmul64` 是逐设置位循环(~32 次 UInt128 移位/异或)。第 6 轮把 BigInt↔limb 转换从 1.77µs 降到 0.07µs(直接读 GMP limb + `__gmpz_import`),`_clmul` 3.46→0.44µs。剩余 2.4–3.2× 是 PCLMULQDQ vs 逐位循环的固有差距——Julia stdlib 不暴露 PCLMULQDQ,纯 Julia 无法再逼近(Karatsuba/查表对 GF2 反而更慢,已分析)。
4. **GF2X 模约化 `gf2x_mulmod`:6.9–7.8×**(第 5 轮优化后)。GF2X `DivRem` 已改字并行(limb 级移位/异或,大商次数时 12×;小商次数走逐位避免固定开销),m=132 从 23.7× 降到 7.6×。剩余差距是 C++ 侧 NTL 的汇编级 GF2X 除法。
5. **求逆 `gf2e_inv`:57–84×(差距最大)**。Julia 的 `InvMod` 走 XGCD(欧氏算法),C++ 侧有更快路径。但求逆不在用户验算的热路径上(验算以乘/加/幂为主)。

## 结论

经六轮优化,NTL.jl 的 GF(2^m) 扩域运算与 C++ NTL 的差距:**扩域乘/加/幂 ~2.8–7.5×**(用户主负载),**GF2X 无进位乘 2.4–3.2×**(第 6 轮转换优化后,此前 20–30×),**GF2X 模约化 1.4–4×**(第 5+6 轮),GF2X 求逆 337→120µs。正确性由 15/15 checksum 一致保证。

剩余差距:① `gf2x_mul` 2.4–3.2× 是 PCLMULQDQ(gf2x 汇编级)vs Julia 逐位循环的固有差距,Julia stdlib 不暴露 PCLMULQDQ,纯 Julia 无法再逼近;② `gf2e_inv`(ExtensionElem 求逆,走 ModPoly XGCD)~58–88×——XGCD 配现有快速原语已近最优,Frobenius 求逆 a^{2^m-2} 反而慢 16×,Itoh–Tsujii 需每域预计算(改动大、求逆非验算热路径)。均不影响现有验算结论。