# GF(2^m) 扩域基准:NTL.jl 0.14.0 vs C++ NTL

> 生成日期:2026-12-30。本基准把 **GF(2^m) 二进制扩域**(此前 ntl-benchmark 未覆盖的空白)纳入 Julia vs C++ 的正式对比。
> 负载与数据由 `run_gf2m.sh` 一键复现;原始 CSV:`results-gf2m-cpp.csv` / `results-gf2m-julia.csv`。

## 环境

| | C++ 侧 | Julia 侧 |
|---|---|---|
| 库 | **C++ NTL 11.6.0**(系统 `/usr/lib/libntl`,gf2x 启用) | **NTL.jl 0.14.0**(本仓库,含七轮性能优化 `5e0b7ac..349e62e` + PCLMULQDQ 硬件乘) |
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
| gf2e_muladd (m=6) | 6.7212 | 18.6102 | 2.77× | ✓ |
| gf2x_mul (m=6) | 1.6805 | 3.9270 | 2.34× | ✓ |
| gf2x_mulmod (m=6) | 0.3849 | 1.7584 | 4.57× | ✓ |
| gf2e_inv (m=6) | 0.1897 | 15.9535 | 84.12× | ✓ |
| gf2e_pow2 (m=6) | 0.2003 | 1.1177 | 5.58× | ✓ |
| gf2e_muladd (m=66) | 18.8098 | 98.5318 | 5.24× | ✓ |
| gf2x_mul (m=66) | 2.1396 | 4.2320 | 1.98× | ✓ |
| gf2x_mulmod (m=66) | 2.3389 | 2.9513 | 1.26× | ✓ |
| gf2e_inv (m=66) | 0.7488 | 42.7742 | 57.13× | ✓ |
| gf2e_pow2 (m=66) | 0.6912 | 3.4007 | 4.92× | ✓ |
| gf2e_muladd (m=132) | 30.4706 | 185.6148 | 6.09× | ✓ |
| gf2x_mul (m=132) | 4.3928 | 5.8959 | 1.34× | ✓ |
| gf2x_mulmod (m=132) | 4.1369 | 7.6778 | 1.86× | ✓ |
| gf2e_inv (m=132) | 1.3305 | 83.2956 | 62.60× | ✓ |
| gf2e_pow2 (m=132) | 1.3221 | 5.9704 | 4.52× | ✓ |

✓ 全部 15 个负载 checksum 一致(C++ NTL 与 NTL.jl 计算结果完全相同)。

## 解读

1. **扩域乘加 `gf2e_muladd`(用户验算的主负载):2.77–6.09×**。第 8 轮(PCLMULQDQ)把 ModPoly{GF2} 乘从 schoolbook 改为位掩码硬件乘(`min(nf,ng)≥16` 时),乘本身快 2.4×;但乘积约化(rem,ModPoly 除法)现占 MulMod 的 ~63%,成为新瓶颈,故整体改善 ~11%(207→186ms)。
2. **Frobenius 幂 `gf2e_pow2`(x^{2^12}):4.52–5.58×**。第 8 轮受益明显(7.5→4.5×):幂 = 12 次 MulMod,每次的 ModPoly 乘走 packed 路径(2.4×)。
3. **GF2X 无进位乘 `gf2x_mul`:1.34–2.34×**(第 8 轮 PCLMULQDQ 后;此前 2.4–3.2×)。`_clmul64` 从逐设置位循环(~13ns/次)改为 `llvm.x86.pclmulqdq` 硬件指令(~0.06ns/次,≈200×);deg=132 只有 3×3=9 次 clmul,BigInt↔limb 转换成新瓶颈,故整体 2.27×(13.4→5.9ms)。m=132 已达 C++ 的 1.34×。
4. **GF2X 模约化 `gf2x_mulmod`:1.26–4.57×**。乘部分走 PCLMULQDQ(第 8 轮),DivRem 已字并行(第 5+6 轮);m=132 从 2.06→1.86×。剩余是 C++ 汇编级 GF2X 除法。
5. **求逆 `gf2e_inv`:57–84×(差距最大)**。`InvMod` 走 XGCD(欧氏算法),其内部 `q*r`/`q*s` 是高度倾斜的乘(商 q 常为常数),packed 路径对倾斜乘无收益(阈值用 `min` 而非 `max` 正是为避免 inv 回归——实测 `max` 阈值使 inv 回归 60%)。求逆不在用户验算热路径上。

## 结论

经八轮优化(末两轮为 PCLMULQDQ 硬件乘),NTL.jl 的 GF(2^m) 扩域运算与 C++ NTL 的差距:**GF2X 无进位乘 1.34–2.34×**(PCLMULQDQ 后,此前 20–30×→3×→1.34×),**扩域乘/加/幂 2.8–6.1×**(packed ModPoly 乘),**GF2X 模约化 1.3–4.6×**,求逆 ~57–84×。正确性由 15/15 checksum 一致 + 完整测试套件保证。

**PCLMULQDQ 是纯 Julia 实现**:`Base.llvmcall` 调 `llvm.x86.pclmulqdq` 内蕴函数,由 Julia 编译器编译进包,**不链接任何外部库**(区别于 ccall libgf2x)。非 x86 架构自动回退逐位并行(`_HAS_PCLMUL` 守卫)。

> **可选 C 后端**:`set_c_backend!(true)` 可将 ≥512 bit 的 GF(2) 无进位乘经 ccall 路由到 libgf2x(Toom-Cook,16384bit 实测 6.2×)。本基准负载(m≤132)低于阈值、恒走纯 Julia 路径,故表中数字与该开关无关;默认关,结果两条路径逐位一致。详见 ntl.jl README "Optional C backend"。

剩余差距:① `gf2e_muladd` 的 rem(~63%)是 ModPoly 标量除法,可路由到 GF2X 已有的 limb 并行 `_divrem_limb`(待评估);② `gf2e_inv` ~57–84×——XGCD 配现有快速原语已近最优。均不影响现有验算结论。

> **7 个纯 Julia 优化开关(后续一轮)**:上表的求逆差距已由 `ITOH_TSUJII_INV` 开关大幅缩小(Itoh–Tsujii
> 平方链,m=66/132 求逆相对默认路径 4.9–5.7×,全开 28–41×);乘加/幂另有 `BARRETT_REDUCTION`、
> `FROBENIUS_SQUARING`、`LIMB_EXTENSION_REP`、`SMALL_FIELD_TABLES` 等开关。这些开关**默认全关**(关时与上表
> 数字逐位一致),开启后 m=132 乘加相对默认路径可达 32.5×、全开已快于 C++ NTL(0.18×)。完整开关说明见
> ntl.jl README "Optional pure-Julia finite-field acceleration switches";逐开关收益与负面结果见
> `Chuck0618/benchmark` 仓 `gf2m/run_gf2m_opts.sh` 与 `gf2m-opts-table.md`。