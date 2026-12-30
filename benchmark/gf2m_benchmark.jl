# benchmark/gf2m_benchmark.jl — GF(2^m) 扩域基准(Julia NTL.jl 侧)
#
# 与 gf2m_benchmark.cpp 一一对应:同一组硬编码不可约模多项式、同一负载、
# 同一 splitmix64 checksum。沿用 ntl-benchmark workloads 框架约定(中位 ms、CSV)。
#
# 运行:julia --project=.. gf2m_benchmark.jl results-gf2m-julia.csv
#   (在 ntl.jl 仓库内;--project=.. 指向 ntl.jl 根,或直接在仓库根用 --project=.)

using NTL
using NTL: GF2, GF2X, GF2E, MulMod, rep, coefficients, gen, one
using Statistics

const MOD_HEX = ("61", "4abe857902ef079cb", "110492d11fd0db1b78b8ece5947e893721")
const MS = (6, 66, 132)

# ---- splitmix64(UInt64 回绕,与 C++ 逐位一致)----
function splitmix64(z::UInt64)::UInt64
    z += 0x9E3779B97F4A7C15
    z = (z ⊻ (z >> 30)) * 0xBF58476D1CE4E5B9
    z = (z ⊻ (z >> 27)) * 0x94D049BB133111EB
    return z ⊻ (z >> 31)
end

# checksum:对置位位置 i 异或 splitmix64(i),16 位 hex
function hash_hex_from_bits(b::BigInt)::String
    h = UInt64(0)
    while b != 0
        l = trailing_zeros(b)
        h ⊻= splitmix64(UInt64(l))
        b &= b - 1
    end
    return lpad(string(h; base=16), 16, '0')
end

# ExtensionElem → BigInt 位掩码(bit k = x^k 系数)
function elem_bits(x)
    b = BigInt(0)
    for (i, c) in enumerate(coefficients(rep(x)))
        if !iszero(c); b |= BigInt(1) << (i - 1); end
    end
    return b
end

function record(io, name, backend, note, reps, fn)
    checksum = fn()  # 预热/JIT 排除
    times = Vector{Float64}(undef, reps)
    for i in 1:reps
        times[i] = @elapsed (checksum = fn())
    end
    ms = 1000 * median(times)
    println(name, " ", ms, " ms")
    println(io, join((name, "NTL.jl", backend, ms, checksum, reps, note), ','))
    flush(io)
end

function main()
    output = length(ARGS) >= 1 ? ARGS[1] : "results-gf2m-julia.csv"
    open(output, "w") do io
        println(io, "workload,package,backend,ms,checksum,trials,note")
        REPS_FAST = 15; REPS_SLOW = 11

        for (mi, m) in enumerate(MS)
            bits = parse(BigInt, MOD_HEX[mi]; base=16)
            mp = GF2X(bits)
            E = GF2E(mp)                      # check=true 验证不可约(一次性)
            # f = 全 1(次数 m-1);g = 偶数位为 1(与 C++ SetCoeff 一致)
            fb = (BigInt(2)^m) - 1
            gb = BigInt(0)
            for i in 0:m-1; if iseven(i); gb |= BigInt(1) << i; end; end
            f = GF2X(fb); g = GF2X(gb)

            # A 用满次通用元 f(而非 x):避免 c=c*A+B 落入不动点导致计时低估。B=1。
            A = E(coefficients(f))             # 满次通用域元
            B = one(E)                         # 1

            N_MULADD = 100000; N_GFXMUL = 50000; N_MULMOD = 5000
            N_INV = 2000; N_POW = 500
            POW_EXP = 4096

            # 显式零参闭包传 record(避免 do 块参数位置歧义)
            record(io, "gf2e_muladd_m$m", "GF2E", "$N_MULADD mul+add; input construction excluded", REPS_FAST, () -> begin
                c = one(E)
                for _ in 1:N_MULADD; c = c * A + B; end
                hash_hex_from_bits(elem_bits(c))
            end)

            record(io, "gf2x_mul_m$m", "GF2X", "$N_GFXMUL carry-less mul, deg $(m-1)", REPS_FAST, () -> begin
                c = f
                for _ in 1:N_GFXMUL; c = f * g; end
                hash_hex_from_bits(NTL.bits(c))
            end)

            record(io, "gf2x_mulmod_m$m", "GF2X", "$N_MULMOD MulMod mod deg-$m modulus", REPS_FAST, () -> begin
                c = mp
                for _ in 1:N_MULMOD; c = MulMod(f, g, mp); end
                hash_hex_from_bits(NTL.bits(c))
            end)

            record(io, "gf2e_inv_m$m", "GF2E", "$N_INV inversions", REPS_SLOW, () -> begin
                c = A
                for _ in 1:N_INV; c = inv(A); end
                hash_hex_from_bits(elem_bits(c))
            end)

            record(io, "gf2e_pow2_m$m", "GF2E", "$N_POW powers x^(2^12)", REPS_SLOW, () -> begin
                c = A
                for _ in 1:N_POW; c = A^POW_EXP; end
                hash_hex_from_bits(elem_bits(c))
            end)

            println("m=$m complete")
        end
    end
    println("Wrote ", output)
end

main()