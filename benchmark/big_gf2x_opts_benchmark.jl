# big_gf2x_opts_benchmark.jl — 大次数 GF2X 乘的开关效果(VPCLMUL/Karatsuba/limb)
# 与 big_gf2x_mul.jl 相同确定性操作数与负载;每组 config 关闭 C 后端,只测纯 Julia。
# C 后端恒关,故 "limb" 行应与 "off" 相同(纯 GF2X 不涉及扩域表示)。
# 同一尺寸的 5 个 config 交错计时(每轮轮换顺序,取 5 次单次计时中位)。

using NTL
using NTL: GF2X
using Statistics

function splitmix64(z::UInt64)::UInt64
    z += 0x9E3779B97F4A7C15
    z = (z ⊻ (z >> 30)) * 0xBF58476D1CE4E5B9
    z = (z ⊻ (z >> 27)) * 0x94D049BB133111EB
    return z ⊻ (z >> 31)
end

function hash_hex_from_bits(b::BigInt)::String
    h = UInt64(0)
    while b != 0
        l = trailing_zeros(b)
        h ⊻= splitmix64(UInt64(l))
        b &= b - 1
    end
    return lpad(string(h; base = 16), 16, '0')
end

bit_a(i::Int) = (UInt64(i) * 2654435761 % 97) % 2 == 0
bit_b(i::Int) = (UInt64(i) * 40503 % 89) % 2 == 1

function build(bits::Int)
    a = BigInt(0); b = BigInt(0)
    for i in 0:bits-1
        bit_a(i) && (a |= BigInt(1) << i)
        bit_b(i) && (b |= BigInt(1) << i)
    end
    return GF2X(a), GF2X(b)
end

const CONFIGS = (
    ("off", false, false),
    ("limb", false, false),
    ("vpclmul", true, false),
    ("karatsuba", false, true),
    ("vp_karatsuba", true, true),
)

function apply_config!(name::AbstractString, vp::Bool, kara::Bool)
    set_all_optimizations!(false)
    set_c_backend!(false)
    name == "limb" && set_limb_extension_rep!(true)
    vp && set_vpclmul!(true)
    kara && set_karatsuba_clmul!(true)
end

function cpu_warmup(seconds::Float64 = 1.0)
    t0 = time_ns()
    x = UInt64(0x123456789abcdef)
    limit = UInt64(seconds * 1e9)
    while UInt64(time_ns() - t0) < limit
        x ⊻= x << 13
        x ⊻= x >> 7
        x ⊻= x << 17
    end
    return x
end

function main()
    cpu_warmup()
    output = length(ARGS) >= 1 ? ARGS[1] : "results-big-gf2x-opts-julia.csv"
    open(output, "w") do io
        println(io, "config,workload,package,backend,ms,checksum,trials,note")
        for bits in (132, 512, 1024, 4096, 8192, 16384)
            f, g = build(bits)
            n = bits >= 4096 ? 300 : 3000
            fns = []
            for (cfg, vp, kara) in CONFIGS
                apply_config!(cfg, vp, kara)
                fn = () -> begin
                    c = f
                    for _ in 1:n
                        c = f * g
                    end
                    hash_hex_from_bits(NTL.bits(c))
                end
                push!(fns, fn)
            end
            checks = [begin
                cfg, vp, kara = CONFIGS[i]
                apply_config!(cfg, vp, kara)
                fns[i]()
            end for i in 1:length(CONFIGS)]
            all(==(checks[1]), checks) || error("checksum mismatch for big_gf2x bits=$bits: $checks")
            reps = 7
            times = [Float64[] for _ in CONFIGS]
            for r in 1:reps
                for k in 1:length(CONFIGS)
                    idx = mod1(k + r - 1, length(CONFIGS))
                    cfg, vp, kara = CONFIGS[idx]
                    apply_config!(cfg, vp, kara)
                    GC.gc(false)
                    push!(times[idx], @elapsed fns[idx]())
                end
            end
            for (ci, (cfg, _, _)) in enumerate(CONFIGS)
                ms = 1000 * median(times[ci])
                note = "carry-less mul $bits bits; ms=rep total ($n muls); interleaved median of $reps; C backend off"
                println(io, join((cfg, "big_gf2x_mul_m$(bits)", "NTL.jl", "GF2X",
                                  ms, checks[ci], reps, note), ','))
                println(cfg, " big_gf2x_mul_m", bits, " ", ms, " ms")
            end
            flush(io)
        end
        set_all_optimizations!(false)
        set_c_backend!(false)
    end
    println("Wrote ", output)
end

main()
