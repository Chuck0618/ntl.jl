# benchmark/gf2m_opts_benchmark.jl — GF(2^m) 开关效果基准(逐 config 对比)
#
# 与 gf2m_benchmark.jl 相同的负载/操作数/checksum,但对每个 config 新建 field
# (因为 LIMB_EXTENSION_REP 在 field 构造时生效)。同一负载的 13 个 config
# 交错计时(每轮轮换顺序,取全部单次 @elapsed 的中位),以免"最先跑的 config
# 因 CPU 频率爬坡而系统性偏慢"——该偏差曾让无关开关在 gf2x_mul 上虚报 ~1.13×。
#
# 运行:julia --project=.. gf2m_opts_benchmark.jl results-gf2m-opts-julia.csv

using NTL
using NTL: GF2, GF2X, GF2E, MulMod, rep, coefficients, gen, one
using Statistics

const MOD_HEX = ("61", "4abe857902ef079cb", "110492d11fd0db1b78b8ece5947e893721")
const MS = (6, 66, 132)

const CONFIGS = (
    ("off", ()),
    ("frob", (:frobenius_squaring,)),
    ("itoh", (:itoh_tsujii_inv,)),
    ("barrett", (:barrett_reduction,)),
    ("limb", (:limb_extension_rep,)),
    ("vpclmul", (:vpclmul,)),
    ("karatsuba", (:karatsuba_clmul,)),
    ("smalltable", (:small_field_tables,)),
    ("limb_barrett", (:limb_extension_rep, :barrett_reduction)),
    ("limb_barrett_vp", (:limb_extension_rep, :barrett_reduction, :vpclmul)),
    ("limb_barrett_kara", (:limb_extension_rep, :barrett_reduction, :karatsuba_clmul)),
    ("limb_barrett_vp_kara", (:limb_extension_rep, :barrett_reduction, :vpclmul, :karatsuba_clmul)),
    ("all", (:frobenius_squaring, :itoh_tsujii_inv, :barrett_reduction,
             :limb_extension_rep, :vpclmul, :karatsuba_clmul, :small_field_tables)),
)

function apply_config!(active::Tuple)
    set_all_optimizations!(false)
    set_c_backend!(false)
    for s in active
        if s === :frobenius_squaring
            set_frobenius_squaring!(true)
        elseif s === :itoh_tsujii_inv
            set_itoh_tsujii_inv!(true)
        elseif s === :barrett_reduction
            set_barrett_reduction!(true)
        elseif s === :limb_extension_rep
            set_limb_extension_rep!(true)
        elseif s === :vpclmul
            set_vpclmul!(true)
        elseif s === :karatsuba_clmul
            set_karatsuba_clmul!(true)
        elseif s === :small_field_tables
            set_small_field_tables!(true)
        else
            error("unknown switch $s")
        end
    end
end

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

function elem_bits(x)
    b = BigInt(0)
    for (i, c) in enumerate(coefficients(rep(x)))
        if !iszero(c)
            b |= BigInt(1) << (i - 1)
        end
    end
    return b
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

# Build the field-dependent closures for one (m, config); construction is excluded
# from timing. The closure executes the exact benchmark loop and returns checksum.
struct FieldCase{E,A,B,F,G,MP}
    E::E
    A::A
    B::B
    f::F
    g::G
    mp::MP
    m::Int
end

function make_case(active::Tuple, m::Int, bits::BigInt)
    apply_config!(active)
    mp = GF2X(bits)
    E = GF2E(mp)
    fb = (BigInt(2)^m) - 1
    gb = BigInt(0)
    for i in 0:(m - 1)
        if iseven(i)
            gb |= BigInt(1) << i
        end
    end
    f = GF2X(fb)
    g = GF2X(gb)
    A = E(coefficients(f))
    B = one(E)
    return FieldCase(E, A, B, f, g, mp, m)
end

const N_MULADD = 100000
const N_GFXMUL = 50000
const N_MULMOD = 5000
const N_INV = 2000
const N_POW = 500
const POW_EXP = 4096

make_fn(::Val{:gf2e_muladd}, c::FieldCase) = () -> begin
    A, B, E = c.A, c.B, c.E
    x = one(E)
    for _ in 1:N_MULADD
        x = x * A + B
    end
    hash_hex_from_bits(elem_bits(x))
end

make_fn(::Val{:gf2x_mul}, c::FieldCase) = () -> begin
    f, g = c.f, c.g
    x = f
    for _ in 1:N_GFXMUL
        x = f * g
    end
    hash_hex_from_bits(NTL.bits(x))
end

make_fn(::Val{:gf2x_mulmod}, c::FieldCase) = () -> begin
    f, g, mp = c.f, c.g, c.mp
    x = mp
    for _ in 1:N_MULMOD
        x = MulMod(f, g, mp)
    end
    hash_hex_from_bits(NTL.bits(x))
end

make_fn(::Val{:gf2e_inv}, c::FieldCase) = () -> begin
    A = c.A
    x = A
    for _ in 1:N_INV
        x = inv(A)
    end
    hash_hex_from_bits(elem_bits(x))
end

make_fn(::Val{:gf2e_pow2}, c::FieldCase) = () -> begin
    A = c.A
    x = A
    for _ in 1:N_POW
        x = A^POW_EXP
    end
    hash_hex_from_bits(elem_bits(x))
end

const WORKLOADS = (
    (:gf2e_muladd, 15),
    (:gf2x_mul, 15),
    (:gf2x_mulmod, 15),
    (:gf2e_inv, 11),
    (:gf2e_pow2, 11),
)

function main()
    cpu_warmup()
    output = length(ARGS) >= 1 ? ARGS[1] : "results-gf2m-opts-julia.csv"
    open(output, "w") do io
        println(io, "config,workload,package,backend,ms,checksum,trials,note")
        for m in MS
            bits = parse(BigInt, MOD_HEX[findfirst(==(m), MS)]; base = 16)
            # Each config needs its own field, so build all of them for this m.
            cases = [make_case(active, m, bits) for (_, active) in CONFIGS]
            acts = [active for (_, active) in CONFIGS]
            for (w, reps) in WORKLOADS
                fns = [make_fn(Val(w), c) for c in cases]
                # Warmup/JIT for every config before any timing, and verify all
                # configs agree on the checksum for this workload. The switches
                # are runtime Refs, so re-apply the config right before each call.
                checks = [begin
                    apply_config!(acts[i])
                    fns[i]()
                end for i in 1:length(CONFIGS)]
                all(==(checks[1]), checks) || error("checksum mismatch for $w m=$m: $checks")
                times = [Float64[] for _ in CONFIGS]
                for r in 1:reps
                    for k in 1:length(CONFIGS)
                        # Rotate starting config each round to cancel drift.
                        idx = mod1(k + r - 1, length(CONFIGS))
                        apply_config!(acts[idx])
                        GC.gc(false)
                        push!(times[idx], @elapsed fns[idx]())
                    end
                end
                for (ci, (cfg, _)) in enumerate(CONFIGS)
                    ms = 1000 * median(times[ci])
                    note = "interleaved; median of $(reps) single-run timings; C backend off"
                    backend = startswith(String(w), "gf2e") ? "GF2E" : "GF2X"
                    println(io, join((cfg, "$(w)_m$(m)", "NTL.jl", backend,
                                      ms, checks[ci], reps, note), ','))
                    println(cfg, " ", w, "_m", m, " ", ms, " ms")
                end
                flush(io)
            end
        end
    end
    set_all_optimizations!(false)
    set_c_backend!(false)
    println("Wrote ", output)
end

main()
