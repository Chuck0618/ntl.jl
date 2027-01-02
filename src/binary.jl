# GF(2) and bit-packed binary polynomials --------------------------------------

export GF2, GF2X, bits, weight, NumBits, NumBytes
export random_GF2X, GF2XFactorization, BuildIrredGF2X
export to_modpoly, from_modpoly
export set_c_backend!, c_backend
export _HAS_VPCLMUL

"""The two-element field. Addition is XOR and multiplication is AND."""
struct GF2 <: Number
    bit::Bool
end
GF2(a::Integer) = GF2(isodd(mod(a, 2)))
GF2(a::GF2) = a

zero(::Type{GF2}) = GF2(false)
one(::Type{GF2}) = GF2(true)
oneunit(::Type{GF2}) = GF2(true)
zero(a::GF2) = GF2(false)
one(a::GF2) = GF2(true)
oneunit(a::GF2) = GF2(true)
iszero(a::GF2) = !a.bit
isone(a::GF2) = a.bit
rep(a::GF2) = Int(a.bit)
parent(::GF2) = GF2
characteristic(::Type{GF2}) = 2
characteristic(::GF2) = 2
modulus(::Type{GF2}) = 2
modulus(::GF2) = 2
_field_order(::Type{GF2}) = BigInt(2)

+(a::GF2, b::GF2) = GF2(xor(a.bit, b.bit))
-(a::GF2, b::GF2) = a + b
-(a::GF2) = a
*(a::GF2, b::GF2) = GF2(a.bit & b.bit)
inv(a::GF2) = iszero(a) ? throw(DomainError(a, "zero is not invertible")) : a
/(a::GF2, b::GF2) = a * inv(b)
^(a::GF2, e::Integer) = e < 0 ? inv(a) : (iszero(e) ? one(GF2) : a)
power(a::GF2, e::Integer) = a^e
sqr(a::GF2) = a

for op in (:+, :-, :*)
    @eval begin
        ($op)(a::GF2, b::Integer) = ($op)(a, GF2(b))
        ($op)(a::Integer, b::GF2) = ($op)(GF2(a), b)
    end
end
/(a::GF2, b::Integer) = a / GF2(b)
/(a::Integer, b::GF2) = GF2(a) / b
==(a::GF2, b::Integer) = rep(a) == mod(b, 2)
==(a::Integer, b::GF2) = b == a
isequal(a::GF2, b::Integer) = a == b
isequal(a::Integer, b::GF2) = b == a
hash(a::GF2, h::UInt) = hash(rep(a), h)
convert(::Type{Int}, a::GF2) = rep(a)
Base.Int(a::GF2) = rep(a)
show(io::IO, a::GF2) = print(io, "GF2(", rep(a), ")")
Random.rand(rng::AbstractRNG, ::Random.SamplerType{GF2}) = GF2(rand(rng, Bool))

"""A binary polynomial stored as nonnegative bits; bit `i` is coefficient `x^i`."""
struct GF2X
    _bits::BigInt
    function GF2X(b::BigInt)
        b >= 0 || throw(DomainError(b, "the bit representation must be nonnegative"))
        new(b)
    end
end
GF2X() = GF2X(BigInt(0))
GF2X(a::Integer) = GF2X(BigInt(a))
GF2X(a::GF2) = GF2X(BigInt(rep(a)))
function GF2X(c::AbstractVector)
    b = BigInt(0)
    for (i, a) in enumerate(c)
        !iszero(GF2(a)) && (b |= BigInt(1) << (i - 1))
    end
    GF2X(b)
end

bits(f::GF2X) = f._bits
field(::GF2X) = GF2
parent(::GF2X) = GF2
degree(f::GF2X) = iszero(f._bits) ? -1 : ndigits(f._bits, base = 2) - 1
deg(f::GF2X) = degree(f)
coeff(f::GF2X, i::Integer) = i < 0 ? throw(DomainError(i, "negative coefficient index")) : GF2(Int((f._bits >> i) & 1))
LeadCoeff(f::GF2X) = iszero(f) ? GF2(0) : GF2(1)
ConstTerm(f::GF2X) = coeff(f, 0)
coefficients(f::GF2X) = [coeff(f, i) for i in 0:degree(f)]
weight(f::GF2X) = sum(!iszero(coeff(f, i)) for i in 0:degree(f))
NumBits(f::GF2X) = degree(f) + 1
NumBytes(f::GF2X) = cld(NumBits(f), 8)
zero(::GF2X) = GF2X()
one(::GF2X) = GF2X(1)
zero(::Type{GF2X}) = GF2X()
one(::Type{GF2X}) = GF2X(1)
iszero(f::GF2X) = iszero(f._bits)
isone(f::GF2X) = f._bits == 1
==(f::GF2X, g::GF2X) = f._bits == g._bits
isequal(f::GF2X, g::GF2X) = f == g
hash(f::GF2X, h::UInt) = hash(f._bits, h)
monic(f::GF2X) = f
ismonic(f::GF2X) = !iszero(f)
show(io::IO, f::GF2X) = print(io, "GF2X(0x", string(f._bits, base = 16), ")")

+(f::GF2X, g::GF2X) = GF2X(xor(f._bits, g._bits))
-(f::GF2X, g::GF2X) = f + g
-(f::GF2X) = f

# ---- 字并行无进位乘(carry-less multiply)----
# 逐位版 *(f,g) 是 O(deg) 次 BigInt 移位/异或;下面把位掩码拆成 UInt64 limb,
# 用 O((deg/64)^2) 次 clmul64(UInt128,无 BigInt 分配)替代,大幅减少 BigInt 运算。
#
# clmul64 的 64×64→128 无进位积:
# - x86 且有 PCLMULQDQ:走硬件指令(llvm.x86.pclmulqdq 内蕴,由 Julia 编译器编译,
#   不链接外部库——仍是纯 Julia,只是用硬件指令)。单次 ~0.06ns vs 逐位 ~13ns(≈200×)。
# - 其它架构/旧 Julia:回退逐位并行(trailing_zeros 跳 1 位,仍 O(popcount))。
# _HAS_PCLMUL 仅做架构/接口检查(llvmcall 需编译器,不能在加载期冒烟测试;
# 函数体只在首次调用时编译,定义含 llvmcall 是安全的)。llvm.x86.pclmulqdq
# 自 LLVM 3.0(2011)稳定存在,Julia 1.11+ 均带 LLVM 15+,故架构检查已足够。
const _HAS_PCLMUL = (Sys.ARCH === :x86_64 || Sys.ARCH === :i686) &&
    isdefined(Base, :llvmcall)

if _HAS_PCLMUL
    # PCLMULQDQ:imm8=0 → 两操作数低 64 位相乘 → 128 位无进位积 {lo,hi}。
    @inline function _clmul64(a::UInt64, b::UInt64)::UInt128
        return Base.llvmcall("""
            %a = insertelement <2 x i64> zeroinitializer, i64 %0, i32 0
            %b = insertelement <2 x i64> zeroinitializer, i64 %1, i32 0
            %3 = call <2 x i64> @llvm.x86.pclmulqdq(<2 x i64> %a, <2 x i64> %b, i8 0)
            %4 = extractelement <2 x i64> %3, i32 0
            %5 = extractelement <2 x i64> %3, i32 1
            %6 = zext i64 %4 to i128
            %7 = zext i64 %5 to i128
            %8 = shl i128 %7, 64
            %9 = or i128 %6, %8
            ret i128 %9
            """, UInt128, Tuple{UInt64, UInt64}, a, b)
    end
else
    @inline function _clmul64(a::UInt64, b::UInt64)::UInt128
        r = UInt128(0)
        while b != 0
            l = trailing_zeros(b)
            r ⊻= UInt128(a) << l
            b &= b - 1
        end
        r
    end
end

# ---- VPCLMULQDQ(256-bit 向量化)与 3-limb Karatsuba(开关控制)---------------
# 默认关(见 switches.jl)。LLVM 内蕴名为 @llvm.x86.pclmulqdq.256(即 256-bit
# VPCLMULQDQ:两条 128-bit lane 各做一次 64×64 无进位乘)。只在 x86_64 且
# /proc/cpuinfo 同时报告 avx 与 vpclmulqdq 时 _HAS_VPCLMUL=true;否则静默回退。
function _probe_vpclmul()
    _HAS_PCLMUL || return false
    Sys.ARCH === :x86_64 || return false
    found = false
    try
        open("/proc/cpuinfo") do io
            for line in eachline(io)
                if startswith(line, "flags")
                    parts = split(line, ':'; limit = 2)
                    if length(parts) == 2
                        flags = split(parts[2])
                        found = ("vpclmulqdq" in flags) && ("avx" in flags)
                    end
                    break
                end
            end
        end
    catch
        found = false
    end
    return found
end
const _HAS_VPCLMUL = _probe_vpclmul()

if _HAS_VPCLMUL
    @inline function _vpclmul2(a0::UInt64, a1::UInt64, b0::UInt64, b1::UInt64)
        Base.llvmcall("""
            %az = insertelement <4 x i64> zeroinitializer, i64 %0, i32 0
            %a = insertelement <4 x i64> %az, i64 %1, i32 2
            %bz = insertelement <4 x i64> zeroinitializer, i64 %2, i32 0
            %b = insertelement <4 x i64> %bz, i64 %3, i32 2
            %r = call <4 x i64> @llvm.x86.pclmulqdq.256(<4 x i64> %a, <4 x i64> %b, i8 0)
            %r0 = extractelement <4 x i64> %r, i32 0
            %r1 = extractelement <4 x i64> %r, i32 1
            %r2 = extractelement <4 x i64> %r, i32 2
            %r3 = extractelement <4 x i64> %r, i32 3
            %s0 = insertvalue [4 x i64] undef, i64 %r0, 0
            %s1 = insertvalue [4 x i64] %s0, i64 %r1, 1
            %s2 = insertvalue [4 x i64] %s1, i64 %r2, 2
            %s3 = insertvalue [4 x i64] %s2, i64 %r3, 3
            ret [4 x i64] %s3
            """, NTuple{4,UInt64}, Tuple{UInt64,UInt64,UInt64,UInt64}, a0, a1, b0, b1)
    end
    @inline function _vpclmul_pair(a0::UInt64, a1::UInt64, b0::UInt64, b1::UInt64)
        r = _vpclmul2(a0, a1, b0, b1)
        return (UInt128(r[1]) | (UInt128(r[2]) << 64),
                UInt128(r[3]) | (UInt128(r[4]) << 64))
    end
else
    @inline _vpclmul_pair(a0::UInt64, a1::UInt64, b0::UInt64, b1::UInt64) =
        (_clmul64(a0, b0), _clmul64(a1, b1))
end

# 两个 64×64 积打包一次算(VPCLMUL 开启且 CPU 支持时用 256-bit 指令;否则回退标量)
@inline function _clmul_pair64(a0::UInt64, a1::UInt64, b0::UInt64, b1::UInt64)
    if _HAS_VPCLMUL && VPCLMUL[]
        return _vpclmul_pair(a0, a1, b0, b1)
    end
    return (_clmul64(a0, b0), _clmul64(a1, b1))
end

@inline _lo64(p::UInt128) = UInt64(p & 0xFFFFFFFFFFFFFFFF)
@inline _hi64(p::UInt128) = UInt64(p >> 64)

@inline function _clmul3_school(a::NTuple{3,UInt64}, b::NTuple{3,UInt64})::NTuple{6,UInt64}
    r = ntuple(_ -> UInt64(0), Val(6))
    @inbounds for i in 1:3
        ai = a[i]
        ai == 0 && continue
        for j in 1:3
            bj = b[j]
            bj == 0 && continue
            p = _clmul64(ai, bj)
            k = i + j - 1
            r = Base.setindex(r, r[k] ⊻ _lo64(p), k)
            r = Base.setindex(r, r[k+1] ⊻ _hi64(p), k + 1)
        end
    end
    return r
end

@inline function _clmul3_karatsuba(a::NTuple{3,UInt64}, b::NTuple{3,UInt64})::NTuple{6,UInt64}
    p0 = _clmul64(a[1], b[1])
    p1 = _clmul64(a[2], b[2])
    p2 = _clmul64(a[3], b[3])
    s01 = _clmul64(a[1] ⊻ a[2], b[1] ⊻ b[2])
    s12 = _clmul64(a[2] ⊻ a[3], b[2] ⊻ b[3])
    s02 = _clmul64(a[1] ⊻ a[3], b[1] ⊻ b[3])
    p01 = s01 ⊻ p0 ⊻ p1
    p12 = s12 ⊻ p1 ⊻ p2
    p02 = s02 ⊻ p0 ⊻ p2
    return (
        _lo64(p0),
        _hi64(p0) ⊻ _lo64(p01),
        _hi64(p01) ⊻ _lo64(p1) ⊻ _lo64(p02),
        _hi64(p1) ⊻ _hi64(p02) ⊻ _lo64(p12),
        _hi64(p12) ⊻ _lo64(p2),
        _hi64(p2),
    )
end

@inline function _clmul3_vpschool(a::NTuple{3,UInt64}, b::NTuple{3,UInt64})::NTuple{6,UInt64}
    q11, q12 = _clmul_pair64(a[1], a[1], b[1], b[2])
    q21, q22 = _clmul_pair64(a[2], a[2], b[1], b[2])
    q31, q32 = _clmul_pair64(a[3], a[3], b[1], b[2])
    q13, q23 = _clmul_pair64(a[1], a[2], b[3], b[3])
    q33 = _clmul64(a[3], b[3])
    return (
        _lo64(q11),
        _hi64(q11) ⊻ _lo64(q12) ⊻ _lo64(q21),
        _hi64(q12) ⊻ _hi64(q21) ⊻ _lo64(q13) ⊻ _lo64(q22) ⊻ _lo64(q31),
        _hi64(q13) ⊻ _hi64(q22) ⊻ _hi64(q31) ⊻ _lo64(q23) ⊻ _lo64(q32),
        _hi64(q23) ⊻ _hi64(q32) ⊻ _lo64(q33),
        _hi64(q33),
    )
end

@inline function _clmul3_vp_karatsuba(a::NTuple{3,UInt64}, b::NTuple{3,UInt64})::NTuple{6,UInt64}
    p0, p1 = _clmul_pair64(a[1], a[2], b[1], b[2])
    s01, s12 = _clmul_pair64(a[1] ⊻ a[2], a[2] ⊻ a[3], b[1] ⊻ b[2], b[2] ⊻ b[3])
    p2, s02 = _clmul_pair64(a[3], a[1] ⊻ a[3], b[3], b[1] ⊻ b[3])
    p01 = s01 ⊻ p0 ⊻ p1
    p12 = s12 ⊻ p1 ⊻ p2
    p02 = s02 ⊻ p0 ⊻ p2
    return (
        _lo64(p0),
        _hi64(p0) ⊻ _lo64(p01),
        _hi64(p01) ⊻ _lo64(p1) ⊻ _lo64(p02),
        _hi64(p1) ⊻ _hi64(p02) ⊻ _lo64(p12),
        _hi64(p12) ⊻ _lo64(p2),
        _hi64(p2),
    )
end

# 3×3 limb 无进位乘总入口:开关默认关 → schoolbook(与优化前相同);
# Karatsuba(6 次 64×64)仅在两个操作数最高 limb 均非零时启用(否则 school 更省)。
@inline function _clmul3(a::NTuple{3,UInt64}, b::NTuple{3,UInt64})::NTuple{6,UInt64}
    dense = (a[3] != 0) && (b[3] != 0)
    if KARATSUBA_CLMUL[]
        dense || return _clmul3_school(a, b)
        if VPCLMUL[] && _HAS_VPCLMUL
            return _clmul3_vp_karatsuba(a, b)
        end
        return _clmul3_karatsuba(a, b)
    elseif VPCLMUL[] && _HAS_VPCLMUL
        dense && return _clmul3_vpschool(a, b)
    end
    return _clmul3_school(a, b)
end

# BigInt ↔ limb 快速路径(GF2X 乘/除的热路径,转换占原 _clmul 耗时 ~51%):
# - _to_limbs:直接读 GMP limb(BigInt 内部 d::Ptr{UInt64}、size::Int32),比逐次移位快 ~40×;
#   带结构守卫,不匹配时回退移位版(跨 Julia 版本安全)。
# - _from_limbs:GMP __gmpz_import ccall(与 polynomial_mul.jl 同款),比逐次移位快 ~19×。
const _BIGINT_LIMBS_DIRECT = Sys.WORD_SIZE == 64 &&
    :d in fieldnames(BigInt) && :size in fieldnames(BigInt)

@inline function _to_limbs(x::BigInt)
    if _BIGINT_LIMBS_DIRECT
        n = abs(Int(x.size))
        n == 0 && return UInt64[0]
        limbs = Vector{UInt64}(undef, n)
        @inbounds for i in 1:n
            limbs[i] = unsafe_load(x.d, i)
        end
        return limbs
    end
    # 回退:逐次移位(结构守卫不通过时)
    limbs = UInt64[]
    while x != 0
        push!(limbs, UInt64(x & typemax(UInt64)))
        x >>= 64
    end
    isempty(limbs) && push!(limbs, UInt64(0))
    limbs
end

function _from_limbs(limbs::Vector{UInt64})
    r = BigInt(0)
    ccall((:__gmpz_import, Base.GMP.libgmp), Cvoid,
          (Ref{BigInt}, Csize_t, Cint, Csize_t, Cint, Csize_t, Ptr{UInt64}),
          r, length(limbs), -1, sizeof(UInt64), 0, 0, limbs)
    return r
end

# VPCLMULQDQ 通用多 limb 路径:每对 b limb 用一条 256-bit 指令同时算
# ai*b[j]、ai*b[j+1]。@noinline 让关开关时的 `_clmul` 保持原来的小热路径。
@noinline function _clmul_vp_limbs(la::Vector{UInt64}, lb::Vector{UInt64})::BigInt
    r = zeros(UInt64, length(la) + length(lb))
    @inbounds for i in 1:length(la)
        ai = la[i]
        ai == 0 && continue
        j = 1
        while j + 1 <= length(lb)
            bj, bj1 = lb[j], lb[j+1]
            if bj != 0 || bj1 != 0
                p0, p1 = _vpclmul_pair(ai, ai, bj, bj1)
                k = i + j - 1
                r[k]     ⊻= _lo64(p0)
                r[k+1]   ⊻= _hi64(p0) ⊻ _lo64(p1)
                r[k+2]   ⊻= _hi64(p1)
            end
            j += 2
        end
        if j <= length(lb)
            bj = lb[j]
            if bj != 0
                p = _clmul64(ai, bj)
                k = i + j - 1
                r[k]   ⊻= _lo64(p)
                r[k+1] ⊻= _hi64(p)
            end
        end
    end
    return _from_limbs(r)
end

@noinline function _clmul_opt(a::BigInt, b::BigInt, vp::Bool, kara::Bool)::BigInt
    la = _to_limbs(a)
    lb = _to_limbs(b)
    if (vp || kara) && length(la) == 3 && length(lb) == 3 &&
       la[3] != 0 && lb[3] != 0
        c = _clmul3((la[1], la[2], la[3]), (lb[1], lb[2], lb[3]))
        return _from_limbs(UInt64[c[1], c[2], c[3], c[4], c[5], c[6]])
    end
    if vp
        return _clmul_vp_limbs(la, lb)
    end
    r = zeros(UInt64, length(la) + length(lb))
    @inbounds for i in 1:length(la)
        ai = la[i]
        ai == 0 && continue
        for j in 1:length(lb)
            bj = lb[j]
            bj == 0 && continue
            p = _clmul64(ai, bj)
            k = i + j - 1
            r[k]     ⊻= _lo64(p)
            r[k+1]   ⊻= _hi64(p)
        end
    end
    return _from_limbs(r)
end

function _clmul(a::BigInt, b::BigInt)::BigInt
    (iszero(a) || iszero(b)) && return BigInt(0)
    vp = VPCLMUL[] && _HAS_VPCLMUL
    kara = KARATSUBA_CLMUL[]
    if vp || kara
        return _clmul_opt(a, b, vp, kara)
    end
    la = _to_limbs(a)
    lb = _to_limbs(b)
    r = zeros(UInt64, length(la) + length(lb))
    @inbounds for i in 1:length(la)
        ai = la[i]
        ai == 0 && continue
        @inbounds for j in 1:length(lb)
            bj = lb[j]
            bj == 0 && continue
            p = _clmul64(ai, bj)
            r[i + j - 1] ⊻= UInt64(p & 0xFFFFFFFFFFFFFFFF)   # 低 64 位(先掩码再截断,避免 InexactError)
            r[i + j]     ⊻= UInt64(p >> 64)                  # 高 64 位
        end
    end
    _from_limbs(r)
end

# ---- 可选 C 后端:libgf2x(纯 C、无状态、可选依赖)----
# 总开关(默认关 = 纯 Julia)。开启且 libgf2x 可用时,GF(2) 无进位乘经 ccall 路由到
# gf2x_mul。实测交叉点 ≈512 bit:以下本包 pclmul 循环更快(gf2x 通用分派开销,132bit 慢 1.29×),
# 以上 gf2x 的 Toom-Cook 快至 5×(8192bit:97µs→19µs)。故按阈值路由——开关打开永不亏。
# 库缺失时静默回退纯 Julia(两条路径结果逐位一致)。
# 注:libntl 是 C++ 库(符号修饰/模板/全局 GF2E::init 上下文),ccall 不可行;libgf2x 纯 C、
# API 稳定,故选为 C 后端。本包既有 ccall GMP(__gmpz_import/export)即同一模式——
# C 是可选加速而非必需依赖,默认行为与纯 Julia 完全相同。
const C_BACKEND = Ref(false)

"""
    set_c_backend!(enabled::Bool = true)

启用或禁用可选的 C 后端(libgf2x)做 GF(2) 多项式无进位乘。默认 `false`(纯 Julia)。
开启且加载期探测到 libgf2x 时,操作数 ≥ 512 bit 的 `GF2X` / `ModPoly{GF2}` 无进位乘
经 ccall 路由到 `gf2x_mul`(Toom-Cook);更小操作数及其余运算仍走纯 Julia。
两条路径结果逐位一致。返回新状态。
"""
function set_c_backend!(enabled::Bool = true)
    C_BACKEND[] = enabled
    return enabled
end

"""返回可选 C 后端(libgf2x)是否启用。"""
c_backend() = C_BACKEND[]

# 加载期探测:找可 dlopen 的库名(结果烘入镜像;ccall 首次调用时按名 dlopen)。
const _LIBGF2X_NAME = let found = nothing
    for n in ("libgf2x", "libgf2x.so.3", "libgf2x.so")
        try
            Libdl.dlopen(n)
            found = n
            break
        catch
        end
    end
    found
end
const _HAS_LIBGF2X = _LIBGF2X_NAME !== nothing

# 首次 ccall 失败(如预编译后库消失)置 true,此后不再重试(避免每调用抛异常)。
const _C_GF2X_BROKEN = Ref(false)

# 阈值:任一操作数 ≥512 bit 才用 gf2x。实测(纯乘法核心,3 轮中位,gf2x/Julia):
# 64bit 0.99×、132bit 1.29×、264bit 1.15×(Julia 循环快);512bit 0.71×、1024bit 0.52×、
# 4096bit 0.28×、8192bit 0.20×(gf2x Toom-Cook 快)。
const _C_GF2X_MIN_BITS = 512
const _C_GF2X_MIN_VAL = BigInt(1) << _C_GF2X_MIN_BITS

# gf2x_mul(c, a, an, b, bn):an/bn 是字数(非 bit 数),c 需 an+bn 字空间,成功返回 0。
function _gf2x_mul_limbs!(r::Vector{UInt64}, a::Vector{UInt64}, b::Vector{UInt64})::Bool
    rc = ccall((:gf2x_mul, _LIBGF2X_NAME), Cint,
               (Ptr{UInt64}, Ptr{UInt64}, Culong, Ptr{UInt64}, Culong),
               r, a, length(a), b, length(b))
    return rc == 0
end

# C 后端尝试(limb 级):返回 true = gf2x_mul 成功(r 已填);false = 调用方回退 Julia 循环。
# 阈值/开关检查放这里,_gf2_poly_mul 等热路径只多一次 Ref 读取(关时短路,~1ns)。
@inline function _c_gf2x_mul_limbs!(r::Vector{UInt64}, a::Vector{UInt64}, b::Vector{UInt64}, max_bits::Int)::Bool
    (C_BACKEND[] && _HAS_LIBGF2X && !_C_GF2X_BROKEN[] && max_bits >= _C_GF2X_MIN_BITS) || return false
    try
        return _gf2x_mul_limbs!(r, a, b)
    catch
        _C_GF2X_BROKEN[] = true
        return false
    end
end

# C 后端无进位乘(BigInt 级):失败返回 nothing(调用方回退纯 Julia)。
function _clmul_c(a::BigInt, b::BigInt)
    (iszero(a) || iszero(b)) && return BigInt(0)
    la = _to_limbs(a)
    lb = _to_limbs(b)
    r = zeros(UInt64, length(la) + length(lb))
    _c_gf2x_mul_limbs!(r, la, lb, max(length(la), length(lb)) * 64) || return nothing
    return _from_limbs(r)
end

function *(f::GF2X, g::GF2X)
    # C 后端路由(默认关;关时仅一次 Ref 读取即短路)
    if C_BACKEND[] && _HAS_LIBGF2X && !_C_GF2X_BROKEN[] &&
       (f._bits ≥ _C_GF2X_MIN_VAL || g._bits ≥ _C_GF2X_MIN_VAL)
        r = _clmul_c(f._bits, g._bits)
        r === nothing || return GF2X(r)
    end
    GF2X(_clmul(f._bits, g._bits))
end

+(f::GF2X, c::Number) = f + GF2X(GF2(c))
+(c::Number, f::GF2X) = f + c
-(f::GF2X, c::Number) = f + c
-(c::Number, f::GF2X) = f + c
*(f::GF2X, c::Number) = iszero(GF2(c)) ? GF2X() : f
*(c::Number, f::GF2X) = f * c

LeftShift(f::GF2X, n::Integer) = n >= 0 ? GF2X(f._bits << n) : throw(DomainError(n, "negative shift"))
RightShift(f::GF2X, n::Integer) = n >= 0 ? GF2X(f._bits >> n) : throw(DomainError(n, "negative shift"))
<<(f::GF2X, n::Integer) = LeftShift(f, n)
>>(f::GF2X, n::Integer) = RightShift(f, n)

function ^(f::GF2X, e::Integer)
    e >= 0 || throw(DomainError(e, "ordinary polynomial powers must be nonnegative"))
    result = one(f)
    base = f
    k = BigInt(e)
    while k > 0
        isodd(k) && (result *= base)
        k >>= 1
        k > 0 && (base *= base)
    end
    result
end

# ---- 字并行 GF(2) 多项式除法辅助(limb 级,避免逐位 BigInt 分配)----
# limb 数组小端:limbs[1] = bit 0..63。
@inline function _bitlength_limbs(limbs::Vector{UInt64})::Int
    for i in length(limbs):-1:1
        w = limbs[i]
        if w != 0
            return (i - 1) * 64 + (64 - leading_zeros(w))
        end
    end
    return 0
end

# r ^= (g << s),limb 级原地异或。r 必须有足够长度(调用方保证 ws+ng+1 <= length(r))。
@inline function _shl_xor_into!(r::Vector{UInt64}, g::Vector{UInt64}, s::Int)
    ws = s >> 6
    bs = s & 63
    ng = length(g)
    @inbounds for i in 1:ng
        gi = g[i]
        gi == 0 && continue
        r[ws + i] ⊻= gi << bs
        if bs != 0
            r[ws + i + 1] ⊻= gi >> (64 - bs)
        end
    end
    return nothing
end

# 逐位版(小商次数时固定开销低):保留为 _divrem_serial
function _divrem_serial(f::GF2X, g::GF2X, dg::Int)
    r = f._bits
    q = BigInt(0)
    gb = g._bits
    while r > 0
        dr = iszero(r) ? -1 : ndigits(r, base = 2) - 1
        dr >= dg || break
        shift = dr - dg
        q |= BigInt(1) << shift
        r = xor(r, gb << shift)
    end
    GF2X(q), GF2X(r)
end

# 字并行版(大商次数时摊销固定开销):limb 级移位/异或,无逐位 BigInt 分配
function _divrem_limb(f::GF2X, g::GF2X, df::Int, dg::Int)
    gl = _to_limbs(g._bits)
    ng = length(gl)
    nrl = max(cld(df + 1, 64), ((df - dg) >> 6) + ng + 2)
    rl = zeros(UInt64, nrl)
    fl = _to_limbs(f._bits)
    @inbounds for i in 1:min(length(fl), nrl)
        rl[i] = fl[i]
    end
    ql = zeros(UInt64, ((df - dg) >> 6) + 1)
    while true
        dr = _bitlength_limbs(rl) - 1
        dr >= dg || break
        s = dr - dg
        ql[(s >> 6) + 1] |= UInt64(1) << (s & 63)
        _shl_xor_into!(rl, gl, s)
    end
    GF2X(_from_limbs(ql)), GF2X(_from_limbs(rl))
end

# 混合分派:商次数(df-dg)小 → 逐位(固定开销低);大 → 字并行(摊销固定开销)。
# 阈值 32 由实测定:gf2x_mulmod(df-dg=132)走字并行(12×),XGCD 的小商 div 走逐位(不回归)。
function DivRem(f::GF2X, g::GF2X)
    iszero(g) && throw(DivideError())
    df, dg = degree(f), degree(g)
    if df < dg
        return GF2X(BigInt(0)), f
    end
    if df - dg < 32
        return _divrem_serial(f, g, dg)
    end
    _divrem_limb(f, g, df, dg)
end
div(f::GF2X, g::GF2X) = DivRem(f, g)[1]
rem(f::GF2X, g::GF2X) = DivRem(f, g)[2]
/(f::GF2X, g::GF2X) = div(f, g)
/(f::GF2X, c::Number) = iszero(GF2(c)) ? throw(DivideError()) : f

function gcd(f::GF2X, g::GF2X)
    a, b = f, g
    while !iszero(b)
        a, b = b, rem(a, b)
    end
    a
end
GCD(f::GF2X, g::GF2X) = gcd(f, g)

function XGCD(f::GF2X, g::GF2X)
    old_r, r = f, g
    old_s, s = one(f), zero(f)
    old_t, t = zero(f), one(f)
    while !iszero(r)
        q = div(old_r, r)
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    end
    old_r, old_s, old_t
end

function derivative(f::GF2X)
    result = BigInt(0)
    for i in 1:2:degree(f)
        !iszero(coeff(f, i)) && (result |= BigInt(1) << (i - 1))
    end
    GF2X(result)
end
diff(f::GF2X) = derivative(f)
evaluate(f::GF2X, x) = iszero(GF2(x)) ? ConstTerm(f) : GF2(weight(f) % 2)
compose(f::GF2X, g::GF2X) = begin
    result = zero(f)
    for i in degree(f):-1:0
        result = result * g + coeff(f, i)
    end
    result
end

function reverse(f::GF2X)
    iszero(f) && return f
    result = BigInt(0)
    for i in 0:degree(f)
        !iszero(coeff(f, i)) && (result |= BigInt(1) << (degree(f) - i))
    end
    GF2X(result)
end
truncate(f::GF2X, n::Integer) = begin
    n >= 0 || throw(DomainError(n, "negative truncation"))
    n == 0 ? GF2X() : GF2X(f._bits & ((BigInt(1) << n) - 1))
end
MulTrunc(f::GF2X, g::GF2X, n::Integer) = truncate(f * g, n)
MulMod(f::GF2X, g::GF2X, m::GF2X) = rem(f * g, m)

function InvMod(f::GF2X, m::GF2X)
    d, s, _ = XGCD(f, m)
    isone(d) || throw(DomainError(f, "polynomial inverse undefined"))
    rem(s, m)
end
function InvModStatus(f::GF2X, m::GF2X)
    d, s, _ = XGCD(f, m)
    isone(d) ? (true, rem(s, m)) : (false, zero(f))
end

function PowerMod(f::GF2X, e::Integer, m::GF2X)
    base = rem(f, m)
    k = BigInt(e)
    if k < 0
        base = InvMod(base, m)
        k = -k
    end
    result = rem(one(f), m)
    while k > 0
        isodd(k) && (result = MulMod(result, base, m))
        k >>= 1
        k > 0 && (base = MulMod(base, base, m))
    end
    result
end

function InvTrunc(f::GF2X, n::Integer)
    n >= 0 || throw(DomainError(n, "negative truncation"))
    n == 0 && return GF2X()
    iszero(ConstTerm(f)) && throw(DomainError(f, "constant term must be one"))
    g = GF2X(1)
    m = 1
    while m < n
        m2 = min(2m, Int(n))
        # In characteristic two, 2-f*g equals f*g, so Newton doubling
        # becomes g' = f*g^2 rather than the char-0-looking 1+f*g form.
        g = truncate(truncate(f, m2) * g * g, m2)
        m = m2
    end
    g
end

random_GF2X(n::Integer; rng::AbstractRNG = Random.default_rng()) = begin
    n >= 0 || throw(DomainError(n, "negative coefficient count"))
    GF2X(RandomBits(n; rng = rng))
end

to_modpoly(f::GF2X) = poly(GF2, coefficients(f))
from_modpoly(f::ModPoly) = field(f) == GF2 ? GF2X(coefficients(f)) : throw(ArgumentError("expected coefficients over GF2"))

struct GF2XFactorization
    unit::GF2
    factors::Vector{Tuple{GF2X,Int}}
end

function factor(f::GF2X; rng::AbstractRNG = Random.default_rng())
    iszero(f) && throw(DomainError(f, "zero has no factorization"))
    fac = factor(to_modpoly(f); rng = rng)
    GF2XFactorization(fac.unit, [(from_modpoly(g), m) for (g, m) in fac.factors])
end
function reconstruct(fac::GF2XFactorization)
    result = GF2X(fac.unit)
    for (g, m) in fac.factors
        result *= g^m
    end
    result
end
is_irreducible(f::GF2X) = is_irreducible(to_modpoly(f))
BuildIrredGF2X(n::Integer; rng::AbstractRNG = Random.default_rng()) = from_modpoly(BuildIrred(GF2, n; rng = rng))
FindRoots(f::GF2X; rng::AbstractRNG = Random.default_rng()) = FindRoots(to_modpoly(f); rng = rng)
FindRoot(f::GF2X; rng::AbstractRNG = Random.default_rng()) = FindRoot(to_modpoly(f); rng = rng)
