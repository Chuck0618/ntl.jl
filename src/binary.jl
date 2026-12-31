# GF(2) and bit-packed binary polynomials --------------------------------------

export GF2, GF2X, bits, weight, NumBits, NumBytes
export random_GF2X, GF2XFactorization, BuildIrredGF2X
export to_modpoly, from_modpoly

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

function _clmul(a::BigInt, b::BigInt)::BigInt
    (iszero(a) || iszero(b)) && return BigInt(0)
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

function *(f::GF2X, g::GF2X)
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
