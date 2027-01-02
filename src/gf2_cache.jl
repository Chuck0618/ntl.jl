# GF(2^m) field acceleration internals (pure Julia) -----------------------------
#
# 本文件在 binary.jl 之后、extension.jl 之前加载:提供
#   - `_LimbBits`:isbits 的 192-bit(3×UInt64)GF(2) 多项式表示;
#   - 定长 NTuple 无进位乘/移位/XOR(零堆分配,配合 PCLMULQDQ/VPCLMULQDQ);
#   - Frobenius 平方表(α^(2i) mod f)与 Frobenius 幂链(供 Itoh–Tsujii 求逆);
#   - Barrett 预计算 (μ = ⌊x^{2m}/f⌋, 特征 2 版);
#   - 小域查找表;
#   - `_GF2ExtCache`:挂在 ExtensionField 上的惰性缓存(表/μ/计数器)。
#
# 所有 limb 加速路径只对 m ≤ `_EXT_MAX_LIMB_DEGREE` (=192) 的 GF(2^m) 生效;
# 更大的 m 由调用方回退到通用 ModPoly 路径。全部纯 Julia。

const _EXT_LIMB_W = 3
const _EXT_MAX_LIMB_DEGREE = 64 * _EXT_LIMB_W   # 192 bit 元素;模多项式 ≤ 193 bit(4 limbs)
const _MOD_LIMB_W = 4
const _PROD_LIMB_W = _EXT_LIMB_W + _EXT_LIMB_W  # 6 limbs (≤ 384 bit)

"""192-bit GF(2) 元素的 isbits 表示(limbs 小端;高位必须为 0)。"""
struct _LimbBits
    w::NTuple{3,UInt64}
end
const _LIMB_ZERO = _LimbBits((0x0000000000000000, 0x0000000000000000, 0x0000000000000000))
const _LIMB_ONE = _LimbBits((0x0000000000000001, 0x0000000000000000, 0x0000000000000000))

# ---- 定长元组工具 -------------------------------------------------------------

"""Truncate/pad an `NTuple{NA,UInt64}` to `NTuple{M,UInt64}`."""
@inline function _resize_nt(a::NTuple{NA,UInt64}, ::Val{M}) where {NA,M}
    ntuple(i -> i <= NA ? a[i] : UInt64(0), Val(M))
end

@inline _xor_nt(a::NTuple{N,UInt64}, b::NTuple{N,UInt64}) where {N} = map(⊻, a, b)

@inline function _bitlength_nt(a::NTuple{N,UInt64}) where {N}
    @inbounds for i in N:-1:1
        w = a[i]
        w == 0 || return (i - 1) * 64 + (64 - leading_zeros(w))
    end
    return 0
end

@inline function _shr_nt(a::NTuple{N,UInt64}, s::Int) where {N}
    ws = s >> 6
    bs = s & 63
    ws >= N && return ntuple(_ -> UInt64(0), Val(N))
    r = ntuple(_ -> UInt64(0), Val(N))
    @inbounds for i in 1:N
        j = i + ws
        v = j <= N ? a[j] >> bs : UInt64(0)
        if bs != 0 && j + 1 <= N
            v |= a[j+1] << (64 - bs)
        end
        r = Base.setindex(r, v, i)
    end
    return r
end

@inline function _shl_nt(a::NTuple{N,UInt64}, s::Int) where {N}
    ws = s >> 6
    bs = s & 63
    r = ntuple(_ -> UInt64(0), Val(N))
    ws >= N && return r
    @inbounds for i in (ws + 1):N
        j = i - ws
        v = a[j] << bs
        if bs != 0 && j > 1
            v |= a[j-1] >> (64 - bs)
        end
        r = Base.setindex(r, v, i)
    end
    return r
end

# 3×3 特化:走 binary.jl 的 `_clmul3`(VPCLMUL/Karatsuba 开关;关闭时 schoolbook)。
@inline function _clmul_nt(a::NTuple{3,UInt64}, b::NTuple{3,UInt64})::NTuple{6,UInt64}
    return _clmul3(a, b)
end

# 3×4(Barrett 中的 q·μ、q·f):m ≤ 191 时第 4 limb 恒为 0,退化为 3×3 快路径。
@inline function _clmul_nt(a::NTuple{3,UInt64}, b::NTuple{4,UInt64})::NTuple{7,UInt64}
    if b[4] == 0
        r = _clmul3(a, (b[1], b[2], b[3]))
        return (r[1], r[2], r[3], r[4], r[5], r[6], UInt64(0))
    end
    r = ntuple(_ -> UInt64(0), Val(7))
    @inbounds for i in 1:3
        ai = a[i]
        ai == 0 && continue
        for j in 1:4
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

# 两个 ≤4-limb 操作数的无进位乘,输出长度 NA+NB(不截断;高位由调用方处理)。
@inline function _clmul_nt(a::NTuple{NA,UInt64}, b::NTuple{NB,UInt64}) where {NA,NB}
    r = ntuple(_ -> UInt64(0), Val(NA + NB))
    @inbounds for i in 1:NA
        ai = a[i]
        ai == 0 && continue
        for j in 1:NB
            bj = b[j]
            bj == 0 && continue
            p = _clmul64(ai, bj)
            k = i + j - 1
            r = Base.setindex(r, r[k] ⊻ UInt64(p & 0xFFFFFFFFFFFFFFFF), k)
            r = Base.setindex(r, r[k+1] ⊻ UInt64(p >> 64), k + 1)
        end
    end
    return r
end

# ---- 系数向量 ↔ limb 表示 -----------------------------------------------------

@inline function _coeffs_to_limb3(c::Vector{GF2})::_LimbBits
    a = UInt64(0)
    b = UInt64(0)
    d = UInt64(0)
    n = length(c)
    @inbounds for i in 1:min(n, _EXT_MAX_LIMB_DEGREE)
        c[i].bit || continue
        w = (i - 1) >> 6
        bit = (i - 1) & 63
        if w == 0
            a |= UInt64(1) << bit
        elseif w == 1
            b |= UInt64(1) << bit
        else
            d |= UInt64(1) << bit
        end
    end
    return _LimbBits((a, b, d))
end

@inline _coeffs_to_limb4(c::Vector{GF2})::NTuple{4,UInt64} = _resize_nt(_coeffs_to_limb3(c).w, Val(4))

@inline function _limb3_bitlength(x::_LimbBits)::Int
    _bitlength_nt(x.w)
end

"""Unpack a limb value to a trimmed `Vector{GF2}` (bits ≥ m are ignored/masked)."""
function _limb3_to_polyvec(x::_LimbBits, m::Int)::Vector{GF2}
    hi = min(_limb3_bitlength(x), m)
    hi <= 0 && return GF2[]
    c = Vector{GF2}(undef, hi)
    w = x.w
    @inbounds for i in 0:(hi - 1)
        c[i+1] = GF2(((w[(i >> 6) + 1] >> (i & 63)) & 0x1) == 0x1)
    end
    return c
end

function _polyvec_to_bigint(c::Vector{GF2})::BigInt
    isempty(c) && return BigInt(0)
    ls = zeros(UInt64, cld(length(c), 64))
    @inbounds for i in eachindex(c)
        c[i].bit && (ls[((i - 1) >> 6) + 1] |= UInt64(1) << ((i - 1) & 63))
    end
    return _from_limbs(ls)
end

function _bigint_to_limb4(x::BigInt)::NTuple{4,UInt64}
    ls = _to_limbs(x)
    return ntuple(i -> i <= length(ls) ? ls[i] : UInt64(0), Val(4))
end

function _bigint_to_limb3(x::BigInt)::_LimbBits
    t = _bigint_to_limb4(x)
    return _LimbBits((t[1], t[2], t[3]))
end

function _limb3_to_bigint(x::_LimbBits)::BigInt
    return _from_limbs(UInt64[x.w[1], x.w[2], x.w[3]])
end

# ---- Frobenius 平方表 ---------------------------------------------------------
# 特征 2: (Σ a_i x^i)^2 = Σ a_i x^{2i} mod f = XOR_{i: a_i=1} T[i],T[i] = x^{2i} mod f。
# 平方是线性映射,一次平方只需对置位查表异或(无乘法)。

struct _FrobeniusTable
    m::Int
    entries::Vector{_LimbBits}   # entries[i+1] = x^(2i) mod f, i = 0..m-1
end

"""Map `x → x^2 mod f`, i.e. apply a precomputed Frobenius table."""
@inline function _apply_frob_limb(tab::_FrobeniusTable, x::_LimbBits)::_LimbBits
    a = UInt64(0)
    b = UInt64(0)
    c = UInt64(0)
    entries = tab.entries
    w1, w2, w3 = x.w
    @inbounds begin
        w = w1
        while w != 0
            l = trailing_zeros(w)
            w &= w - 1
            e = entries[l + 1].w
            a ⊻= e[1]; b ⊻= e[2]; c ⊻= e[3]
        end
        w = w2
        while w != 0
            l = trailing_zeros(w)
            w &= w - 1
            e = entries[l + 65].w
            a ⊻= e[1]; b ⊻= e[2]; c ⊻= e[3]
        end
        w = w3
        while w != 0
            l = trailing_zeros(w)
            w &= w - 1
            e = entries[l + 129].w
            a ⊻= e[1]; b ⊻= e[2]; c ⊻= e[3]
        end
    end
    return _LimbBits((a, b, c))
end

"""
    _build_frobenius_table(m, fbig) -> _FrobeniusTable

Precompute `T[i] = x^(2i) mod f` for `i = 0..m-1` (m ≤ 192). Iteratively
`cur ← cur·x² mod f`; since deg(cur·x²) ≤ m+1, reduction is ≤ 2 XORs with f.
"""
function _build_frobenius_table(m::Int, fbig::BigInt)::_FrobeniusTable
    entries = Vector{_LimbBits}(undef, m)
    cur = BigInt(1)
    @inbounds for i in 1:m
        entries[i] = _bigint_to_limb3(cur)
        cur <<= 2
        while cur != 0
            d = Int(ndigits(cur, base = 2)) - 1
            d < m && break
            cur ⊻= fbig << (d - m)
        end
    end
    return _FrobeniusTable(m, entries)
end

"""Compose a Frobenius table with itself: image of x^i becomes M(M(x^i))."""
function _compose_frob(tab::_FrobeniusTable)::_FrobeniusTable
    ents = tab.entries
    m = tab.m
    new = Vector{_LimbBits}(undef, m)
    @inbounds for i in 1:m
        new[i] = _apply_frob_limb(tab, ents[i])
    end
    return _FrobeniusTable(m, new)
end

"""Precomputed chain of squaring-power linear maps: tables[k+1] = squaring^(2^k)."""
struct _FrobeniusPowChain
    tables::Vector{_FrobeniusTable}
end

function _build_frobpow_chain(tab::_FrobeniusTable, m::Int)::_FrobeniusPowChain
    ntables = max(1, ndigits(max(m - 1, 1), base = 2))
    tables = Vector{_FrobeniusTable}(undef, ntables)
    tables[1] = tab
    for k in 2:ntables
        tables[k] = _compose_frob(tables[k-1])
    end
    return _FrobeniusPowChain(tables)
end

"""Apply `len` squarings using the chain (binary decomposition of `len`)."""
@inline function _apply_sqr_block(x::_LimbBits, chain::_FrobeniusPowChain, len::Int)::_LimbBits
    k = 1
    n = len
    tables = chain.tables
    while n > 0
        isodd(n) && (x = _apply_frob_limb(tables[k], x))
        n >>= 1
        k += 1
    end
    return x
end

# ---- Barrett 约化(特征 2)-----------------------------------------------------
# 对 f 首一、deg f = m,μ = ⌊x^{2m}/f⌋。对 deg r ≤ 2m-2:
#   q1 = r >> (m-1); q2 = q1·μ; q3 = q2 >> (m+1); r' = r + q3·f
# 则 q3 精确等于 ⌊r/f⌋ 且 deg r' < m(随机+穷举测试验证,见 test/optimization_switches.jl)。

struct _GF2Barrett
    m::Int
    f::NTuple{4,UInt64}
    mu::NTuple{4,UInt64}
end

function _gf2_quotient_big(a::BigInt, b::BigInt)::BigInt
    iszero(b) && throw(DivideError())
    db = Int(ndigits(b, base = 2)) - 1
    q = BigInt(0)
    while a != 0
        da = Int(ndigits(a, base = 2)) - 1
        da < db && break
        s = da - db
        q |= BigInt(1) << s
        a ⊻= b << s
    end
    return q
end

function _build_barrett(m::Int, fbig::BigInt)::_GF2Barrett
    mu_big = _gf2_quotient_big(BigInt(1) << (2m), fbig)
    return _GF2Barrett(m, _bigint_to_limb4(fbig), _bigint_to_limb4(mu_big))
end

@inline function _barrett_reduce_limb(r::NTuple{6,UInt64}, bd::_GF2Barrett)::_LimbBits
    n = bd.m
    q1_3 = _resize_nt(_shr_nt(r, n - 1), Val(3))
    q2 = _clmul_nt(q1_3, bd.mu)              # 3×4 → 7 limbs
    q3_3 = _resize_nt(_shr_nt(q2, n + 1), Val(3))
    q3f = _clmul_nt(q3_3, bd.f)              # 3×4 → 7 limbs
    rf = _xor_nt(_resize_nt(r, Val(7)), q3f)
    return _LimbBits(_resize_nt(rf, Val(3)))
end

"""Schoolbook long division of a 6-limb product by the modulus (Barrett off fallback)."""
function _limb_reduce_school(p::NTuple{6,UInt64}, f::NTuple{4,UInt64}, m::Int)::_LimbBits
    r = p
    @inbounds for d in (2m - 2):-1:m
        w = d >> 6
        b = d & 63
        if (r[w+1] >> b) & 0x1 == 0x1
            s = d - m
            # 先补零到 6 limbs 再左移:f 左移 s 后可达 2m-1 位(> 4 limbs 宽度)
            r = _xor_nt(r, _shl_nt(_resize_nt(f, Val(6)), s))
        end
    end
    return _LimbBits(_resize_nt(r, Val(3)))
end

# ---- 小域查找表(m ≤ 8)--------------------------------------------------------

struct _SmallFieldTables
    m::Int
    size::Int
    mul::Vector{UInt8}
    inv::Vector{UInt8}
end

function _small_poly_mul(a::Int, b::Int, fbits::Int, m::Int)::Int
    p = 0
    y = b
    while y != 0
        l = trailing_zeros(y)
        p ⊻= a << l
        y &= y - 1
    end
    while p != 0
        d = 63 - leading_zeros(p)
        d < m && break
        p ⊻= fbits << (d - m)
    end
    return p
end

function _build_small_tables(m::Int, fbits::Int)::_SmallFieldTables
    sz = 1 << m
    mul = Vector{UInt8}(undef, sz * sz)
    @inbounds for a in 0:(sz - 1), b in 0:(sz - 1)
        mul[a * sz + b + 1] = UInt8(_small_poly_mul(a, b, fbits, m))
    end
    inv = zeros(UInt8, sz)
    @inbounds for a in 1:(sz - 1)
        for b in 1:(sz - 1)
            if mul[a * sz + b + 1] == 1
                inv[a + 1] = UInt8(b)
                break
            end
        end
    end
    return _SmallFieldTables(m, sz, mul, inv)
end

# ---- 每域缓存 -----------------------------------------------------------------

struct _NoExtCache end
const _NO_EXT_CACHE = _NoExtCache()

# 类型参数 L 在构造 field 时确定元素表示:L=true → `_LimbBits`(isbits 定长),
# L=false → `ModPoly{GF2}`。这样元素类型完全具体,热路径无 Union 分派。
mutable struct _GF2ExtCache{L}
    m::Int
    fbig::BigInt
    f4::NTuple{4,UInt64}
    frob::Union{Nothing,_FrobeniusTable}
    @atomic frob_count::Int
    frobpow::Union{Nothing,_FrobeniusPowChain}
    @atomic it_count::Int
    barrett::Union{Nothing,_GF2Barrett}
    small::Union{Nothing,_SmallFieldTables}
    lock::ReentrantLock
    function _GF2ExtCache{L}(m::Int, fbig::BigInt, f4::NTuple{4,UInt64}) where {L}
        new{L}(m, fbig, f4, nothing, 0, nothing, 0, nothing, nothing, ReentrantLock())
    end
end

function _make_gf2_cache(m::ModPoly{GF2,DataType})
    md = degree(m)
    fbig = _polyvec_to_bigint(m._coeffs)
    f4 = md <= _EXT_MAX_LIMB_DEGREE ? _bigint_to_limb4(fbig) : ntuple(_ -> UInt64(0), Val(4))
    limb = LIMB_EXTENSION_REP[] && 1 <= md <= _EXT_MAX_LIMB_DEGREE
    return limb ? _GF2ExtCache{true}(md, fbig, f4) : _GF2ExtCache{false}(md, fbig, f4)
end

# 表构建阈值(按实测 build 成本 / 每次节省 设定;见 benchmark 文档)
const _FROB_MIN_SQUARINGS = 64    # 平方表建表 ~百 µs,单次平方节省 ~1µs
const _IT_MIN_INVERSIONS = 8      # Frobenius 幂链建链 ~百 µs,单次求逆节省 ~30µs
