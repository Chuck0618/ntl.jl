# GF(2^m) extension-element specializations (pure Julia) ------------------------
#
# 本文件在 extension.jl 之后加载,为 GF(2) 基域的扩域提供更特化的方法:
#   - Frobenius 平方表(开关 FROBENIUS_SQUARING)
#   - Itoh–Tsujii 求逆(开关 ITOH_TSUJII_INV)
#   - Barrett 约化(开关 BARRETT_REDUCTION)
#   - isbits limb 表示(开关 LIMB_EXTENSION_REP,构造 field 时生效)
#   - 小域查找表(开关 SMALL_FIELD_TABLES)
# 所有开关默认关;关闭时走原 ModPoly 路径,行为逐位一致。
#
# 元素表示由 field 的 cache 类型参数 L 静态决定:
#   L=false → 元素 `_rep::ModPoly{GF2}`(默认;与优化前完全相同的表示)
#   L=true  → 元素 `_rep::_LimbBits`(3×UInt64,值语义,无系数 Vector 堆分配)

const _GF2PolyElem = ExtensionElem{GF2,DataType,_GF2ExtCache{false},ModPoly{GF2,DataType}}
const _GF2LimbElem = ExtensionElem{GF2,DataType,_GF2ExtCache{true},_LimbBits}
const _GF2PolyField = ExtensionField{GF2,DataType,_GF2ExtCache{false}}
const _GF2LimbField = ExtensionField{GF2,DataType,_GF2ExtCache{true}}

@inline _is_limb_type(::Type{_GF2ExtCache{true}}) = true
@inline _is_limb_type(::Type{<:_GF2ExtCache}) = false

@inline function _limb_to_modpoly(E::ExtensionField{GF2,DataType,<:_GF2ExtCache}, x::_LimbBits)
    # _limb3_to_polyvec 已按最高置位截断,直接构造 ModPoly 避免 _make_poly 的二次拷贝
    coeffs = _limb3_to_polyvec(x, E._cache.m)
    return ModPoly{GF2,DataType}(GF2, coeffs)
end

@inline _from_limb(E::_GF2PolyField, x::_LimbBits) =
    _raw_extension(E, _limb_to_modpoly(E, x))
@inline _from_limb(E::_GF2LimbField, x::_LimbBits) =
    _raw_limb_extension(E, x)

@inline _elem_limb(a::_GF2PolyElem) = _coeffs_to_limb3(a._rep._coeffs)
@inline _elem_limb(a::_GF2LimbElem) = a._rep

# ---- lazy table builders ------------------------------------------------------

function _get_frob!(cache::_GF2ExtCache)::_FrobeniusTable
    t = cache.frob
    if t === nothing
        lock(cache.lock)
        try
            t = cache.frob
            if t === nothing
                t = _build_frobenius_table(cache.m, cache.fbig)
                cache.frob = t
            end
        finally
            unlock(cache.lock)
        end
    end
    return t::_FrobeniusTable
end

function _get_frobpow!(cache::_GF2ExtCache)::_FrobeniusPowChain
    c = cache.frobpow
    if c === nothing
        lock(cache.lock)
        try
            c = cache.frobpow
            if c === nothing
                tab = cache.frob
                if tab === nothing
                    tab = _build_frobenius_table(cache.m, cache.fbig)
                    cache.frob = tab
                end
                c = _build_frobpow_chain(tab, cache.m)
                cache.frobpow = c
            end
        finally
            unlock(cache.lock)
        end
    end
    return c::_FrobeniusPowChain
end

function _get_barrett!(cache::_GF2ExtCache)::_GF2Barrett
    bd = cache.barrett
    if bd === nothing
        lock(cache.lock)
        try
            bd = cache.barrett
            if bd === nothing
                bd = _build_barrett(cache.m, cache.fbig)
                cache.barrett = bd
            end
        finally
            unlock(cache.lock)
        end
    end
    return bd::_GF2Barrett
end

function _get_small!(cache::_GF2ExtCache)::_SmallFieldTables
    t = cache.small
    if t === nothing
        lock(cache.lock)
        try
            t = cache.small
            if t === nothing
                m = cache.m
                fbits = Int(cache.f4[1] & ((UInt64(1) << (m + 1)) - UInt64(1)))
                t = _build_small_tables(m, fbits)
                cache.small = t
            end
        finally
            unlock(cache.lock)
        end
    end
    return t::_SmallFieldTables
end

# ---- low-level limb arithmetic ------------------------------------------------

@inline function _mul_limb(x::_LimbBits, y::_LimbBits, cache::_GF2ExtCache)::_LimbBits
    p = _clmul_nt(x.w, y.w)
    if BARRETT_REDUCTION[]
        return _barrett_reduce_limb(p, _get_barrett!(cache))
    end
    return _limb_reduce_school(p, cache.f4, cache.m)
end

function _inv_it_limb(a::_LimbBits, cache::_GF2ExtCache)::_LimbBits
    m = cache.m
    m <= 1 && return a
    chain = _get_frobpow!(cache)
    n = m - 1
    beta = a
    len = 1
    if n > 1
        nbits = ndigits(n, base = 2)
        for bitpos in (nbits - 2):-1:0
            blk = _apply_sqr_block(beta, chain, len)
            beta = _mul_limb(blk, beta, cache)
            len <<= 1
            if ((n >> bitpos) & 1) == 1
                beta = _mul_limb(_apply_frob_limb(chain.tables[1], beta), a, cache)
                len += 1
            end
        end
    end
    return _apply_frob_limb(chain.tables[1], beta)
end

# ---- constructors & constants -------------------------------------------------

function (E::_GF2PolyField)(p::ModPoly{GF2,DataType})
    return _raw_extension(E, rem(p, E._modulus))
end
function (E::_GF2LimbField)(p::ModPoly{GF2,DataType})
    r = rem(p, E._modulus)
    return _raw_limb_extension(E, _coeffs_to_limb3(r._coeffs))
end

zero(E::_GF2PolyField) = _raw_extension(E, zero(E._modulus))
one(E::_GF2PolyField) = _raw_extension(E, one(E._modulus))
zero(E::_GF2LimbField) = _raw_limb_extension(E, _LIMB_ZERO)
one(E::_GF2LimbField) = _raw_limb_extension(E, _LIMB_ONE)

# ---- element operations -------------------------------------------------------

function +(a::_GF2LimbElem, b::_GF2LimbElem)
    E = _check_extension_parents(a, b)
    return _raw_limb_extension(E, _LimbBits(map(⊻, a._rep.w, b._rep.w)))
end
function -(a::_GF2LimbElem, b::_GF2LimbElem)
    E = _check_extension_parents(a, b)
    return _raw_limb_extension(E, _LimbBits(map(⊻, a._rep.w, b._rep.w)))
end
-(a::_GF2LimbElem) = a

@inline function _small_index(x::_LimbBits, tab::_SmallFieldTables)::Int
    return Int(x.w[1] & UInt64(tab.size - 1))
end

@inline _small_result(E::_GF2LimbField, z::UInt8) =
    _raw_limb_extension(E, _LimbBits((UInt64(z), UInt64(0), UInt64(0))))
@inline _small_result(E::_GF2PolyField, z::UInt8) =
    _from_limb(E, _LimbBits((UInt64(z), UInt64(0), UInt64(0))))

@noinline function _gf2_poly_mul_opt(a::_GF2PolyElem, b::_GF2PolyElem, E, cache)
    if SMALL_FIELD_TABLES[] && cache.m <= 8
        tab = _get_small!(cache)
        ia = _small_index(_elem_limb(a), tab)
        ib = _small_index(_elem_limb(b), tab)
        return _small_result(E, tab.mul[ia * tab.size + ib + 1])
    end
    if BARRETT_REDUCTION[] && cache.m <= _EXT_MAX_LIMB_DEGREE
        z = _mul_limb(_elem_limb(a), _elem_limb(b), cache)
        return _from_limb(E, z)
    end
    return _raw_extension(E, MulMod(a._rep, b._rep, E._modulus))
end

@inline function *(a::_GF2PolyElem, b::_GF2PolyElem)
    E = _check_extension_parents(a, b)
    if SMALL_FIELD_TABLES[] || BARRETT_REDUCTION[]
        return _gf2_poly_mul_opt(a, b, E, E._cache)
    end
    return _raw_extension(E, MulMod(a._rep, b._rep, E._modulus))
end

function *(a::_GF2LimbElem, b::_GF2LimbElem)
    E = _check_extension_parents(a, b)
    cache = E._cache
    if SMALL_FIELD_TABLES[] && cache.m <= 8
        tab = _get_small!(cache)
        ia = _small_index(a._rep, tab)
        ib = _small_index(b._rep, tab)
        return _small_result(E, tab.mul[ia * tab.size + ib + 1])
    end
    z = _mul_limb(a._rep, b._rep, cache)
    return _raw_limb_extension(E, z)
end

@noinline function _gf2_sqr_opt(a::ExtensionElem{GF2,DataType,R}, E, cache) where {R<:_GF2ExtCache}
    if SMALL_FIELD_TABLES[] && cache.m <= 8
        tab = _get_small!(cache)
        x = _elem_limb(a)
        ia = _small_index(x, tab)
        return _small_result(E, tab.mul[ia * tab.size + ia + 1])
    end
    if FROBENIUS_SQUARING[] && cache.m <= _EXT_MAX_LIMB_DEGREE
        n = @atomic cache.frob_count
        if cache.frob !== nothing || n >= _FROB_MIN_SQUARINGS
            tab = _get_frob!(cache)
            return _from_limb(E, _apply_frob_limb(tab, _elem_limb(a)))
        end
        @atomic cache.frob_count = n + 1
    end
    # 小域 poly 表示 + Barrett: 逐次转 limb 再转回的开销超过直接 packed 平方,
    # 故 m ≤ 8 仍走原 MulMod 平方(mul 仍受益于 Barrett);limb 表示无转换开销。
    if !_is_limb_type(R) && BARRETT_REDUCTION[] && cache.m <= 8
        return _raw_extension(E, MulMod(a._rep, a._rep, E._modulus))
    end
    return a * a
end

@inline function sqr(a::ExtensionElem{GF2,DataType,R}) where {R<:_GF2ExtCache}
    if _is_limb_type(R) || SMALL_FIELD_TABLES[] || FROBENIUS_SQUARING[] ||
       BARRETT_REDUCTION[]
        E = parent(a)
        return _gf2_sqr_opt(a, E, E._cache)
    end
    E = parent(a)
    return _raw_extension(E, MulMod(a._rep, a._rep, E._modulus))
end

@noinline function _gf2_inv_opt(a::ExtensionElem{GF2,DataType,R}, E, cache) where {R<:_GF2ExtCache}
    if SMALL_FIELD_TABLES[] && cache.m <= 8
        tab = _get_small!(cache)
        ia = _small_index(_elem_limb(a), tab)
        return _small_result(E, tab.inv[ia + 1])
    end
    if ITOH_TSUJII_INV[] && 1 <= cache.m <= _EXT_MAX_LIMB_DEGREE
        n = @atomic cache.it_count
        if cache.frobpow !== nothing || n >= _IT_MIN_INVERSIONS
            return _from_limb(E, _inv_it_limb(_elem_limb(a), cache))
        end
        @atomic cache.it_count = n + 1
    end
    if _is_limb_type(R)
        r = InvMod(_limb_to_modpoly(E, a._rep), E._modulus)
        return _raw_limb_extension(E, _coeffs_to_limb3(r._coeffs))
    end
    return _raw_extension(E, InvMod(a._rep, E._modulus))
end

function inv(a::ExtensionElem{GF2,DataType,R}) where {R<:_GF2ExtCache}
    iszero(a) && throw(DomainError(a, "zero is not invertible"))
    E = parent(a)
    cache = E._cache
    if _is_limb_type(R) || SMALL_FIELD_TABLES[] ||
       (ITOH_TSUJII_INV[] && cache.m <= _EXT_MAX_LIMB_DEGREE)
        return _gf2_inv_opt(a, E, cache)
    end
    return _raw_extension(E, InvMod(a._rep, E._modulus))
end

function power(a::ExtensionElem{GF2,DataType,R}, e::Integer) where {R<:_GF2ExtCache}
    E = parent(a)
    cache = E._cache
    m = cache.m
    # 仅当某个已启用开关确实作用于这个域时才走自定义平方-乘循环;
    # 否则保留原 `PowerMod` 路径(例如 ITOH 只影响求逆,不影响正指数幂;
    # SMALL_FIELD_TABLES 只作用于 m ≤ 8 的域),避免无关开关拖慢幂运算。
    custom = _is_limb_type(R) ||
             (BARRETT_REDUCTION[] && m <= _EXT_MAX_LIMB_DEGREE) ||
             (FROBENIUS_SQUARING[] && m <= _EXT_MAX_LIMB_DEGREE) ||
             (SMALL_FIELD_TABLES[] && m <= 8) ||
             (e < 0 && ITOH_TSUJII_INV[] && 1 <= m <= _EXT_MAX_LIMB_DEGREE)
    if custom
        bn = BigInt(e)
        base = a
        if bn < 0
            base = inv(base)
            bn = -bn
        end
        result = one(E)
        while bn > 0
            isodd(bn) && (result = result * base)
            bn >>= 1
            bn > 0 && (base = sqr(base))
        end
        return result
    end
    # PowerMod 已返回约化结果,直接 _raw_extension 包装,省去 E(...) 里冗余的第二次 rem
    return _raw_extension(E, PowerMod(a._rep, e, E._modulus))
end

==(a::_GF2PolyElem, b::_GF2PolyElem) =
    parent(a) == parent(b) && a._rep == b._rep
==(a::_GF2LimbElem, b::_GF2LimbElem) =
    parent(a) == parent(b) && a._rep.w == b._rep.w
isequal(a::Union{_GF2PolyElem,_GF2LimbElem}, b::Union{_GF2PolyElem,_GF2LimbElem}) = a == b

iszero(a::_GF2PolyElem) = iszero(a._rep)
@inline iszero(a::_GF2LimbElem) =
    a._rep.w[1] == 0 && a._rep.w[2] == 0 && a._rep.w[3] == 0
isone(a::_GF2PolyElem) = isone(a._rep)
@inline isone(a::_GF2LimbElem) =
    a._rep.w[1] == UInt64(1) && a._rep.w[2] == 0 && a._rep.w[3] == 0
