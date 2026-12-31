# Optional polynomial multiplication acceleration ------------------------------

export set_polynomial_acceleration!, polynomial_acceleration, poly_mul

const POLY_ACCELERATION = Ref(true)
const KARATSUBA_THRESHOLD = 64
const NTT_THRESHOLD = 256

"""Enable or disable degree-based polynomial multiplication acceleration."""
function set_polynomial_acceleration!(enabled::Bool = true)
    POLY_ACCELERATION[] = enabled
    enabled
end

"""Return whether degree-based polynomial acceleration is enabled."""
polynomial_acceleration() = POLY_ACCELERATION[]

function _schoolbook_coeff(a, b, z)
    (isempty(a) || isempty(b)) && return typeof(z)[]
    c = fill(z, length(a) + length(b) - 1)
    for i in eachindex(a), j in eachindex(b)
        c[i + j - 1] += a[i] * b[j]
    end
    c
end

function _karatsuba_coeff(a, b, z)
    n = max(length(a), length(b))
    n <= KARATSUBA_THRESHOLD && return _schoolbook_coeff(a, b, z)
    n = nextpow(2, n)
    a = vcat(a, fill(z, n - length(a)))
    b = vcat(b, fill(z, n - length(b)))
    m = n >> 1
    a0, a1 = a[1:m], a[(m + 1):n]
    b0, b1 = b[1:m], b[(m + 1):n]
    z0 = _karatsuba_coeff(a0, b0, z)
    z2 = _karatsuba_coeff(a1, b1, z)
    z1 = _karatsuba_coeff(a0 + a1, b0 + b1, z)
    for i in eachindex(z0)
        z1[i] -= z0[i]
        z1[i] -= z2[i]
    end
    out = fill(z, 2n - 1)
    for i in eachindex(z0)
        out[i] += z0[i]
        out[i + n] += z2[i]
        out[i + m] += z1[i]
    end
    out
end

function _poly_mul_karatsuba(f::ModPoly, g::ModPoly)
    F = _check_poly_parents(f, g)
    _make_poly(F, _karatsuba_coeff(copy(f._coeffs), copy(g._coeffs), zero(F)))
end

function _ntt_length_supported(F, total)
    F == GF2 && return false
    P = modulus(F)
    n = nextpow(2, total)
    (P - 1) % n == 0 || return false
    F isa BigModRing ? ProbPrime(P) : true
end

function _poly_mul_ntt(f::ModPoly, g::ModPoly)
    F = _check_poly_parents(f, g)
    total = degree(f) + degree(g) + 1
    _ntt_length_supported(F, total) || throw(ArgumentError("the selected modulus does not support the required NTT length"))
    _make_poly(F, ntt_convolve(f._coeffs, g._coeffs))
end

_fft_parent_supported(F) = (F isa Type && F <: PrimeField) || F isa BigModRing || F == GF2

function _poly_mul_fft(f::ModPoly, g::ModPoly)
    F = _check_poly_parents(f, g)
    _fft_parent_supported(F) || throw(ArgumentError("FFT convolution requires scalar modular coefficients"))
    _make_poly(F, fft_convolve(f._coeffs, g._coeffs))
end

# ---- GF(2) 系数 ModPoly 乘:PCLMULQDQ 位掩码路径 ----
# Vector{GF2} 系数打包成位掩码(bit i = 系数 i),用 PCLMULQDQ 做 O((n/64)²) 次
# 64×64→128 无进位乘,再解包。min(nf,ng)≥16 时比 schoolbook 快 ~2-5×
# (O((n/64)²) 硬件乘 vs O(n²) 标量 AND/XOR);小次数或高度倾斜的乘打包/解包开销反而亏,走 schoolbook。
# 阈值分支放在本独立函数内(_poly_mul_auto 保持单行委托,避免 Round 7 的内联回归)。
@inline function _gf2_coeffs_to_limbs(c::Vector{GF2})::Vector{UInt64}
    n = length(c)
    limbs = zeros(UInt64, cld(n, 64))
    @inbounds for i in 1:n
        c[i].bit && (limbs[(i - 1) >> 6 + 1] |= UInt64(1) << ((i - 1) & 63))
    end
    return limbs
end

@inline function _gf2_limbs_to_coeffs(limbs::Vector{UInt64}, n)::Vector{GF2}
    c = Vector{GF2}(undef, n)
    @inbounds for i in 1:n
        c[i] = GF2((limbs[(i - 1) >> 6 + 1] >> ((i - 1) & 63)) & 0x1 == 0x1)
    end
    return c
end

function _gf2_poly_mul(f::ModPoly{GF2,F}, g::ModPoly{GF2,F}) where {F}
    _check_poly_parents(f, g)
    (iszero(f) || iszero(g)) && return zero(f)
    cf, cg = f._coeffs, g._coeffs
    nf, ng = length(cf), length(cg)
    # 阈值用 min(两边都够大):packed 收益来自 O((n/64)²) 硬件乘替代 O(n²) 标量乘,
    # 但打包/解包是 O(nf+ng)。对高度倾斜的乘(一边极小,如 XGCD 的 商q×余式r,q 常为常数),
    # 打包开销 ≈ schoolbook,packed 无收益甚至更慢(实测使 inv 回归 60%)。故要求 min≥16。
    if !_HAS_PCLMUL || min(nf, ng) < 16
        return poly_mul_schoolbook(f, g)
    end
    lf = _gf2_coeffs_to_limbs(cf)
    lg = _gf2_coeffs_to_limbs(cg)
    nprod = nf + ng - 1
    # r 长度 = length(lf)+length(lg) ≥ 最大写入下标 i+j;≥ cld(nprod,64),解包读取在界内
    r = zeros(UInt64, length(lf) + length(lg))
    # C 后端(默认关):操作数 ≥512 bit 时 gf2x_mul(Toom-Cook)快至 5×;否则/失败走下方 Julia 循环
    if !_c_gf2x_mul_limbs!(r, lf, lg, max(nf, ng))
        @inbounds for i in 1:length(lf)
            ai = lf[i]
            ai == 0 && continue
            @inbounds for j in 1:length(lg)
                bj = lg[j]
                bj == 0 && continue
                p = _clmul64(ai, bj)
                r[i + j - 1] ⊻= UInt64(p & 0xFFFFFFFFFFFFFFFF)   # 低 64 位
                r[i + j]     ⊻= UInt64(p >> 64)                  # 高 64 位
            end
        end
    end
    c = _gf2_limbs_to_coeffs(r, nprod)
    return ModPoly{GF2,F}(f._field, _trim!(c))
end

function _poly_mul_auto(f::ModPoly{GF2,F}, g::ModPoly{GF2,F}) where {F}
    # 单行委托(保持可内联):GF2 系数乘走 _gf2_poly_mul(内含 PCLMULQDQ/schoolbook 分派)。
    # 注:GF2 乘即 AND(极廉价),Karatsuba 的拆分/填充/合并开销反而更慢,故不用 Karatsuba。
    _gf2_poly_mul(f, g)
end

function _poly_mul_auto(f::ModPoly, g::ModPoly)
    n = max(length(f._coeffs), length(g._coeffs))
    n <= KARATSUBA_THRESHOLD && return poly_mul_schoolbook(f, g)
    n < NTT_THRESHOLD && return _poly_mul_karatsuba(f, g)
    _fft_parent_supported(field(f)) || return _poly_mul_karatsuba(f, g)
    try
        return _poly_mul_fft(f, g)
    catch err
        err isa ArgumentError || rethrow()
        return _poly_mul_karatsuba(f, g)
    end
end

# Pack each coefficient as a base-2^bits digit. When the worst-case
# coefficient fits in one digit, an integer product computes the exact
# convolution without carries crossing coefficient boundaries.
function _packed_polynomial_input(values::Vector{PrimeField{P}}, nails::Int) where {P}
    # On a 64-bit build PrimeField stores exactly one nonnegative native Int.
    # GMP can read the already contiguous words in native byte order.
    words = Sys.WORD_SIZE == 64 ? values : [UInt64(rep(value)) for value in values]
    packed = BigInt(0)
    # Julia 1.13 removed Base.GMP.MPZ.import!; call GMP directly instead.
    if isdefined(Base.GMP.MPZ, :import!)
        Base.GMP.MPZ.import!(packed, length(words), -1, sizeof(UInt64), 0, nails, words)
    else
        ccall((:__gmpz_import, Base.GMP.libgmp), Cvoid,
              (Ref{BigInt}, Csize_t, Cint, Csize_t, Cint, Csize_t, Ptr{UInt64}),
              packed, length(words), -1, sizeof(UInt64), 0, nails, words)
    end
    packed
end

function _poly_mul_auto(f::ModPoly{T,DataType}, g::ModPoly{T,DataType}) where {P,T<:PrimeField{P}}
    n, m = length(f._coeffs), length(g._coeffs)
    if P <= typemax(UInt32) && max(n, m) >= 128 && min(n, m) >= 32
        bound = UInt128(P - 1)^2 * min(n, m)
        if bound <= typemax(UInt64)
            nails = leading_zeros(UInt64(bound))
            field = _check_poly_parents(f, g)
            a = _packed_polynomial_input(f._coeffs, nails)
            b = _packed_polynomial_input(g._coeffs, nails)
            digits = zeros(UInt64, n + m - 1)
            # Julia 1.9 has GMP import! but does not expose MPZ.export!.
            ccall((:__gmpz_export, Base.GMP.libgmp), Ptr{UInt64},
                  (Ptr{UInt64}, Ptr{Csize_t}, Cint, Csize_t, Cint, Csize_t, Ref{BigInt}),
                  digits, C_NULL, -1, sizeof(UInt64), 0, nails, a * b)
            values = [_raw(Val{P}(), Int(x % UInt64(P))) for x in digits]
            return ModPoly{T,DataType}(field, _trim!(values))
        end
    end
    invoke(_poly_mul_auto, Tuple{ModPoly,ModPoly}, f, g)
end

"""
    poly_mul(f, g; method=:default)

Multiply two dense polynomials. `method` can be `:default`, `:schoolbook`,
`:karatsuba`, `:ntt`, `:fft`, or `:auto`. The default preserves the original schoolbook
algorithm unless acceleration has been disabled explicitly. Acceleration is enabled by default.
"""
function poly_mul(f::ModPoly, g::ModPoly; method::Symbol = :default)
    method == :schoolbook && return poly_mul_schoolbook(f, g)
    method == :karatsuba && return _poly_mul_karatsuba(f, g)
    method == :ntt && return _poly_mul_ntt(f, g)
    method == :fft && return _poly_mul_fft(f, g)
    (method == :default || method == :auto) || throw(ArgumentError("unknown polynomial multiplication method: $method"))
    if method == :auto || POLY_ACCELERATION[]
        return _poly_mul_auto(f, g)
    end
    poly_mul_schoolbook(f, g)
end

*(f::ModPoly, g::ModPoly) = poly_mul(f, g)
