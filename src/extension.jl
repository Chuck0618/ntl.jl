# Finite-field extensions ------------------------------------------------------

export ExtensionField, ExtensionElem, extension_field, GF2E
export base_field, defining_polynomial, extension_degree, cardinality, gen
export trace, norm

"""
A finite-field parent `F[x]/(m)` with an irreducible defining polynomial.

The third type parameter `R` is an internal per-field acceleration cache:
`_NoExtCache` for general fields, `_GF2ExtCache` for GF(2^m) (Frobenius tables,
Barrett data, small-field tables, optional limb representation). It is chosen
when the field is constructed.
"""
struct ExtensionField{T,F,R}
    _base::F
    _modulus::ModPoly{T,F}
    symbol::Symbol
    _cache::R
end
function ExtensionField(base, m::ModPoly{T,F}, symbol::Symbol = :α) where {T,F}
    if base === GF2 && F === DataType
        cache = _make_gf2_cache(m)
        return ExtensionField{T,F,typeof(cache)}(base, m, symbol, cache)
    end
    return ExtensionField{T,F,_NoExtCache}(base, m, symbol, _NO_EXT_CACHE)
end

# 元素表示类型由 field 的 cache 类型静态决定,无运行时 Union。
@inline _extension_rep_type(::Type{T}, ::Type{F}, ::Type{<:_GF2ExtCache}) where {T,F} = ModPoly{T,F}
@inline _extension_rep_type(::Type{T}, ::Type{F}, ::Type{_GF2ExtCache{true}}) where {T,F} = _LimbBits

# Internal marker: only the parent call may construct an already reduced rep.
struct _UnsafeExtensionRep end
const _unsafe_extension_rep = _UnsafeExtensionRep()

"""
    ExtensionElem{T,F} <: Number

An element of an `ExtensionField`, represented by a polynomial reduced modulo
the defining polynomial. Use `E = extension_field(F, m)` to build the parent,
then normally construct elements with `E([a0, a1, ...])`, `E(a)`, or `E(p)`.
This is the canonical extension-element type. Coefficient vectors run from
low degree to high degree.
"""
struct ExtensionElem{T,F,R,P} <: Number
    _parent::ExtensionField{T,F,R}
    # GF(2^m) 域在构造时可选用 `_LimbBits`(开关 LIMB_EXTENSION_REP);
    # 否则为 `ModPoly`。P 由构造时的 `_extension_rep_type` 决定,热路径无 Union 字段。
    _rep::P
    function ExtensionElem{T,F,R,P}(parent::ExtensionField{T,F,R},
                       rep::P,
                       ::_UnsafeExtensionRep) where {T,F,R,P}
        new{T,F,R,P}(parent, rep)
    end
end

@inline _raw_extension(E::ExtensionField{T,F,R}, p::ModPoly{T,F}) where {T,F,R} =
    ExtensionElem{T,F,R,ModPoly{T,F}}(E, p, _unsafe_extension_rep)
@inline _raw_limb_extension(E::ExtensionField{GF2,DataType,_GF2ExtCache{true}}, x::_LimbBits) =
    ExtensionElem{GF2,DataType,_GF2ExtCache{true},_LimbBits}(E, x, _unsafe_extension_rep)

"""Build an extension parent and optionally verify that `m` is irreducible."""
function extension_field(F, m::ModPoly; check::Bool = true)
    field(m) == F || throw(ArgumentError("the defining polynomial has the wrong base field"))
    degree(m) > 0 || throw(DomainError(m, "the defining polynomial must have positive degree"))
    check && !is_irreducible(m) && throw(ArgumentError("the defining polynomial is not irreducible"))
    ExtensionField(F, monic(m))
end
extension_field(F, m::GF2X; check::Bool = true) = extension_field(F, to_modpoly(m); check = check)

"""Construct a binary extension field from a `GF2X` or a `ModPoly` over `GF2`."""
GF2E(m::Union{GF2X,ModPoly}; check::Bool = true) = extension_field(GF2, m; check = check)

base_field(E::ExtensionField) = E._base
defining_polynomial(E::ExtensionField) = E._modulus
extension_degree(E::ExtensionField) = degree(defining_polynomial(E))
degree(E::ExtensionField) = extension_degree(E)
modulus(E::ExtensionField) = defining_polynomial(E)
characteristic(E::ExtensionField) = characteristic(base_field(E))

cardinality(::Type{PrimeField{P}}) where {P} = BigInt(P)
cardinality(F::BigModRing) = modulus(F)
cardinality(::Type{GF2}) = BigInt(2)
cardinality(E::ExtensionField) = cardinality(base_field(E))^extension_degree(E)
_field_order(E::ExtensionField) = cardinality(E)
_field_characteristic(E::ExtensionField) = BigInt(characteristic(E))

==(E::ExtensionField, G::ExtensionField) = base_field(E) == base_field(G) && defining_polynomial(E) == defining_polynomial(G)
isequal(E::ExtensionField, G::ExtensionField) = E == G

function (E::ExtensionField)(p::ModPoly)
    field(p) == base_field(E) || throw(ArgumentError("coefficient parent mismatch"))
    _raw_extension(E, rem(p, defining_polynomial(E)))
end
(E::ExtensionField)(c::AbstractVector) = E(poly(base_field(E), c))
(E::ExtensionField)(c::Number) = E(poly(base_field(E), c))
(E::ExtensionField)(a::ExtensionElem) = parent(a) == E ? a : throw(ArgumentError("extension parent mismatch"))
ExtensionElem(E::ExtensionField, p::ModPoly) = E(p)
ExtensionElem(E::ExtensionField, c::AbstractVector) = E(c)
ExtensionElem(E::ExtensionField, c::Number) = E(c)
ExtensionElem(E::ExtensionField, a::ExtensionElem) = E(a)

parent(a::ExtensionElem) = a._parent
@inline rep(a::ExtensionElem) = a._rep
@inline rep(a::ExtensionElem{GF2,DataType,_GF2ExtCache{true},_LimbBits}) =
    _limb_to_modpoly(a._parent, a._rep)
base_field(a::ExtensionElem) = base_field(parent(a))
modulus(a::ExtensionElem) = defining_polynomial(parent(a))
characteristic(a::ExtensionElem) = characteristic(parent(a))
zero(E::ExtensionField) = E(poly(base_field(E), 0))
one(E::ExtensionField) = E(poly(base_field(E), 1))
oneunit(E::ExtensionField) = one(E)
zero(a::ExtensionElem) = zero(parent(a))
one(a::ExtensionElem) = one(parent(a))
oneunit(a::ExtensionElem) = one(a)
iszero(a::ExtensionElem) = iszero(rep(a))
isone(a::ExtensionElem) = isone(rep(a))

"""Return the image of the polynomial indeterminate in the extension."""
gen(E::ExtensionField) = E(xpoly(base_field(E)))

function show(io::IO, E::ExtensionField)
    print(io, "ExtensionField(", base_field(E), ", ", defining_polynomial(E), E.symbol === :α ? "" : ", " * string(E.symbol), ")")
end
show(io::IO, a::ExtensionElem) = print(io, "ExtensionElem(", parent(a), ", ", rep(a), ")")

function _check_extension_parents(a::ExtensionElem, b::ExtensionElem)
    pa, pb = parent(a), parent(b)
    # 快路径:同一 parent 对象(常见情形)直接通过,避免 O(n) 模多项式比较
    if pa !== pb
        pa == pb || throw(ArgumentError("extension parents differ"))
    end
    pa
end
# 注:rep(a) 恒为已归约表示(构造时经 rem;MulMod/+/− 结果次数亦 < deg mod),
# 故用 _raw_extension 直接包装,省去 parent(a)(...) 里冗余的第二次 rem。
+(a::ExtensionElem, b::ExtensionElem) = (_check_extension_parents(a, b); _raw_extension(parent(a), rep(a) + rep(b)))
-(a::ExtensionElem, b::ExtensionElem) = (_check_extension_parents(a, b); _raw_extension(parent(a), rep(a) - rep(b)))
-(a::ExtensionElem) = _raw_extension(parent(a), -rep(a))
*(a::ExtensionElem, b::ExtensionElem) = (_check_extension_parents(a, b); _raw_extension(parent(a), MulMod(rep(a), rep(b), defining_polynomial(parent(a)))))
sqr(a::ExtensionElem) = a * a

+(a::ExtensionElem, c::Number) = a + parent(a)(c)
+(c::Number, a::ExtensionElem) = parent(a)(c) + a
-(a::ExtensionElem, c::Number) = a - parent(a)(c)
-(c::Number, a::ExtensionElem) = parent(a)(c) - a
*(a::ExtensionElem, c::Number) = a * parent(a)(c)
*(c::Number, a::ExtensionElem) = parent(a)(c) * a

function inv(a::ExtensionElem)
    iszero(a) && throw(DomainError(a, "zero is not invertible"))
    parent(a)(InvMod(rep(a), defining_polynomial(parent(a))))
end
/(a::ExtensionElem, b::ExtensionElem) = a * inv(b)
/(a::ExtensionElem, c::Number) = a / parent(a)(c)
/(c::Number, a::ExtensionElem) = parent(a)(c) / a

function power(a::ExtensionElem, e::Integer)
    parent(a)(PowerMod(rep(a), e, defining_polynomial(parent(a))))
end
^(a::ExtensionElem, e::Integer) = power(a, e)

==(a::ExtensionElem, b::ExtensionElem) = parent(a) == parent(b) && rep(a) == rep(b)
isequal(a::ExtensionElem, b::ExtensionElem) = a == b
==(a::ExtensionElem, c::Number) = a == parent(a)(c)
==(c::Number, a::ExtensionElem) = a == c

Random.rand(E::ExtensionField) = rand(Random.default_rng(), E)
function Random.rand(rng::AbstractRNG, E::ExtensionField)
    E(random_poly(base_field(E), extension_degree(E); rng = rng))
end
function Random.rand(rng::AbstractRNG, E::ExtensionField, dims::Dims)
    T = typeof(zero(E))
    A = Array{T}(undef, dims)
    for i in eachindex(A)
        A[i] = rand(rng, E)
    end
    A
end
Random.rand(rng::AbstractRNG, E::ExtensionField, d::Integer, dims::Integer...) = rand(rng, E, (d, dims...))
Random.rand(E::ExtensionField, dims::Dims) = rand(Random.default_rng(), E, dims)
Random.rand(E::ExtensionField, d::Integer, dims::Integer...) = rand(Random.default_rng(), E, (d, dims...))

"""Absolute trace from an extension to its base field."""
function trace(a::ExtensionElem)
    E = parent(a)
    q = cardinality(base_field(E))
    d = extension_degree(E)
    term = a
    result = zero(a)
    for _ in 1:d
        result += term
        term = term^q
    end
    degree(rep(result)) <= 0 || error("trace did not land in the base field")
    ConstTerm(rep(result))
end

"""Absolute norm from an extension to its base field."""
function norm(a::ExtensionElem)
    E = parent(a)
    q = cardinality(base_field(E))
    d = extension_degree(E)
    result = a^div(q^d - 1, q - 1)
    degree(rep(result)) <= 0 || error("norm did not land in the base field")
    ConstTerm(rep(result))
end
