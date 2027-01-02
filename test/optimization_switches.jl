using Test
using Random
using NTL

# Differential tests for the seven optional pure-Julia acceleration switches.
# All fixtures are irreducible binary polynomials (checked below).
const _OPT_FIXTURES = (
    ("m=6", BigInt(0x61)),
    ("m=7", BigInt(0x83)),
    ("m=8", BigInt(0x11b)),
    ("m=31", (BigInt(1) << 31) | big(0x9)),
    ("m=66", parse(BigInt, "4abe857902ef079cb"; base = 16)),
    ("m=127", (BigInt(1) << 127) | big(3)),
    ("m=132", parse(BigInt, "110492d11fd0db1b78b8ece5947e893721"; base = 16)),
    ("m=163", (BigInt(1) << 163) | big(0xc9)),
)

function _opt_packbits(x)
    b0 = NTL._elem_limb(x)
    return BigInt(b0.w[1]) | (BigInt(b0.w[2]) << 64) | (BigInt(b0.w[3]) << 128)
end

function _opt_randbits(rng, m)
    b = BigInt(0)
    for k in 0:(cld(m, 64) - 1)
        b |= BigInt(rand(rng, UInt64)) << (64k)
    end
    return b & ((big(1) << m) - 1)
end

function _opt_frombits(E, b)
    d = NTL.extension_degree(E)
    return E([GF2(((b >> i) & 1) == 1) for i in 0:(d - 1)])
end

@testset "pure-Julia finite-field optimization switches" begin
    saved = optimizations()
    saved_c = c_backend()

    try
        @testset "switch API and defaults" begin
            set_all_optimizations!(false)
            @test !frobenius_squaring() && !itoh_tsujii_inv() && !barrett_reduction()
            @test !limb_extension_rep() && !vpclmul() && !karatsuba_clmul()
            @test !small_field_tables()
            @test optimizations() === (
                frobenius_squaring = false, itoh_tsujii_inv = false,
                barrett_reduction = false, limb_extension_rep = false,
                vpclmul = false, karatsuba_clmul = false,
                small_field_tables = false,
            )
            @test set_frobenius_squaring!(true) === true
            @test frobenius_squaring()
            @test set_frobenius_squaring!(false) === false
            @test set_itoh_tsujii_inv!(true) === true && itoh_tsujii_inv()
            @test set_itoh_tsujii_inv!(false) === false
            @test set_barrett_reduction!(true) === true && barrett_reduction()
            @test set_barrett_reduction!(false) === false
            @test set_limb_extension_rep!(true) === true && limb_extension_rep()
            @test set_limb_extension_rep!(false) === false
            @test set_vpclmul!(true) === true && vpclmul()
            @test set_vpclmul!(false) === false
            @test set_karatsuba_clmul!(true) === true && karatsuba_clmul()
            @test set_karatsuba_clmul!(false) === false
            @test set_small_field_tables!(true) === true && small_field_tables()
            @test set_small_field_tables!(false) === false

            all_on = set_all_optimizations!(true)
            @test all(values(all_on))
            @test optimizations() == all_on
            @test NTL._HAS_VPCLMUL isa Bool

            # set_all_optimizations! must not touch the orthogonal C_BACKEND switch.
            set_c_backend!(false)
            set_all_optimizations!(true)
            @test !c_backend()
            set_c_backend!(true)
            set_all_optimizations!(false)
            @test c_backend()
            set_c_backend!(false)
            @test !c_backend()
        end

        @testset "differential: all 128 switch combinations" begin
            rng = MersenneTwister(2027)
            for (name, bits) in _OPT_FIXTURES
                mp = NTL.to_modpoly(GF2X(bits))
                @test NTL.is_irreducible(mp)
                m = NTL.degree(mp)
                set_all_optimizations!(false)
                set_c_backend!(false)

                Eref = GF2E(GF2X(bits); check = false)
                xs = BigInt[_opt_randbits(rng, m) for _ in 1:4]
                xs[1] = BigInt(0)
                xs[2] = BigInt(1)
                xs[3] = big(1) << (m - 1)
                xs[4] |= 1
                ys = BigInt[_opt_randbits(rng, m) for _ in 1:4]
                ys[2] = (big(1) << m) - 1
                X = [_opt_frombits(Eref, b) for b in xs]
                Y = [_opt_frombits(Eref, b) for b in ys]

                refs = Dict{Any,BigInt}()
                for i in 1:4, j in 1:4
                    refs[(:mul, i, j)] = _opt_packbits(X[i] * Y[j])
                    refs[(:add, i, j)] = _opt_packbits(X[i] + Y[j])
                    refs[(:sub, i, j)] = _opt_packbits(X[i] - Y[j])
                end
                for i in 1:4
                    refs[(:sqr, i)] = _opt_packbits(NTL.sqr(X[i]))
                    refs[(:inv, i)] = iszero(X[i]) ? BigInt(-1) : _opt_packbits(inv(X[i]))
                    refs[(:pow, i)] = _opt_packbits(X[i]^13)
                    refs[(:powneg, i)] = iszero(X[i]) ? BigInt(-1) : _opt_packbits(X[i]^-1)
                end

                # 3-limb raw GF2X multiply: exercises the BigInt _clmul fast path
                # shared by VPCLMUL and 3-limb Karatsuba.
                u3 = xs[1] | (xs[2] << 64) | (ys[3] << 128) | (big(1) << 160) | (big(1) << 170)
                v3 = ys[1] | (xs[3] << 64) | (xs[4] << 128) | (big(1) << 165)
                rawref = NTL.bits(GF2X(u3) * GF2X(v3))

                for mask in 0:127
                    set_frobenius_squaring!(mask & 1 != 0)
                    set_itoh_tsujii_inv!(mask & 2 != 0)
                    set_barrett_reduction!(mask & 4 != 0)
                    set_limb_extension_rep!(mask & 8 != 0)
                    set_small_field_tables!(mask & 16 != 0)
                    set_vpclmul!(mask & 32 != 0)
                    set_karatsuba_clmul!(mask & 64 != 0)
                    set_c_backend!(false)

                    @test NTL.bits(GF2X(u3) * GF2X(v3)) == rawref

                    E = GF2E(GF2X(bits); check = false)
                    XE = [_opt_frombits(E, b) for b in xs]
                    YE = [_opt_frombits(E, b) for b in ys]
                    @test iszero(zero(E)) && isone(one(E))
                    @test zero(E) == E(0) && one(E) == E(1)
                    @test_throws DomainError inv(zero(E))

                    ok = true
                    for rep in 1:90
                        i = mod1(rep, 4)
                        j = mod1(rep + 1, 4)
                        if rep <= 16
                            if _opt_packbits(XE[i] * YE[j]) != refs[(:mul, i, j)] ||
                               _opt_packbits(XE[i] + YE[j]) != refs[(:add, i, j)] ||
                               _opt_packbits(XE[i] - YE[j]) != refs[(:sub, i, j)] ||
                               _opt_packbits(XE[i]^13) != refs[(:pow, i)]
                                ok = false
                                break
                            end
                            if !iszero(XE[i]) && _opt_packbits(XE[i]^-1) != refs[(:powneg, i)]
                                ok = false
                                break
                            end
                        end
                        if _opt_packbits(NTL.sqr(XE[i])) != refs[(:sqr, i)] ||
                           (!iszero(XE[i]) && _opt_packbits(inv(XE[i])) != refs[(:inv, i)])
                            ok = false
                            break
                        end
                    end
                    @test ok
                    @test trace(XE[4]) == trace(X[4])
                    @test norm(XE[4]) == norm(X[4])
                    # rep() is always a reduced ModPoly; degree < m.
                    @test NTL.degree(rep(XE[4])) < m
                    # Limb representation is selected at field construction.
                    @test (XE[4]._rep isa NTL._LimbBits) == (mask & 8 != 0)
                    # Random sampling works for both representations.
                    @test rand(MersenneTwister(5), E, 2) == rand(MersenneTwister(5), E, 2)
                    # Parent equality ignores internal cache types.
                    @test E == Eref
                end
                println("  optimization differential $name passed")
            end
        end

        @testset "exhaustive small field (m=6) and barriers" begin
            bits = BigInt(0x61)
            m = 6
            set_all_optimizations!(false)
            set_c_backend!(false)
            Eref = GF2E(GF2X(bits); check = false)
            # Reference multiplication table and inverses via all-off path.
            refmul = Matrix{BigInt}(undef, 64, 64)
            refinv = Vector{BigInt}(undef, 64)
            for a in 0:63
                xa = _opt_frombits(Eref, BigInt(a))
                for b in 0:63
                    refmul[a + 1, b + 1] = _opt_packbits(xa * _opt_frombits(Eref, BigInt(b)))
                end
                refinv[a + 1] = a == 0 ? BigInt(-1) : _opt_packbits(inv(xa))
            end
            # Configurations isolating small tables, Barrett (poly and limb rep),
            # Frobenius squaring (after lazy threshold) and Itoh–Tsujii inverse.
            configs = (
                (small = true,  barrett = false, limb = false, frob = false, itoh = false),
                (small = false, barrett = true,  limb = false, frob = false, itoh = false),
                (small = false, barrett = true,  limb = true,  frob = false, itoh = false),
                (small = false, barrett = false, limb = true,  frob = true,  itoh = true),
                (small = true,  barrett = true,  limb = true,  frob = true,  itoh = true),
            )
            for cfg in configs
                set_all_optimizations!(false)
                set_small_field_tables!(cfg.small)
                set_barrett_reduction!(cfg.barrett)
                set_limb_extension_rep!(cfg.limb)
                set_frobenius_squaring!(cfg.frob)
                set_itoh_tsujii_inv!(cfg.itoh)
                E = GF2E(GF2X(bits); check = false)
                XV = [_opt_frombits(E, BigInt(a)) for a in 0:63]
                mulok = true
                sqrok = true
                invok = true
                for a in 0:63
                    for b in 0:63
                        if _opt_packbits(XV[a + 1] * XV[b + 1]) != refmul[a + 1, b + 1]
                            mulok = false
                        end
                    end
                    if _opt_packbits(NTL.sqr(XV[a + 1])) != refmul[a + 1, a + 1]
                        sqrok = false
                    end
                    if a == 0
                        invok &= (try
                            inv(XV[1]); false
                        catch err
                            err isa DomainError
                        end)
                    else
                        ia = inv(XV[a + 1])
                        if _opt_packbits(ia) != refinv[a + 1] || XV[a + 1] * ia != one(E)
                            invok = false
                        end
                    end
                end
                @test mulok
                @test sqrok
                @test invok
            end
        end

        @testset "runtime toggling and limb field construction" begin
            bits = parse(BigInt, "110492d11fd0db1b78b8ece5947e893721"; base = 16)
            # Field built before any limb switch: scalar switches may still toggle
            # on/off repeatedly on the same field.
            set_all_optimizations!(false)
            E = GF2E(GF2X(bits); check = false)
            a = gen(E)^5 + gen(E)^17 + 1
            b = gen(E)^3 + gen(E)^40 + gen(E)^77
            off = _opt_packbits(a * b)
            offsq = _opt_packbits(NTL.sqr(a))
            offinv = _opt_packbits(inv(a))
            @test !(a._rep isa NTL._LimbBits)
            for _ in 1:3
                set_all_optimizations!(true)
                @test _opt_packbits(a * b) == off
                @test _opt_packbits(NTL.sqr(a)) == offsq
                @test _opt_packbits(inv(a)) == offinv
                set_all_optimizations!(false)
                @test _opt_packbits(a * b) == off
                @test _opt_packbits(NTL.sqr(a)) == offsq
                @test _opt_packbits(inv(a)) == offinv
            end

            # Field built while LIMB_EXTENSION_REP=true uses the isbits limb rep;
            # toggling the switch afterwards does not change the existing field.
            set_limb_extension_rep!(true)
            E2 = GF2E(GF2X(bits); check = false)
            a2 = E2([GF2(isodd(i) && i < 132) for i in 0:131])
            b2 = E2([GF2(isodd(i) || i == 0) for i in 0:131])
            abig = sum((isodd(i) ? big(1) << i : big(0) for i in 0:131); init = big(0))
            bbig = sum(((isodd(i) || i == 0) ? big(1) << i : big(0) for i in 0:131); init = big(0))
            aref = _opt_frombits(E, abig)
            bref = _opt_frombits(E, bbig)
            @test a2._rep isa NTL._LimbBits
            @test _opt_packbits(a2 * b2) == _opt_packbits(aref * bref)
            set_all_optimizations!(false)
            @test a2._rep isa NTL._LimbBits
            off2 = _opt_packbits(a2 * b2)
            off2inv = _opt_packbits(inv(a2))
            off2sq = _opt_packbits(NTL.sqr(a2))
            @test off2inv == _opt_packbits(inv(aref))
            @test off2sq == _opt_packbits(NTL.sqr(aref))
            @test a2 * inv(a2) == one(E2)
            @test parent(a2) == E2
            @test parent(a2) == parent(_opt_frombits(E2, _opt_packbits(a2)))
            set_all_optimizations!(true)
            @test _opt_packbits(a2 * b2) == off2
            @test _opt_packbits(inv(a2)) == off2inv
            @test _opt_packbits(NTL.sqr(a2)) == off2sq
        end
    finally
        set_frobenius_squaring!(saved.frobenius_squaring)
        set_itoh_tsujii_inv!(saved.itoh_tsujii_inv)
        set_barrett_reduction!(saved.barrett_reduction)
        set_limb_extension_rep!(saved.limb_extension_rep)
        set_vpclmul!(saved.vpclmul)
        set_karatsuba_clmul!(saved.karatsuba_clmul)
        set_small_field_tables!(saved.small_field_tables)
        set_c_backend!(saved_c)
    end
end
