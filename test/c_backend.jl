# 可选 C 后端(libgf2x)测试:开关行为 + 两条路径结果逐位一致。
# 注意:libgf2x 是可选依赖——缺失时 C 路径不可用,但开关与回退仍须正常(结果不变)。
# 测试结束恢复开关为默认(关),不影响其他测试。

@testset "optional C backend (libgf2x)" begin
    @testset "switch behavior" begin
        @test c_backend() == NTL.C_BACKEND[]
        saved = c_backend()
        try
            @test set_c_backend!(true) === true
            @test c_backend() === true
            @test set_c_backend!(false) === false
            @test c_backend() === false
            @test set_c_backend!() === true   # 默认参数 = true
        finally
            set_c_backend!(saved)
        end
        @test c_backend() == saved
    end

    @testset "library detection is consistent" begin
        # 探测结果与 ccall 可用性一致:若 _HAS_LIBGF2X 为 true,则 _gf2x_mul_limbs! 必须成功
        if NTL._HAS_LIBGF2X
            @test NTL._LIBGF2X_NAME isa String
            la = fill(UInt64(0xdead_beef), 2)
            lb = fill(UInt64(0x1234_5678), 3)
            r = zeros(UInt64, 5)
            @test NTL._gf2x_mul_limbs!(r, la, lb) === true
        else
            @test NTL._LIBGF2X_NAME === nothing
        end
    end

    if NTL._HAS_LIBGF2X
        @testset "GF2X multiplication: C backend vs pure Julia (bit-identical)" begin
            rng = MersenneTwister(20261231)
            # rand(::BigInt) 不支持,从随机 limb 构造
            rand_bigint(nwords) = begin
                b = BigInt(0)
                for i in 1:nwords; b |= BigInt(rand(rng, UInt64)) << (64 * (i - 1)); end
                b
            end
            # 覆盖阈值两侧:小(1-8 limb)、阈值附近(512bit=8limb)、大(Toom 区)
            for (na, nb) in ((1, 1), (3, 3), (8, 8), (9, 7), (16, 32), (64, 48), (128, 128))
                a = rand_bigint(na)
                b = rand_bigint(nb)
                f, g = GF2X(a), GF2X(b)
                set_c_backend!(false)
                r_julia = f * g
                set_c_backend!(true)
                r_c = f * g
                @test NTL.bits(r_c) == NTL.bits(r_julia)
                # 与独立参考(逐位)一致
                ref = BigInt(0)
                x = b
                while x != 0
                    l = trailing_zeros(x)
                    ref ⊻= a << l
                    x &= x - 1
                end
                @test NTL.bits(r_c) == ref
            end
            # 边界:零、单位、全 1、倾斜
            for (a, b) in ((BigInt(0), BigInt(5)), (BigInt(7), BigInt(0)),
                           (BigInt(0), BigInt(0)),
                           ((BigInt(1) << 600) - 1, BigInt(1)),
                           ((BigInt(1) << 1024) - 1, (BigInt(1) << 768) - 1))
                f, g = GF2X(a), GF2X(b)
                set_c_backend!(false); r_j = f * g
                set_c_backend!(true);  r_c = f * g
                @test NTL.bits(r_c) == NTL.bits(r_j)
            end
        end

        @testset "ModPoly{GF2} multiplication: C backend vs pure Julia (bit-identical)" begin
            rng = MersenneTwister(31415926)
            F = GF2
            for n in (16, 132, 511, 512, 513, 1024, 2048)
                cf = [rand(rng, Bool) ? GF2(true) : GF2(false) for _ in 1:n]
                cg = [rand(rng, Bool) ? GF2(true) : GF2(false) for _ in 1:min(n, 300)]
                f, g = poly(F, cf), poly(F, cg)
                set_c_backend!(false)
                r_j = coefficients(f * g)
                set_c_backend!(true)
                r_c = coefficients(f * g)
                @test r_c == r_j
            end
        end

        @testset "DivRem/powers unaffected by backend flag" begin
            # 除法是 Julia 路径(libgf2x 本构建无 divrem 导出),开关不应改变结果
            a = GF2X((BigInt(1) << 700) - 1)
            b = GF2X((BigInt(1) << 300) + 1)
            set_c_backend!(false); q1, r1 = divrem(a, b)
            set_c_backend!(true);  q2, r2 = divrem(a, b)
            @test NTL.bits(q1) == NTL.bits(q2)
            @test NTL.bits(r1) == NTL.bits(r2)
            # GF2E 扩域乘(操作数 <512bit,恒走 Julia)结果不变
            mp = GF2X(parse(BigInt, "110492d11fd0db1b78b8ece5947e893721"; base = 16))
            E = GF2E(mp)
            A = E(coefficients(GF2X(BigInt(2)^132 - 1)))
            set_c_backend!(false); x1 = A * A + A
            set_c_backend!(true);  x2 = A * A + A
            @test x1 == x2
        end
    else
        @testset "graceful fallback when libgf2x missing" begin
            # 库缺失:开关打开也必须正常(静默回退纯 Julia)
            set_c_backend!(true)
            f = GF2X(BigInt(0xdeadbeef))
            g = GF2X(BigInt(0xfeedface))
            ref = BigInt(0); x = g._bits
            while x != 0
                l = trailing_zeros(x); ref ⊻= f._bits << l; x &= x - 1
            end
            @test NTL.bits(f * g) == ref
            set_c_backend!(false)
        end
    end

    # 恢复默认(关),避免影响后续测试
    set_c_backend!(false)
end