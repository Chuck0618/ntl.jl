# Optional pure-Julia acceleration switches -------------------------------------
#
# 每个开关都是运行期 `Ref(false)`(默认关 = 原始纯 Julia 行为),与 C_BACKEND 同风格。
# 关闭时热路径只多一次 Ref 读取 + 分支(约 1ns),行为与未加优化前逐位一致。
# 所有开关彼此独立;`set_all_optimizations!` 便于 A/B 实验,测试结束务必恢复默认。

export set_frobenius_squaring!, frobenius_squaring
export set_itoh_tsujii_inv!, itoh_tsujii_inv
export set_barrett_reduction!, barrett_reduction
export set_limb_extension_rep!, limb_extension_rep
export set_vpclmul!, vpclmul
export set_karatsuba_clmul!, karatsuba_clmul
export set_small_field_tables!, small_field_tables
export optimizations, set_all_optimizations!

"""开关:GF(2^m) 扩域平方走预计算 Frobenius 线性表(默认关)。"""
const FROBENIUS_SQUARING = Ref(false)
"""开关:GF(2^m) 扩域求逆走 Itoh–Tsujii 平方链(默认关;配合 Frobenius 表最快)。"""
const ITOH_TSUJII_INV = Ref(false)
"""开关:固定 GF(2) 模数约化走 Barrett 预计算(默认关)。"""
const BARRETT_REDUCTION = Ref(false)
"""开关:GF(2^m) 扩域元改用 isbits 定长 limb 表示(构造 field 时生效;默认关)。"""
const LIMB_EXTENSION_REP = Ref(false)
"""开关:无进位乘使用 VPCLMULQDQ 向量化(需 CPU 支持;默认关)。"""
const VPCLMUL = Ref(false)
"""开关:3-limb 无进位乘使用 Karatsuba(默认关)。"""
const KARATSUBA_CLMUL = Ref(false)
"""开关:小 GF(2^m) 域(m ≤ 8)使用乘/逆查找表(默认关)。"""
const SMALL_FIELD_TABLES = Ref(false)

"""`set_frobenius_squaring!(enabled=true)` — 启用/禁用 Frobenius 平方表。返回新状态。"""
function set_frobenius_squaring!(enabled::Bool = true)
    FROBENIUS_SQUARING[] = enabled
    return enabled
end
frobenius_squaring() = FROBENIUS_SQUARING[]

"""`set_itoh_tsujii_inv!(enabled=true)` — 启用/禁用 Itoh–Tsujii 求逆。返回新状态。"""
function set_itoh_tsujii_inv!(enabled::Bool = true)
    ITOH_TSUJII_INV[] = enabled
    return enabled
end
itoh_tsujii_inv() = ITOH_TSUJII_INV[]

"""`set_barrett_reduction!(enabled=true)` — 启用/禁用 GF(2) 多项式 Barrett 约化。返回新状态。"""
function set_barrett_reduction!(enabled::Bool = true)
    BARRETT_REDUCTION[] = enabled
    return enabled
end
barrett_reduction() = BARRETT_REDUCTION[]

"""`set_limb_extension_rep!(enabled=true)` — 启用/禁用扩域元的 isbits limb 表示(新建 field 生效)。返回新状态。"""
function set_limb_extension_rep!(enabled::Bool = true)
    LIMB_EXTENSION_REP[] = enabled
    return enabled
end
limb_extension_rep() = LIMB_EXTENSION_REP[]

"""`set_vpclmul!(enabled=true)` — 启用/禁用 VPCLMULQDQ 向量化(CPU 不支持时静默回退)。返回新状态。"""
function set_vpclmul!(enabled::Bool = true)
    VPCLMUL[] = enabled
    return enabled
end
vpclmul() = VPCLMUL[]

"""`set_karatsuba_clmul!(enabled=true)` — 启用/禁用 3-limb Karatsuba 无进位乘。返回新状态。"""
function set_karatsuba_clmul!(enabled::Bool = true)
    KARATSUBA_CLMUL[] = enabled
    return enabled
end
karatsuba_clmul() = KARATSUBA_CLMUL[]

"""`set_small_field_tables!(enabled=true)` — 启用/禁用小扩域查找表。返回新状态。"""
function set_small_field_tables!(enabled::Bool = true)
    SMALL_FIELD_TABLES[] = enabled
    return enabled
end
small_field_tables() = SMALL_FIELD_TABLES[]

"""
    optimizations()

Return a `NamedTuple` with the state of every pure-Julia acceleration switch.
"""
function optimizations()
    (
        frobenius_squaring = FROBENIUS_SQUARING[],
        itoh_tsujii_inv = ITOH_TSUJII_INV[],
        barrett_reduction = BARRETT_REDUCTION[],
        limb_extension_rep = LIMB_EXTENSION_REP[],
        vpclmul = VPCLMUL[],
        karatsuba_clmul = KARATSUBA_CLMUL[],
        small_field_tables = SMALL_FIELD_TABLES[],
    )
end

"""
    set_all_optimizations!(enabled::Bool = true)

Set every pure-Julia acceleration switch (everything except `C_BACKEND`) at once
and return the resulting state as in [`optimizations`](@ref).
"""
function set_all_optimizations!(enabled::Bool = true)
    FROBENIUS_SQUARING[] = enabled
    ITOH_TSUJII_INV[] = enabled
    BARRETT_REDUCTION[] = enabled
    LIMB_EXTENSION_REP[] = enabled
    VPCLMUL[] = enabled
    KARATSUBA_CLMUL[] = enabled
    SMALL_FIELD_TABLES[] = enabled
    return optimizations()
end
