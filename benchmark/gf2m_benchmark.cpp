// benchmark/gf2m_benchmark.cpp — GF(2^m) 扩域基准(C++ NTL 侧)
//
// 沿用 ntl-benchmark 的 workloads 框架约定:measure 取中位 ms、写 CSV、
// checksum 跨实现校验。负载针对 GF(2^m) 扩域(GF2E)与二进制多项式(GF2X),
// 与 Julia 侧 gf2m_benchmark.jl(NTL.jl)一一对应,用同一组硬编码不可约模多项式。
//
// 编译:g++ -O3 -march=native -o gf2m_benchmark_cpp gf2m_benchmark.cpp -lntl -lgf2x
// 运行:./gf2m_benchmark_cpp results-gf2m-cpp.csv
//
// 注:本机 C++ NTL 版本见运行时输出(NTL_VERSION);与 Julia NTL.jl 0.14.0 对比。

#include <NTL/GF2E.h>
#include <NTL/GF2X.h>
#include <NTL/GF2XFactoring.h>
#include <NTL/version.h>
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace NTL;
using Clock = std::chrono::steady_clock;
using namespace std;

// ---- 硬编码不可约模多项式(big-endian hex,bit k = x^k 系数;Julia 侧同值)----
// 由 NTL BuildIrred 生成并经 is_irreducible 验证(2026-12-30)。
static const char* MOD_HEX[3] = {
    "61",                          // m=6:  x^6+x^5+1
    "4abe857902ef079cb",           // m=66
    "110492d11fd0db1b78b8ece5947e893721"  // m=132
};
static const int MS[3] = {6, 66, 132};

// ---- splitmix64(与 Julia 侧逐位一致)----
static uint64_t splitmix64(uint64_t z) {
    z += 0x9E3779B97F4A7C15ULL;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static int hexval(char c) {
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'a' && c <= 'f') return c - 'a' + 10;
    if (c >= 'A' && c <= 'F') return c - 'A' + 10;
    return -1;
}

// big-endian hex 串 -> GF2X(bit k = x^k 系数)
static GF2X gf2x_from_hex(const string& h) {
    GF2X x;
    long bit = 0;
    for (int i = (int)h.size() - 1; i >= 0; --i) {
        int v = hexval(h[i]);
        for (int b = 0; b < 4; ++b) {
            if ((v >> b) & 1) SetCoeff(x, bit);
            ++bit;
        }
    }
    return x;
}

// checksum:对置位位置 i 异或 splitmix64(i),输出 16 位 hex(两侧一致)
static string gf2x_hash_hex(const GF2X& f) {
    uint64_t h = 0;
    long n = NumBits(f);
    for (long i = 0; i < n; ++i)
        if (IsOne(coeff(f, i))) h ^= splitmix64((uint64_t)i);
    ostringstream out;
    out << hex << setfill('0') << setw(16) << h;
    return out.str();
}

static double measure(const string& name, const function<string()>& fn, int reps,
                      ofstream& out, const string& backend, const string& note) {
    string checksum = fn();  // 预热
    vector<double> times;
    for (int i = 0; i < reps; ++i) {
        auto start = Clock::now();
        checksum = fn();
        auto stop = Clock::now();
        times.push_back(chrono::duration<double, milli>(stop - start).count());
    }
    sort(times.begin(), times.end());
    double ms = times[times.size() / 2];
    out << name << ",C++ NTL," << backend << ',' << fixed << setprecision(8)
        << ms << ',' << checksum << ',' << reps << ',' << note << "\n";
    out.flush();
    cout << name << " " << ms << " ms\n";
    return ms;
}

int main(int argc, char** argv) {
    string output = argc > 1 ? argv[1] : "results-gf2m-cpp.csv";
    ofstream out(output);
    out << "workload,package,backend,ms,checksum,trials,note\n";
    const int REPS_FAST = 15, REPS_SLOW = 11;

    for (int mi = 0; mi < 3; ++mi) {
        const int m = MS[mi];
        GF2X modulus = gf2x_from_hex(MOD_HEX[mi]);
        GF2E::init(modulus);

        GF2X f, g;
        for (int i = 0; i < m; ++i) { SetCoeff(f, i); SetCoeff(g, i, (i % 2 == 0)); }
        // f = 全 1(次数 m-1);g = 偶数位为 1
        // A 用满次通用元 f(而非 x):避免 c=c*A+B 落入不动点(如 A=x,B=x+1 时 c=1→1),
        // 否则 mul 只作用在 0/1 次多项式上,计时严重低估。B=1。
        const GF2E A = to_GF2E(f);
        const GF2E B = to_GF2E(gf2x_from_hex("1"));

        const long N_MULADD = 100000, N_GFXMUL = 50000, N_MULMOD = 5000;
        const long N_INV = 2000, N_POW = 500;
        const long POW_EXP = 4096;  // 2^12,对应验算脚本的 ^4096

        // 1) GF(2^m) 扩域 mul+add(ExtensionElem 乘法的 C++ 对应)
        measure("gf2e_muladd_m" + to_string(m), [&]() {
            GF2E c = to_GF2E(1L);
            for (long i = 0; i < N_MULADD; ++i) { c = c * A + B; }
            return gf2x_hash_hex(rep(c));
        }, REPS_FAST, out, "GF2E", to_string(N_MULADD) + " mul+add; input construction excluded");

        // 2) GF2X 无进位乘(carry-less multiply)
        measure("gf2x_mul_m" + to_string(m), [&]() {
            GF2X c;
            for (long i = 0; i < N_GFXMUL; ++i) { c = f * g; }
            return gf2x_hash_hex(c);
        }, REPS_FAST, out, "GF2X", to_string(N_GFXMUL) + " carry-less mul, deg " + to_string(m - 1));

        // 3) GF2X 模约化 MulMod(f,g,modulus)
        measure("gf2x_mulmod_m" + to_string(m), [&]() {
            GF2X c;
            for (long i = 0; i < N_MULMOD; ++i) { c = MulMod(f, g, modulus); }
            return gf2x_hash_hex(c);
        }, REPS_FAST, out, "GF2X", to_string(N_MULMOD) + " MulMod mod deg-" + to_string(m) + " modulus");

        // 4) GF(2^m) 求逆
        measure("gf2e_inv_m" + to_string(m), [&]() {
            GF2E c;
            for (long i = 0; i < N_INV; ++i) { c = inv(A); }
            return gf2x_hash_hex(rep(c));
        }, REPS_SLOW, out, "GF2E", to_string(N_INV) + " inversions");

        // 5) GF(2^m) Frobenius 幂 x^(2^12)
        measure("gf2e_pow2_m" + to_string(m), [&]() {
            GF2E c;
            for (long i = 0; i < N_POW; ++i) { c = power(A, POW_EXP); }
            return gf2x_hash_hex(rep(c));
        }, REPS_SLOW, out, "GF2E", to_string(N_POW) + " powers x^(2^12)");

        cout << "m=" << m << " complete\n";
    }
    cerr << "NTL version " << NTL_VERSION << "; wrote " << output << "\n";
    return 0;
}