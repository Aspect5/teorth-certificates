#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

using u32 = uint32_t;
using u64 = uint64_t;
using u128 = __uint128_t;
using i128 = __int128_t;
using Rows = std::vector<u32>;
constexpr std::array<u32, 5> primes = {1107296257, 1711276033, 1811939329, 2013265921, 2113929217};

static void check(bool test, const char *reason) {
    if (!test) throw std::invalid_argument(reason);
}

static std::string decimal(u128 n) {
    std::string s;
    do {
        s += char(n % 10 + '0');
        n /= 10;
    } while (n);
    return {s.rbegin(), s.rend()};
}

static u32 power(u64 x, u32 e, u32 p) {
    u64 y = 1;
    while (e) {
        if (e & 1) y = y * x % p;
        x = x * x % p;
        e >>= 1;
    }
    return y;
}

struct Ring {
    u32 p, neg, n, root;
    Rows twiddle;

    Ring(u32 mod, u32 size) : p(mod), neg(1), n(size), root(0), twiddle(size / 2) {
        for (u32 i = 2; u64(i) * i <= p; ++i) check(p % i, "prime factor");
        check(p < (1u << 31) && (p - 1) % n == 0, "bad modulus");
        for (u32 a = 2; a < p; ++a) {
            root = power(a, (p - 1) / n, p);
            if (power(root, n / 2, p) == p - 1) break;
        }
        check(power(root, n, p) == 1 && power(root, n / 2, p) == p - 1, "root order");
        for (int i = 0; i < 5; ++i) neg *= 2 - p * neg;
        neg = -neg;
        check(neg * p == UINT32_MAX, "Montgomery inverse");
        u32 omega = encode(root);
        twiddle[0] = encode(1);
        for (u32 j = 1; j < n / 2; ++j) twiddle[j] = mul(twiddle[j - 1], omega);
    }

    u32 encode(int64_t a) const {
        int64_t t = a % p;
        return (u64(t < 0 ? t + p : t) << 32) % p;
    }

    u32 reduce(u32 a) const { return a < p ? a : a - p; }

    u32 mul(u32 a, u32 b) const {
        u64 t = u64(a) * b;
        u32 k = u32(t) * neg;
        return reduce((t + u64(k) * p) >> 32);
    }

    // Decimation in frequency, then decimation in time at the same root.
    // The two forward transforms compose to n times index reversal.
    void transform(Rows &f, bool back) const {
        for (u32 h = back ? 1 : n / 2; h && h < n; h = back ? 2 * h : h / 2) {
            u32 stride = n / (2 * h);
            for (u32 i = 0; i < n; i += 2 * h) {
                for (u32 j = 0; j < h; ++j) {
                    u32 a = f[i + j], b = f[i + j + h], w = twiddle[j * stride];
                    if (back) b = mul(b, w);
                    f[i + j] = reduce(a + b);
                    u32 d = reduce(a + p - b);
                    f[i + j + h] = back ? d : mul(d, w);
                }
            }
        }
    }
};

static Rows residue(const std::vector<int64_t> &w, bool overlap, u32 p) {
    u32 length = w.size(), m = std::bit_ceil(2 * length - 1);
    Ring r(p, m);
    Rows x(m);
    for (u32 i = 0; i < length; ++i) x[i] = r.encode(w[i]);
    r.transform(x, false);
    if (overlap) {
        Rows y(m);
        for (u32 i = 0; i < length; ++i) y[length - 1 - i] = r.encode((1LL << 53) - w[i]);
        r.transform(y, false);
        for (u32 i = 0; i < m; ++i) x[i] = r.mul(x[i], y[i]);
    } else {
        for (u32 &v : x) v = r.mul(v, v);
    }
    r.transform(x, true);
    u32 inv = power(m, p - 2, p);
    std::reverse(x.begin() + 1, x.end());
    for (u32 j = 2 * length - 1; j < m; ++j) check(!x[j], "NTT padding");
    x.resize(2 * length - 1);
    if (overlap) std::reverse(x.begin(), x.end());
    for (u32 &v : x) v = r.mul(v, inv);
    return x;
}

int main(int argc, char **argv) try {
    static_assert(std::endian::native == std::endian::little);
    check(argc == 4, "ntt b|d grid output");
    bool b = std::string(argv[1]) == "b";
    check(b || std::string(argv[1]) == "d", "mode");
    const int n = b ? 7012352 : 13107200;
    const int64_t D = 1LL << 53;
    std::vector<int64_t> w(n);
    std::ifstream in(argv[2], std::ios::binary);
    in.read(reinterpret_cast<char *>(w.data()), n * 8);
    check(in.good() && in.peek() == EOF, "grid length");
    i128 sum = 0;
    u128 bound = 0;
    for (i128 v : w) {
        if (b) check(v >= 0 && v <= D, "range");
        sum += v;
        u128 term = b ? v * D : v * v;
        check(term <= ~u128(0) - bound, "coefficient bound overflow");
        bound += term;
    }
    check(b ? sum * 2 == i128(D) * n : sum > 0, "mass");
    std::array<u128, 5> product{1};
    std::array<u32, 5> inv{};
    for (int i = 1; i < 5; ++i) {
        check(primes[i] > primes[i - 1], "distinct");
        product[i] = product[i - 1] * primes[i - 1];
        inv[i] = power(product[i] % primes[i], primes[i] - 2, primes[i]);
        check((product[i] % primes[i]) * inv[i] % primes[i] == 1, "CRT inverse");
    }
    check(b ? bound / product[4] < primes[4] : bound < product[4] / 2, "uniqueness");
    std::array<Rows, 5> r;
    #pragma omp parallel for schedule(dynamic, 1)
    for (int i = 0; i < 5; ++i) r[i] = residue(w, b, primes[i]);
    std::vector<i128> c(2 * n - 1);
    u128 peak = 0;
    int arg = 0;
    for (int j = 0; j < 2 * n - 1; ++j) {
        u128 x = r[0][j];
        for (int i = 1; i < 5; ++i) {
            u32 p = primes[i];
            u32 t = u64(r[i][j] + p - u32(x % p)) * inv[i] % p;
            if (i < 4) {
                x += product[i] * t;
            } else if (!b && t == p - 1) {
                c[j] = -i128(product[i] - x);
            } else {
                check(t <= (~u128(0) - x) / product[i], "CRT overflow");
                x += product[i] * t;
                check(x < (u128(1) << 127), "output range");
                c[j] = x;
            }
        }
        u128 mag = c[j] < 0 ? -c[j] : c[j];
        check(mag <= bound, "coefficient bound");
        if (mag > peak) {
            peak = mag;
            arg = j;
        }
    }
    std::ofstream out(argv[3], std::ios::binary);
    out.write(reinterpret_cast<char *>(c.data()), c.size() * 16);
    out.close();
    check(out.good(), "write");
    std::cout << "primes=";
    for (auto p : primes) std::cout << p << ' ';
    std::cout << "N=" << n << " knots=" << c.size() << " mass=" << decimal(sum)
              << " bound=" << decimal(bound) << " peak=" << decimal(peak)
              << " k=" << (b ? arg - n + 1 : arg) << '\n';
} catch (const std::exception &err) {
    std::cerr << err.what() << '\n';
    return 1;
}
