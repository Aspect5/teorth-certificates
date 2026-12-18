#include <gmpxx.h>

#include <algorithm>
#include <bit>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <vector>

using U = __uint128_t;
using I = __int128_t;
using std::vector;

static void require(bool ok, const char *msg) {
    if (!ok) throw std::runtime_error(msg);
}

static mpz_class z(I x) {
    U v = x < 0 ? U(-x) : U(x);
    mpz_class r;
    mpz_import(r.get_mpz_t(), 1, 1, sizeof v, 0, 0, &v);
    return x < 0 ? -r : r;
}

static mp_ptr limbs(vector<U> &x) {
    static_assert(GMP_NUMB_BITS == 64 && std::endian::native == std::endian::little);
    return reinterpret_cast<mp_ptr>(x.data());
}

int main(int argc, char **argv) try {
    require(argc == 4, "usage: packed b|d heights.i64le knots.i128le");
    bool b = std::string(argv[1]) == "b";
    require(b || std::string(argv[1]) == "d", "bad mode");
    constexpr int64_t D = 1LL << 53;
    int n = b ? 7012352 : 13107200;
    vector<int64_t> w(n);
    std::ifstream in(argv[2], std::ios::binary);
    in.read(reinterpret_cast<char *>(w.data()), 8LL * n);
    require(in.good() && in.peek() == EOF, "wrong input length");
    I sum = 0;
    U norm = 0;
    for (I x : w) {
        sum += x;
        if (b) {
            require(0 <= x && x <= D, "box constraint");
        } else {
            norm += x * x;
            require(norm < (U(1) << 127), "balanced digit bound");
        }
    }
    require(b ? 2 * sum == I(n) * D : sum != 0, "invalid integral");
    require(!b || U(sum) <= ~U(0) / D, "unsigned digit bound");
    vector<U> digits(2 * n);
    {
        vector<U> a(n);
        if (b) {
            vector<U> g(n);
            for (int i = 0; i < n; ++i) {
                a[n - 1 - i] = w[i];
                g[i] = D - w[i];
            }
            mpn_mul_n(limbs(digits), limbs(a), limbs(g), 2 * n);
        } else {
            // Evaluate the signed polynomial (or its negative) at 2^128.
            int sign = 1;
            for (int i = n - 1; i >= 0; --i)
                if (w[i]) {
                    sign = w[i] > 0 ? 1 : -1;
                    break;
                }
            int borrow = 0;
            for (int i = 0; i < n; ++i) {
                I v = sign * I(w[i]) - borrow;
                a[i] = U(v);
                borrow = v < 0;
            }
            require(!borrow, "input borrow");
            mpn_sqr(limbs(digits), limbs(a), 2 * n);
            int carry = 0;
            for (U &v : digits) {
                v += carry;
                carry = I(v) < 0 || (carry && !v);
                require((I(v) < 0 ? U(0) - v : v) <= norm, "Cauchy bound");
            }
            require(!carry, "output carry");
        }
    }
    require(!digits.back(), "padding");
    digits.pop_back();
    I peak = 0, second = 0, smallest = I(digits[0]);
    int at = -1, ties = 0;
    for (int j = 0; j < 2 * n - 1; ++j) {
        I v = I(digits[j]);
        require(!b || v >= 0, "overlap exceeds signed storage");
        smallest = std::min(smallest, v);
        I m = v < 0 ? -v : v;
        if (m > peak) {
            second = peak;
            peak = m;
            at = j;
            ties = 1;
        } else {
            ties += m == peak;
            second = std::max(second, m);
        }
    }
    require(at >= 0, "empty peak");
    I direct = 0;
    int k = b ? at - n + 1 : at;
    for (int i = 0; i < n; ++i) {
        int j = b ? i + k : k - i;
        if (0 <= j && j < n) direct += I(w[i]) * (b ? D - w[j] : w[j]);
    }
    require(direct == I(digits[at]), "direct peak");
    mpq_class ratio = b ? mpq_class(z(peak), z(sum) * D)
                        : mpq_class(2 * n * z(peak), z(sum) * z(sum));
    ratio.canonicalize();
    std::ofstream out(argv[3], std::ios::binary);
    out.write(reinterpret_cast<char *>(digits.data()), 16LL * digits.size());
    out.close();
    require(out.good(), "output");
    std::cout << "n=" << n << " sum=" << z(sum) << " knots=" << digits.size()
              << " digit_bound=" << z(b ? sum : I(norm)) * (b ? D : 1)
              << "\npeak=" << z(peak) << " direct=" << z(direct) << " k=" << k
              << " multiplicity=" << ties << " runner_up=" << z(second)
              << " min=" << z(smallest) << "\nratio=" << ratio << '\n';
} catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
