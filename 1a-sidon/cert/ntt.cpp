#include <bit>
#include <cstdint>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <omp.h>
#include <stdexcept>
#include <vector>

using U = uint32_t;
using V = std::vector<U>;

static void check(bool ok, const char *why) {
    if (!ok)
        throw std::runtime_error(why);
}

static U multiply(U a, U b, U p) {
    return uint64_t(a) * b % p;
}

static U power(U a, U n, U p) {
    U x = 1;
    for (; n; n >>= 1, a = multiply(a, a, p))
        if (n & 1)
            x = multiply(x, a, p);
    return x;
}

static bool prime(U p) {
    for (U d = 2; uint64_t(d) * d <= p; ++d)
        if (p % d == 0)
            return false;
    return p > 1;
}

struct Field {
    U p, root;
    V a, b;
    size_t mismatches = 0;

    Field(U p, U n) : p(p), root(0), a(n), b(n) {
        for (U x = 2; x < p; ++x) {
            root = power(x, (p - 1) / n, p);
            if (power(root, n / 2, p) == p - 1)
                break;
        }
        check(power(root, n, p) == 1 && power(root, n / 2, p) == p - 1, "order");
    }

    void verify() {
        const U n = a.size();
        V powers(n / 2);
        powers[0] = 1;
        for (U i = 1; i < n / 2; ++i)
            powers[i] = multiply(powers[i - 1], root, p);
        // Evaluate both polynomials in the same bit-reversed frequency order.
        for (V *v : {&a, &b}) {
            auto *x = v->data();
            for (U len = n; len > 1; len /= 2) {
                const U half = len / 2, step = n / len;
                for (U i = 0; i < n; i += len) {
                    for (U j = 0; j < half; ++j) {
                        U l = x[i + j], r = x[i + j + half];
                        x[i + j] = l + r < p ? l + r : l + r - p;
                        x[i + j + half] = multiply(l >= r ? l - r : l + p - r,
                                                  powers[j * step], p);
                    }
                }
            }
        }
        for (U i = 0; i < n; ++i)
            mismatches += multiply(a[i], a[i], p) != b[i];
    }
};

int main(int argc, char **argv) try {
    check(argc == 4, "ntt HEIGHTS COEFFICIENTS LENGTH");
    const U n = std::stoul(argv[3]);
    check(std::has_single_bit(n) && n >= 2 && n <= (1u << 22), "length");
    std::ifstream in(argv[1]), coeff(argv[2], std::ios::binary | std::ios::ate);
    const auto bytes = coeff.tellg();
    check(in && coeff && bytes > 0 && bytes % (2 * n - 1) == 0, "files");
    const size_t stride = bytes / (2 * n - 1);
    check(stride <= 64, "stride");
    coeff.seekg(0);
    std::vector<Field> fields;
    mpz_class product = 1, mass = 0, energy = 0, x = 0, peak = 0;
    for (U k = INT32_MAX / (2 * n); k && product < (mpz_class(1) << (8 * stride)); --k) {
        const U p = 2 * n * k + 1;
        if (prime(p)) {
            fields.emplace_back(p, 2 * n);
            product *= p;
        }
    }
    if (in.peek() == '#')
        in.ignore(4096, '\n');
    for (U i = 0; i < n; ++i) {
        check((in >> x) && x >= 0, "height");
        mass += x;
        energy += x * x;
        for (auto &f : fields)
            f.a[i] = mpz_fdiv_ui(x.get_mpz_t(), f.p);
    }
    std::string extra;
    check(!(in >> extra) && in.eof() && mass > 0 && energy < product, "range or length");
    U arg = 0;
    char buf[64];
    for (U i = 0; i < 2 * n - 1; ++i) {
        check(bool(coeff.read(buf, stride)), "coefficient");
        mpz_import(x.get_mpz_t(), stride, -1, 1, 0, 0, buf);
        check(x <= energy, "coefficient bound");
        if (x > peak) {
            peak = x;
            arg = i;
        }
        for (auto &f : fields)
            f.b[i] = mpz_fdiv_ui(x.get_mpz_t(), f.p);
    }
#pragma omp parallel for schedule(static)
    for (size_t i = 0; i < fields.size(); ++i)
        fields[i].verify();
    for (auto &f : fields) {
        std::cout << "p=" << f.p << " root=" << f.root << " length=" << 2 * n
                  << " mismatches=" << f.mismatches << '\n';
        check(f.mismatches == 0, "polynomial mismatch");
    }
    mpq_class score(2 * n * peak, mass * mass);
    score.canonicalize();
    std::cout << "product=" << product << " energy=" << energy << " coefficients=" << 2 * n - 1
              << " argmax=" << arg << " Q=" << score << '\n';
    return 0;
} catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
