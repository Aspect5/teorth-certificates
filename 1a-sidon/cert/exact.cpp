#include <algorithm>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Z = mpz_class;
using Q = mpq_class;

static void require(bool test, const char *why) {
    if (!test)
        throw std::runtime_error(why);
}

static std::string decimal(const Q &q) {
    const std::string scale = "1" + std::string(30, '0');
    const Z digits = q.get_num() * Z(scale) / q.get_den();
    auto s = digits.get_str();
    if (s.size() < scale.size())
        s.insert(0, scale.size() - s.size(), '0');
    return s.insert(s.size() - 30, ".");
}

int main(int argc, char **argv) try {
    require(argc >= 2 && argc <= 4, "usage: exact HEIGHTS [UPPER_FRACTION [COEFF_FILE]]");
    std::ifstream in(argv[1]);
    std::vector<Z> h;
    Z s = 0, energy = 0;
    for (std::string line; std::getline(in, line);) {
        if (h.empty() && line.starts_with('#'))
            continue;
        require(!line.empty() && line.find_first_not_of("0123456789") == std::string::npos,
                "not an unsigned decimal height");
        auto &a = h.emplace_back(line, 10);
        s += a;
        energy += a * a;
    }
    require(in.eof() && s > 0, "missing or invalid input");
    const size_t n = h.size();
    // Cauchy-Schwarz bounds every convolution coefficient by energy.
    const size_t stride = (mpz_sizeinbase(energy.get_mpz_t(), 2) + 7) / 8;
    std::vector<unsigned char> data(2 * n * stride);
    size_t count;
    for (size_t i = 0; i < n; ++i)
        mpz_export(data.data() + stride * i, &count, -1, 1, 0, 0, h[i].get_mpz_t());
    Z pack;
    mpz_import(pack.get_mpz_t(), stride * n, -1, 1, 0, 0, data.data());
    pack *= pack;
    std::fill(data.begin(), data.end(), 0);
    mpz_export(data.data(), &count, -1, 1, 0, 0, pack.get_mpz_t());
    require(count <= (2 * n - 1) * stride, "unexpected carry");
    Z peak = 0, coeff, check = 0;
    size_t arg = 0, ties = 0;
    for (size_t i = 0; i < 2 * n - 1; ++i) {
        mpz_import(coeff.get_mpz_t(), stride, -1, 1, 0, 0, data.data() + i * stride);
        require(coeff <= energy, "energy exceeded");
        check += coeff;
        if (peak < coeff) {
            peak = coeff;
            arg = i;
            ties = 1;
        } else if (peak == coeff) {
            ++ties;
        }
    }
    require(check == s * s, "bad coefficient sum");
    Z dot = 0;
    for (size_t i = 0; i <= arg && i < n; ++i)
        if (arg - i < n)
            dot += h[i] * h[arg - i];
    require(dot == peak, "peak dot product mismatch");
    Q score(2 * n * peak, s * s);
    score.canonicalize();
    std::cout << "N=" << n << " S=" << s << " energy=" << energy << " stride=" << stride
              << " knots=" << 2 * n - 1 << " M=" << peak << " argmax=" << arg
              << " ties=" << ties << " direct=" << dot << " Q=" << score
              << " floor30=" << decimal(score) << '\n';
    if (argc >= 3) {
        Q bound(argv[2], 10);
        require(bound.get_den() > 0, "invalid comparison");
        bound.canonicalize();
        std::cout << "target=" << bound << " gap=" << bound - score << '\n';
        require(score < bound, "strict inequality fails");
    }
    if (argc == 4) {
        std::ofstream out(argv[3], std::ios::binary);
        out.write(reinterpret_cast<char *>(data.data()), (2 * n - 1) * stride);
        require(out.good(), "coefficient write failure");
    }
    return 0;
} catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
