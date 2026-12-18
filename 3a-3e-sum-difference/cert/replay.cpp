#include <algorithm>
#include <cstdint>
#include <fstream>
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using Z = mpz_class;
using Cost = int64_t;

namespace {
constexpr int u = 220, a = 13963, b = 13968;
constexpr Cost w1 = 160814664506104, w2 = 160887272773990;
const Z p("1272558363897332011"), q("1000000000000000000"), n("1000000000000000000000");

Z ten(unsigned e) {
    Z z;
    mpz_ui_pow_ui(z.get_mpz_t(), 10, e);
    return z;
}
const Z scale = ten(100);

Z divide(const Z &x, const Z &d, bool up) {
    Z z;
    if (up) mpz_cdiv_q(z.get_mpz_t(), x.get_mpz_t(), d.get_mpz_t());
    else mpz_fdiv_q(z.get_mpz_t(), x.get_mpz_t(), d.get_mpz_t());
    return z;
}

vector<Z> powers(Cost w, bool diff, bool up) {
    Z exponent = (diff ? p : q) * w;
    Z base = scale - scale / (q * ten(15));
    Z step = scale;
    for (int i = int(mpz_sizeinbase(exponent.get_mpz_t(), 2)) - 1; i >= 0; --i) {
        step = divide(step * step, scale, up);
        if (mpz_tstbit(exponent.get_mpz_t(), i))
            step = divide(step * base, scale, up);
    }
    vector<Z> out{scale};
    for (int i = 0; i < 2 * u; ++i) out.push_back(divide(out.back() * step, scale, up));
    return out;
}

bool digit(int d) {
    return d >= 0 && d <= u && d != 1 && d != 2 && d != 3 && d != 6 && d != 7 && d != 11;
}

struct Entry {
    Cost cost = INT64_MAX;
    Z lo, hi;
};

struct Table {
    int size = 0;
    vector<Entry> entries;
    Z lower, upper;

    Table(bool diff, ostream &out) {
        int left = diff ? -u : 0, right = diff ? u : 2*u;
        vector<int> component(2*u + 1, -1);
        for (int z = left; z <= right; ++z) {
            for (int y = 0; y <= u; ++y) {
                int x = diff ? z + y : z - y;
                if (digit(y) && digit(x)) {
                    component[z - left] = x + y;
                    break;
                }
            }
        }
        auto l1 = powers(w1, diff, false), l2 = powers(w2, diff, false);
        auto h1 = powers(w1, diff, true), h2 = powers(w2, diff, true);
        for (int z = 143 * left; z <= 143 * right; ++z) {
            Entry e;
            int s = 0, t = 0;
            // 71*x + 72*y = z implies y = z (mod 71).
            for (int y = left + ((z - left) % 71 + 71) % 71; y <= right; y += 71) {
                int x = (z - 72*y) / 71;
                if (x < left || x > right) continue;
                int v = component[x - left], w = component[y - left];
                if (v < 0 || w < 0) continue;
                Cost cost = w1 * v + w2 * w;
                if (cost < e.cost) {
                    e.cost = cost;
                    s = v;
                    t = w;
                }
            }
            if (e.cost != INT64_MAX) {
                e.lo = divide(l1[s] * l2[t], scale, false);
                e.hi = divide(h1[s] * h2[t], scale, true);
                lower += e.lo;
                upper += e.hi;
                ++size;
                out << (diff ? -1 : 1) << ' ' << z << ' ' << s << ' ' << t << '\n';
            }
            entries.push_back(move(e));
        }
    }
};

struct Change {
    Cost increase;
    const Z *before, *after;
};

vector<Change> changes(const Table &table, int step, bool up) {
    vector<Change> result;
    for (int i = max(0, -step); i < int(table.entries.size()) - max(0, step); ++i) {
        auto &from = table.entries[i], &to = table.entries[i + step];
        if (from.cost == INT64_MAX || to.cost == INT64_MAX) continue;
        result.push_back({to.cost - from.cost, up ? &from.hi : &from.lo, up ? &to.hi : &to.lo});
    }
    sort(result.begin(), result.end(), [](const Change &x, const Change &y) {
        return x.increase < y.increase;
    });
    return result;
}

Z loss(const Table &t, int k, bool up) {
    auto first = changes(t, k * b, up), second = changes(t, -k * a, up);
    Z before = 0, after = 0, result = 0;
    for (auto &z : second) after += *z.after;
    auto i = second.begin();
    for (auto it = first.rbegin(); it != first.rend(); ++it) {
        while (i != second.end() && it->increase + i->increase < 0) {
            before += *i->before;
            after -= *i->after;
            ++i;
        }
        result += *it->before * before + *it->after * after;
    }
    return result;
}

// log(a/b) for 1 <= a/b <= 2. The omitted tail is below 3^(-300).
Z reduced_log(const Z &num, const Z &den, bool up) {
    if (num < den || num > 2 * den) throw runtime_error("bad log reduction");
    Z x = num - den, y = num + den, pn = x, pd = y;
    Z z = up ? 1 : 0;
    for (int k = 1; k < 300; k += 2) {
        z += divide(2 * scale * pn, k * pd, up);
        pn *= x * x;
        pd *= y * y;
    }
    return z;
}

Z logarithm(const Z &num, Z den, bool up) {
    int e = 0;
    while (den * 2 <= num) {
        den *= 2;
        ++e;
    }
    return reduced_log(num, den, up) + e * reduced_log(2, 1, up);
}
}  // namespace

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    ofstream out(argv[1]);
    if (!out) return 2;
    Table d(true, out), s(false, out);
    Z zs = s.upper * s.upper - loss(s, 1, false);
    Z zd = d.lower * d.lower;
    int k = 0;
    while ((k + 1) * b < int(d.entries.size())) zd -= loss(d, ++k, true);
    Z cap = 2 * u * Z(w1 + w2);
    Z delta = n * logarithm(zd, scale * scale, false)
              - (n / q * p) * logarithm(zs, scale * scale, true)
              - 2 * logarithm(n * cap + 1, 1, true);
    Z bits = divide(delta, reduced_log(2, 1, true), false);
    cout << "{\"D1_count\":" << d.size << ",\"S1_count\":" << s.size
         << ",\"layers\":" << k << ",\"partition_scale\":" << scale * scale
         << ",\"D_lower\":" << zd << ",\"S_upper\":" << zs
         << ",\"log_scale\":" << scale << ",\"log_margin_lower\":" << delta
         << ",\"margin_bits_lower\":" << bits << "}\n";
    return delta > 0 && out.good() ? 0 : 1;
}
