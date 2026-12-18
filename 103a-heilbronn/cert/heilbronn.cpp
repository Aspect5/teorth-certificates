#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;

namespace {
constexpr int r = 7;
constexpr int m = 64;
constexpr int denom = 192;
using Field = array<int, 3>;
using Row = array<int, m + 1>;
using Column = array<Row, 3>;
constexpr Field one{1, 0, 0}, beta{0, 1, 0};

Field mul(const Field &x, const Field &y) {
    return {(x[0] * y[0] + 2 * (x[1] * y[2] + x[2] * y[1])) % r,
            (x[0] * y[1] + x[1] * y[0] + 2 * x[2] * y[2]) % r,
            (x[0] * y[2] + x[1] * y[1] + x[2] * y[0]) % r};
}

Field power(Field x, int n) {
    Field v = one;
    for (; n; n >>= 1) {
        if (n & 1) v = mul(v, x);
        x = mul(x, x);
    }
    return v;
}

int mod(int x) { return (x % r + r) % r; }

struct Block {
    int position;
    const char *word;
    int weight;
};

// Lipkinz, checks65/verify_k65.py, c8efbafe67a9ff426328bac7ea72112a1f3505c4.
const vector<Block> rows[] = {
    {{0,"001",3}, {2,"002",-3}, {4,"102",3}, {6,"012",1}, {7,"000",3}, {12,"202",3}},
    {{0,"011",1}, {1,"210",1}, {2,"111",1}, {4,"112",1}, {6,"201",1}, {9,"110",1},
     {10,"211",1}, {12,"212",1}},
    {{0,"120",-3}, {1,"221",-3}, {3,"222",-3}, {7,"021",1}, {8,"220",3},
     {9,"121",3}, {11,"122",3}}
};

Column make_column(const Field &x, bool patch) {
    Column col{};
    for (int i = 0; i < 3; ++i) {
        for (auto [d, u, w] : rows[i]) {
            int e = (u[0] - '0') + r * ((u[1] - '0') + r * (u[2] - '0'));
            auto v = power(x, e);
            if (i < 2) {
                for (int j = 0; j < 3; ++j) col[i][5 * d + j] = w * v[j];
            } else {
                for (int j = 0; j <= 4; ++j) {
                    col[i][5 * d + 4 - j] = w * 3 * v[0];
                    v = mul(v, beta);
                }
            }
        }
    }
    if (patch) {
        int norm2 = power(x, 2 * (1 + r + r * r))[0];
        col[2][19] += 12 * norm2;
        col[2][64] -= 12 * norm2;
    }
    int inv = power({mod(col[0][0]), 0, 0}, r - 2)[0];
    for (auto &row : col)
        for (int &v : row) v = mod(v * inv);
    return col;
}

Row wedge(const Column &x, const Column &y) {
    Row result{};
    for (int i = 0; i <= m; ++i)
        for (int j = 0; j <= m - i; ++j)
            result[m - i - j] += x[0][i] * y[1][j] - y[0][i] * x[1][j];
    for (int &v : result) v = mod(v);
    return result;
}

int norm_difference(const Field &x, const Field &y) {
    Field d;
    for (int i = 0; i < 3; ++i) d[i] = mod(y[i] - x[i]);
    return power(d, 1 + r + r * r)[0];
}

int dot(const Row &a, const Row &b) {
    return inner_product(a.begin(), a.end(), b.begin(), 0);
}

bool check_columns(const char *file, bool patch) {
    vector<Field> labels;
    vector<Column> cols;
    vector<int> scale;
    map<pair<int, int>, int> fibers;
    ofstream out(file);
    if (!out) throw runtime_error("cannot open column output");
    for (int a = 1; a < r; ++a)
        for (int b = 0; b < r; ++b)
            for (int c = 0; c < r; ++c) {
                labels.push_back({a, b, c});
                cols.push_back(make_column(labels.back(), patch));
                scale.push_back(power({3 * a % r, 0, 0}, r - 2)[0]);
                auto &col = cols.back();
                ++fibers[{col[1][0], col[2][0]}];
                out << a << ' ' << b << ' ' << c;
                for (auto &row : col)
                    for (auto v : row) out << ' ' << v;
                out << '\n';
            }
    int max_fiber = 0;
    for (auto [key, size] : fibers) max_fiber = max(max_fiber, size);
    int n = int(labels.size());
    vector<Row> pairs(n * n);
    vector<int> norms(n * n);
    int bad_prefixes = 0;
    array<int, 5> prefix{};
    for (int x = 0; x < n; ++x)
        for (int y = x + 1; y < n; ++y) {
            auto &w = pairs[x * n + y];
            w = wedge(cols[x], cols[y]);
            norms[x * n + y] = norm_difference(labels[x], labels[y]);
            int t = 0;
            while (t <= 4 && w[m - t] == 0) ++t;
            if (t > 4) ++bad_prefixes;
            else ++prefix[t];
        }
    int tested = 0, errors = 0;
    array<int, r> histogram{};
    for (int i = 0; i < n; ++i)
        for (int j = i + 1; j < n; ++j)
            for (int k = j + 1; k < n; ++k) {
                int observed = mod(dot(pairs[i*n+j], cols[k][2]) + dot(pairs[j*n+k], cols[i][2])
                                   - dot(pairs[i*n+k], cols[j][2]));
                int expected = mod(9 * scale[i] * scale[j] * scale[k] *
                                   norms[i*n+j] * norms[i*n+k] * norms[j*n+k]);
                ++tested;
                ++histogram[observed];
                if (observed != expected) {
                    if (!errors)
                        cout << "counterexample: " << i << ' ' << j << ' ' << k
                             << " observed=" << observed << " expected=" << expected << '\n';
                    ++errors;
                }
            }
    cout << "prime=" << r << " labels=" << n << " max_fiber=" << max_fiber
         << " bad_prefixes=" << bad_prefixes << " first_nonzero=";
    for (int v : prefix) cout << ' ' << v;
    cout << "\ntriples=" << tested << " mismatches=" << errors << " residues=";
    for (int v : histogram) cout << ' ' << v;
    cout << '\n';
    return !bad_prefixes && !errors && max_fiber <= 4 * r;
}

void search() {
    int best = INT32_MAX, feasible = 0;
    array<int, 8> params{};
    for (int u = 2 * denom; u <= 4 * denom; ++u) {
        int b = 2 * denom + u;
        int w = m * u;
        int h = denom + m * (b + denom);
        int jexp = (m - 4) * b;
        if (2 * h > 2 * jexp + w) continue;
        bool valid = true;
        for (int i = 0; i <= m + 1; ++i)
            for (int j = 0; j <= m; ++j) {
                int v = (i - 2 * max(0, i - j - 1)) * denom + j * (b - 2 * u);
                if (v > 3 * denom || (j <= 4 && v > 2 * denom)) valid = false;
            }
        if (!valid) continue;
        for (int q = 0; q <= 800 * denom; ++q) {
            int p = q + w / 3;
            int t = 3 * (h + q) - (h - denom);
            if (2 * (w + 3 * q + 3 * denom - p) < t + 2 * denom) continue;
            if (2 * (w + 2 * q) < t + 2 * denom) continue;
            ++feasible;
            if (t < best) {
                best = t;
                params = {u, b, w, h, jexp, q, p, t};
            }
            break;
        }
    }
    cout << "scale=" << denom << " feasible_u=" << feasible << " u b w h j q p t:";
    for (int v : params) cout << ' ' << v;
    cout << '\n';
}
}  // namespace

int main(int argc, char **argv) {
    if (argc != 3 || (string(argv[1]) != "full" && string(argv[1]) != "unpatched")) return 2;
    search();
    return check_columns(argv[2], string(argv[1]) == "full") ? 0 : 1;
}
