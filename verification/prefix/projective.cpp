// Orderly generation of projective bases modulo the coordinate monomial group.
// Compile with -DQ=2 -DN=7, or -DQ=3/4/5 -DN=5. No external dependencies.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
#ifndef Q
#define Q 2
#endif
#ifndef N
#define N 7
#endif
constexpr int q = Q, n = N, m = (n - 1) / 2;
constexpr int power(int a, int b) { return b ? a * power(a, b - 1) : 1; }
constexpr int ambient = power(q, n), points = (ambient - 1) / (q - 1), small = power(q, m + 1);
using Row = std::array<int, n>;
using Image = std::array<unsigned short, points>;
void insist(bool yes, const char *s) {
    if (!yes)
        throw std::runtime_error(s);
}
int plusf(int a, int b) {
    if constexpr (q == 3 || q == 5)
        return (a + b) % q;
    else
        return a ^ b;
}
int negf(int a) { return (q == 3 || q == 5) ? (q - a) % q : a; }
int timesf(int a, int b) {
    if constexpr (q != 4)
        return a * b % q;
    if (!a || !b)
        return 0;
    const int product[4][4] = {{0, 0, 0, 0}, {0, 1, 2, 3}, {0, 2, 3, 1}, {0, 3, 1, 2}};
    return product[a][b];
}
int inv(int a) {
    for (int i = 1; i < q; ++i)
        if (timesf(a, i) == 1)
            return i;
    throw std::runtime_error("inverse of zero");
}
int digits[ambient][n], scale[q][ambient], addtable[ambient][ambient], first[ambient],
    normraw[ambient];
int point_id[ambient], point[points], weight[points], lower_weight[points];
int compress[1 << n][ambient], expand_normal[1 << n][small];
std::vector<Image> group;
int add(int a, int b) {
    if constexpr (q == 2 || q == 4)
        return a ^ b;
    else
        return addtable[a][b];
}
int dot(int a, int b) {
    if constexpr (q == 2)
        return __builtin_parity(static_cast<unsigned>(a & b));
    int s = 0;
    for (int i = 0; i < n; ++i)
        s = plusf(s, timesf(digits[a][i], digits[b][i]));
    return s;
}
void fields() {
    std::vector<std::pair<int, int>> ordered;
    for (int v = 0; v < ambient; ++v) {
        int x = v, w = 0;
        first[v] = n;
        for (int i = 0; i < n; ++i) {
            digits[v][i] = x % q;
            x /= q;
            if (digits[v][i]) {
                ++w;
                first[v] = std::min(first[v], i);
            }
        }
        for (int a = 0; a < q; ++a)
            for (int i = 0; i < n; ++i)
                scale[a][v] += timesf(a, digits[v][i]) * power(q, i);
        if (v) {
            normraw[v] = scale[inv(digits[v][first[v]])][v];
            if (normraw[v] == v)
                ordered.emplace_back(w, v);
        }
    }
    if constexpr (q == 3 || q == 5)
        for (int u = 0; u < ambient; ++u)
            for (int v = 0; v < ambient; ++v)
                for (int i = 0; i < n; ++i)
                    addtable[u][v] += plusf(digits[u][i], digits[v][i]) * power(q, i);
    std::sort(ordered.begin(), ordered.end());
    insist(ordered.size() == points, "projective point count");
    for (int i = 0; i < points; ++i) {
        weight[i] = ordered[i].first;
        point[i] = ordered[i].second;
        point_id[point[i]] = i;
        lower_weight[i] = (i && weight[i] == weight[i - 1]) ? lower_weight[i - 1] : i;
    }
    for (int mask = 0; mask < (1 << n); ++mask)
        if (__builtin_popcount(unsigned(mask)) == m + 1)
            for (int v = 0; v < ambient; ++v) {
                int smallv = 0, large = 0, k = 0;
                for (int i = 0; i < n; ++i)
                    if (mask & (1 << i)) {
                        smallv += digits[v][i] * power(q, k++);
                        large += digits[v][i] * power(q, i);
                    }
                compress[mask][v] = smallv;
                expand_normal[mask][smallv] = large;
            }
}
void monomials() {
    Row perm{};
    std::iota(perm.begin(), perm.end(), 0);
    do {
        for (int d = 0; d < power(q - 1, n - 1); ++d) {
            int v = d;
            Row mult{};
            mult[0] = 1;
            for (int i = 1; i < n; ++i) {
                mult[i] = 1 + v % (q - 1);
                v /= q - 1;
            }
            Image image{};
            for (int p = 0; p < points; ++p) {
                int x = 0;
                for (int i = 0; i < n; ++i)
                    x += timesf(digits[point[p]][i], mult[i]) * power(q, perm[i]);
                image[p] = point_id[normraw[x]];
            }
            group.push_back(image);
        }
    } while (std::next_permutation(perm.begin(), perm.end()));
}
bool insert(std::array<int, n> &piv, int v) {
    while (v) {
        int i = first[v];
        if (!piv[i]) {
            piv[i] = normraw[v];
            return true;
        }
        v = add(v, scale[negf(digits[v][i])][piv[i]]);
    }
    return false;
}
int kernel[small][small][m == 2 ? 1 : small];
void normals() {
    for (int a = 0; a < small; ++a)
        for (int b = 0; b < small; ++b)
            for (int c = 0; c < (m == 2 ? 1 : small); ++c) {
                int found = 0, count = 0;
                for (int x = 1; x < small; ++x)
                    if (normraw[x] == x && !dot(x, a) && !dot(x, b) && !dot(x, c)) {
                        found = x;
                        ++count;
                    }
                kernel[a][b][c] = count == 1 ? found : 0;
            }
}
struct Pattern {
    Row free{}, amask{}, bmask{};
    std::array<std::array<int, m>, n> bi{};
    Pattern(const Row &order, const Row &bperm) {
        for (int j = 0; j < n; ++j) {
            for (int k = 1; k <= m; ++k) {
                int u = order[(j + n - k) % n], v = bperm[order[(j + k) % n]];
                amask[j] |= 1 << u;
                bmask[j] |= 1 << v;
                bi[j][k - 1] = v;
            }
            free[j] = ((1 << n) - 1) ^ amask[j];
        }
    }
};
std::vector<Pattern> quick, anchored;
std::uint32_t prng = 6172026;
std::uint32_t randomword() {
    prng ^= prng << 13;
    prng ^= prng >> 17;
    prng ^= prng << 5;
    return prng;
}
void shuffle(Row &r) {
    for (int i = n - 1; i > 0; --i)
        std::swap(r[i], r[randomword() % unsigned(i + 1)]);
}
void patterns() {
    Row id{};
    std::iota(id.begin(), id.end(), 0);
    Row p = id;
    do {
        anchored.emplace_back(p, id);
    } while (std::next_permutation(p.begin() + 1, p.end()));
    for (int k = 0; k < 4096; ++k) {
        Row order = id, b = id;
        shuffle(order);
        shuffle(b);
        quick.emplace_back(order, b);
    }
}
bool support_match(int a, const Row &b, Row &owner, int &seen) {
    for (int j = 0; j < n; ++j)
        if (!(seen & (1 << j)) && digits[b[j]][a]) {
            seen |= 1 << j;
            if (owner[j] < 0 || support_match(owner[j], b, owner, seen)) {
                owner[j] = a;
                return true;
            }
        }
    return false;
}
void verify(const Pattern &t, const Row &b, const Row &normals_found) {
    // Independent of the projected-kernel table: check complete columns and
    // orthogonality in the ambient coordinates, and elimination on the full normals.
    Row dual{}, ca{}, cb{};
    for (int j = 0; j < n; ++j) {
        Row basis{};
        for (int i = 0; i < n; ++i) {
            if (t.amask[j] & (1 << i)) {
                int x = power(q, i);
                ++ca[i];
                insist(!dot(x, normals_found[j]) && insert(basis, x), "A prefix");
            }
            if (t.bmask[j] & (1 << i)) {
                ++cb[i];
                insist(!dot(b[i], normals_found[j]) && insert(basis, b[i]), "B prefix");
            }
        }
        insist(__builtin_popcount(unsigned(t.amask[j])) == m &&
                   __builtin_popcount(unsigned(t.bmask[j])) == m,
               "column balance");
        insist(insert(dual, normals_found[j]), "dual basis");
    }
    for (int i = 0; i < n; ++i)
        insist(ca[i] == m && cb[i] == m, "row balance");
}
bool check(const Pattern &t, const Row &b) {
    Row dual{}, out{};
    for (int j = 0; j < n; ++j) {
        int f = t.free[j];
        auto *c = compress[f];
        const auto &idx = t.bi[j];
        int z = 0;
        if constexpr (m == 3)
            z = c[b[idx[2]]];
        int x = expand_normal[f][kernel[c[b[idx[0]]]][c[b[idx[1]]]][z]];
        if (!x || !insert(dual, x))
            return false;
        out[j] = x;
    }
    verify(t, b, out);
    return true;
}
long long orbits = 0, mass = 0, attempts = 0;
int hardest = 0;
Row hard_basis{}, current{};
void representative(int stab) {
    Row raw{}, owner{}, b{};
    owner.fill(-1);
    for (int j = 0; j < n; ++j)
        raw[j] = point[current[j]];
    for (int i = 0; i < n; ++i) {
        int seen = 0;
        insist(support_match(i, raw, owner, seen), "support matching");
    }
    for (int j = 0; j < n; ++j)
        b[owner[j]] = raw[j];
    int tries = 0;
    bool success = false;
    auto try_it = [&](const Pattern &t) {
        ++tries;
        return check(t, b);
    };
    for (int i = 0; i < std::min(5, int(anchored.size())) && !success; ++i)
        success = try_it(anchored[i]);
    for (const auto &t : quick) {
        if (success)
            break;
        success = try_it(t);
    }
    if (!success) {
        Row id{};
        std::iota(id.begin(), id.end(), 0);
        Row bp = id;
        do {
            Row order = id;
            do {
                Pattern t(order, bp);
                success = try_it(t);
                if (success)
                    break;
            } while (std::next_permutation(order.begin() + 1, order.end()));
            if (success)
                break;
        } while (std::next_permutation(bp.begin(), bp.end()));
    }
    if (!success) {
        std::cerr << "uncovered";
        for (int v : raw)
            std::cerr << ' ' << v;
        std::cerr << '\n';
        std::exit(2);
    }
    ++orbits;
    insist(stab && group.size() % stab == 0, "stabilizer order");
    mass += group.size() / stab;
    attempts += tries;
    if (tries > hardest) {
        hardest = tries;
        hard_basis = raw;
    }
}
// A canonical prefix is least among its images when points are sorted by weight,
// then by their normalized coordinate code. Lighter weight classes are complete.
void extend(int len, int first_block, const std::vector<int> &lighter,
            const std::vector<int> &stabilizer, const Row &piv) {
    int start = len ? current[len - 1] + 1 : 0;
    for (int p = start; p <= points - (n - len); ++p) {
        Row next_piv = piv;
        if (!insert(next_piv, point[p]))
            continue;
        bool new_weight = !len || weight[p] != weight[current[len - 1]];
        int pos = new_weight ? len : first_block;
        const auto &eligible = new_weight ? stabilizer : lighter;
        current[len] = p;
        std::vector<int> equal;
        bool minimum = true;
        for (int g : eligible) {
            Row mapped{};
            for (int i = pos; i <= len; ++i)
                mapped[i] = group[g][current[i]];
            std::sort(mapped.begin() + pos, mapped.begin() + len + 1);
            int i = pos;
            while (i <= len && mapped[i] == current[i])
                ++i;
            if (i > len)
                equal.push_back(g);
            else if (mapped[i] < current[i]) {
                minimum = false;
                break;
            }
        }
        if (!minimum)
            continue;
        if (len + 1 == n)
            representative(equal.size());
        else
            extend(len + 1, pos, eligible, equal, next_piv);
    }
}
int main() {
    static_assert((q == 2 && n == 7) || ((q == 2 || q == 3 || q == 4 || q == 5) && n == 5));
    fields();
    monomials();
    normals();
    patterns();
    std::vector<int> full(group.size());
    std::iota(full.begin(), full.end(), 0);
    Row empty{};
    extend(0, 0, full, full, empty);
    // Unordered projective bases, product ((q^n-q^i)/(q-1)), divided by n!.
    // Cancel the factorial before multiplying to avoid overflow.
    std::vector<long long> factors;
    for (int i = 0; i < n; ++i)
        factors.push_back((ambient - power(q, i)) / (q - 1));
    for (int d = 2; d <= n; ++d) {
        int k = d;
        for (auto &v : factors) {
            int g = std::gcd(v, (long long)k);
            k /= g;
            v /= g;
        }
        insist(k == 1, "factorial");
    }
    long long expected = 1;
    for (auto v : factors)
        expected *= v;
    insist(mass == expected, "orbit coverage");
    std::cout << "field " << q << " rank " << n << " group " << group.size() << " orbits " << orbits
              << " mass " << mass << " trials " << attempts << " largest " << hardest
              << " hard_basis";
    for (int v : hard_basis)
        std::cout << ' ' << v;
    std::cout << std::endl;
}
