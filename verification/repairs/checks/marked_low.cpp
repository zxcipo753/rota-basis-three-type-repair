// Fresh-column searches on every normalized binary pair in ranks three and four.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <vector>
using Vec = std::vector<int>;
int rank_binary(Vec v) {
    int p[5] = {}, r = 0;
    for (int x : v) {
        while (x) {
            int b = 31 - __builtin_clz((unsigned)x);
            if (p[b]) {
                x ^= p[b];
            } else {
                p[b] = x;
                ++r;
                break;
            }
        }
    }
    return r;
}
struct Survey {
    int n;
    Vec unit, code, rank, power, basis;
    std::vector<Vec> perms, rows;
    std::set<unsigned> covered;
    long long inputs = 0, one = 0, strict_fail = 0, relaxed_fail = 0;
    Survey(int n) : n(n), unit(n), code(n), power(n, 1), basis(n), rows(n, Vec(n)) {
        Vec v(n);
        std::iota(v.begin(), v.end(), 0);
        do {
            perms.push_back(v);
        } while (std::next_permutation(v.begin(), v.end()));
        for (int i = 0; i < n; ++i) {
            unit[i] = 1 << i;
            if (i) {
                power[i] = n * power[i - 1];
            }
        }
        rank.resize(power.back() * n);
        rows[0] = perms[0];
    }
    bool path(int bad, int used, bool relaxed) {
        for (int j = 0; j < n; ++j) {
            if (j == bad || (!relaxed && (used >> j & 1))) {
                continue;
            }
            for (int r = 0; r < n; ++r) {
                int diff = (rows[r][j] - rows[r][bad]) * power[r];
                if (rank[code[bad] + diff] != n) {
                    continue;
                }
                int rd = rank[code[j] - diff];
                if (rd == n) {
                    return true;
                }
                if (used >> j & 1) {
                    continue;
                }
                std::swap(rows[r][j], rows[r][bad]);
                code[bad] += diff;
                code[j] -= diff;
                bool ok = path(j, used | (1 << j), relaxed);
                std::swap(rows[r][j], rows[r][bad]);
                code[bad] -= diff;
                code[j] += diff;
                if (ok) {
                    return true;
                }
            }
        }
        return false;
    }
    void witness(const char *label) {
        std::cout << label;
        for (int r = 0; r < n; ++r) {
            std::cout << " /";
            for (int x : rows[r]) {
                std::cout << ' ' << (r < n - 2 ? unit[x] : basis[x]);
            }
        }
        std::cout << '\n';
    }
    void states(int r) {
        if (r < n) {
            for (const auto &p : perms) {
                rows[r] = p;
                states(r + 1);
            }
            return;
        }
        int D = 0, bad = -1;
        for (int j = 0; j < n; ++j) {
            int x = 0;
            for (int i = 0; i < n; ++i) {
                x += rows[i][j] * power[i];
            }
            code[j] = x;
            D += n - rank[x];
            if (rank[x] < n) {
                bad = j;
            }
        }
        if (D != 1) {
            return;
        }
        ++one;
        if (!path(bad, 1 << bad, false)) {
            if (!strict_fail++) {
                witness("strict");
            }
            if (!path(bad, 1 << bad, true) && !relaxed_fail++) {
                witness("relaxed");
            }
        }
    }
    unsigned key(const Vec &p) const {
        unsigned k = 0;
        for (int x : basis) {
            int y = 0;
            for (int i = 0; i < n; ++i) {
                if (x >> i & 1) {
                    y |= 1 << p[i];
                }
            }
            k |= 1u << y;
        }
        return k;
    }
    void bases(int i, int lo) {
        if (i < n) {
            for (int x = lo; x < 1 << n; ++x) {
                basis[i] = x;
                bases(i + 1, x + 1);
            }
            return;
        }
        if (rank_binary(basis) != n || covered.count(key(perms[0]))) {
            return;
        }
        ++inputs;
        for (const auto &p : perms) {
            covered.insert(key(p));
        }
        for (int c = 0; c < (int)rank.size(); ++c) {
            Vec col(n);
            for (int i = 0; i < n; ++i) {
                col[i] = (i < n - 2 ? unit : basis)[(c / power[i]) % n];
            }
            rank[c] = rank_binary(col);
        }
        states(1);
    }
    void run() {
        bases(0, 1);
        std::cout << "n " << n << " orbits " << inputs << " D1 " << one << " strict_fail "
                  << strict_fail << " relaxed_fail " << relaxed_fail << '\n';
    }
};
int main() {
    Survey(3).run();
    Survey(4).run();
}
