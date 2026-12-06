// Exact L1 components in a rank-three graphic or binary summand on fixed cells.
// The complement can be filled by n-3 coloops. Their positions are invariant
// along any defect-at-most-one path. Compile with -O3 -std=c++17.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <random>
#include <vector>

using Triple = std::array<int, 3>;

struct Instance {
    std::vector<Triple> columns_by_row;
    std::vector<Triple> vectors_by_row;
};

int rank_of(const Triple& a) {
    if (a[0] == a[1] && a[1] == a[2]) return 1;
    if (a[0] == a[1] || a[1] == a[2] || a[0] == a[2]) return 2;
    return (a[0] ^ a[1] ^ a[2]) ? 3 : 2;
}

Instance sample(int n, int type, std::mt19937& rng) {
    Instance g;
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    g.columns_by_row.resize(n);
    for (int j = 0; j < 3; ++j) {
        bool ok;
        do {
            std::shuffle(order.begin(), order.end(), rng);
            ok = true;
            for (int r = 0; r < n; ++r)
                for (int k = 0; k < j; ++k)
                    if (g.columns_by_row[r][k] == order[r]) ok = false;
        } while (!ok);
        for (int r = 0; r < n; ++r) g.columns_by_row[r][j] = order[r];
    }
    // Vectors 1,2,3,4,5,6 represent the edges of K4 with a root suppressed.
    std::vector<int> points = {1,2,3,4,5,6};
    if (type == 1) points.push_back(7);
    const Triple a = {1,3,6}, b = {2,4,5};
    for (int r = 0; r < n; ++r) {
        Triple base;
        if (type == 2) {
            base = rng() % 2 ? a : b;
        } else {
            do {
                std::shuffle(points.begin(), points.end(), rng);
                std::copy_n(points.begin(), 3, base.begin());
            } while (rank_of(base) != 3);
        }
        g.vectors_by_row.push_back(base);
    }
    return g;
}

int main(int argc, char** argv) {
    if (argc != 4) return 2;
    const int n = std::stoi(argv[1]), instances = std::stoi(argv[2]);
    if (n < 3 || n > 8 || instances < 1) return 2;
    std::mt19937 rng(std::stoul(argv[3]));
    std::array<Triple,6> perms;
    Triple p = {0,1,2};
    int count = 0;
    do { perms[count++] = p; } while (std::next_permutation(p.begin(), p.end()));
    std::array<Triple,6> next;
    for (int i = 0; i < 6; ++i) {
        int t = 0;
        for (int u = 0; u < 3; ++u) for (int v = u + 1; v < 3; ++v) {
            auto q = perms[i];
            std::swap(q[u], q[v]);
            next[i][t++] = std::find(perms.begin(), perms.end(), q) - perms.begin();
        }
    }
    std::vector<int> pow6(n + 1, 1);
    for (int i = 1; i <= n; ++i) pow6[i] = 6 * pow6[i-1];
    std::uint64_t good_count = 0, defect_count = 0;
    for (int trial = 0; trial < instances; ++trial) {
        auto g = sample(n, trial % 3, rng);
        std::vector<Triple> rows(n), slots(n);
        std::vector<int> degree(n, 0);
        for (int r = 0; r < n; ++r) for (int s = 0; s < 3; ++s) {
            int c = g.columns_by_row[r][s];
            rows[c][degree[c]] = r;
            slots[c][degree[c]++] = s;
        }
        std::vector<std::array<unsigned char,216>> costs(n);
        for (int c = 0; c < n; ++c) for (int h = 0; h < 216; ++h) {
            int a = h;
            Triple vecs;
            for (int s = 0; s < 3; ++s, a /= 6)
                vecs[s] = g.vectors_by_row[rows[c][s]][perms[a % 6][slots[c][s]]];
            costs[c][h] = 3 - rank_of(vecs);
        }
        std::vector<int> queue;
        std::vector<unsigned char> state(pow6[n], 0);
        std::vector<int> assignment(n,0);
        for (int h = 0; h < pow6[n]; ++h) {
            int cost = 0;
            for (int c = 0; c < n && cost < 2; ++c) {
                auto r = rows[c];
                cost += costs[c][assignment[r[0]] + 6*assignment[r[1]] + 36*assignment[r[2]]];
            }
            if (cost == 0) { queue.push_back(h); ++good_count; }
            if (cost == 1) { state[h] = 1; ++defect_count; }
            for (int r = 0; r < n; ++r) {
                if (++assignment[r] < 6) break;
                assignment[r] = 0;
            }
        }
        for (size_t k = 0; k < queue.size(); ++k) {
            const int h = queue[k];
            int word = h;
            for (int r = 0; r < n; ++r, word /= 6) {
                int d = word % 6;
                for (int z : next[d]) {
                    int neighbor = h + (z-d)*pow6[r];
                    if (state[neighbor] == 1) {
                        state[neighbor] = 0;
                        queue.push_back(neighbor);
                    }
                }
            }
        }
        auto missing = std::find(state.begin(), state.end(), 1);
        if (missing != state.end()) {
            int h = missing - state.begin();
            std::cout << "TRAP trial " << trial << " state " << h << "\n";
            for (int i = 0; i < n; ++i) {
                for (auto z : g.columns_by_row[i]) std::cout << z << ' ';
                std::cout << " | ";
                for (auto z : g.vectors_by_row[i]) std::cout << z << ' ';
                std::cout << '\n';
            }
            return 1;
        }
    }
    std::cout << "n=" << n << " instances=" << instances << " arrangements="
              << std::uint64_t(pow6[n]) * instances << " solutions=" << good_count
              << " defect_one=" << defect_count << " unreachable=0\n";
}
