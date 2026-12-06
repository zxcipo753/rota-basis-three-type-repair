// Exhaustive rank-seven tree-pair search. All certificates pass an independent
// forest-component check and an exact determinant check before being counted.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

constexpr int n = 7, vertices = 8;
using Row = std::array<int, n>;
using Edge = std::pair<int, int>;
using Tree = std::vector<Edge>;
std::vector<Edge> edges;
int edge_id[vertices][vertices];
int compress_to_four[128][128], expand_four[128][16], kernel[16][16][16];

void require(bool p, const char *why) {
    if (!p)
        throw std::runtime_error(why);
}
int bit(int i) { return 1 << i; }
int parity(int x) { return __builtin_parity(static_cast<unsigned>(x)); }
int pop(int x) { return __builtin_popcount(static_cast<unsigned>(x)); }

std::string rooted(const Tree &t, int v, int parent) {
    std::vector<std::string> children;
    for (auto [a, b] : t) {
        int u = (a == v ? b : b == v ? a : -1);
        if (u >= 0 && u != parent)
            children.push_back(rooted(t, u, v));
    }
    std::sort(children.begin(), children.end());
    std::string code = "(";
    for (auto &c : children)
        code += c;
    return code + ")";
}
std::string shape(const Tree &t) {
    std::string best = rooted(t, 0, -1);
    for (int v = 1; v <= int(t.size()); ++v)
        best = std::min(best, rooted(t, v, -1));
    return best;
}
std::vector<Tree> shapes() {
    std::vector<Tree> level(1);
    for (int v = 1; v < vertices; ++v) {
        std::map<std::string, Tree> next;
        for (auto &t : level)
            for (int u = 0; u < v; ++u) {
                Tree with = t;
                with.emplace_back(u, v);
                next.emplace(shape(with), with);
            }
        level.clear();
        for (auto &kv : next)
            level.push_back(kv.second);
    }
    return level;
}
using EncTree = std::array<unsigned char, n>;
std::vector<EncTree> labelled_trees() {
    std::vector<EncTree> all;
    for (int code = 0; code < (1 << 18); ++code) {
        std::array<int, 6> prufer{};
        std::array<int, vertices> degrees;
        degrees.fill(1);
        int x = code;
        for (int &v : prufer) {
            v = x % 8;
            x /= 8;
            ++degrees[v];
        }
        EncTree t{};
        int index = 0;
        for (int v : prufer) {
            int leaf = std::find(degrees.begin(), degrees.end(), 1) - degrees.begin();
            t[index++] = edge_id[leaf][v];
            degrees[leaf] = 0;
            --degrees[v];
        }
        int u = std::find(degrees.begin(), degrees.end(), 1) - degrees.begin();
        degrees[u] = 0;
        int v = std::find(degrees.begin(), degrees.end(), 1) - degrees.begin();
        t[index] = edge_id[u][v];
        all.push_back(t);
    }
    return all;
}
void init() {
    for (int i = 0; i < vertices; ++i)
        for (int j = i + 1; j < vertices; ++j) {
            edge_id[i][j] = edge_id[j][i] = int(edges.size());
            edges.emplace_back(i, j);
        }
    for (int mask = 0; mask < 128; ++mask)
        if (pop(mask) == 4) {
            for (int x = 0; x < 128; ++x) {
                int small = 0, k = 0;
                for (int i = 0; i < n; ++i)
                    if (mask & bit(i)) {
                        if (x & bit(i))
                            small |= bit(k);
                        ++k;
                    }
                compress_to_four[mask][x] = small;
                expand_four[mask][small] = x & mask;
            }
        }
    for (int a = 0; a < 16; ++a)
        for (int b = 0; b < 16; ++b)
            for (int c = 0; c < 16; ++c) {
                int count = 0, normal = 0;
                for (int v = 1; v < 16; ++v)
                    if (!parity(v & a) && !parity(v & b) && !parity(v & c)) {
                        ++count;
                        normal = v;
                    }
                kernel[a][b][c] = count == 1 ? normal : 0;
            }
}
struct Forest {
    std::array<int, vertices> parent{};
    Forest() { std::iota(parent.begin(), parent.end(), 0); }
    int root(int x) {
        while (parent[x] != x)
            x = parent[x];
        return x;
    }
    bool join(Edge e) {
        int a = root(e.first), b = root(e.second);
        if (a == b)
            return false;
        parent[a] = b;
        return true;
    }
};
int determinant(Row cuts) {
    // Fraction-free elimination on the cut indicators in non-root vertex coordinates.
    int a[n][n];
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            a[i][j] = bool(cuts[i] & bit(j));
    int prev = 1, sgn = 1;
    for (int k = 0; k < n - 1; ++k) {
        int p = k;
        while (p < n && !a[p][k])
            ++p;
        if (p == n)
            return 0;
        if (p != k) {
            std::swap(a[k], a[p]);
            sgn = -sgn;
        }
        for (int i = k + 1; i < n; ++i)
            for (int j = k + 1; j < n; ++j)
                a[i][j] = (a[i][j] * a[k][k] - a[i][k] * a[k][j]) / prev;
        prev = a[k][k];
    }
    return sgn * a[n - 1][n - 1];
}
struct Template {
    Row axes{}, selected{}, remaining{};
    std::array<std::array<int, 3>, n> bindex{};
};
Template make_template(const Row &order) {
    Template t;
    for (int j = 0; j < n; ++j) {
        for (int k = 1; k <= 3; ++k) {
            int a = order[(j + n - k) % n], b = order[(j + k) % n];
            t.axes[j] |= bit(a);
            t.selected[j] |= bit(b);
            t.bindex[j][k - 1] = b;
        }
        t.remaining[j] = 127 ^ t.axes[j];
    }
    return t;
}
bool match(int a, const Row &b, Row &owner, int &seen) {
    for (int j = 0; j < n; ++j)
        if ((b[j] & bit(a)) && !(seen & bit(j))) {
            seen |= bit(j);
            if (owner[j] < 0 || match(owner[j], b, owner, seen)) {
                owner[j] = a;
                return true;
            }
        }
    return false;
}
struct ShapeData {
    Tree tree;
    std::array<int, 28> path{};
    std::array<int, 128> cut{};
    explicit ShapeData(const Tree &source) : tree(source) {
        for (int i = 0; i < n; ++i) {
            Forest f;
            for (int j = 0; j < n; ++j)
                if (i != j)
                    require(f.join(tree[j]), "A cycle");
            for (int e = 0; e < 28; ++e)
                if (f.root(edges[e].first) != f.root(edges[e].second))
                    path[e] |= bit(i);
        }
        for (int mask = 0; mask < 128; ++mask) {
            for (int v = 0; v < n; ++v)
                if (parity(mask & path[edge_id[v][7]]))
                    cut[mask] |= bit(v);
        }
    }
};
void verify_forest(const Tree &a, const Row &b, const Template &t, const Row &cuts) {
    Row ca{}, cb{};
    for (int j = 0; j < n; ++j) {
        Forest f;
        require(pop(t.axes[j]) == 3 && pop(t.selected[j]) == 3, "column counts");
        for (int i = 0; i < n; ++i) {
            if (t.axes[j] & bit(i)) {
                ++ca[i];
                require(f.join(a[i]), "A forest");
            }
            if (t.selected[j] & bit(i)) {
                ++cb[i];
                require(f.join(edges[b[i]]), "B forest");
            }
        }
        int away = 0;
        for (int v = 0; v < n; ++v)
            if (f.root(v) != f.root(7))
                away |= bit(v);
        require(away && away == cuts[j], "fundamental cut mismatch");
    }
    for (int i = 0; i < n; ++i)
        require(ca[i] == 3 && cb[i] == 3, "row multiplicities");
}
bool check(const ShapeData &s, const Row &b, const Row &labels, const Template &t) {
    Row piv{}, cuts{};
    for (int j = 0; j < n; ++j) {
        int mask = t.remaining[j];
        const int *comp = compress_to_four[mask];
        const auto &idx = t.bindex[j];
        int x = expand_four[mask][kernel[comp[b[idx[0]]]][comp[b[idx[1]]]][comp[b[idx[2]]]]];
        if (!x)
            return false;
        cuts[j] = s.cut[x];
        while (x) {
            int p = __builtin_ctz(static_cast<unsigned>(x));
            if (!piv[p]) {
                piv[p] = x;
                break;
            }
            x ^= piv[p];
        }
        if (!x)
            return false;
    }
    if (std::abs(determinant(cuts)) != 1)
        return false;
    verify_forest(s.tree, labels, t, cuts);
    return true;
}
int main(int argc, char **argv) {
    init();
    auto types = shapes();
    auto trees = labelled_trees();
    require(types.size() == 23 && trees.size() == 262144, "coverage counts");
    Row ord{};
    std::iota(ord.begin(), ord.end(), 0);
    std::vector<Template> templates;
    do {
        templates.push_back(make_template(ord));
    } while (std::next_permutation(ord.begin() + 1, ord.end()));
    int start = argc > 1 ? std::stoi(argv[1]) : 0, stop = argc > 2 ? std::stoi(argv[2]) : 23;
    require(start >= 0 && start < stop && stop <= 23, "shape range");
    for (int shape_id = start; shape_id < stop; ++shape_id) {
        ShapeData s(types[shape_id]);
        int largest = 0, fallback = 0;
        long long attempts = 0, covered = 0;
        for (int code = 0; code < int(trees.size()); ++code) {
            const EncTree &tree = trees[code];
            Row raw{}, owner{}, b{}, labels{};
            for (int j = 0; j < n; ++j)
                raw[j] = s.path[tree[j]];
            owner.fill(-1);
            for (int i = 0; i < n; ++i) {
                int seen = 0;
                require(match(i, raw, owner, seen), "support matching");
            }
            for (int j = 0; j < n; ++j) {
                b[owner[j]] = raw[j];
                labels[owner[j]] = tree[j];
            }
            int tries = 0;
            bool success = false;
            for (const auto &t : templates) {
                ++tries;
                if (check(s, b, labels, t)) {
                    success = true;
                    break;
                }
            }
            if (!success) {
                // Different matchings and unmatched permutations are legitimate placements.
                ++fallback;
                Row perm{};
                std::iota(perm.begin(), perm.end(), 0);
                do {
                    for (int j = 0; j < n; ++j) {
                        b[j] = raw[perm[j]];
                        labels[j] = tree[perm[j]];
                    }
                    for (const auto &t : templates) {
                        ++tries;
                        if (check(s, b, labels, t)) {
                            success = true;
                            break;
                        }
                    }
                    if (success)
                        break;
                } while (std::next_permutation(perm.begin(), perm.end()));
            }
            if (!success) {
                std::cerr << "uncovered shape " << shape_id << " Prufer code " << code << "\n";
                return 2;
            }
            ++covered;
            attempts += tries;
            largest = std::max(largest, tries);
        }
        std::cout << shape_id << ' ' << covered << ' ' << attempts << ' ' << largest << ' '
                  << fallback << std::endl;
    }
}
