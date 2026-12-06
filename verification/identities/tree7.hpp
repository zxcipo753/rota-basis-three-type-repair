// Tree and placement enumeration shared with the rank-seven graphic certificate.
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
