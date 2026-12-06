// All rank-five binary (2,3) inputs. An array entry is a five-bit vector.
// Fix the triple-repeated base to the five coordinate axes. Exhaust the
// loopless 2-regular missing-pair multigraph and all its three-row realizations.
// Red denotes the two B rows, blue the three coordinate-basis rows. Distances
// are stored plus one so zero can mark an unreached state.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <vector>

using Five = std::array<int, 5>;
using Table = std::array<Five, 5>;
using Triple = std::array<int, 3>;

int linear_rank(const Five &v) {
    Five piv{};
    int r = 0;
    for (int x : v) {
        for (int b = 4; b >= 0 && x; --b) {
            if (x & (1 << b)) {
                if (piv[b]) {
                    x ^= piv[b];
                } else {
                    piv[b] = x;
                    ++r;
                    break;
                }
            }
        }
    }
    return r;
}

struct Shape {
    Five miss;
    std::vector<Triple> blue;
};
struct BinaryRankFiveCheck {
    std::vector<Five> perm;
    std::map<Five, int> perm_index;
    std::vector<Shape> shapes;
    std::map<Five, int> shape_index;
    std::vector<std::array<int, 20>> red_edges;
    std::vector<std::array<uint8_t, 5>> red_columns;
    std::vector<std::array<uint8_t, 14400>> distance_plus_one, defect_class;
    long long orbits = 0, raw_bases = 0, shape_count = 0, good = 0, one = 0, frozen_bad = 0,
              physical = 0;
    long long one_step_escapes = 0, two_step_escapes = 0, three_step_escapes = 0, failed = 0;
    long long no_flat_orbits = 0, no_flat_bad = 0;
    long long replay_count = 0, replay_steps = 0;
    int max_red = 0, max_replayed = 0;
    BinaryRankFiveCheck() {
        Five a = {0, 1, 2, 3, 4};
        do {
            perm_index[a] = perm.size();
            perm.push_back(a);
        } while (std::next_permutation(a.begin(), a.end()));
        Five pairs{};
        make_shapes(pairs, 0, 0, Five{});
        if (shapes.size() != 22) {
            throw std::logic_error("The set of missing-pair multigraphs has the wrong size");
        }
        std::vector<std::array<int, 10>> ne(120);
        for (int t = 0; t < 120; ++t) {
            int z = 0;
            for (int i = 0; i < 5; ++i) {
                for (int j = i + 1; j < 5; ++j) {
                    Five a = perm[t];
                    std::swap(a[i], a[j]);
                    ne[t][z++] = perm_index.at(a);
                }
            }
        }
        red_edges.resize(14400);
        red_columns.resize(14400);
        for (int p = 0; p < 120; ++p) {
            for (int q = 0; q < 120; ++q) {
                int id = 120 * p + q;
                for (int i = 0; i < 10; ++i) {
                    red_edges[id][i] = 120 * ne[p][i] + q;
                    red_edges[id][10 + i] = 120 * p + ne[q][i];
                }
                for (int c = 0; c < 5; ++c) {
                    red_columns[id][c] = 5 * perm[p][c] + perm[q][c];
                }
            }
        }
        defect_class.resize(shapes.size());
        distance_plus_one.resize(shapes.size());
    }
    void make_shapes(Five &m, int pos, int lower, Five degree) {
        if (pos == 5) {
            if (degree != Five{2, 2, 2, 2, 2}) {
                return;
            }
            Shape s{m, {}};
            std::vector<int> valid;
            for (int i = 0; i < 120; ++i) {
                bool ok = true;
                for (int c = 0; c < 5; ++c) {
                    if (m[c] & (1 << perm[i][c])) {
                        ok = false;
                    }
                }
                if (ok) {
                    valid.push_back(i);
                }
            }
            for (int p : valid) {
                for (int q : valid) {
                    if (q > p) {
                        Five last;
                        bool ok = true;
                        for (int c = 0; c < 5 && ok; ++c) {
                            int x = perm[p][c], y = perm[q][c];
                            if (x == y) {
                                ok = false;
                                break;
                            }
                            int left = 31 ^ (m[c] | (1 << x) | (1 << y));
                            last[c] = __builtin_ctz((unsigned)left);
                        }
                        if (!ok) {
                            continue;
                        }
                        auto it = perm_index.find(last);
                        if (it != perm_index.end() && it->second > q) {
                            s.blue.push_back({p, q, it->second});
                        }
                    }
                }
            }
            if (s.blue.empty()) {
                throw std::logic_error("A regular shape has no matching decomposition");
            }
            shape_index[m] = shapes.size();
            shapes.push_back(s);
            return;
        }
        for (int x = lower; x < 32; ++x) {
            if (__builtin_popcount((unsigned)x) == 2) {
                Five d = degree;
                bool ok = true;
                for (int k = 0; k < 5; ++k) {
                    if ((x >> k & 1) && ++d[k] > 2) {
                        ok = false;
                    }
                }
                if (ok) {
                    m[pos] = x;
                    make_shapes(m, pos + 1, x, d);
                }
            }
        }
    }
    void red_bfs(const Five &B, int s) {
        ++shape_count;
        auto &defects = defect_class[s];
        auto &distances = distance_plus_one[s];
        distances.fill(0);
        std::array<std::array<int, 25>, 5> cost;
        for (int c = 0; c < 5; ++c) {
            for (int i = 0; i < 5; ++i) {
                for (int j = 0; j < 5; ++j) {
                    int a = B[i] & shapes[s].miss[c], b = B[j] & shapes[s].miss[c];
                    cost[c][5 * i + j] = (a == 0 && b == 0)             ? 2
                                         : (a == 0 || b == 0 || a == b) ? 1
                                                                        : 0;
                    Five col{B[i], B[j], 0, 0, 0};
                    int pos = 2;
                    for (int l = 0; l < 5; ++l) {
                        if (!(shapes[s].miss[c] & (1 << l))) {
                            col[pos++] = 1 << l;
                        }
                    }
                    if (5 - linear_rank(col) != cost[c][5 * i + j]) {
                        throw std::logic_error(
                            "The projected rank disagrees with Gaussian elimination");
                    }
                }
            }
        }
        std::vector<int> queue;
        queue.reserve(14400);
        for (int id = 0; id < 14400; ++id) {
            int d = 0;
            for (int c = 0; c < 5 && d < 2; ++c) {
                d += cost[c][red_columns[id][c]];
            }
            defects[id] = std::min(d, 2);
            if (d == 0) {
                queue.push_back(id);
                distances[id] = 1;
                ++good;
            } else if (d == 1) {
                ++one;
            }
        }
        if (queue.empty()) {
            throw std::logic_error("The fixed coordinate rows have no completion");
        }
        for (size_t k = 0; k < queue.size(); ++k) {
            int a = queue[k];
            for (int b : red_edges[a]) {
                if (defects[b] == 1 && distances[b] == 0) {
                    distances[b] = distances[a] + 1;
                    max_red = std::max(max_red, (int)distances[b] - 1);
                    queue.push_back(b);
                }
            }
        }
    }
    // Return sum of deficits, together with the currently missing coordinate pairs.
    int state(const Table &t, const Five &B, Five &miss) const {
        int D = 0;
        for (int c = 0; c < 5; ++c) {
            int used = (1 << t[2][c]) | (1 << t[3][c]) | (1 << t[4][c]);
            miss[c] = 31 ^ used;
            int a = B[t[0][c]] & miss[c], b = B[t[1][c]] & miss[c];
            int rb = (a != 0) + (b != 0 && b != a);
            D += 5 - __builtin_popcount((unsigned)used) - rb;
            if (D > 1) {
                return D;
            }
        }
        return D;
    }
    int red_value(const Table &t, const Five &m) const {
        for (int z : m) {
            if (__builtin_popcount((unsigned)z) != 2) {
                return 0;
            }
        }
        Five order = {0, 1, 2, 3, 4};
        std::stable_sort(order.begin(), order.end(), [&](int i, int j) { return m[i] < m[j]; });
        Five key, p, q;
        for (int i = 0; i < 5; ++i) {
            int c = order[i];
            key[i] = m[c];
            p[i] = t[0][c];
            q[i] = t[1][c];
        }
        return distance_plus_one[shape_index.at(key)][120 * perm_index.at(p) + perm_index.at(q)];
    }
    // Finish if full rank, or if this normalized three-row arrangement already
    // has a red-only repair. At most "left" physical swaps are examined.
    bool escape(Table &t, const Five &B, int left, std::vector<Triple> &path, int last = -1) const {
        int move = 0;
        for (int r = 0; r < 5; ++r) {
            for (int i = 0; i < 5; ++i) {
                for (int j = i + 1; j < 5; ++j, ++move) {
                    if (move == last) {
                        continue;
                    }
                    std::swap(t[r][i], t[r][j]);
                    Five missing{};
                    int d = state(t, B, missing);
                    path.push_back({r, i, j});
                    bool ok =
                        d == 0 || (d == 1 && (red_value(t, missing) > 0 ||
                                              (left > 1 && escape(t, B, left - 1, path, move))));
                    std::swap(t[r][i], t[r][j]);
                    if (ok) {
                        return true;
                    }
                    path.pop_back();
                }
            }
        }
        return false;
    }
    // Independent rank replay on the five full columns in their physical order.
    void replay(Table t, const Five &B, std::vector<Triple> path) {
        auto full_defect = [&]() {
            int d = 0;
            for (int c = 0; c < 5; ++c) {
                Five col = {B[t[0][c]], B[t[1][c]], 1 << t[2][c], 1 << t[3][c], 1 << t[4][c]};
                d += 5 - linear_rank(col);
            }
            return d;
        };
        if (full_defect() != 1) {
            throw std::logic_error("An exception replay started at the wrong defect");
        }
        int length = 0;
        for (auto [r, i, j] : path) {
            std::swap(t[r][i], t[r][j]);
            ++length;
            if (full_defect() > 1) {
                throw std::logic_error("A physical prefix swap exceeded deficit one");
            }
        }
        while (full_defect() != 0) {
            Five miss{};
            if (state(t, B, miss) != 1) {
                throw std::logic_error("The compressed defect disagrees during replay");
            }
            int old = red_value(t, miss);
            if (old < 2) {
                throw std::logic_error("No red-only repair is available at the end of the prefix");
            }
            bool advanced = false;
            for (int r = 0; r < 2 && !advanced; ++r) {
                for (int i = 0; i < 5 && !advanced; ++i) {
                    for (int j = i + 1; j < 5 && !advanced; ++j) {
                        std::swap(t[r][i], t[r][j]);
                        if (red_value(t, miss) == old - 1) {
                            if (full_defect() > 1) {
                                throw std::logic_error(
                                    "A red-only distance step exceeded deficit one");
                            }
                            ++length;
                            advanced = true;
                        } else {
                            std::swap(t[r][i], t[r][j]);
                        }
                    }
                }
            }
            if (!advanced) {
                throw std::logic_error("A positive red-only distance has no decreasing move");
            }
        }
        ++replay_count;
        replay_steps += length;
        max_replayed = std::max(max_replayed, length);
    }
    void test(const Five &B) {
        ++orbits;
        bool nf = true;
        for (int k = 1; k < 31; ++k) {
            int contained = 0;
            for (int x : B) {
                if ((x & ~k) == 0) {
                    ++contained;
                }
            }
            if (contained == __builtin_popcount((unsigned)k)) {
                nf = false;
            }
        }
        if (nf) {
            ++no_flat_orbits;
        }
        for (int s = 0; s < (int)shapes.size(); ++s) {
            red_bfs(B, s);
        }
        for (int s = 0; s < (int)shapes.size(); ++s) {
            for (int t = 0; t < 14400; ++t) {
                if (defect_class[s][t] != 1 || distance_plus_one[s][t]) {
                    continue;
                }
                ++frozen_bad;
                if (nf) {
                    ++no_flat_bad;
                }
                int p = t / 120, q = t % 120;
                if (p > q) {
                    continue;
                }
                for (auto blue : shapes[s].blue) {
                    Table A = {perm[p], perm[q], perm[blue[0]], perm[blue[1]], perm[blue[2]]};
                    Five m{};
                    if (state(A, B, m) != 1 || m != shapes[s].miss) {
                        throw std::logic_error(
                            "Expansion changed the rank defect or missing coordinates");
                    }
                    ++physical;
                    if (nf && no_flat_bad == 1 && blue == shapes[s].blue.front()) {
                        std::cout << "FROZEN_NO_FLAT\n";
                        for (int r = 0; r < 5; ++r) {
                            std::cout << "row";
                            for (int v : A[r]) {
                                std::cout << " " << (r < 2 ? B[v] : (1 << v));
                            }
                            std::cout << "\n";
                        }
                    }
                    std::vector<Triple> path;
                    if (escape(A, B, 1, path)) {
                        ++one_step_escapes;
                        replay(A, B, path);
                        continue;
                    }
                    if (escape(A, B, 2, path)) {
                        ++two_step_escapes;
                        replay(A, B, path);
                        continue;
                    }
                    if (escape(A, B, 3, path)) {
                        ++three_step_escapes;
                        replay(A, B, path);
                        continue;
                    }
                    if (!failed++) {
                        std::cout << "UNDECIDED B";
                        for (int x : B) {
                            std::cout << " " << x;
                        }
                        std::cout << " shape " << s << " red " << p << " " << q << " blue";
                        for (int x : blue) {
                            std::cout << " " << x;
                        }
                        std::cout << "\n";
                    }
                }
            }
        }
    }
    void run() {
        std::set<uint32_t> visited;
        Five b;
        for (b[0] = 1; b[0] < 28; ++b[0]) {
            for (b[1] = b[0] + 1; b[1] < 29; ++b[1]) {
                for (b[2] = b[1] + 1; b[2] < 30; ++b[2]) {
                    for (b[3] = b[2] + 1; b[3] < 31; ++b[3]) {
                        for (b[4] = b[3] + 1; b[4] <= 31; ++b[4]) {
                            if (linear_rank(b) != 5) {
                                continue;
                            }
                            ++raw_bases;
                            uint32_t key = 0;
                            for (int x : b) {
                                key |= uint32_t(1) << x;
                            }
                            if (visited.count(key)) {
                                continue;
                            }
                            for (const auto &p : perm) {
                                uint32_t code = 0;
                                for (int x : b) {
                                    int y = 0;
                                    for (int i = 0; i < 5; ++i) {
                                        if (x & (1 << i)) {
                                            y |= 1 << p[i];
                                        }
                                    }
                                    code |= uint32_t(1) << y;
                                }
                                visited.insert(code);
                            }
                            test(b);
                        }
                    }
                }
            }
        }
        if (raw_bases != 83328 || (long long)visited.size() != raw_bases) {
            throw std::logic_error("The basis orbits do not cover all binary bases");
        }
        if (orbits != 885 || shape_count != 19470 || replay_count != physical || max_red > 9 ||
            max_replayed > 8) {
            throw std::logic_error("The orbit, replay coverage or distance certificate failed");
        }
        std::cout << "rank 5 raw_bases " << raw_bases << " coordinate_orbits " << orbits
                  << " missing_multigraphs " << shapes.size() << " tests " << shape_count
                  << " normalized_D0 " << good << " normalized_D1 " << one << " red_only_unreached "
                  << frozen_bad << " no_common_flat_orbits " << no_flat_orbits
                  << " no_flat_red_only_unreached " << no_flat_bad
                  << " expanded_after_row_symmetry " << physical << " escape1 " << one_step_escapes
                  << " escape2 " << two_step_escapes << " escape3 " << three_step_escapes
                  << " unresolved " << failed << " max_red_steps " << max_red
                  << " full_rank_replays " << replay_count << " replayed_moves " << replay_steps
                  << " longest_exception_replay " << max_replayed << "\n";
    }
};
int main() {
    BinaryRankFiveCheck check;
    check.run();
    return check.failed ? 1 : 0;
}
