// Check every partition of the specified catalogue entries into disjoint bases.
// First row fixed by column relabeling. Rank four uses rows A,A,B,B.
// Rank three uses arbitrary A,B,C. Only the rankline oracle enters this file.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

using Vec = std::vector<int>;
struct CatalogueStateGraph {
    int n, ground, q, N, codecount, states, largest = 0;
    long long entries = 0, instances = 0, total0 = 0, total1 = 0, fixed_fail = 0, l1_fail = 0;
    std::vector<Vec> perms, neighbors, index;
    Vec power;
    explicit CatalogueStateGraph(int r)
        : n(r), ground(r == 3 ? 9 : 8), q(1 << ground), power(r, 1) {
        Vec p(n);
        std::iota(p.begin(), p.end(), 0);
        do {
            perms.push_back(p);
        } while (std::next_permutation(p.begin(), p.end()));
        N = perms.size();
        for (int j = 1; j < n; ++j) {
            power[j] = N * power[j - 1];
        }
        states = power.back();
        codecount = 1;
        for (int c = 0; c < n; ++c) {
            codecount *= n;
        }
        std::vector<Vec> next(N);
        for (int i = 0; i < N; ++i) {
            for (int c = 0; c < n; ++c) {
                for (int d = c + 1; d < n; ++d) {
                    p = perms[i];
                    std::swap(p[c], p[d]);
                    next[i].push_back(std::lower_bound(perms.begin(), perms.end(), p) -
                                      perms.begin());
                }
            }
        }
        neighbors.resize(states);
        index.resize(states, Vec(n, 0));
        for (int a = 0; a < states; ++a) {
            Vec w(n, 0);
            int z = a;
            for (int r = 1; r < n; ++r, z /= N) {
                w[r] = z % N;
            }
            for (int c = 0; c < n; ++c) {
                int f = 1;
                for (int r = 0; r < n; ++r) {
                    index[a][c] += f * perms[w[r]][c];
                    f *= n;
                }
            }
            for (int r = 0; r < n; ++r) {
                for (int t = 0; t < (int)next[0].size(); ++t) {
                    int b = a;
                    if (r) {
                        b += (next[w[r]][t] - w[r]) * power[r - 1];
                    } else {
                        for (int s = 1; s < n; ++s) {
                            b += (next[w[s]][t] - w[s]) * power[s - 1];
                        }
                    }
                    neighbors[a].push_back(b);
                }
            }
        }
    }
    void run_tuple(const Vec &masks, const Vec &classify) {
        ++instances;
        std::vector<Vec> rows;
        for (int m : masks) {
            Vec b;
            for (int j = 0; j < ground; ++j) {
                if (m >> j & 1) {
                    b.push_back(1 << j);
                }
            }
            rows.push_back(b);
        }
        Vec table(codecount);
        for (int t = 0; t < codecount; ++t) {
            int z = t, m = 0;
            for (int r = 0; r < n; ++r, z /= n) {
                m |= rows[r][z % n];
            }
            table[t] = classify[m];
        }
        std::vector<int16_t> h(states, 0);
        Vec zero;
        for (int a = 0; a < states; ++a) {
            int f = 0;
            for (auto t : index[a]) {
                int g = table[t];
                if (g < 0 || (g > 0 && f > 0)) {
                    f = -1;
                    break;
                }
                if (g > 0) {
                    f = g;
                }
            }
            h[a] = f;
            if (f == 0) {
                zero.push_back(a);
                ++total0;
            } else if (f > 0) {
                ++total1;
            }
        }
        for (bool fixed : {true, false}) {
            std::vector<int16_t> dist(states, -1);
            Vec queue = zero;
            for (int a : zero) {
                dist[a] = 0;
            }
            for (size_t i = 0; i < queue.size(); ++i) {
                int a = queue[i], f = h[a];
                for (auto b : neighbors[a]) {
                    if (h[b] > 0 && dist[b] < 0 && (!fixed || f == 0 || f == h[b])) {
                        dist[b] = dist[a] + 1;
                        queue.push_back(b);
                        if (!fixed && dist[b] > largest) {
                            largest = dist[b];
                            std::cout << "NEW_MAX " << largest << " catalogue_slice_line "
                                      << entries << " state " << b << " masks";
                            for (int m : masks) {
                                std::cout << " " << m;
                            }
                            std::cout << "\n";
                        }
                    }
                }
            }
            for (int a = 0; a < states; ++a) {
                if (h[a] > 0 && dist[a] < 0) {
                    auto &cnt = fixed ? fixed_fail : l1_fail;
                    if (++cnt == 1) {
                        std::cout << "FIRST " << (fixed ? "fixed" : "L1")
                                  << " catalogue_slice_line " << entries << " state " << a
                                  << " masks";
                        for (int m : masks) {
                            std::cout << " " << m;
                        }
                        std::cout << "\n";
                    }
                }
            }
        }
    }
    void matroid(const std::string &line) {
        ++entries;
        if ((int)line.size() != q || line[0] != '0' || line.back() != '0' + n) {
            throw std::runtime_error("Invalid rank table length or ground-set rank");
        }
        Vec classify(q, -1), bases;
        for (int s = 0; s < q; ++s) {
            if (line[s] == '0' + n) {
                classify[s] = 0;
                if (__builtin_popcount((unsigned)s) == n) {
                    bases.push_back(s);
                }
            }
            if (line[s] == '0' + n - 1) {
                int f = s;
                for (int e = 0; e < ground; ++e) {
                    if (line[s | (1 << e)] == line[s]) {
                        f |= 1 << e;
                    }
                }
                classify[s] = f;
            }
        }
        for (int a : bases) {
            int d = (q - 1) ^ a;
            if (n == 4) {
                if (a < d && classify[d] == 0) {
                    run_tuple({a, a, d, d}, classify);
                }
            } else {
                for (int b : bases) {
                    if (a >= b || (a & b)) {
                        continue;
                    }
                    int c = d ^ b;
                    if (b < c && classify[c] == 0) {
                        run_tuple({a, b, c}, classify);
                    }
                }
            }
        }
    }
};
int main(int argc, char **argv) {
    if (argc != 3) {
        return 2;
    }
    int n = std::stoi(argv[1]);
    if (n != 3 && n != 4) {
        return 2;
    }
    CatalogueStateGraph graph(n);
    std::ifstream file(argv[2]);
    if (!file) {
        return 2;
    }
    std::string s;
    while (std::getline(file, s)) {
        graph.matroid(s);
    }
    if (graph.entries != (n == 3 ? 1275 : 940)) {
        throw std::runtime_error("The target catalogue slice is incomplete");
    }
    std::cout << "rank " << n << " catalogue_entries " << graph.entries << " basis_partitions "
              << graph.instances << " states_per_partition " << graph.states << " D0 "
              << graph.total0 << " D1 " << graph.total1 << " fixed_H_unreached " << graph.fixed_fail
              << " L1_unreached " << graph.l1_fail << " maximum_shortest_L1 " << graph.largest
              << "\n";
    return (graph.l1_fail || graph.largest != (n == 3 ? 2 : 3)) ? 1 : 0;
}
