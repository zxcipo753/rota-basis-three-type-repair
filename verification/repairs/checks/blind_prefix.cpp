// A four-row prefix for every pair of rank-five binary bases.
// The five column hyperplane normals form a basis, so Hall's theorem
// completes every fifth input basis after the prefix has been fixed.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <set>
#include <stdexcept>
#include <vector>
using Five = std::array<int, 5>;

int rank_of(const Five &vectors) {
    Five pivots{};
    int rank = 0;
    for (int x : vectors) {
        for (int k = 4; k >= 0 && x; --k) {
            if ((x & (1 << k)) == 0) {
                continue;
            }
            if (pivots[k] != 0) {
                x ^= pivots[k];
            } else {
                pivots[k] = x;
                ++rank;
                break;
            }
        }
    }
    return rank;
}

int normal(int x, int y, int z, int w) {
    int answer = 0;
    for (int h = 1; h < 32; ++h) {
        if ((__builtin_parity(h & x) | __builtin_parity(h & y) | __builtin_parity(h & z) |
             __builtin_parity(h & w)) == 0) {
            if (answer != 0) {
                return 0;
            }
            answer = h;
        }
    }
    return answer;
}
uint32_t mask_of(const Five &b, const Five &coord) {
    uint32_t mask = 0;
    for (int v : b) {
        int image = 0;
        for (int j = 0; j < 5; ++j) {
            if (v & (1 << j)) {
                image |= 1 << coord[j];
            }
        }
        mask |= uint32_t(1) << image;
    }
    return mask;
}

int main() {
    const Five identity = {0, 1, 2, 3, 4};
    Five p = identity;
    std::vector<Five> perms, derangements;
    do {
        perms.push_back(p);
        bool deranged = true;
        for (int j = 0; j < 5; ++j) {
            if (p[j] == j) {
                deranged = false;
            }
        }
        if (deranged) {
            derangements.push_back(p);
        }
    } while (std::next_permutation(p.begin(), p.end()));
    std::set<uint32_t> covered;
    int total = 0, orbits = 0, missing = 0;
    long long tests = 0, maximum = 0;
    Five b{};
    for (b[0] = 1; b[0] < 28; ++b[0]) {
        for (b[1] = b[0] + 1; b[1] < 29; ++b[1]) {
            for (b[2] = b[1] + 1; b[2] < 30; ++b[2]) {
                for (b[3] = b[2] + 1; b[3] < 31; ++b[3]) {
                    for (b[4] = b[3] + 1; b[4] < 32; ++b[4]) {
                        if (rank_of(b) != 5) {
                            continue;
                        }
                        ++total;
                        if (covered.count(mask_of(b, identity))) {
                            continue;
                        }
                        ++orbits;
                        for (const auto &g : perms) {
                            covered.insert(mask_of(b, g));
                        }
                        int oracle[5][5][5][5]{};
                        for (int i = 0; i < 5; ++i) {
                            for (int j = 0; j < 5; ++j) {
                                for (int s = 0; s < 5; ++s) {
                                    for (int t = 0; t < 5; ++t) {
                                        oracle[i][j][s][t] = normal(1 << i, 1 << j, b[s], b[t]);
                                    }
                                }
                            }
                        }
                        bool found = false;
                        long long attempts = 0;
                        for (const Five &a : derangements) {
                            for (const Five &r : perms) {
                                for (const Five &v : derangements) {
                                    ++attempts;
                                    Five normals{}, last{};
                                    bool ok = true;
                                    for (int c = 0; c < 5; ++c) {
                                        last[c] = r[v[c]];
                                        normals[c] = oracle[c][a[c]][r[c]][last[c]];
                                        if (normals[c] == 0) {
                                            ok = false;
                                            break;
                                        }
                                    }
                                    if (ok && rank_of(normals) == 5) {
                                        std::cout << "w";
                                        for (const auto &line : {b, a, r, last, normals}) {
                                            for (int x : line) {
                                                std::cout << ' ' << x;
                                            }
                                        }
                                        std::cout << '\n';
                                        found = true;
                                        break;
                                    }
                                }
                                if (found) {
                                    break;
                                }
                            }
                            if (found) {
                                break;
                            }
                        }
                        tests += attempts;
                        maximum = std::max(maximum, attempts);
                        if (!found) {
                            ++missing;
                            std::cout << "unresolved";
                            for (int x : b) {
                                std::cout << ' ' << x;
                            }
                            std::cout << '\n';
                        }
                    }
                }
            }
        }
    }
    std::cout << "rank 5 bases " << total << " covered " << covered.size() << " orbits " << orbits
              << " missing " << missing << " prefixes_examined " << tests << " maximum " << maximum
              << '\n';
    return (total == 83328 && covered.size() == 83328 && orbits == 885 && missing == 0) ? 0 : 1;
}
