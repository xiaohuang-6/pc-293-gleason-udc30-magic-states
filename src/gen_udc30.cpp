#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <string>
#include <vector>

static const uint8_t MUL4[4][4] = {{0,0,0,0},{0,1,2,3},{0,2,3,1},{0,3,1,2}};
static const uint8_t CONJ4[4] = {0,1,3,2};
static const uint8_t INV4[4] = {0,1,3,2};

static inline uint8_t gf16_mul(uint8_t a, uint8_t b) {
    uint8_t r = 0;
    for (int i = 0; i < 4; ++i) {
        if (b & 1) r ^= a;
        uint8_t hi = a & 8;
        a = (uint8_t)((a << 1) & 15);
        if (hi) a ^= 3;
        b >>= 1;
    }
    return r;
}

static inline uint8_t gf16_pow(uint8_t a, int e) {
    uint8_t r = 1;
    while (e > 0) {
        if (e & 1) r = gf16_mul(r, a);
        a = gf16_mul(a, a);
        e >>= 1;
    }
    return r;
}

using Vec15 = std::array<uint8_t, 15>;

static Vec15 adj_coeff(const Vec15 &a) {
    Vec15 r{};
    for (int k = 0; k < 15; ++k) r[k] = CONJ4[a[(15 - k) % 15]];
    return r;
}

static Vec15 canon(const Vec15 &a) {
    static const int units[8] = {1,2,4,7,8,11,13,14};
    Vec15 best{};
    bool has = false;
    for (int do_adj = 0; do_adj < 2; ++do_adj) {
        Vec15 v0 = do_adj ? adj_coeff(a) : a;
        for (int do_frob = 0; do_frob < 2; ++do_frob) {
            Vec15 v1{};
            for (int k = 0; k < 15; ++k) v1[k] = do_frob ? CONJ4[v0[k]] : v0[k];
            for (int ui = 0; ui < 8; ++ui) {
                int u = units[ui];
                Vec15 v2{};
                for (int k = 0; k < 15; ++k) v2[k] = v1[(u * k) % 15];
                for (int s = 0; s < 15; ++s) {
                    Vec15 vs{};
                    uint8_t inv = 0;
                    for (int k = 0; k < 15; ++k) {
                        uint8_t x = v2[(k + s) % 15];
                        if (!inv && x) inv = INV4[x];
                        vs[k] = x;
                    }
                    for (int k = 0; k < 15; ++k) vs[k] = MUL4[vs[k]][inv];
                    if (!has || vs < best) { best = vs; has = true; }
                }
            }
        }
    }
    return best;
}

static bool has_wt2(const Vec15 &a) {
    int wt = 0;
    for (int k = 0; k < 15; ++k) if (a[k]) ++wt;
    if (wt <= 1) return true;
    for (int s = 1; s < 15; ++s) {
        uint8_t ratio = 0;
        bool ok = true;
        for (int k = 0; k < 15; ++k) {
            uint8_t x = a[k], y = a[(k + s) % 15];
            if ((x == 0) != (y == 0)) { ok = false; break; }
            if (x) {
                uint8_t r = MUL4[y][INV4[x]];
                if (!ratio) ratio = r;
                else if (ratio != r) { ok = false; break; }
            }
        }
        if (ok) return true;
    }
    return false;
}

int main() {
    uint8_t w = gf16_pow(2, 5);
    uint8_t w2 = gf16_mul(w, w);
    uint8_t gf4_to_16[4] = {0, 1, w, w2};
    uint8_t gf16_to_4[16]{};
    gf16_to_4[1] = 1; gf16_to_4[w] = 2; gf16_to_4[w2] = 3;
    uint8_t P[15];
    for (int e = 0; e < 15; ++e) P[e] = gf16_pow(2, e);
    uint8_t t_gf4[3] = {1, w, w2};

    std::set<Vec15> orbits, orbits_d4;
    int wt_hist[16]{};
    uint8_t pow4[16], pow13[16];
    for (int u = 1; u < 16; ++u) {
        pow4[u] = gf16_pow((uint8_t)u, 4);
        pow13[u] = gf16_pow((uint8_t)u, 13);
    }

    for (int i0 = 0; i0 < 3; ++i0)
    for (int i5 = 0; i5 < 3; ++i5)
    for (int i10 = 0; i10 < 3; ++i10)
    for (int t3 = 1; t3 < 16; ++t3)
    for (int t1 = 1; t1 < 16; ++t1)
    for (int t2 = 1; t2 < 16; ++t2) {
        uint8_t ah[15]{};
        ah[0] = t_gf4[i0]; ah[5] = t_gf4[i5]; ah[10] = t_gf4[i10];
        int j0s[3] = {3, 1, 2};
        uint8_t us[3] = {(uint8_t)t3, (uint8_t)t1, (uint8_t)t2};
        for (int m = 0; m < 3; ++m) {
            int j0 = j0s[m];
            uint8_t u = us[m];
            ah[j0] = u;
            ah[(4 * j0) % 15] = pow4[u];
            uint8_t v = pow13[u];
            ah[(13 * j0) % 15] = v;
            ah[(4 * 13 * j0) % 15] = pow4[v];
        }
        Vec15 a{};
        for (int k = 0; k < 15; ++k) {
            uint8_t s = 0;
            for (int j = 0; j < 15; ++j)
                s ^= gf16_mul(ah[j], P[(15 - (j * k) % 15) % 15]);
            a[k] = gf16_to_4[s];
        }
        // Check unitarity on every element!
        for (int m = 0; m < 15; ++m) {
            uint8_t sum = 0;
            for (int k = 0; k < 15; ++k)
                sum ^= MUL4[a[k]][CONJ4[a[(k + m) % 15]]];
            if (sum != (m == 0 ? 1 : 0)) {
                std::cerr << "NON-UNITARY!\n";
                return 1;
            }
        }
        Vec15 c = canon(a);
        if (orbits.insert(c).second) {
            if (!has_wt2(c)) {
                orbits_d4.insert(c);
                int wt = 0;
                for (int k = 0; k < 15; ++k) if (c[k]) ++wt;
                wt_hist[wt]++;
            }
        }
    }

    std::cout << "Total unitary circulants: " << 27 * 15 * 15 * 15 << "\n";
    std::cout << "Total canonical orbits: " << orbits.size() << "\n";
    std::cout << "Canonical orbits without weight-2 words (d_C >= 4): " << orbits_d4.size() << "\n";
    std::cout << "Row weight histogram:";
    for (int i = 0; i <= 15; ++i) if (wt_hist[i]) std::cout << " " << i << ":" << wt_hist[i];
    std::cout << "\n";

    std::ofstream fout("data/udc30_orbits_d4.txt");
    for (const auto &c : orbits_d4) {
        for (int k = 0; k < 15; ++k) fout << (char)('0' + c[k]);
        fout << "\n";
    }
    return 0;
}
