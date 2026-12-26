#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <set>
#include <string>
#include <vector>

static const uint8_t MUL4[4][4] = {{0,0,0,0},{0,1,2,3},{0,2,3,1},{0,3,1,2}};
static const uint8_t CONJ4[4] = {0,1,3,2};
static const uint8_t INV4[4] = {0,1,3,2};

static inline uint16_t m12(uint16_t a, uint16_t b) {
    uint16_t r = 0;
    for (int i = 0; i < 12; ++i) {
        if (b & 1u) r ^= a;
        uint16_t hi = a & 0x800u;
        a = (uint16_t)((a << 1) & 0xFFFu);
        if (hi) a ^= 0x0FFFu; // z^12 = z^11 + ... + 1
        b >>= 1;
    }
    return r;
}

static inline uint16_t p12(uint16_t a, int e) {
    uint16_t r = 1;
    while (e > 0) {
        if (e & 1) r = m12(r, a);
        a = m12(a, a);
        e >>= 1;
    }
    return r;
}

using Vec13 = std::array<uint8_t, 13>;

static Vec13 adj13(const Vec13 &a) {
    Vec13 r{};
    for (int k = 0; k < 13; ++k) r[k] = CONJ4[a[(13 - k) % 13]];
    return r;
}

static Vec13 canon13(const Vec13 &a) {
    Vec13 best{};
    bool has = false;
    for (int da = 0; da < 2; ++da) {
        Vec13 v0 = da ? adj13(a) : a;
        for (int df = 0; df < 2; ++df) {
            Vec13 v1{};
            for (int k = 0; k < 13; ++k) v1[k] = df ? CONJ4[v0[k]] : v0[k];
            for (int u = 1; u < 13; ++u) {
                Vec13 v2{};
                for (int k = 0; k < 13; ++k) v2[k] = v1[(u * k) % 13];
                for (int s = 0; s < 13; ++s) {
                    Vec13 vs{};
                    uint8_t inv = 0;
                    for (int k = 0; k < 13; ++k) {
                        uint8_t x = v2[(k + s) % 13];
                        if (!inv && x) inv = INV4[x];
                        vs[k] = x;
                    }
                    for (int k = 0; k < 13; ++k) vs[k] = MUL4[vs[k]][inv];
                    if (!has || vs < best) { best = vs; has = true; }
                }
            }
        }
    }
    return best;
}

static bool has_wt2(const Vec13 &a) {
    int wt = 0;
    for (int k = 0; k < 13; ++k) if (a[k]) ++wt;
    if (wt <= 1) return true;
    for (int s = 1; s < 13; ++s) {
        uint8_t ratio = 0;
        bool ok = true;
        for (int k = 0; k < 13; ++k) {
            uint8_t x = a[k], y = a[(k + s) % 13];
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

static inline int64_t pow_i64(int64_t b, int e) {
    int64_t r = 1;
    for (int i = 0; i < e; ++i) r *= b;
    return r;
}

int main() {
    uint16_t w = 2532, w2 = 2533; // verified above
    if (p12(w, 3) != 1 || (w ^ w2) != 1) { std::cerr << "bad w\n"; return 1; }
    uint16_t gf4_12[3] = {1, w, w2};
    uint16_t P13[13];
    for (int e = 0; e < 13; ++e) P13[e] = p12(2, e);
    auto to4 = [&](uint16_t x) -> uint8_t {
        if (x == 0) return 0;
        if (x == 1) return 1;
        if (x == w) return 2;
        if (x == w2) return 3;
        std::cerr << "IDFT not in GF4!\n";
        std::exit(2);
    };

    std::set<Vec13> orbits, orbits_d4;
    // Enumerate all 3 * 4095 = 12,285 unitary circulants of length 13!
    // Wait: ah[1] in GF(4^6)^* = {1..4095}, ah[6] = ah[1]^2047!
    for (int i0 = 0; i0 < 3; ++i0) {
        for (int u = 1; u < 4096; ++u) {
            uint16_t ah[13]{};
            ah[0] = gf4_12[i0];
            uint16_t cu = (uint16_t)u;
            uint16_t cv = p12(cu, 2047);
            int idx1 = 1, idx2 = 6;
            for (int s = 0; s < 6; ++s) {
                ah[idx1] = cu;
                ah[idx2] = cv;
                cu = p12(cu, 4);
                cv = p12(cv, 4);
                idx1 = (4 * idx1) % 13;
                idx2 = (4 * idx2) % 13;
            }
            Vec13 a{};
            for (int k = 0; k < 13; ++k) {
                uint16_t s = 0;
                for (int j = 0; j < 13; ++j)
                    if (ah[j]) s ^= m12(ah[j], P13[(13 - (j * k) % 13) % 13]);
                a[k] = to4(s);
            }
            Vec13 c = canon13(a);
            if (orbits.insert(c).second && !has_wt2(c)) {
                orbits_d4.insert(c);
            }
        }
    }
    std::cout << "UDC [26,13]_4 total=" << 3 * 4095
              << " canonical_orbits=" << orbits.size()
              << " d>=4_orbits=" << orbits_d4.size() << "\n";

    std::ofstream fout("data/udc26_orbits_d4.txt");
    for (const auto &c : orbits_d4) {
        for (int k = 0; k < 13; ++k) fout << (char)('0' + c[k]);
        fout << "\n";
    }
    // Check unitarity and exact 2^24 weight enumerator on EVERY d>=4 orbit!
    int idx = 0;
    for (const auto &a : orbits_d4) {
        for (int m = 0; m < 13; ++m) {
            uint8_t s = 0;
            for (int k = 0; k < 13; ++k) s ^= MUL4[a[k]][CONJ4[a[(k + m) % 13]]];
            if (s != (m == 0 ? 1 : 0)) { std::cerr << "NON-UNITARY!\n"; return 2; }
        }
        uint32_t bx[26]{}, bz[26]{};
        for (int r = 0; r < 13; ++r) {
            uint32_t lx0 = 1u << r, lz0 = 0, lx1 = 0, lz1 = 1u << r;
            uint32_t rx0 = 0, rz0 = 0, rx1 = 0, rz1 = 0;
            for (int c = 0; c < 13; ++c) {
                uint8_t v = a[(c - r + 13) % 13];
                uint8_t vw = MUL4[2][v];
                if (v & 1) rx0 |= 1u << (13 + c);
                if (v & 2) rz0 |= 1u << (13 + c);
                if (vw & 1) rx1 |= 1u << (13 + c);
                if (vw & 2) rz1 |= 1u << (13 + c);
            }
            bx[2*r] = lx0 | rx0; bz[2*r] = lz0 | rz0;
            bx[2*r+1] = lx1 | rx1; bz[2*r+1] = lz1 | rz1;
        }
        uint64_t S[14]{}, X[14]{};
        uint32_t sx = 0, sz = 0, xx = bx[0], xz = bz[0];
        S[0]++;
        X[__builtin_popcount(xx | xz) >> 1]++;
        for (uint32_t i = 1; i < (1u << 24); ++i) {
            int bit = __builtin_ctz(i);
            uint32_t gx = bx[2 + bit], gz = bz[2 + bit];
            sx ^= gx; sz ^= gz;
            xx ^= gx; xz ^= gz;
            S[__builtin_popcount(sx | sz) >> 1]++;
            X[__builtin_popcount(xx | xz) >> 1]++;
        }
        auto evalA = [&](int64_t r, int64_t s) {
            __int128 acc = 0;
            for (int j = 0; j <= 13; ++j) {
                __int128 t = (__int128)S[j] * pow_i64(r, j) * pow_i64(s, 13 - j);
                acc += (j % 2 == 0) ? t : -t;
            }
            return acc;
        };
        auto evalX = [&](int64_t r, int64_t s) {
            __int128 acc = 0;
            for (int j = 1; j <= 13; ++j) {
                __int128 t = (__int128)X[j] * pow_i64(r, j - 1) * pow_i64(s, 14 - j);
                acc += (j % 2 == 0) ? t : -t;
            }
            return acc;
        };
        __int128 ap = evalA(1, 3), xp = evalX(1, 3);
        int sig = (ap > 0 && xp == ap) ? 1 : ((ap > 0 && xp == -ap) ? -1 : 0);
        int64_t A4 = S[2] + 3*X[2], A6 = S[3] + 3*X[3], A8 = S[4] + 3*X[4];
        __int128 d7 = sig ? ((__int128)sig * evalX(1, 7) - evalA(1, 7)) : 0;
        std::string sa; for (int k = 0; k < 13; ++k) sa.push_back('0' + a[k]);
        // Estimate q* if valid
        double qs = -1;
        if (sig) {
            auto Dld = [&](long double q) {
                long double t2 = q / 3.0L, tp = 1.0L, A = 0.0L, Bx = 0.0L;
                for (int j = 0; j <= 13; ++j) {
                    long double sg = (j % 2 == 0) ? 1.0L : -1.0L;
                    A += sg * (long double)S[j] * tp;
                    if (j >= 1) Bx += sg * (long double)X[j] * (tp / t2);
                    tp *= t2;
                }
                return 3.0L * ((long double)sig * Bx - A);
            };
            if (Dld(0.99999L) > 0) {
                long double q = 0.99999L;
                for (int i = 1; i <= 2000; ++i) {
                    long double qn = 1.0L - (long double)i * (2.0L/3.0L) / 2000;
                    if (Dld(qn) <= 0) {
                        long double lo = qn, hi = q;
                        for (int it = 0; it < 55; ++it) {
                            long double mid = 0.5L*(lo+hi);
                            if (Dld(mid) > 0) hi = mid; else lo = mid;
                        }
                        qs = (double)(0.5L*(lo+hi));
                        break;
                    }
                    q = qn;
                }
            }
        }
        std::cout << "idx=" << idx << " a=" << sa << " A4=" << A4 << " A6=" << A6 << " A8=" << A8
                  << " sig=" << sig << " ap=" << (double)ap
                  << " d7=" << (sig ? (d7>0?"+":(d7<0?"-":"0")) : "NA")
                  << " q*=" << qs << "\n";
        ++idx;
    }
    return 0;
}
