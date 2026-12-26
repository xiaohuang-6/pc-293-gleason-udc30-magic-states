#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <random>
#include <string>
#include <unordered_set>
#include <vector>

// Fast exact (A2, A4, A6) optimizer on Hermitian self-dual [30, 15]_4 codes [I_15 | M],
// M in U(15, GF(4)), M * M^\dagger = I_15!
// Key theorem: any codeword (u, uM) of weight <= 6 has wt(u) <= 3 OR wt(uM) <= 3!
// So enumerating the 15 + 105*3 + 455*9 = 4,425 projective words u of wt <= 3
// (plus the 4,425 projective words v of wt <= 3 via v M^\dagger) computes EXACT (A2, A4, A6)
// in ~0.05 ms per code (zero approximation)!
// Moves preserve M * M^\dagger = I_15 identically:
//   - U3: multiply 3 rows (or cols) by J_3 - I_3 (over GF(4), (J_3-I_3)^2 = I_3, unitary!)
//   - U4: multiply 4 rows (or cols) by J_4 - I_4 (WAIT: over GF(4), row dot product of J4-I4 is 2=0 mod 2, self-dot is 3=1 mod 2 => UNITARY!)
//   - Diag phase: multiply a row/col by w or w^2
//   - Row/col swaps
//   - U3_w: DFT_3 [[1,1,1],[1,w,w2],[1,w2,w]] (check: 1+1+1=1, 1+w+w2=0 => UNITARY!)
//
// Goal 1 (mode=0): maximize A6 subject to A2 == 0 and A4 == 0 (target: A6 >= 180 -> q* < 3/7!!)
// Goal 2 (mode=1): maximize A4 subject to A2 == 0 (and minimize A6? actually check full WE!)
// Saves any promising code to stdout for exact 2^{29} evaluation!

static const uint8_t MUL4[4][4] = {{0,0,0,0},{0,1,2,3},{0,2,3,1},{0,3,1,2}};
static const uint8_t CONJ4[4] = {0,1,3,2};

struct Word { uint16_t x, z; };
struct Code {
    // rx[r], rz[r] = row r of M (15-bit)
    // cx[c], cz[c] = row c of M^\dagger (15-bit)
    uint16_t rx[15], rz[15];
    uint16_t cx[15], cz[15];
};

static inline void sync_cols(Code &C) {
    for (int c = 0; c < 15; ++c) { C.cx[c] = 0; C.cz[c] = 0; }
    for (int r = 0; r < 15; ++r) {
        for (int c = 0; c < 15; ++c) {
            uint8_t bx = (C.rx[r] >> c) & 1u;
            uint8_t bz = (C.rz[r] >> c) & 1u;
            // v = bx + 2*bz; conj(v): 0->0, 1->1, 2->3, 3->2 (i.e. if bz, flip bx!)
            uint8_t cbz = bz;
            uint8_t cbx = bx ^ bz;
            C.cx[c] |= (uint16_t)(cbx << r);
            C.cz[c] |= (uint16_t)(cbz << r);
        }
    }
}

static inline void mul_rows_w(Code &C, int r, uint8_t s) {
    if (s == 1) return;
    uint16_t x = C.rx[r], z = C.rz[r];
    if (s == 2) { C.rx[r] = z; C.rz[r] = x ^ z; } // wait: check! 1(X)->w(2=Z)? NO!
    // Wait: encoding: v = bx + 2*bz (so 1->(1,0), 2->(0,1), 3->(1,1))
    // mul by 2 (w): 1->2 => (1,0)->(0,1); 2->3 => (0,1)->(1,1); 3->1 => (1,1)->(1,0)
    // Formula: nx = bz, nz = bx ^ bz! Check: (1,0)->(0,1), (0,1)->(1,1), (1,1)->(1,0)! EXACT!
    // mul by 3 (w^2): nx = bx ^ bz, nz = bx! Check: (1,0)->(1,1), (0,1)->(1,0), (1,1)->(0,1)! EXACT!
    if (s == 3) { C.rx[r] = x ^ z; C.rz[r] = x; }
}

static inline void apply_u3_rows(Code &C, int a, int b, int c, bool dft) {
    uint16_t ax = C.rx[a], az = C.rz[a], bx = C.rx[b], bz = C.rz[b], cx = C.rx[c], cz = C.rz[c];
    if (!dft) {
        // [[w,1,1],[1,w,1],[1,1,w]] (wait: (w,1,1).(1,w,1)^H = w + w^2 + 1 = 0, norm = 1+1+1 = 1!)
        // Wait: (w+1)*x = w^2*x! So row_a -> (a+b+c) + w^2*a!
        uint16_t sx = ax ^ bx ^ cx, sz = az ^ bz ^ cz;
        C.rx[a] = sx ^ (ax ^ az); C.rz[a] = sz ^ ax;
        C.rx[b] = sx ^ (bx ^ bz); C.rz[b] = sz ^ bx;
        C.rx[c] = sx ^ (cx ^ cz); C.rz[c] = sz ^ cx;
    } else {
        // [[1,1,1],[1,w,w2],[1,w2,w]]
        // w*(x,z) = (z, x^z), w^2*(x,z) = (x^z, x)
        uint16_t bwx = bz, bwz = bx ^ bz, bw2x = bx ^ bz, bw2z = bx;
        uint16_t cwx = cz, cwz = cx ^ cz, cw2x = cx ^ cz, cw2z = cx;
        C.rx[a] = ax ^ bx ^ cx; C.rz[a] = az ^ bz ^ cz;
        C.rx[b] = ax ^ bwx ^ cw2x; C.rz[b] = az ^ bwz ^ cw2z;
        C.rx[c] = ax ^ bw2x ^ cwx; C.rz[c] = az ^ bw2z ^ cwz;
    }
}

static inline void apply_u4_rows(Code &C, int a, int b, int c, int d) {
    uint16_t sx = C.rx[a] ^ C.rx[b] ^ C.rx[c] ^ C.rx[d];
    uint16_t sz = C.rz[a] ^ C.rz[b] ^ C.rz[c] ^ C.rz[d];
    C.rx[a] ^= sx; C.rz[a] ^= sz;
    C.rx[b] ^= sx; C.rz[b] ^= sz;
    C.rx[c] ^= sx; C.rz[c] ^= sz;
    C.rx[d] ^= sx; C.rz[d] ^= sz;
}

static bool check_unitary(const Code &C) {
    for (int i = 0; i < 15; ++i) {
        for (int j = i; j < 15; ++j) {
            uint8_t s = 0;
            for (int c = 0; c < 15; ++c) {
                uint8_t vi = ((C.rx[i] >> c) & 1u) | (((C.rz[i] >> c) & 1u) << 1);
                uint8_t vj = ((C.rx[j] >> c) & 1u) | (((C.rz[j] >> c) & 1u) << 1);
                s ^= MUL4[vi][CONJ4[vj]];
            }
            if (s != (i == j ? 1 : 0)) return false;
        }
    }
    return true;
}

struct Counts { int a2, a4, a6; };

// Precomputed projective vectors of weight <= 3 (index list + w-mul mask)
// Each entry: r0, r1, r2 (r1=-1 if unused), s1, s2 in {1,2,3} (s0=1 always!)
// Total: 15 + 105*3 + 455*9 = 4,425!
struct Triplet { int8_t r0, r1, r2, s1, s2; uint8_t wt; };
static std::vector<Triplet> g_trips;

static void init_trips() {
    g_trips.reserve(4425);
    for (int i = 0; i < 15; ++i)
        g_trips.push_back({(int8_t)i, -1, -1, 0, 0, 1});
    for (int i = 0; i < 15; ++i)
        for (int j = i + 1; j < 15; ++j)
            for (int s1 = 1; s1 <= 3; ++s1)
                g_trips.push_back({(int8_t)i, (int8_t)j, -1, (int8_t)s1, 0, 2});
    for (int i = 0; i < 15; ++i)
        for (int j = i + 1; j < 15; ++j)
            for (int k = j + 1; k < 15; ++k)
                for (int s1 = 1; s1 <= 3; ++s1)
                    for (int s2 = 1; s2 <= 3; ++s2)
                        g_trips.push_back({(int8_t)i, (int8_t)j, (int8_t)k, (int8_t)s1, (int8_t)s2, 3});
}

static inline void accum_mul(uint16_t rx, uint16_t rz, int s, uint16_t &ox, uint16_t &oz) {
    if (s == 1) { ox ^= rx; oz ^= rz; }
    else if (s == 2) { ox ^= rz; oz ^= (rx ^ rz); }
    else { ox ^= (rx ^ rz); oz ^= rx; }
}

static Counts exact_a246(const Code &C) {
    // Wait: projective counts (multiply by 3 at the end!)
    int p2 = 0, p4 = 0, p6 = 0;
    // Pass 1: u with wt(u) <= 3 -> count ALL words with wt(u) + wt(uM) <= 6
    for (const auto &t : g_trips) {
        uint16_t ox = C.rx[t.r0], oz = C.rz[t.r0];
        if (t.wt >= 2) accum_mul(C.rx[t.r1], C.rz[t.r1], t.s1, ox, oz);
        if (t.wt >= 3) accum_mul(C.rx[t.r2], C.rz[t.r2], t.s2, ox, oz);
        int rw = __builtin_popcount(ox | oz);
        int w = t.wt + rw;
        if (w == 2) ++p2;
        else if (w == 4) ++p4;
        else if (w == 6) ++p6;
    }
    // Pass 2: v with wt(v) <= 3 -> count ONLY words with wt(v M^\dagger) >= 4 AND wt(v) + wt(v M^\dagger) <= 6
    // (avoiding double count with Pass 1!)
    for (const auto &t : g_trips) {
        uint16_t ox = C.cx[t.r0], oz = C.cz[t.r0];
        if (t.wt >= 2) accum_mul(C.cx[t.r1], C.cz[t.r1], t.s1, ox, oz);
        if (t.wt >= 3) accum_mul(C.cx[t.r2], C.cz[t.r2], t.s2, ox, oz);
        int lw = __builtin_popcount(ox | oz);
        if (lw <= 3) continue; // already counted in Pass 1!
        int w = lw + t.wt;
        if (w == 6) ++p6;
        // note: if lw >= 4 and t.wt >= 1, w >= 5, and w is even so only w == 6 possible!
    }
    return {3 * p2, 3 * p4, 3 * p6};
}

static std::string code_hex(const Code &C) {
    std::string s;
    for (int r = 0; r < 15; ++r) {
        if (r) s.push_back(',');
        for (int c = 0; c < 15; ++c) {
            uint8_t v = ((C.rx[r] >> c) & 1u) | (((C.rz[r] >> c) & 1u) << 1);
            s.push_back('0' + v);
        }
    }
    return s;
}

static Code init_identity() {
    Code C{};
    for (int i = 0; i < 15; ++i) { C.rx[i] = 1u << i; C.rz[i] = 0; }
    sync_cols(C);
    return C;
}

int main(int argc, char **argv) {
    int mode = (argc >= 2) ? std::atoi(argv[1]) : 0; // 0 = maximize A6 with A2=A4=0; 1 = maximize A4 with A2=0
    int steps = (argc >= 3) ? std::atoi(argv[2]) : 20000;
    int restarts = (argc >= 4) ? std::atoi(argv[3]) : 64;
    uint64_t seed0 = (argc >= 5) ? std::stoull(argv[4]) : 20261226ULL;
    init_trips();

    std::cout << "m3_sa30 mode=" << mode << " steps=" << steps << " restarts=" << restarts
              << " threads=" << omp_get_max_threads() << "\n" << std::flush;

    int best_global_a6 = -1;
    int best_global_a4 = -1;

    #pragma omp parallel for schedule(dynamic)
    for (int rid = 0; rid < restarts; ++rid) {
        std::mt19937_64 rng(seed0 + 1000003ULL * (uint64_t)(rid + 1));
        Code C = init_identity();
        // Scramble with 40 random unitary moves
        auto rand_move = [&](Code &X) {
            int tp = (int)(rng() % 10);
            int p[15];
            for (int i = 0; i < 15; ++i) p[i] = i;
            for (int i = 0; i < 4; ++i) std::swap(p[i], p[i + (int)(rng() % (15 - i))]);
            if (tp < 4) {
                apply_u3_rows(X, p[0], p[1], p[2], (tp & 1) != 0);
                sync_cols(X);
            } else if (tp < 8) {
                apply_u4_rows(X, p[0], p[1], p[2], p[3]);
                sync_cols(X);
            } else if (tp == 8) {
                mul_rows_w(X, p[0], (uint8_t)(2 + (rng() & 1)));
                sync_cols(X);
            } else {
                // transpose (apply on columns!) by syncing and applying on cx/cz then syncing back
                Code T{};
                for (int r = 0; r < 15; ++r) { T.rx[r] = X.cx[r]; T.rz[r] = X.cz[r]; }
                if (rng() & 1) apply_u3_rows(T, p[0], p[1], p[2], (rng() & 1) != 0);
                else apply_u4_rows(T, p[0], p[1], p[2], p[3]);
                sync_cols(T);
                for (int r = 0; r < 15; ++r) { X.rx[r] = T.cx[r]; X.rz[r] = T.cz[r]; }
                sync_cols(X);
            }
        };
        for (int k = 0; k < 35; ++k) rand_move(C);
        if (rid == 0 && !check_unitary(C)) {
            #pragma omp critical
            std::cerr << "FATAL: non-unitary scramble!\n";
            std::exit(2);
        }

        auto score_of = [&](const Counts &ct) -> double {
            if (mode == 0) {
                // Target: A2=0, A4=0, max A6!
                if (ct.a2 > 0) return -100000.0 - 500.0 * ct.a2 - 50.0 * ct.a4;
                if (ct.a4 > 0) return -10000.0 - 30.0 * ct.a4 + 0.2 * ct.a6;
                return (double)ct.a6;
            } else {
                // Target: A2=0, max A4!
                if (ct.a2 > 0) return -100000.0 - 500.0 * ct.a2;
                return (double)ct.a4;
            }
        };

        Counts cur = exact_a246(C);
        double cur_sc = score_of(cur);
        int local_best_a6 = -1, local_best_a4 = -1;

        for (int st = 0; st < steps; ++st) {
            Code N = C;
            rand_move(N);
            Counts nc = exact_a246(N);
            double nsc = score_of(nc);
            double T = 20.0 * std::pow(0.01, (double)st / steps);
            if (nsc >= cur_sc || std::uniform_real_distribution<double>(0.0, 1.0)(rng) < std::exp((nsc - cur_sc) / T)) {
                C = N; cur = nc; cur_sc = nsc;
            }
            if (mode == 0 && cur.a2 == 0 && cur.a4 == 0 && cur.a6 > local_best_a6) {
                local_best_a6 = cur.a6;
                if (cur.a6 >= 60 || cur.a6 > best_global_a6) {
                    #pragma omp critical
                    {
                        if (cur.a6 > best_global_a6) best_global_a6 = cur.a6;
                        if (cur.a6 >= 60 || cur.a6 == best_global_a6) {
                            std::cout << "[D6] rid=" << rid << " st=" << st
                                      << " A6=" << cur.a6 << " M=" << code_hex(C) << "\n" << std::flush;
                        }
                    }
                }
            }
            if (mode == 1 && cur.a2 == 0 && cur.a4 > local_best_a4) {
                local_best_a4 = cur.a4;
                if (cur.a4 >= 225 || cur.a4 > best_global_a4) {
                    #pragma omp critical
                    {
                        if (cur.a4 > best_global_a4) best_global_a4 = cur.a4;
                        if (cur.a4 >= 270 || cur.a4 == best_global_a4) {
                            std::cout << "[D4] rid=" << rid << " st=" << st
                                      << " A4=" << cur.a4 << " A6=" << cur.a6
                                      << " M=" << code_hex(C) << "\n" << std::flush;
                        }
                    }
                }
            }
        }
    }
    std::cout << "DONE mode=" << mode << " best_a6(d>=6)=" << best_global_a6
              << " best_a4(d>=4)=" << best_global_a4 << "\n";
    return 0;
}
