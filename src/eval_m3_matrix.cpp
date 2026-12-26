#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <sstream>
#include <string>
#include <vector>

// Exact 2^28 weight enumerator evaluator for ANY Hermitian self-dual [30, 15]_4 code
// given as [I_15 | M] where M is a comma-separated 15x15 matrix over {0,1,2,3}
// (encoding: 0=I, 1=X, 2=Z (w), 3=Y (w^2)).
// Evaluates ALL 30 shortening coordinates (actually checks coord 0..14 and 15..29
// if --all-coords is passed, or coord 0 by default)!

static const uint8_t MUL4[4][4] = {{0,0,0,0},{0,1,2,3},{0,2,3,1},{0,3,1,2}};
static const uint8_t CONJ4[4] = {0,1,3,2};

static inline int64_t pow_i64(int64_t b, int e) {
    int64_t r = 1;
    for (int i = 0; i < e; ++i) r *= b;
    return r;
}

static __int128 eval_A(const std::array<uint64_t, 16> &S, int64_t r, int64_t s) {
    __int128 acc = 0;
    for (int j = 0; j <= 15; ++j) {
        __int128 term = (__int128)S[j] * pow_i64(r, j) * pow_i64(s, 15 - j);
        acc += (j % 2 == 0) ? term : -term;
    }
    return acc;
}
static __int128 eval_X(const std::array<uint64_t, 16> &X, int64_t r, int64_t s) {
    __int128 acc = 0;
    for (int j = 1; j <= 15; ++j) {
        __int128 term = (__int128)X[j] * pow_i64(r, j - 1) * pow_i64(s, 16 - j);
        acc += (j % 2 == 0) ? term : -term;
    }
    return acc;
}

static double find_qstar(const std::array<uint64_t, 16> &S, const std::array<uint64_t, 16> &X, int sig) {
    auto Dld = [&](long double q) {
        long double t2 = q / 3.0L, tp = 1.0L, A = 0.0L, Bx = 0.0L;
        for (int j = 0; j <= 15; ++j) {
            long double sg = (j % 2 == 0) ? 1.0L : -1.0L;
            A += sg * (long double)S[j] * tp;
            if (j >= 1) Bx += sg * (long double)X[j] * (tp / t2);
            tp *= t2;
        }
        return 3.0L * ((long double)sig * Bx - A);
    };
    if (Dld(0.999999L) <= 0.0L) return 9.99;
    const int STEPS = 4000;
    for (int i = 1; i <= STEPS; ++i) {
        long double q = 1.0L - (long double)i * (2.0L / 3.0L) / STEPS;
        if (Dld(q) <= 0.0L) {
            long double lo = q, hi = 1.0L - (long double)(i - 1) * (2.0L / 3.0L) / STEPS;
            for (int it = 0; it < 60; ++it) {
                long double mid = 0.5L * (lo + hi);
                if (Dld(mid) > 0.0L) hi = mid; else lo = mid;
            }
            return (double)(0.5L * (lo + hi));
        }
    }
    return 1.0 / 3.0;
}

int main(int argc, char **argv) {
    if (argc < 2) { std::cerr << "usage: eval_m3_matrix M_str [coord]\n"; return 1; }
    std::string ms = argv[1];
    int pcoord = (argc >= 3) ? std::atoi(argv[2]) : -1; // -1 = check ALL 30 coords in ONE pass!
    uint8_t M[15][15]{};
    std::stringstream ss(ms);
    std::string tok;
    int r = 0;
    while (std::getline(ss, tok, ',') && r < 15) {
        if (tok.size() != 15) { std::cerr << "bad row\n"; return 1; }
        for (int c = 0; c < 15; ++c) M[r][c] = (uint8_t)(tok[c] - '0');
        ++r;
    }
    if (r != 15) { std::cerr << "need 15 rows\n"; return 1; }
    // Verify unitarity M M^\dagger = I_15
    for (int i = 0; i < 15; ++i)
        for (int j = i; j < 15; ++j) {
            uint8_t s = 0;
            for (int c = 0; c < 15; ++c) s ^= MUL4[M[i][c]][CONJ4[M[j][c]]];
            if (s != (i == j ? 1 : 0)) { std::cerr << "NON-UNITARY M\n"; return 2; }
        }
    uint32_t bx[30]{}, bz[30]{};
    for (int i = 0; i < 15; ++i) {
        bx[2*i] = 1u << i; bz[2*i] = 0;
        bx[2*i+1] = 0; bz[2*i+1] = 1u << i;
        for (int c = 0; c < 15; ++c) {
            uint8_t v = M[i][c], vw = MUL4[2][v];
            if (v & 1) bx[2*i] |= 1u << (15 + c);
            if (v & 2) bz[2*i] |= 1u << (15 + c);
            if (vw & 1) bx[2*i+1] |= 1u << (15 + c);
            if (vw & 2) bz[2*i+1] |= 1u << (15 + c);
        }
    }
    // Single pass over ALL 4^15 = 2^30 words -> count S_coord[j] (for ALL 30 coords!) and C_tot[j]!
    // Notice for a Hermitian self-dual [30,15]_4 code, C_tot[j] = S_coord[j] + 3 * X_coord[j]!
    // Wait: actually track only C_tot[j] and S_coord[0..29][j] via bit-masking!
    // Use 12 outer bits (4096 tasks), 18 inner bits (262144 Gray steps):
    // Wait: checking ALL 30 coords inside inner loop would be 30x slower -> instead,
    // use 1 single pass over 2^30 with u_0 = 0 (2^28) and u_0 = 1 (2^28) for coord 0,
    // OR for ALL 30 coords: accumulate `if (sup & (1u << p))` using word-level S[p][w] += ...
    // Actually faster: compute C_tot[j] in 1 pass, and for pcoord >= 0 swap row/col to check!
    // Wait: for pcoord < 0, do ALL 30 coords using 2^28? No, 2^30 / 128 cores = 8M per core;
    // even checking 30 coords takes only ~0.5s on 128 cores!
    uint64_t C_tot[16]{};
    uint64_t S_all[30][16]{};
    const int OUTER_BITS = 12, INNER_BITS = 18;
    const uint32_t OUTER_N = 1u << OUTER_BITS, INNER_N = 1u << INNER_BITS;
    if (pcoord >= 0) {
        // single coord check: fast exact swap pcoord to 0 isn't even needed, just count (sup>>pcoord)&1!
        uint64_t S_loc_tot[16]{};
        #pragma omp parallel
        {
            uint64_t cl[16]{}, sl[16]{};
            #pragma omp for schedule(static)
            for (uint32_t o = 0; o < OUTER_N; ++o) {
                uint32_t ox = 0, oz = 0;
                for (int b = 0; b < OUTER_BITS; ++b)
                    if ((o >> b) & 1u) { ox ^= bx[INNER_BITS + b]; oz ^= bz[INNER_BITS + b]; }
                uint32_t sx = ox, sz = oz;
                uint32_t sup = sx | sz;
                int j = __builtin_popcount(sup) >> 1;
                cl[j]++;
                if (!((sup >> pcoord) & 1u)) sl[j]++;
                for (uint32_t i = 1; i < INNER_N; ++i) {
                    int bit = __builtin_ctz(i);
                    sx ^= bx[bit]; sz ^= bz[bit];
                    sup = sx | sz;
                    j = __builtin_popcount(sup) >> 1;
                    cl[j]++;
                    if (!((sup >> pcoord) & 1u)) sl[j]++;
                }
            }
            #pragma omp critical
            for (int j = 0; j < 16; ++j) { C_tot[j] += cl[j]; S_loc_tot[j] += sl[j]; }
        }
        for (int j = 0; j < 16; ++j) S_all[pcoord][j] = S_loc_tot[j];
    } else {
        #pragma omp parallel
        {
            uint64_t cl[16]{}, sl[30][16]{};
            #pragma omp for schedule(static)
            for (uint32_t o = 0; o < OUTER_N; ++o) {
                uint32_t ox = 0, oz = 0;
                for (int b = 0; b < OUTER_BITS; ++b)
                    if ((o >> b) & 1u) { ox ^= bx[INNER_BITS + b]; oz ^= bz[INNER_BITS + b]; }
                uint32_t sx = ox, sz = oz;
                auto rec = [&](uint32_t sup) {
                    int j = __builtin_popcount(sup) >> 1;
                    cl[j]++;
                    uint32_t zeros = (~sup) & 0x3FFFFFFFu;
                    while (zeros) {
                        int p = __builtin_ctz(zeros);
                        sl[p][j]++;
                        zeros &= zeros - 1;
                    }
                };
                rec(sx | sz);
                for (uint32_t i = 1; i < INNER_N; ++i) {
                    int bit = __builtin_ctz(i);
                    sx ^= bx[bit]; sz ^= bz[bit];
                    rec(sx | sz);
                }
            }
            #pragma omp critical
            {
                for (int j = 0; j < 16; ++j) C_tot[j] += cl[j];
                for (int p = 0; p < 30; ++p)
                    for (int j = 0; j < 16; ++j) S_all[p][j] += sl[p][j];
            }
        }
    }
    std::cout << "W:";
    for (int j = 0; j <= 15; ++j) std::cout << " " << C_tot[j];
    std::cout << "\n";
    double best_q = 9.0; int best_p = -1;
    int p0 = (pcoord >= 0) ? pcoord : 0;
    int p1 = (pcoord >= 0) ? pcoord + 1 : 30;
    for (int p = p0; p < p1; ++p) {
        std::array<uint64_t, 16> S{}, X{};
        for (int j = 0; j < 16; ++j) {
            S[j] = S_all[p][j];
            X[j] = (C_tot[j] - S[j]) / 3;
        }
        __int128 ap = eval_A(S, 1, 3), xp = eval_X(X, 1, 3);
        if (ap <= 0) continue;
        int sig = (xp == ap) ? 1 : (xp == -ap ? -1 : 0);
        if (!sig) continue;
        __int128 d7 = (__int128)sig * eval_X(X, 1, 7) - eval_A(S, 1, 7);
        double qs = find_qstar(S, X, sig);
        if (qs < best_q) { best_q = qs; best_p = p; }
        if (qs < 3.0/7.0 + 1e-4 || d7 >= 0) {
            std::cout << (d7 > 0 ? "[BEAT!!] " : (d7 == 0 ? "[TIE] " : "[NEAR] "))
                      << "p=" << p << " sig=" << sig << " q*=" << qs
                      << " d7=" << (d7 > 0 ? "+" : (d7 == 0 ? "0" : "-")) << "\n";
        }
    }
    std::cout << "BEST p=" << best_p << " q*=" << best_q << "\n";
    return 0;
}
