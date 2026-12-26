#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

static const uint8_t MUL4[4][4] = {{0,0,0,0},{0,1,2,3},{0,2,3,1},{0,3,1,2}};
static const uint8_t CONJ4[4] = {0,1,3,2};

struct Triplet { int8_t r0, r1, r2, s1, s2; uint8_t wt; };
static std::vector<Triplet> g_trips;
static void init_trips() {
    for (int i = 0; i < 15; ++i) g_trips.push_back({(int8_t)i,-1,-1,0,0,1});
    for (int i = 0; i < 15; ++i)
        for (int j = i+1; j < 15; ++j)
            for (int s1 = 1; s1 <= 3; ++s1) g_trips.push_back({(int8_t)i,(int8_t)j,-1,(int8_t)s1,0,2});
    for (int i = 0; i < 15; ++i)
        for (int j = i+1; j < 15; ++j)
            for (int k = j+1; k < 15; ++k)
                for (int s1 = 1; s1 <= 3; ++s1)
                    for (int s2 = 1; s2 <= 3; ++s2)
                        g_trips.push_back({(int8_t)i,(int8_t)j,(int8_t)k,(int8_t)s1,(int8_t)s2,3});
}
static inline void accum_mul(uint16_t rx, uint16_t rz, int s, uint16_t &ox, uint16_t &oz) {
    if (s == 1) { ox ^= rx; oz ^= rz; }
    else if (s == 2) { ox ^= rz; oz ^= (rx ^ rz); }
    else { ox ^= (rx ^ rz); oz ^= rx; }
}

int main() {
    init_trips();
    std::ifstream fin("data/udc30_orbits_d4.txt");
    std::string line;
    int idx = 0, d6 = 0, d8 = 0, d10 = 0;
    while (std::getline(fin, line)) {
        if (line.size() < 15) continue;
        uint8_t a[15];
        for (int i = 0; i < 15; ++i) a[i] = line[i] - '0';
        uint16_t rx[15]{}, rz[15]{}, cx[15]{}, cz[15]{};
        for (int r = 0; r < 15; ++r) {
            for (int c = 0; c < 15; ++c) {
                uint8_t v = a[(c - r + 15) % 15];
                if (v & 1) rx[r] |= (1u << c);
                if (v & 2) rz[r] |= (1u << c);
                uint8_t vc = CONJ4[v];
                if (vc & 1) cx[c] |= (1u << r);
                if (vc & 2) cz[c] |= (1u << r);
            }
        }
        int p2 = 0, p4 = 0, p6 = 0;
        for (const auto &t : g_trips) {
            uint16_t ox = rx[t.r0], oz = rz[t.r0];
            if (t.wt >= 2) accum_mul(rx[t.r1], rz[t.r1], t.s1, ox, oz);
            if (t.wt >= 3) accum_mul(rx[t.r2], rz[t.r2], t.s2, ox, oz);
            int w = t.wt + __builtin_popcount(ox | oz);
            if (w == 2) ++p2; else if (w == 4) ++p4; else if (w == 6) ++p6;
        }
        for (const auto &t : g_trips) {
            uint16_t ox = cx[t.r0], oz = cz[t.r0];
            if (t.wt >= 2) accum_mul(cx[t.r1], cz[t.r1], t.s1, ox, oz);
            if (t.wt >= 3) accum_mul(cx[t.r2], cz[t.r2], t.s2, ox, oz);
            int lw = __builtin_popcount(ox | oz);
            if (lw <= 3) continue;
            if (lw + t.wt == 6) ++p6;
        }
        if (p4 == 0) {
            ++d6;
            if (p6 == 0) ++d8;
            std::cout << "[d>=6] idx=" << idx << " a=" << line << " A2=" << 3*p2 << " A4=" << 3*p4 << " A6=" << 3*p6 << "\n";
        } else {
            std::cout << "[d=4] idx=" << idx << " a=" << line << " A4=" << 3*p4 << " A6=" << 3*p6 << " score=" << (6*p4 + 3*p6 - 180) << "\n";
        }
        ++idx;
    }
    std::cout << "Total=" << idx << " d>=6: " << d6 << " d>=8: " << d8 << "\n";
    return 0;
}
