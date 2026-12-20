#include <bits/stdc++.h>
#include <omp.h>
using namespace std;

// Independent exact-integer Collatz-Wielandt verifier for diagonal sublattice
// transfer matrix T_L, V_L = Z^2 / L, L = <(a,0), (b,d)>, D = {(0,0),(1,0),(0,1)}.

struct Lattice {
    int a, b, d, N;
    uint32_t nb_mask[32];
    int sym_perm[6][32];
    int n_sym = 0;
    vector<array<uint8_t, 32>> all_perms;

    int id(int x, int y) const {
        int y2 = y % d; if (y2 < 0) y2 += d;
        int k = (y - y2) / d;
        int x2 = (x - b * k) % a; if (x2 < 0) x2 += a;
        return x2 + a * y2;
    }
    bool in_L(int x, int y) const { return id(x, y) == 0; }
    Lattice(int a_, int b_, int d_) : a(a_), b(b_), d(d_), N(a_ * d_) {
        for (int y = 0; y < d; y++)
            for (int x = 0; x < a; x++) {
                int u = x + a * y;
                nb_mask[u] = (1u << id(x, y)) | (1u << id(x + 1, y)) | (1u << id(x, y + 1));
            }
        auto map_s3 = [&](int t, int x, int y) -> pair<int, int> {
            switch (t) {
                case 0: return {x, y};
                case 1: return {y, x};
                case 2: return {-x - y, y};
                case 3: return {-x - y, x};
                case 4: return {x, -x - y};
                case 5: return {y, -x - y};
            }
            return {x, y};
        };
        for (int t = 0; t < 6; t++) {
            auto [x1, y1] = map_s3(t, a, 0);
            auto [x2, y2] = map_s3(t, b, d);
            if (in_L(x1, y1) && in_L(x2, y2)) {
                for (int y = 0; y < d; y++)
                    for (int x = 0; x < a; x++) {
                        auto [nx, ny] = map_s3(t, x, y);
                        sym_perm[n_sym][x + a * y] = id(nx, ny);
                    }
                // Independently verify sym_perm[n_sym] is a bijection and maps D to t_s + D!
                vector<bool> seen(N, false);
                for (int u = 0; u < N; u++) {
                    int v = sym_perm[n_sym][u];
                    if (v < 0 || v >= N || seen[v]) { cerr << "sym_perm not bijective\n"; exit(12); }
                    seen[v] = true;
                }
                // Find t_s from image of D = {id(0,0), id(1,0), id(0,1)}
                uint32_t phi_D = (1u << sym_perm[n_sym][id(0,0)]) |
                                 (1u << sym_perm[n_sym][id(1,0)]) |
                                 (1u << sym_perm[n_sym][id(0,1)]);
                bool matched_t = false;
                for (int ty = 0; ty < d && !matched_t; ty++)
                    for (int tx = 0; tx < a && !matched_t; tx++) {
                        uint32_t tD = (1u << id(tx, ty)) | (1u << id(tx+1, ty)) | (1u << id(tx, ty+1));
                        if (tD == phi_D) {
                            matched_t = true;
                            // Verify on EVERY u in V_L that phi(u + D) == (phi(u) + t_s) + D!
                            for (int y = 0; y < d; y++)
                                for (int x = 0; x < a; x++) {
                                    int u = x + a * y;
                                    int pu = sym_perm[n_sym][u];
                                    int px = pu % a, py = pu / a;
                                    uint32_t lhs = (1u << sym_perm[n_sym][id(x,y)]) |
                                                   (1u << sym_perm[n_sym][id(x+1,y)]) |
                                                   (1u << sym_perm[n_sym][id(x,y+1)]);
                                    uint32_t rhs = (1u << id(px+tx, py+ty)) |
                                                   (1u << id(px+tx+1, py+ty)) |
                                                   (1u << id(px+tx, py+ty+1));
                                    if (lhs != rhs) { cerr << "Property C check failed!\n"; exit(13); }
                                }
                        }
                    }
                if (!matched_t) { cerr << "phi(D) not a translate of D!\n"; exit(14); }
                n_sym++;
            }
        }
        for (int ty = 0; ty < d; ty++)
            for (int tx = 0; tx < a; tx++)
                for (int s = 0; s < n_sym; s++) {
                    array<uint8_t, 32> p{};
                    for (int y = 0; y < d; y++)
                        for (int x = 0; x < a; x++) {
                            int u = x + a * y;
                            int v = sym_perm[s][u];
                            p[u] = (uint8_t)id((v % a) + tx, (v / a) + ty);
                        }
                    all_perms.push_back(p);
                }
    }
    bool is_simple() const {
        if (a <= 0 || d <= 0 || b < 0 || b >= a || N > 30) return false;
        int bad[6][2] = {{1,0},{-1,0},{0,1},{0,-1},{1,-1},{-1,1}};
        for (auto& e : bad) if (in_L(e[0], e[1])) return false;
        // Also check each vertex has 3 distinct neighbors in D
        for (int u = 0; u < N; u++) if (__builtin_popcount(nb_mask[u]) != 3) return false;
        return true;
    }
    inline uint32_t permute(uint32_t mask, const array<uint8_t, 32>& p) const {
        uint32_t out = 0;
        while (mask) {
            int u = __builtin_ctz(mask);
            out |= (1u << p[u]);
            mask &= mask - 1;
        }
        return out;
    }
};

struct LeafBuf {
    uint32_t buf[64];
    int n = 0;
    const uint32_t* id_of;
    const uint64_t* in;
    unsigned __int128 acc = 0;
    inline void push(uint32_t target) {
        __builtin_prefetch(&id_of[target], 0, 1);
        buf[n++] = target;
        if (n == 64) flush();
    }
    inline void flush() {
        for (int i = 0; i < n; i++) {
            uint32_t oid = id_of[buf[i]];
            acc += in[oid];
        }
        n = 0;
    }
};

static inline void dfs_exact(
    uint32_t ru, uint32_t fv, uint32_t full,
    const uint32_t* nb_mask, bool comp, LeafBuf& lb
) {
    while (ru) {
        uint32_t tmp = ru;
        int best_u = -1, best_deg = 4;
        uint32_t best_cand = 0;
        bool forced = false;
        while (tmp) {
            int u = __builtin_ctz(tmp);
            tmp &= tmp - 1;
            uint32_t cand = nb_mask[u] & fv;
            int deg = __builtin_popcount(cand);
            if (deg == 0) return;
            if (deg == 1) {
                ru ^= (1u << u);
                fv ^= cand;
                forced = true;
                break;
            }
            if (deg < best_deg) { best_deg = deg; best_u = u; best_cand = cand; }
        }
        if (forced) continue;
        ru ^= (1u << best_u);
        uint32_t b1 = best_cand & -best_cand; best_cand ^= b1;
        uint32_t b2 = best_cand & -best_cand; best_cand ^= b2;
        dfs_exact(ru, fv ^ b1, full, nb_mask, comp, lb);
        dfs_exact(ru, fv ^ b2, full, nb_mask, comp, lb);
        if (best_cand) dfs_exact(ru, fv ^ best_cand, full, nb_mask, comp, lb);
        return;
    }
    lb.push(comp ? fv : (full ^ fv));
}

static uint64_t binom64(int n, int k) {
    uint64_t r = 1;
    for (int i = 1; i <= k; i++) r = r * (uint64_t)(n - k + i) / (uint64_t)i;
    return r;
}

static string u128_str(unsigned __int128 x) {
    if (x == 0) return "0";
    string s;
    while (x > 0) { s.push_back('0' + int(x % 10)); x /= 10; }
    reverse(s.begin(), s.end());
    return s;
}

int main(int argc, char** argv) {
    if (argc < 2) { cerr << "Usage: verify_cert cert.bin\n"; return 1; }
    ifstream f(argv[1], ios::binary);
    if (!f) { cerr << "Cannot open " << argv[1] << "\n"; return 1; }
    char magic[4] = {};
    f.read(magic, 4);
    if (!f) { cerr << "Truncated certificate header (magic)\n"; return 8; }
    if (memcmp(magic, "DC3L", 4) != 0) { cerr << "Bad magic\n"; return 2; }
    uint32_t hdr[7] = {};
    f.read((char*)hdr, sizeof(hdr));
    if (!f) { cerr << "Truncated certificate header\n"; return 8; }
    if (hdr[0] == 0 || hdr[2] == 0 || hdr[1] >= hdr[0] || (uint64_t)hdr[0] * hdr[2] > 30) {
        cerr << "Invalid lattice parameters in header\n"; return 3;
    }
    int a = (int)hdr[0], b = (int)hdr[1], d = (int)hdr[2], sec = (int)hdr[3];
    uint32_t M_hdr = hdr[4], is_mid_hdr = hdr[5], scale_bits = hdr[6];

    Lattice L(a, b, d);
    int N = L.N;
    if (!L.is_simple()) { cerr << "Lattice invalid/not simple\n"; return 3; }
    if (sec < 0 || sec > N / 2) { cerr << "Invalid sector\n"; return 4; }
    bool is_mid_even = (N % 2 == 0 && sec == N / 2);
    if (is_mid_hdr != (uint32_t)is_mid_even) { cerr << "mid_even mismatch\n"; return 5; }

    uint32_t S = 1u << N, full = S - 1;
    vector<uint32_t> id_of(S, UINT32_MAX);
    vector<uint32_t> orbs;
    uint64_t subset_count = 0;
    if (sec == 0) {
        orbs.push_back(0);
        id_of[0] = 0;
        subset_count = 1;
    } else {
        uint32_t m = (1u << sec) - 1;
        while (m < S && m != 0) {
            subset_count++;
            if (id_of[m] == UINT32_MAX) {
                uint32_t oid = orbs.size();
                orbs.push_back(m);
                for (const auto& p : L.all_perms) {
                    uint32_t pm = L.permute(m, p);
                    if (id_of[pm] != UINT32_MAX && id_of[pm] != oid) {
                        cerr << "Orbit conflict!\n"; return 6;
                    }
                    id_of[pm] = oid;
                }
            }
            uint32_t c = m & -m, r = m + c;
            if (r == 0 || r >= S) break;
            m = (((r ^ m) >> 2) / c) | r;
        }
    }
    uint64_t expected_sub = binom64(N, sec);
    if (subset_count != expected_sub) { cerr << "Subset count mismatch\n"; return 6; }
    uint64_t M = orbs.size();
    if (M != M_hdr) { cerr << "Orbit count mismatch: " << M << " vs " << M_hdr << "\n"; return 7; }

    vector<uint64_t> vm(M), vp(is_mid_even ? 0 : M);
    f.read((char*)vm.data(), M * sizeof(uint64_t));
    if (!is_mid_even) f.read((char*)vp.data(), M * sizeof(uint64_t));
    if (!f) { cerr << "Truncated certificate\n"; return 8; }
    char extra;
    if (f.read(&extra, 1)) { cerr << "Trailing bytes in certificate\n"; return 9; }

    uint64_t max_v = 0;
    for (uint64_t x : vm) { if (x == 0) { cerr << "Zero entry in vm!\n"; return 10; } max_v = max(max_v, x); }
    for (uint64_t x : vp) { if (x == 0) { cerr << "Zero entry in vp!\n"; return 10; } max_v = max(max_v, x); }
    // Safe addition check: max_v <= 2^50 and actual row sums are verified < 2^64 below.
    if (max_v >= (1ULL << 50)) { cerr << "max_v exceeds 2^50!\n"; return 11; }
    // Cross-multiplication overflow check: with out[r] < 2^64 and max_v < 2^50, out[r]*max_v < 2^114 < 2^128.
    auto check_u64_bound = [](const vector<unsigned __int128>& v, const char* name) {
        const unsigned __int128 LIM = ((unsigned __int128)1) << 64;
        for (auto x : v) if (x >= LIM) { cerr << name << " >= 2^64, uint128 cross-mult unsafe!\n"; exit(11); }
    };

    if (is_mid_even) {
        vector<unsigned __int128> out(M);
        #pragma omp parallel for schedule(dynamic, 64)
        for (uint64_t r = 0; r < M; r++) {
            LeafBuf lb; lb.id_of = id_of.data(); lb.in = vm.data();
            dfs_exact(orbs[r], full, full, L.nb_mask, true, lb);
            lb.flush();
            out[r] = lb.acc;
        }
        check_u64_bound(out, "out");
        unsigned __int128 bn = 0, bd = 1;
        uint64_t br = 0;
        for (uint64_t r = 0; r < M; r++) {
            if (r == 0 || out[r] * bd > bn * (unsigned __int128)vm[r]) {
                bn = out[r]; bd = vm[r]; br = r;
            }
        }
        cout << "{\"status\":\"OK\",\"a\":"<<a<<",\"b\":"<<b<<",\"d\":"<<d
             <<",\"N\":"<<N<<",\"K\":"<<L.n_sym<<",\"G\":"<<L.all_perms.size()
             <<",\"sec\":"<<sec<<",\"orbits\":"<<M<<",\"subsets\":"<<subset_count
             <<",\"mid_even\":true,\"scale_bits\":"<<scale_bits
             <<",\"x_num\":\""<<u128_str(bn)<<"\",\"x_den\":\""<<u128_str(bd)<<"\",\"x_arg\":"<<br<<"}\n";
    } else {
        vector<unsigned __int128> oy(M), ox(M);
        #pragma omp parallel for schedule(dynamic, 64)
        for (uint64_t r = 0; r < M; r++) {
            LeafBuf lby; lby.id_of = id_of.data(); lby.in = vm.data();
            dfs_exact(full ^ orbs[r], full, full, L.nb_mask, true, lby);
            lby.flush();
            oy[r] = lby.acc;
            LeafBuf lbx; lbx.id_of = id_of.data(); lbx.in = vp.data();
            dfs_exact(orbs[r], full, full, L.nb_mask, false, lbx);
            lbx.flush();
            ox[r] = lbx.acc;
        }
        check_u64_bound(oy, "oy");
        check_u64_bound(ox, "ox");
        unsigned __int128 xbn = 0, xbd = 1, ybn = 0, ybd = 1;
        uint64_t xbr = 0, ybr = 0;
        for (uint64_t r = 0; r < M; r++) {
            if (r == 0 || ox[r] * xbd > xbn * (unsigned __int128)vm[r]) { xbn = ox[r]; xbd = vm[r]; xbr = r; }
            if (r == 0 || oy[r] * ybd > ybn * (unsigned __int128)vp[r]) { ybn = oy[r]; ybd = vp[r]; ybr = r; }
        }
        cout << "{\"status\":\"OK\",\"a\":"<<a<<",\"b\":"<<b<<",\"d\":"<<d
             <<",\"N\":"<<N<<",\"K\":"<<L.n_sym<<",\"G\":"<<L.all_perms.size()
             <<",\"sec\":"<<sec<<",\"orbits\":"<<M<<",\"subsets\":"<<subset_count
             <<",\"mid_even\":false,\"scale_bits\":"<<scale_bits
             <<",\"x_num\":\""<<u128_str(xbn)<<"\",\"x_den\":\""<<u128_str(xbd)<<"\",\"x_arg\":"<<xbr
             <<",\"y_num\":\""<<u128_str(ybn)<<"\",\"y_den\":\""<<u128_str(ybd)<<"\",\"y_arg\":"<<ybr<<"}\n";
    }
    return 0;
}
