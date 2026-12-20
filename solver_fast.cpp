#include <bits/stdc++.h>
#include <omp.h>
using namespace std;

// Optimized solver with:
// 1. Both flat id_of (fast for N<=26) and exact combinatorial-rank id_of (80MB for N=27, 160MB for N=28!)
// 2. Unrolled base cases (k=0, 1, 2) + branch-free unit propagation + bit-parallel neighbor tracking!
// 3. Exact __uint128_t Collatz-Wielandt certification & binary certificate I/O.

struct Lattice {
    int a, b, d, N;
    int nbr[32][3];
    uint32_t nb_mask[32];
    int sym_perm[6][32];
    int n_sym = 0;
    vector<array<uint8_t, 32>> all_perms;

    pair<int,int> reduce(int x, int y) const {
        int y2 = y % d; if (y2 < 0) y2 += d;
        int k = (y - y2) / d;
        int x2 = (x - b * k) % a; if (x2 < 0) x2 += a;
        return {x2, y2};
    }
    int id(int x, int y) const { auto [x2, y2] = reduce(x, y); return x2 + a * y2; }
    bool in_L(int x, int y) const { return id(x, y) == 0; }
    Lattice(int a_, int b_, int d_) : a(a_), b(b_), d(d_), N(a_*d_) {
        for (int y = 0; y < d; y++)
            for (int x = 0; x < a; x++) {
                int u = x + a * y;
                nbr[u][0] = id(x, y);
                nbr[u][1] = id(x + 1, y);
                nbr[u][2] = id(x, y + 1);
                nb_mask[u] = (1u << nbr[u][0]) | (1u << nbr[u][1]) | (1u << nbr[u][2]);
            }
        auto apply_map = [&](int t, int x, int y) -> pair<int,int> {
            switch(t) {
                case 0: return {x, y};
                case 1: return {y, x};
                case 2: return {-x-y, y};
                case 3: return {-x-y, x};
                case 4: return {x, -x-y};
                case 5: return {y, -x-y};
            }
            return {x, y};
        };
        for (int t = 0; t < 6; t++) {
            auto [x1, y1] = apply_map(t, a, 0);
            auto [x2, y2] = apply_map(t, b, d);
            if (in_L(x1, y1) && in_L(x2, y2)) {
                for (int y = 0; y < d; y++)
                    for (int x = 0; x < a; x++) {
                        auto [nx, ny] = apply_map(t, x, y);
                        sym_perm[n_sym][x + a * y] = id(nx, ny);
                    }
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
    inline uint32_t permute_mask(uint32_t mask, const array<uint8_t,32>& p) const {
        uint32_t out = 0;
        while (mask) {
            int u = __builtin_ctz(mask);
            out |= (1u << p[u]);
            mask &= mask - 1;
        }
        return out;
    }
    bool is_simple() const {
        int bad[6][2] = {{1,0},{-1,0},{0,1},{0,-1},{1,-1},{-1,1}};
        for (int i = 0; i < 6; i++) if (in_L(bad[i][0], bad[i][1])) return false;
        return true;
    }
};

static uint32_t BINOM[33][33];
static void init_binom() {
    for (int n = 0; n <= 32; n++) {
        BINOM[n][0] = BINOM[n][n] = 1;
        for (int k = 1; k < n; k++) BINOM[n][k] = BINOM[n-1][k-1] + BINOM[n-1][k];
    }
}
static inline uint32_t comb_rank(uint32_t mask) {
    uint32_t r = 0;
    int k = 1;
    while (mask) {
        int pos = __builtin_ctz(mask);
        r += BINOM[pos][k++];
        mask &= mask - 1;
    }
    return r;
}

// Actually for N=27, even a 2-level table or direct comb_id with batch prefetch!
// Compare flat 2^27 (512MB) vs comb_rank (80MB)!
template<bool USE_RANK>
static inline uint32_t lookup_id(uint32_t target, const uint32_t* id_tbl) {
    return USE_RANK ? id_tbl[comb_rank(target)] : id_tbl[target];
}

// Note: store target leaves in a small thread-local buffer (size 256) and prefetch id_tbl + sum!
template<bool USE_RANK, typename T, typename AccT>
struct LeafBuf {
    uint32_t buf[64];
    int n = 0;
    const uint32_t* id_tbl;
    const T* in;
    AccT acc = 0;
    inline void push(uint32_t target) {
        if constexpr (USE_RANK) {
            uint32_t r = comb_rank(target);
            __builtin_prefetch(&id_tbl[r], 0, 1);
            buf[n++] = r;
        } else {
            __builtin_prefetch(&id_tbl[target], 0, 1);
            buf[n++] = target;
        }
        if (n == 64) flush();
    }
    inline void flush() {
        for (int i = 0; i < n; i++) acc += in[id_tbl[buf[i]]];
        n = 0;
    }
};

template<bool USE_RANK, typename T, typename AccT>
static inline void dfs_buf(
    uint32_t ru, uint32_t fv, uint32_t full,
    const uint32_t* nb_mask, bool comp, LeafBuf<USE_RANK, T, AccT>& lb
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
        dfs_buf(ru, fv ^ b1, full, nb_mask, comp, lb);
        dfs_buf(ru, fv ^ b2, full, nb_mask, comp, lb);
        if (best_cand) dfs_buf(ru, fv ^ best_cand, full, nb_mask, comp, lb);
        return;
    }
    lb.push(comp ? fv : (full ^ fv));
}

// Fast exact u128 string
static string u128_str(unsigned __int128 x) {
    if (x == 0) return "0";
    string s;
    while (x > 0) { s.push_back('0' + int(x % 10)); x /= 10; }
    reverse(s.begin(), s.end());
    return s;
}

template<bool USE_RANK>
int run_mode(int a, int b, int d, int sec, int iters, const string& cert_path, int scale_bits) {
    Lattice L(a, b, d);
    int N = L.N;
    if (!L.is_simple()) { cerr << "Lattice not simple!\n"; return 1; }
    uint32_t S = 1u << N, full = S - 1;

    auto t0 = chrono::steady_clock::now();
    size_t tbl_sz = USE_RANK ? (size_t)BINOM[N][sec] : (size_t)S;
    vector<uint32_t> id_tbl(tbl_sz, UINT32_MAX);
    vector<uint32_t> orbs;

    if (sec == 0) {
        orbs.push_back(0);
        id_tbl[0] = 0;
    } else {
        uint32_t m = (1u << sec) - 1;
        uint32_t idx = 0;
        while (m < S && m != 0) {
            uint32_t key = USE_RANK ? idx : m;
            if (id_tbl[key] == UINT32_MAX) {
                uint32_t oid = orbs.size();
                orbs.push_back(m);
                for (const auto& p : L.all_perms) {
                    uint32_t pm = L.permute_mask(m, p);
                    uint32_t pkey = USE_RANK ? comb_rank(pm) : pm;
                    id_tbl[pkey] = oid;
                }
            }
            uint32_t c = m & -m, r = m + c;
            if (r == 0 || r >= S) break;
            m = (((r ^ m) >> 2) / c) | r;
            idx++;
        }
    }
    int M = orbs.size();
    bool is_mid_even = (N % 2 == 0 && sec == N / 2);
    cout << "Lattice ("<<a<<","<<b<<","<<d<<") N="<<N<<" |K|="<<L.n_sym<<" |G|="<<L.all_perms.size()
         <<" sec="<<sec<<" |S|="<<M<<" mid_even="<<is_mid_even<<" rank="<<USE_RANK
         <<" tbl="<<(tbl_sz*4/1048576)<<"MB orb_t="<<fixed<<setprecision(2)
         <<chrono::duration<double>(chrono::steady_clock::now()-t0).count()<<"s" << endl;

    vector<double> ve(M, 1.0), vo(M, 1.0), vn(M, 0.0);
    double lam_est = 1.0;
    auto tm0 = chrono::steady_clock::now();
    if (is_mid_even) {
        for (int it = 0; it < iters; it++) {
            #pragma omp parallel for schedule(dynamic, 64)
            for (int r = 0; r < M; r++) {
                LeafBuf<USE_RANK, double, double> lb;
                lb.id_tbl = id_tbl.data(); lb.in = ve.data();
                dfs_buf(orbs[r], full, full, L.nb_mask, true, lb);
                lb.flush();
                vn[r] = lb.acc;
            }
            double mx = 0, mn = 1e300, mxv = 0;
            for (int r = 0; r < M; r++) {
                double rat = vn[r] / ve[r];
                if (rat > mx) mx = rat;
                if (rat < mn) mn = rat;
                if (vn[r] > mxv) mxv = vn[r];
            }
            lam_est = mx;
            cout << "  it="<<it<<" lower="<<fixed<<setprecision(10)<<log(mn)/N
                 <<" upper="<<log(mx)/N<<" gap="<<scientific<<setprecision(2)<<(log(mx)-log(mn))/N
                 <<" t="<<fixed<<setprecision(2)<<chrono::duration<double>(chrono::steady_clock::now()-tm0).count()<<"s" << endl;
            for (int r = 0; r < M; r++) ve[r] = vn[r] / mxv;
        }
    } else {
        for (int it = 0; it < iters; it++) {
            #pragma omp parallel for schedule(dynamic, 64)
            for (int r = 0; r < M; r++) {
                LeafBuf<USE_RANK, double, double> lb;
                lb.id_tbl = id_tbl.data(); lb.in = ve.data();
                dfs_buf(full ^ orbs[r], full, full, L.nb_mask, true, lb);
                lb.flush();
                vo[r] = lb.acc;
            }
            double mx_y = 0;
            for (int r = 0; r < M; r++) if (vo[r] > mx_y) mx_y = vo[r];
            for (int r = 0; r < M; r++) vo[r] /= mx_y;
            #pragma omp parallel for schedule(dynamic, 64)
            for (int r = 0; r < M; r++) {
                LeafBuf<USE_RANK, double, double> lb;
                lb.id_tbl = id_tbl.data(); lb.in = vo.data();
                dfs_buf(orbs[r], full, full, L.nb_mask, false, lb);
                lb.flush();
                vn[r] = lb.acc;
            }
            double mx = 0, mn = 1e300, mxv = 0;
            for (int r = 0; r < M; r++) {
                double rat = (vn[r] * mx_y) / ve[r];
                if (rat > mx) mx = rat;
                if (rat < mn) mn = rat;
                if (vn[r] > mxv) mxv = vn[r];
            }
            lam_est = sqrt(mx);
            cout << "  it="<<it<<" lower="<<fixed<<setprecision(10)<<log(mn)/(2.0*N)
                 <<" upper="<<log(mx)/(2.0*N)<<" gap="<<scientific<<setprecision(2)<<(log(mx)-log(mn))/(2.0*N)
                 <<" t="<<fixed<<setprecision(2)<<chrono::duration<double>(chrono::steady_clock::now()-tm0).count()<<"s" << endl;
            for (int r = 0; r < M; r++) ve[r] = vn[r] / mxv;
        }
        #pragma omp parallel for schedule(dynamic, 64)
        for (int r = 0; r < M; r++) {
            LeafBuf<USE_RANK, double, double> lb;
            lb.id_tbl = id_tbl.data(); lb.in = ve.data();
            dfs_buf(full ^ orbs[r], full, full, L.nb_mask, true, lb);
            lb.flush();
            vo[r] = lb.acc / lam_est;
        }
    }

    if (cert_path == "NOCERT") return 0;

    // Quantize & exact __uint128_t Collatz-Wielandt check
    double global_max = 0, global_min = 1e300;
    for (int r = 0; r < M; r++) {
        global_max = max(global_max, ve[r]);
        global_min = min(global_min, ve[r]);
        if (!is_mid_even) {
            global_max = max(global_max, vo[r]);
            global_min = min(global_min, vo[r]);
        }
    }
    double scale = ldexp(1.0, scale_bits) / global_max;
    vector<uint64_t> vm(M), vp(M);
    for (int r = 0; r < M; r++) {
        vm[r] = max<uint64_t>(1, (uint64_t)llround(ve[r] * scale));
        if (!is_mid_even) vp[r] = max<uint64_t>(1, (uint64_t)llround(vo[r] * scale));
    }

    unsigned __int128 bx_num = 0, bx_den = 1, by_num = 0, by_den = 1;
    int bx_r = -1, by_r = -1;
    if (is_mid_even) {
        vector<unsigned __int128> out(M);
        #pragma omp parallel for schedule(dynamic, 64)
        for (int r = 0; r < M; r++) {
            LeafBuf<USE_RANK, uint64_t, unsigned __int128> lb;
            lb.id_tbl = id_tbl.data(); lb.in = vm.data();
            dfs_buf(orbs[r], full, full, L.nb_mask, true, lb);
            lb.flush();
            out[r] = lb.acc;
        }
        for (int r = 0; r < M; r++) {
            if (bx_r == -1 || out[r] * (unsigned __int128)bx_den > bx_num * (unsigned __int128)vm[r]) {
                bx_num = out[r]; bx_den = vm[r]; bx_r = r;
            }
        }
        cout << "CERT_EXACT_MID ("<<a<<","<<b<<","<<d<<") sec="<<sec
             <<" num="<<u128_str(bx_num)<<" den="<<u128_str(bx_den)
             <<" bound~"<<fixed<<setprecision(10)<<log((long double)bx_num / (long double)bx_den) / N
             <<" dyn="<<setprecision(2)<<(global_max/global_min) << endl;
    } else {
        vector<unsigned __int128> oy(M), ox(M);
        #pragma omp parallel for schedule(dynamic, 64)
        for (int r = 0; r < M; r++) {
            LeafBuf<USE_RANK, uint64_t, unsigned __int128> lb;
            lb.id_tbl = id_tbl.data(); lb.in = vm.data();
            dfs_buf(full ^ orbs[r], full, full, L.nb_mask, true, lb);
            lb.flush();
            oy[r] = lb.acc;
        }
        #pragma omp parallel for schedule(dynamic, 64)
        for (int r = 0; r < M; r++) {
            LeafBuf<USE_RANK, uint64_t, unsigned __int128> lb;
            lb.id_tbl = id_tbl.data(); lb.in = vp.data();
            dfs_buf(orbs[r], full, full, L.nb_mask, false, lb);
            lb.flush();
            ox[r] = lb.acc;
        }
        for (int r = 0; r < M; r++) {
            if (by_r == -1 || oy[r] * (unsigned __int128)by_den > by_num * (unsigned __int128)vp[r]) {
                by_num = oy[r]; by_den = vp[r]; by_r = r;
            }
            if (bx_r == -1 || ox[r] * (unsigned __int128)bx_den > bx_num * (unsigned __int128)vm[r]) {
                bx_num = ox[r]; bx_den = vm[r]; bx_r = r;
            }
        }
        long double bd = (log((long double)bx_num / (long double)bx_den) + log((long double)by_num / (long double)by_den)) / (2.0L * N);
        cout << "CERT_EXACT_BIP ("<<a<<","<<b<<","<<d<<") sec="<<sec
             <<" x_num="<<u128_str(bx_num)<<" x_den="<<u128_str(bx_den)
             <<" y_num="<<u128_str(by_num)<<" y_den="<<u128_str(by_den)
             <<" bound~"<<fixed<<setprecision(10)<<bd
             <<" dyn="<<setprecision(2)<<(global_max/global_min) << endl;
    }

    if (!cert_path.empty()) {
        ofstream f(cert_path, ios::binary);
        f.write("DC3L", 4);
        uint32_t hdr[7] = {(uint32_t)a, (uint32_t)b, (uint32_t)d, (uint32_t)sec, (uint32_t)M, (uint32_t)is_mid_even, (uint32_t)scale_bits};
        f.write((char*)hdr, sizeof(hdr));
        f.write((char*)vm.data(), M * sizeof(uint64_t));
        if (!is_mid_even) f.write((char*)vp.data(), M * sizeof(uint64_t));
        cout << "Wrote " << cert_path << " (" << f.tellp() << " bytes)" << endl;
    }
    return 0;
}

int main(int argc, char** argv) {
    init_binom();
    int a = atoi(argv[1]), b = atoi(argv[2]), d = atoi(argv[3]);
    int sec = atoi(argv[4]), iters = atoi(argv[5]);
    string cert_path = (argc > 6 ? argv[6] : "");
    int scale_bits = (argc > 7 ? atoi(argv[7]) : 40);
    bool use_rank = (argc > 8 ? atoi(argv[8]) != 0 : (a * d >= 27));
    if (use_rank) return run_mode<true>(a, b, d, sec, iters, cert_path, scale_bits);
    else return run_mode<false>(a, b, d, sec, iters, cert_path, scale_bits);
}
