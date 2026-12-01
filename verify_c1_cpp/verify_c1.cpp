#include <algorithm>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <omp.h>

#pragma STDC FENV_ACCESS ON

// Hardware IEEE-754 directed-rounding interval arithmetic (threads maintain FE_UPWARD).
// With FE_UPWARD active:
//   fl_up(x) = x  (rounded toward +inf)
//   fl_down(x) = -fl_up(-x) (rounded toward -inf)

__attribute__((noinline)) static double up_add(double a, double b) { return a + b; }
__attribute__((noinline)) static double up_sub(double a, double b) { return a - b; }
__attribute__((noinline)) static double up_mul(double a, double b) { return a * b; }
__attribute__((noinline)) static double up_div(double a, double b) { return a / b; }
__attribute__((noinline)) static double up_sqrt(double a) { return std::sqrt(a); }

static inline double up_pow(double x, int n) {
    // Assumes x >= 0; monotonic under FE_UPWARD.
    double r = 1.0;
    for (int i = 0; i < n; ++i) r = up_mul(r, x);
    return r;
}

static inline double dn_add(double a, double b) { return -up_add(-a, -b); }
static inline double dn_sub(double a, double b) { return -up_sub(-a, -b); }
static inline double dn_mul(double a, double b) { return -up_mul(-a, b); }
static inline double dn_div(double a, double b) { return -up_div(-a, b); }
static inline double dn_sqrt(double a) {
    if (a <= 0.0) return 0.0;
    double r = up_sqrt(a);
    // Since hardware sqrt is correctly rounded (<= 1 ulp error above exact under FE_UPWARD),
    // nextafter(r, 0.0) is strictly <= exact sqrt(a) whenever up_mul(r,r) > a;
    // using nextafter unconditionally if r*r > a guarantees tightest sound lower bound.
    return (up_mul(r, r) > a || dn_mul(r, r) > a) ? std::nextafter(r, 0.0) : r;
}

struct Ival {
    double lo;
    double hi;

    static Ival exact(double x) { return {x, x}; }
    static Ival from_int64(int64_t x) {
        double d = static_cast<double>(x);
        if (static_cast<int64_t>(d) == x) return {d, d};
        // Handle edge cases > 2^53 cleanly
        return {std::nextafter(d, -INFINITY), std::nextafter(d, INFINITY)};
    }
    static Ival from_frac(int64_t num, int64_t den) {
        if (den == 0) throw std::runtime_error("Ival::from_frac division by zero");
        if (den < 0) { num = -num; den = -den; }
        double nd = static_cast<double>(num);
        double dd = static_cast<double>(den);
        if (static_cast<int64_t>(nd) != num || static_cast<int64_t>(dd) != den) {
            throw std::runtime_error("Ival::from_frac integer not exactly representable in double");
        }
        return {dn_div(nd, dd), up_div(nd, dd)};
    }

    Ival operator-() const { return {-hi, -lo}; }
    Ival operator+(const Ival& o) const { return {dn_add(lo, o.lo), up_add(hi, o.hi)}; }
    Ival operator-(const Ival& o) const { return {dn_sub(lo, o.hi), up_sub(hi, o.lo)}; }
    Ival operator*(const Ival& o) const {
        double p1_lo = dn_mul(lo, o.lo), p1_hi = up_mul(lo, o.lo);
        double p2_lo = dn_mul(lo, o.hi), p2_hi = up_mul(lo, o.hi);
        double p3_lo = dn_mul(hi, o.lo), p3_hi = up_mul(hi, o.lo);
        double p4_lo = dn_mul(hi, o.hi), p4_hi = up_mul(hi, o.hi);
        return {
            std::min({p1_lo, p2_lo, p3_lo, p4_lo}),
            std::max({p1_hi, p2_hi, p3_hi, p4_hi})
        };
    }
    Ival operator/(const Ival& o) const {
        if (o.lo <= 0.0 && o.hi >= 0.0) throw std::runtime_error("Ival division by interval containing 0");
        double inv_lo = dn_div(1.0, o.hi);
        double inv_hi = up_div(1.0, o.lo);
        return (*this) * Ival{inv_lo, inv_hi};
    }
    double abs_max() const { return std::max(std::abs(lo), std::abs(hi)); }
    Ival abs_ival() const {
        if (lo >= 0.0) return *this;
        if (hi <= 0.0) return -(*this);
        return {0.0, std::max(-lo, hi)};
    }
    double mid() const { return 0.5 * (lo + hi); }
};

static inline Ival iv_sqrt(const Ival& x) {
    if (x.lo < 0.0) throw std::runtime_error("iv_sqrt of negative interval");
    return {dn_sqrt(x.lo), up_sqrt(x.hi)};
}

// Compute tight interval enclosure of pi using Machin's formula:
// pi = 16*atan(1/5) - 4*atan(1/239) via exact Taylor series in Ival.
static Ival iv_atan_unit_frac(int q) {
    // atan(1/q) = sum_{n=0}^{N-1} (-1)^n / ((2n+1) * q^{2n+1}) + remainder bounded by 1/((2N+1)*q^{2N+1})
    Ival inv_q = Ival::from_frac(1, q);
    Ival inv_q2 = inv_q * inv_q;
    Ival pow_q = inv_q;
    Ival sum = Ival::exact(0.0);
    const int N = 16;
    for (int n = 0; n < N; ++n) {
        Ival term = pow_q / Ival::exact(static_cast<double>(2 * n + 1));
        if (n % 2 == 0) sum = sum + term;
        else sum = sum - term;
        pow_q = pow_q * inv_q2;
    }
    Ival rem = pow_q / Ival::exact(static_cast<double>(2 * N + 1));
    return {dn_sub(sum.lo, rem.hi), up_add(sum.hi, rem.hi)};
}

static Ival compute_iv_pi() {
    Ival a1 = iv_atan_unit_frac(5);
    Ival a2 = iv_atan_unit_frac(239);
    return Ival::exact(16.0) * a1 - Ival::exact(4.0) * a2;
}

static void iv_cos_sin_taylor_small(const Ival& u, Ival& c_out, Ival& s_out) {
    // Assumes |u| <= pi/4 < 0.79; degree-18/19 Taylor enclosure with rigorous Lagrange remainder.
    Ival u2 = u * u;
    Ival c_sum = Ival::exact(1.0);
    Ival c_term = Ival::exact(1.0);
    for (int n = 1; n <= 9; ++n) {
        c_term = c_term * u2 / Ival::exact(static_cast<double>((2 * n - 1) * (2 * n)));
        if (n % 2 == 1) c_sum = c_sum - c_term;
        else c_sum = c_sum + c_term;
    }
    // |cos rem| <= |u|^20 / 20!, where 20! = 2432902008176640000 > 2.43290200817663e18
    double umax = u.abs_max();
    double c_rem = up_mul(up_div(up_pow(umax, 20), 2.43290200817663e18), 1.01);
    c_out = {std::max(-1.0, dn_sub(c_sum.lo, c_rem)), std::min(1.0, up_add(c_sum.hi, c_rem))};

    Ival s_sum = u;
    Ival s_term = u;
    for (int n = 1; n <= 9; ++n) {
        s_term = s_term * u2 / Ival::exact(static_cast<double>((2 * n) * (2 * n + 1)));
        if (n % 2 == 1) s_sum = s_sum - s_term;
        else s_sum = s_sum + s_term;
    }
    // |sin rem| <= |u|^21 / 21!, where 21! = 51090942171709440000 > 5.10909421717094e19
    double s_rem = up_mul(up_div(up_pow(umax, 21), 5.10909421717094e19), 1.01);
    s_out = {std::max(-1.0, dn_sub(s_sum.lo, s_rem)), std::min(1.0, up_add(s_sum.hi, s_rem))};
}

// Compute cos(2*pi*k*(p/q)) and sin(2*pi*k*(p/q)) with exact range reduction modulo pi/2.
static void iv_cos_sin_rational_2pik(const Ival& iv_pi, int64_t k, int64_t p, int64_t q, Ival& c_out, Ival& s_out) {
    if (q < 0) { p = -p; q = -q; }
    // 2*pi*k*(p/q) = (pi/2) * (4*k*p / q)
    __int128 num = static_cast<__int128>(4) * k * p;
    __int128 den = q;
    // Nearest integer m = round(num / den)
    __int128 m;
    if (num >= 0) m = (num + den / 2) / den;
    else m = -((-num + den / 2) / den);
    __int128 rem = num - m * den; // |rem| <= den/2 => |rem / den| <= 1/2
    // u = (pi / 2) * (rem / den) => |u| <= pi / 4? Actually |rem/den| <= 1/2 => |u| <= pi/4! No: pi/2 * 1/2 = pi/4? Wait:
    // If den is even, den/2 => |rem| <= den/2 => |u| <= pi/4 = 0.7854. Let's use pi/4 * ... no wait, for |u| <= 0.7854 degree 20 Taylor is STILL < 0.79^20 / 2.4e18 = 3.6e-21!
    Ival u = (iv_pi * Ival::exact(0.5)) * Ival::from_frac(static_cast<int64_t>(rem), static_cast<int64_t>(den));
    Ival cu, su;
    iv_cos_sin_taylor_small(u, cu, su);
    int quad = static_cast<int>(((m % 4) + 4) % 4);
    if (quad == 0) { c_out = cu; s_out = su; }
    else if (quad == 1) { c_out = -su; s_out = cu; }
    else if (quad == 2) { c_out = -cu; s_out = -su; }
    else { c_out = su; s_out = -cu; }
}

struct Rat {
    int64_t n, d;
    bool operator==(const Rat& o) const {
        return static_cast<__int128>(n) * o.d == static_cast<__int128>(o.n) * d;
    }
    bool operator<(const Rat& o) const {
        __int128 lhs = static_cast<__int128>(n) * o.d;
        __int128 rhs = static_cast<__int128>(o.n) * d;
        return lhs < rhs;
    }
    Ival to_iv() const { return Ival::from_frac(n, d); }
};

struct CertNode {
    bool is_leaf = false;
    std::vector<std::pair<Rat, Rat>> box;
    int32_t split_k = 0;
    Rat mid{0, 1};
    int left_idx = -1, right_idx = -1;

    bool is_infeasible = false;
    int32_t K = 0, d = 0, K_f = 0, L_b = 0;
    bool use_var2 = false, use_Th = false, use_Mb_core = false;
    double dual_safe_py = 0.0;
    std::vector<double> z_proj;
};

static void read_exact(std::ifstream& in, void* dst, std::streamsize nbytes, const char* what) {
    if (nbytes < 0) throw std::runtime_error(std::string("Negative read size for ") + what);
    if (nbytes == 0) return;
    in.read(reinterpret_cast<char*>(dst), nbytes);
    if (!in || in.gcount() != nbytes) {
        throw std::runtime_error(std::string("Truncated or failed binary read at ") + what);
    }
}

static CertNode read_node(std::ifstream& in, int n_bk, int max_nodes, std::vector<CertNode>& nodes) {
    if (static_cast<int>(nodes.size()) >= max_nodes) {
        throw std::runtime_error("Certificate node count exceeds declared header n_nodes");
    }
    CertNode nd;
    uint8_t is_leaf = 0;
    read_exact(in, &is_leaf, 1, "node.is_leaf");
    if (is_leaf > 1) throw std::runtime_error("Invalid node.is_leaf flag");
    nd.is_leaf = (is_leaf != 0);
    nd.box.resize(n_bk);
    for (int i = 0; i < n_bk; ++i) {
        int64_t buf[4];
        read_exact(in, buf, sizeof(buf), "node.box");
        if (buf[1] <= 0 || buf[3] <= 0) throw std::runtime_error("Invalid rational denominator");
        nd.box[i] = {Rat{buf[0], buf[1]}, Rat{buf[2], buf[3]}};
    }
    int my_idx = static_cast<int>(nodes.size());
    nodes.push_back(nd);
    if (!nd.is_leaf) {
        int32_t sk = 0;
        int64_t mn = 0, md = 1;
        read_exact(in, &sk, 4, "split_k");
        read_exact(in, &mn, 8, "mid_num");
        read_exact(in, &md, 8, "mid_den");
        if (md <= 0) throw std::runtime_error("Invalid split midpoint denominator");
        nodes[my_idx].split_k = sk;
        nodes[my_idx].mid = Rat{mn, md};
        int lidx = static_cast<int>(nodes.size());
        read_node(in, n_bk, max_nodes, nodes);
        int ridx = static_cast<int>(nodes.size());
        read_node(in, n_bk, max_nodes, nodes);
        nodes[my_idx].left_idx = lidx;
        nodes[my_idx].right_idx = ridx;
    } else {
        uint8_t is_inf = 0, uv2 = 0, uth = 0, umb = 0;
        int32_t K = 0, d = 0, Kf = 0, Lb = 0, zlen = 0;
        double dsafe = 0.0;
        read_exact(in, &is_inf, 1, "leaf.is_infeasible");
        read_exact(in, &K, 4, "leaf.K");
        read_exact(in, &d, 4, "leaf.d");
        read_exact(in, &Kf, 4, "leaf.K_f");
        read_exact(in, &uv2, 1, "leaf.use_var2");
        read_exact(in, &uth, 1, "leaf.use_Th");
        read_exact(in, &Lb, 4, "leaf.L_b");
        read_exact(in, &umb, 1, "leaf.use_Mb_core");
        read_exact(in, &dsafe, 8, "leaf.dual_safe");
        read_exact(in, &zlen, 4, "leaf.zlen");
        if (is_inf > 1) throw std::runtime_error("Invalid leaf.is_infeasible flag");
        if (zlen < 0 || zlen > 10000000) throw std::runtime_error("Invalid leaf.zlen");
        nodes[my_idx].is_infeasible = (is_inf != 0);
        nodes[my_idx].K = K;
        nodes[my_idx].d = d;
        nodes[my_idx].K_f = Kf;
        nodes[my_idx].use_var2 = (uv2 != 0);
        nodes[my_idx].use_Th = (uth != 0);
        nodes[my_idx].L_b = Lb;
        nodes[my_idx].use_Mb_core = (umb != 0);
        nodes[my_idx].dual_safe_py = dsafe;
        nodes[my_idx].z_proj.resize(zlen);
        read_exact(in, nodes[my_idx].z_proj.data(), static_cast<std::streamsize>(zlen) * sizeof(double), "leaf.z_proj");
    }
    return nodes[my_idx];
}

struct SparseRow {
    std::vector<std::pair<int, Ival>> terms;
    Ival rhs;
};

struct BaseModel {
    int K, d, K_f, L_b;
    bool use_var2, use_Th, use_Mb_core;
    int idx_Omega, p0, a0, b0, u0, z0, w0, v0, n_vars;
    std::map<std::pair<int, int>, int> mb_idx;
    Ival X_bound;
    std::vector<SparseRow> rows;
    std::vector<std::pair<int, int>> specs; // (0=zero, 1=nonneg, 2=soc, 3=psd), size
};

static int64_t floor_div_int(int64_t num, int64_t den) {
    // den > 0
    if (num >= 0) return num / den;
    return -((-num + den - 1) / den);
}
static int64_t ceil_div_int(int64_t num, int64_t den) {
    // den > 0
    if (num >= 0) return (num + den - 1) / den;
    return -((-num) / den);
}

static void iv_cos_sin_extrema(const Ival& iv_pi, int k, int d, int j,
                                Ival& c_lo, Ival& c_hi, Ival& s_lo, Ival& s_hi) {
    // I_j = [-1/4 + j/(2d), -1/4 + (j+1)/(2d)] = [(-d + 2j)/(4d), (-d + 2j + 2)/(4d)]
    int64_t den = 4LL * d;
    int64_t a_n = -d + 2LL * j;
    int64_t b_n = a_n + 2;

    std::vector<std::pair<int64_t, int64_t>> pts_c = {{a_n, den}, {b_n, den}};
    // 2*k*a = 2*k*a_n / den
    int64_t m_lo_c = ceil_div_int(2LL * k * a_n, den);
    int64_t m_hi_c = floor_div_int(2LL * k * b_n, den);
    for (int64_t m = m_lo_c; m <= m_hi_c; ++m) {
        pts_c.push_back({m, 2LL * k});
    }

    std::vector<std::pair<int64_t, int64_t>> pts_s = {{a_n, den}, {b_n, den}};
    // 2*k*a - 1/2 = (4*k*a_n - den) / (2*den)
    int64_t m_lo_s = ceil_div_int(4LL * k * a_n - den, 2LL * den);
    int64_t m_hi_s = floor_div_int(4LL * k * b_n - den, 2LL * den);
    for (int64_t m = m_lo_s; m <= m_hi_s; ++m) {
        pts_s.push_back({2LL * m + 1, 4LL * k});
    }

    c_lo = {INFINITY, INFINITY}; c_hi = {-INFINITY, -INFINITY};
    for (auto [pn, pd] : pts_c) {
        Ival c, s;
        iv_cos_sin_rational_2pik(iv_pi, k, pn, pd, c, s);
        c_lo.lo = std::min(c_lo.lo, c.lo); c_lo.hi = std::min(c_lo.hi, c.hi);
        c_hi.lo = std::max(c_hi.lo, c.lo); c_hi.hi = std::max(c_hi.hi, c.hi);
    }
    s_lo = {INFINITY, INFINITY}; s_hi = {-INFINITY, -INFINITY};
    for (auto [pn, pd] : pts_s) {
        Ival c, s;
        iv_cos_sin_rational_2pik(iv_pi, k, pn, pd, c, s);
        s_lo.lo = std::min(s_lo.lo, s.lo); s_lo.hi = std::min(s_lo.hi, s.hi);
        s_hi.lo = std::max(s_hi.lo, s.lo); s_hi.hi = std::max(s_hi.hi, s.hi);
    }
}

static void append_row(std::vector<SparseRow>& rows, const Ival& rhs_const,
                       const std::vector<std::pair<int, Ival>>& terms) {
    std::map<int, Ival> acc;
    Ival c0 = rhs_const;
    for (const auto& [vi, cf] : terms) {
        if (vi < 0) c0 = c0 + cf;
        else {
            auto it = acc.find(vi);
            if (it == acc.end()) acc.emplace(vi, cf);
            else it->second = it->second + cf;
        }
    }
    SparseRow sr;
    sr.rhs = c0;
    for (const auto& [vi, cf] : acc) {
        if (cf.lo != 0.0 || cf.hi != 0.0) sr.terms.push_back({vi, -cf});
    }
    rows.push_back(std::move(sr));
}

template <typename Fn>
static void append_psd_real(std::vector<SparseRow>& rows, int n, const Ival& s2, Fn&& fn) {
    Ival one = Ival::exact(1.0);
    for (int s = 0; s < n; ++s) {
        for (int r = 0; r <= s; ++r) {
            Ival sc = (r == s) ? one : s2;
            std::vector<std::pair<int, Ival>> raw = fn(r, s);
            std::vector<std::pair<int, Ival>> scaled;
            scaled.reserve(raw.size());
            for (const auto& [vi, cf] : raw) scaled.push_back({vi, cf * sc});
            append_row(rows, Ival::exact(0.0), scaled);
        }
    }
}

template <typename Fn>
static void append_psd_herm(std::vector<SparseRow>& rows, int n, const Ival& s2, Fn&& fn) {
    append_psd_real(rows, 2 * n, s2, [&](int R, int S) {
        if (R < n && S < n) return fn(R, S).first;
        if (R >= n && S >= n) return fn(R - n, S - n).first;
        auto im = fn(R, S - n).second;
        for (auto& kv : im) kv.second = -kv.second;
        return im;
    });
}

static BaseModel build_base_model(int K, int d, int K_f, bool use_var2, bool use_Th, int L_b, bool use_Mb_core,
                                  const Ival& iv_pi, const Ival& iv_s2) {
    if (!(K >= 4 && d >= 8 && d % 2 == 0 && 2 <= K_f && K_f <= K)) {
        throw std::runtime_error("Invalid (K, d, K_f) parameters in BaseModel");
    }
    if (use_Mb_core && !(1 <= L_b && 2 * L_b <= K)) {
        throw std::runtime_error("Covariance block C_b requires 1 <= L_b and 2*L_b <= K");
    }
    BaseModel m;
    m.K = K; m.d = d; m.K_f = K_f; m.use_var2 = use_var2; m.use_Th = use_Th; m.L_b = L_b; m.use_Mb_core = use_Mb_core;
    m.idx_Omega = 0;
    m.p0 = 1;
    int cur = 1 + d;
    m.a0 = cur; cur += K;
    m.b0 = cur; cur += K;
    m.u0 = cur; cur += K;
    m.z0 = cur; cur += K;
    m.w0 = cur; cur += K;
    m.v0 = cur; cur += K;
    if (use_Mb_core) {
        for (int j = 1; j <= L_b; ++j)
            for (int k = j + 1; k <= L_b; ++k)
                m.mb_idx[{j, k}] = cur++;
    }
    m.n_vars = cur;
    // Tighter proved a-priori l1 bound X'(K, L_b) = 3 + 4*K + C(L_b, 2):
    //   |a_k|+|b_k|+u_k+z_k+|w_k|+v_k <= sqrt(2) + 1 + 1/2 + 1 < 4 per mode.
    m.X_bound = Ival::exact(static_cast<double>(2 + 1 + 4 * K + static_cast<int>(m.mb_idx.size())));

    Ival one = Ival::exact(1.0), half = Ival::exact(0.5), two = Ival::exact(2.0);
    // 1. ZeroCone(1)
    {
        std::vector<std::pair<int, Ival>> t;
        for (int j = 0; j < d; ++j) t.push_back({m.p0 + j, one});
        append_row(m.rows, Ival::exact(-1.0), t);
        m.specs.push_back({0, 1});
    }
    // 2. Nonneg
    int nn0 = static_cast<int>(m.rows.size());
    for (int j = 0; j < d; ++j) append_row(m.rows, Ival::exact(0.0), {{m.p0 + j, one}});
    append_row(m.rows, Ival::exact(0.0), {{m.idx_Omega, one}});
    append_row(m.rows, two, {{m.idx_Omega, -one}});
    for (int k = 0; k < K; ++k) {
        append_row(m.rows, Ival::exact(0.0), {{m.u0 + k, one}});
        append_row(m.rows, Ival::exact(0.0), {{m.z0 + k, one}});
        append_row(m.rows, one, {{m.u0 + k, -one}, {m.z0 + k, -one}});
        append_row(m.rows, Ival::exact(0.0), {{m.v0 + k, one}});
        append_row(m.rows, one, {{m.v0 + k, -one}});
    }
    append_row(m.rows, Ival::exact(0.0), {{m.b0, one}});
    append_row(m.rows, Ival::exact(0.0), {{m.b0, one}, {m.z0, -one}});
    append_row(m.rows, Ival::exact(0.0), {{m.a0, one}, {m.u0, -one}});
    {
        std::vector<std::pair<int, Ival>> t = {{m.idx_Omega, one}};
        for (int k = 0; k < K; ++k) t.push_back({m.v0 + k, Ival::exact(-2.0)});
        append_row(m.rows, Ival::exact(-1.0), t);
    }

    std::vector<std::vector<Ival>> Clo(K, std::vector<Ival>(d)), Chi(K, std::vector<Ival>(d));
    std::vector<std::vector<Ival>> Slo(K, std::vector<Ival>(d)), Shi(K, std::vector<Ival>(d));
    for (int k = 1; k <= K; ++k)
        for (int j = 0; j < d; ++j)
            iv_cos_sin_extrema(iv_pi, k, d, j, Clo[k - 1][j], Chi[k - 1][j], Slo[k - 1][j], Shi[k - 1][j]);

    auto add_env = [&](int vbase, int vsgn, const std::vector<std::vector<Ival>>& mat, int psgn) {
        for (int k = 0; k < K; ++k) {
            std::vector<std::pair<int, Ival>> t = {{vbase + k, Ival::exact(static_cast<double>(vsgn))}};
            Ival ps = Ival::exact(static_cast<double>(psgn));
            for (int j = 0; j < d; ++j) t.push_back({m.p0 + j, ps * mat[k][j]});
            append_row(m.rows, Ival::exact(0.0), t);
        }
    };
    add_env(m.a0, 1, Clo, -1);
    add_env(m.a0, -1, Chi, 1);
    add_env(m.b0, 1, Slo, -1);
    add_env(m.b0, -1, Shi, 1);
    m.specs.push_back({1, static_cast<int>(m.rows.size()) - nn0});

    // 3. SOC3
    for (int k = 0; k < K; ++k) {
        append_row(m.rows, one, {{m.v0 + k, one}});
        append_row(m.rows, one, {{m.v0 + k, -one}});
        append_row(m.rows, Ival::exact(0.0), {{m.u0 + k, two}, {m.z0 + k, two}});
        m.specs.push_back({2, 3});
    }

    // 4. 3x3 & 2x2 PSD
    for (int k = 0; k < K; ++k) {
        append_psd_real(m.rows, 3, iv_s2, [&](int r, int s) -> std::vector<std::pair<int, Ival>> {
            if (r == 0 && s == 0) return {{-1, one}};
            if (r == 0 && s == 1) return {{m.a0 + k, one}};
            if (r == 0 && s == 2) return {{m.b0 + k, one}};
            if (r == 1 && s == 1) return {{m.u0 + k, one}};
            if (r == 1 && s == 2) return {{m.w0 + k, one}};
            return {{m.z0 + k, one}};
        });
        m.specs.push_back({3, 3});
        if (use_var2 && 2 * (k + 1) <= K) {
            int a2i = m.a0 + (2 * k + 1), b2i = m.b0 + (2 * k + 1);
            append_psd_real(m.rows, 2, iv_s2, [&](int r, int s) -> std::vector<std::pair<int, Ival>> {
                if (r == 0 && s == 0) return {{-1, half}, {a2i, half}, {m.u0 + k, -one}};
                if (r == 0 && s == 1) return {{b2i, half}, {m.w0 + k, -one}};
                return {{-1, half}, {a2i, -half}, {m.z0 + k, -one}};
            });
            m.specs.push_back({3, 2});
        }
    }

    // 5. Mb & Cb - Mb
    if (use_Mb_core) {
        auto mb_var = [&](int r, int s) -> std::vector<std::pair<int, Ival>> {
            if (r == 0 && s == 0) return {{-1, one}};
            if (r == 0) return {{m.b0 + s - 1, one}};
            if (r == s) return {{m.z0 + r - 1, one}};
            return {{m.mb_idx.at({r, s}), one}};
        };
        append_psd_real(m.rows, L_b + 1, iv_s2, mb_var);
        m.specs.push_back({3, L_b + 1});
        append_psd_real(m.rows, L_b, iv_s2, [&](int r, int s) {
            int j = r + 1, k = s + 1;
            if (j + k > K || std::abs(j - k) > K) {
                throw std::runtime_error("Cb index out of range");
            }
            std::vector<std::pair<int, Ival>> t;
            if (j == k) t.push_back({-1, half});
            else t.push_back({m.a0 + std::abs(j - k) - 1, half});
            t.push_back({m.a0 + (j + k) - 1, -half});
            for (auto& kv : mb_var(j, k)) t.push_back({kv.first, -kv.second});
            return t;
        });
        m.specs.push_back({3, L_b});
    }

    auto fh = [&](int lag) {
        std::pair<std::vector<std::pair<int, Ival>>, std::vector<std::pair<int, Ival>>> res;
        if (lag == 0) { res.first.push_back({-1, one}); return res; }
        int al = std::abs(lag);
        double sgn = (lag > 0) ? -1.0 : 1.0;
        res.first.push_back({m.a0 + al - 1, one});
        res.second.push_back({m.b0 + al - 1, Ival::exact(sgn)});
        return res;
    };
    auto gh = [&](int lag) {
        std::pair<std::vector<std::pair<int, Ival>>, std::vector<std::pair<int, Ival>>> res;
        if (lag == 0) { res.first.push_back({-1, one}); return res; }
        int al = std::abs(lag);
        double sgn = (lag > 0) ? -1.0 : 1.0;
        res.first.push_back({m.u0 + al - 1, one});
        res.first.push_back({m.z0 + al - 1, -one});
        res.second.push_back({m.w0 + al - 1, Ival::exact(2.0 * sgn)});
        return res;
    };

    // 6. Tf, Tnu
    append_psd_herm(m.rows, K_f + 1, iv_s2, [&](int r, int s) { return fh(r - s); });
    m.specs.push_back({3, 2 * (K_f + 1)});
    append_psd_herm(m.rows, K_f, iv_s2, [&](int r, int s) {
        int lag = r - s;
        auto [r1, i1] = fh(lag - 1);
        auto [r2, i2] = fh(lag + 1);
        std::pair<std::vector<std::pair<int, Ival>>, std::vector<std::pair<int, Ival>>> out;
        for (auto& kv : r1) out.first.push_back({kv.first, half * kv.second});
        for (auto& kv : r2) out.first.push_back({kv.first, half * kv.second});
        for (auto& kv : i1) out.second.push_back({kv.first, half * kv.second});
        for (auto& kv : i2) out.second.push_back({kv.first, half * kv.second});
        return out;
    });
    m.specs.push_back({3, 2 * K_f});

    // 7. Tg, Om*I - Tg
    append_psd_herm(m.rows, K + 1, iv_s2, [&](int r, int s) { return gh(r - s); });
    m.specs.push_back({3, 2 * (K + 1)});
    append_psd_herm(m.rows, K + 1, iv_s2, [&](int r, int s) {
        auto [rg, ig] = gh(r - s);
        std::pair<std::vector<std::pair<int, Ival>>, std::vector<std::pair<int, Ival>>> out;
        if (r == s) out.first.push_back({m.idx_Omega, one});
        for (auto& kv : rg) out.first.push_back({kv.first, -kv.second});
        for (auto& kv : ig) out.second.push_back({kv.first, -kv.second});
        return out;
    });
    m.specs.push_back({3, 2 * (K + 1)});

    if (use_Th) {
        append_psd_real(m.rows, K + 1, iv_s2, [&](int r, int s) -> std::vector<std::pair<int, Ival>> {
            int al = std::abs(r - s);
            if (al == 0) return {{-1, one}};
            return {{m.u0 + al - 1, one}, {m.z0 + al - 1, one}};
        });
        m.specs.push_back({3, K + 1});
    }
    return m;
}

static double certify_psd_alg3_iv(const double* y_slice, int n, const Ival& iv_s2, double sigma_f = 1e-10) {
    std::vector<Ival> Y_iv(n * n);
    std::vector<double> Y_mid(n * n, 0.0);
    int idx = 0;
    for (int s = 0; s < n; ++s) {
        for (int r = 0; r <= s; ++r) {
            Ival yv = Ival::exact(y_slice[idx++]);
            if (r == s) {
                Y_iv[r * n + r] = yv;
                Y_mid[r * n + r] = yv.lo;
            } else {
                Ival val = yv / iv_s2;
                Y_iv[r * n + s] = val;
                Y_iv[s * n + r] = val;
                double fm = val.mid();
                Y_mid[r * n + s] = fm;
                Y_mid[s * n + r] = fm;
            }
        }
    }

    // (a) Standard floating Cholesky of A_shift = Y_mid - sigma * I
    std::vector<double> L(n * n, 0.0);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            double sum = Y_mid[i * n + j] - (i == j ? sigma_f : 0.0);
            for (int k = 0; k < j; ++k) sum -= L[i * n + k] * L[j * n + k];
            if (i == j) {
                if (sum <= 0.0 || !std::isfinite(sum))
                    throw std::runtime_error("Algorithm 3 Cholesky failed on PSD block");
                L[i * n + i] = std::sqrt(sum);
            } else {
                L[i * n + j] = sum / L[j * n + j];
            }
        }
    }

    // (b) Exact interval inverse B = L^{-1} by forward substitution
    std::vector<Ival> B(n * n, Ival::exact(0.0));
    Ival one = Ival::exact(1.0);
    for (int col = 0; col < n; ++col) {
        B[col * n + col] = one / Ival::exact(L[col * n + col]);
        for (int row = col + 1; row < n; ++row) {
            Ival acc = Ival::exact(0.0);
            for (int k = col; k < row; ++k)
                acc = acc + Ival::exact(L[row * n + k]) * B[k * n + col];
            B[row * n + col] = (-acc) / Ival::exact(L[row * n + row]);
        }
    }

    // Gershgorin upper bound on lambda_max(B^T B)
    double lam_plus_up = 0.0;
    for (int i = 0; i < n; ++i) {
        double diag_up = 0.0;
        double row_sum_up = 0.0;
        for (int j = 0; j < n; ++j) {
            Ival cij = Ival::exact(0.0);
            int k0 = std::max(i, j);
            for (int k = k0; k < n; ++k) cij = cij + B[k * n + i] * B[k * n + j];
            if (i == j) diag_up = cij.hi;
            else row_sum_up = up_add(row_sum_up, cij.abs_max());
        }
        lam_plus_up = std::max(lam_plus_up, up_add(diag_up, row_sum_up));
    }
    if (!(lam_plus_up > 0.0 && std::isfinite(lam_plus_up))) {
        throw std::runtime_error("Algorithm 3 Gershgorin bound invalid");
    }
    Ival lam_min_LLT = one / Ival::exact(lam_plus_up);

    // (c) Interval Frobenius norm ||E||_F^+
    Ival sig_iv = Ival::exact(sigma_f);
    Ival frob_sq = Ival::exact(0.0);
    for (int r = 0; r < n; ++r) {
        for (int s = r; s < n; ++s) {
            Ival llt_rs = Ival::exact(0.0);
            for (int k = 0; k <= r; ++k)
                llt_rs = llt_rs + Ival::exact(L[r * n + k]) * Ival::exact(L[s * n + k]);
            Ival target = (r == s) ? (Y_iv[r * n + s] - sig_iv) : Y_iv[r * n + s];
            Ival err = target - llt_rs;
            double amax = err.abs_max();
            Ival sq = Ival::exact(amax) * Ival::exact(amax);
            if (r != s) sq = Ival::exact(2.0) * sq;
            frob_sq = frob_sq + sq;
        }
    }
    Ival err_F = iv_sqrt(frob_sq);
    Ival margin = sig_iv + lam_min_LLT - err_F;
    if (margin.lo <= 0.0)
        throw std::runtime_error("Algorithm 3 margin <= 0");
    return margin.lo;
}

static bool parse_decimal_rational(const std::string& s, int64_t& num_out, int64_t& den_out) {
    if (s.empty()) return false;
    size_t dot = s.find('.');
    std::string digits;
    int64_t den = 1;
    if (dot == std::string::npos) {
        digits = s;
    } else {
        digits = s.substr(0, dot) + s.substr(dot + 1);
        for (size_t i = dot + 1; i < s.size(); ++i) {
            if (den > (INT64_MAX / 10)) return false;
            den *= 10;
        }
    }
    if (digits.empty()) return false;
    int64_t num = 0;
    for (char ch : digits) {
        if (ch < '0' || ch > '9') return false;
        if (num > (INT64_MAX - (ch - '0')) / 10) return false;
        num = num * 10 + (ch - '0');
    }
    num_out = num;
    den_out = den;
    return true;
}

int main(int argc, char** argv) {
    if (fesetround(FE_UPWARD) != 0) {
        std::cerr << "Failed to set FE_UPWARD\n";
        return 1;
    }

    // Unit-test Ival hardware directed rounding
    {
        Ival third = Ival::exact(1.0) / Ival::exact(3.0);
        Ival prod = third * Ival::exact(3.0);
        if (!(prod.lo <= 1.0 && 1.0 <= prod.hi && prod.lo < prod.hi)) {
            std::cerr << "Ival directed-rounding self-test FAILED\n";
            return 1;
        }
        Ival s2 = iv_sqrt(Ival::exact(2.0));
        Ival s2sq = s2 * s2;
        if (!(s2sq.lo <= 2.0 && 2.0 <= s2sq.hi)) {
            std::cerr << "Ival sqrt self-test FAILED\n";
            return 1;
        }
        Ival pi_chk = compute_iv_pi();
        if (!(pi_chk.lo <= 3.1415926535897931 && 3.1415926535897936 <= pi_chk.hi && pi_chk.lo < pi_chk.hi && (pi_chk.hi - pi_chk.lo) < 1e-13)) {
            std::cerr << "Ival pi self-test FAILED: [" << pi_chk.lo << ", " << pi_chk.hi << "]\n";
            return 1;
        }
        Ival c, s;
        iv_cos_sin_rational_2pik(pi_chk, 1, 1, 4, c, s);
        if (!(c.lo <= 0.0 && 0.0 <= c.hi && s.lo <= 1.0 && 1.0 <= s.hi && c.hi - c.lo < 1e-14 && s.hi - s.lo < 1e-14)) {
            std::cerr << "Ival trig (1/4) self-test FAILED\n";
            return 1;
        }
        iv_cos_sin_rational_2pik(pi_chk, 1, 1, 8, c, s);
        Ival half_s2 = s2 * Ival::exact(0.5);
        if (!(c.lo <= half_s2.hi && half_s2.lo <= c.hi && s.lo <= half_s2.hi && half_s2.lo <= s.hi && c.hi - c.lo < 1e-14 && s.hi - s.lo < 1e-14)) {
            std::cerr << "Ival trig (1/8) self-test FAILED\n";
            return 1;
        }
        iv_cos_sin_rational_2pik(pi_chk, 1, -1, 4, c, s);
        if (!(c.lo <= 0.0 && 0.0 <= c.hi && s.lo <= -1.0 && -1.0 <= s.hi && c.hi - c.lo < 1e-14 && s.hi - s.lo < 1e-14)) {
            std::cerr << "Ival trig (-1/4) self-test FAILED\n";
            return 1;
        }
    }

    const std::string cert_path = (argc >= 2) ? argv[1] : "certificates/c1_cert_export.bin";
    double t0 = omp_get_wtime();

    std::ifstream in(cert_path, std::ios::binary);
    if (!in) { std::cerr << "Cannot open " << cert_path << "\n"; return 1; }
    int32_t n_bk = 0, n_nodes = 0;
    std::vector<int32_t> branch_k;
    std::vector<CertNode> nodes;
    std::vector<int> leaf_indices;
    try {
        char magic[8];
        read_exact(in, magic, 8, "header.magic");
        if (std::memcmp(magic, "C1CERT01", 8) != 0) throw std::runtime_error("Bad magic");
        read_exact(in, &n_bk, 4, "header.n_bk");
        if (n_bk <= 0 || n_bk > 1024) throw std::runtime_error("Invalid n_bk in header");
        branch_k.resize(n_bk);
        read_exact(in, branch_k.data(), static_cast<std::streamsize>(n_bk) * 4, "header.branch_k");
        read_exact(in, &n_nodes, 4, "header.n_nodes");
        if (n_nodes <= 0 || n_nodes > 10000000) throw std::runtime_error("Invalid n_nodes in header");

        nodes.reserve(n_nodes);
        read_node(in, n_bk, n_nodes, nodes);
        if (static_cast<int>(nodes.size()) != n_nodes) {
            throw std::runtime_error("Node count mismatch");
        }
        char extra = 0;
        if (in.read(&extra, 1) || in.gcount() != 0) {
            throw std::runtime_error("Unexpected trailing bytes after certificate tree");
        }

        // 1. Independently verify exact rational partition completeness over [0,1]x[-1,1]^{n_bk-1}
        for (int i = 0; i < n_bk; ++i) {
            Rat exp_lo = (branch_k[i] == 1) ? Rat{0, 1} : Rat{-1, 1};
            Rat exp_hi = Rat{1, 1};
            if (!(nodes[0].box[i].first == exp_lo && nodes[0].box[i].second == exp_hi)) {
                throw std::runtime_error("Root box mismatch");
            }
        }
        auto check_tree = [&](auto&& self, int idx) -> void {
            if (idx < 0 || idx >= static_cast<int>(nodes.size())) {
                throw std::runtime_error("Node child index out of bounds");
            }
            const CertNode& nd = nodes[idx];
            if (nd.is_leaf) { leaf_indices.push_back(idx); return; }
            int pos = -1;
            for (int i = 0; i < n_bk; ++i) if (branch_k[i] == nd.split_k) pos = i;
            if (pos < 0) throw std::runtime_error("Invalid split_k");
            Rat lo = nd.box[pos].first, hi = nd.box[pos].second;
            if (!(lo < nd.mid && nd.mid < hi)) throw std::runtime_error("Split mid out of bounds");
            if (nd.left_idx < 0 || nd.left_idx >= static_cast<int>(nodes.size()) ||
                nd.right_idx < 0 || nd.right_idx >= static_cast<int>(nodes.size())) {
                throw std::runtime_error("Invalid child node index");
            }
            for (int i = 0; i < n_bk; ++i) {
                Rat llo = nd.box[i].first, lhi = (i == pos ? nd.mid : nd.box[i].second);
                Rat rlo = (i == pos ? nd.mid : nd.box[i].first), rhi = nd.box[i].second;
                if (!(nodes[nd.left_idx].box[i].first == llo && nodes[nd.left_idx].box[i].second == lhi))
                    throw std::runtime_error("Left child box mismatch");
                if (!(nodes[nd.right_idx].box[i].first == rlo && nodes[nd.right_idx].box[i].second == rhi))
                    throw std::runtime_error("Right child box mismatch");
            }
            self(self, nd.left_idx);
            self(self, nd.right_idx);
        };
        check_tree(check_tree, 0);
    } catch (const std::exception& e) {
        std::cerr << "VERIFICATION FAILED: " << e.what() << "\n";
        return 1;
    }
    std::cout << "C++20 Hardware-Interval Verifier: Exact rational partition check PASSED ("
              << leaf_indices.size() << " leaves, 0 gaps).\n";

    Ival iv_pi = compute_iv_pi();
    Ival iv_s2 = iv_sqrt(Ival::exact(2.0));
    Ival one = Ival::exact(1.0);

    // Check distinct branch_k and per-leaf order preconditions
    {
        std::vector<int32_t> bk_sorted = branch_k;
        std::sort(bk_sorted.begin(), bk_sorted.end());
        for (size_t i = 1; i < bk_sorted.size(); ++i) {
            if (bk_sorted[i] == bk_sorted[i - 1]) {
                std::cerr << "Duplicate coordinate in branch_k\n"; return 1;
            }
        }
    }

    // Prebuild BaseModels for each distinct (K, d, K_f, uv2, uth, L_b, umb)
    std::map<std::vector<int>, BaseModel> base_models;
    for (int lidx : leaf_indices) {
        const CertNode& lf = nodes[lidx];
        for (int32_t bk_coord : branch_k) {
            if (!(1 <= bk_coord && bk_coord <= lf.K)) {
                std::cerr << "VERIFICATION FAILED: branch_k coord out of [1, K]\n"; return 1;
            }
            if (lf.use_Mb_core && bk_coord > lf.L_b) {
                std::cerr << "VERIFICATION FAILED: branch_k coord > L_b\n"; return 1;
            }
        }
        std::vector<int> key = {lf.K, lf.d, lf.K_f, lf.use_var2 ? 1 : 0, lf.use_Th ? 1 : 0, lf.L_b, lf.use_Mb_core ? 1 : 0};
        if (base_models.find(key) == base_models.end()) {
            try {
                base_models.emplace(key, build_base_model(lf.K, lf.d, lf.K_f, lf.use_var2, lf.use_Th, lf.L_b, lf.use_Mb_core, iv_pi, iv_s2));
            } catch (const std::exception& e) {
                std::cerr << "VERIFICATION FAILED: " << e.what() << "\n";
                return 1;
            }
        }
    }

    double min_L = INFINITY;
    double worst_pen = 0.0;
    double worst_r = 0.0;
    double min_psd = INFINITY;
    double min_soc = INFINITY;
    double min_nn = INFINITY;
    double min_farkas = INFINITY;
    int n_opt = 0, n_inf = 0;
    std::string err_msg;

    #pragma omp parallel for schedule(dynamic, 4) reduction(min:min_L,min_psd,min_soc,min_nn,min_farkas) reduction(max:worst_pen,worst_r) reduction(+:n_opt,n_inf)
    for (int li = 0; li < static_cast<int>(leaf_indices.size()); ++li) {
        if (fesetround(FE_UPWARD) != 0 || fegetround() != FE_UPWARD) {
            #pragma omp critical
            { err_msg = "Thread fesetround(FE_UPWARD) failed"; }
            continue;
        }
        try {
            const CertNode& lf = nodes[leaf_indices[li]];
            for (double zv : lf.z_proj) {
                if (!std::isfinite(zv)) throw std::runtime_error("Non-finite entry in z_proj");
            }
            std::vector<int> key = {lf.K, lf.d, lf.K_f, lf.use_var2 ? 1 : 0, lf.use_Th ? 1 : 0, lf.L_b, lf.use_Mb_core ? 1 : 0};
            const BaseModel& base = base_models.at(key);

            std::vector<SparseRow> box_rows;
            for (int j_pos = 0; j_pos < n_bk; ++j_pos) {
                int j = branch_k[j_pos];
                Ival lj = lf.box[j_pos].first.to_iv();
                Ival hj = lf.box[j_pos].second.to_iv();
                int bj = base.b0 + j - 1, zj = base.z0 + j - 1, aj = base.a0 + j - 1, wj = base.w0 + j - 1;
                append_row(box_rows, -lj, {{bj, one}});
                append_row(box_rows, hj, {{bj, -one}});
                append_row(box_rows, -(lj * hj), {{bj, lj + hj}, {zj, -one}});
                Ival la = (j == 1) ? Ival::exact(0.0) : Ival::exact(-1.0);
                Ival ha = one;
                append_row(box_rows, la * lj, {{wj, one}, {bj, -la}, {aj, -lj}});
                append_row(box_rows, ha * hj, {{wj, one}, {bj, -ha}, {aj, -hj}});
                append_row(box_rows, -(la * hj), {{bj, la}, {aj, hj}, {wj, -one}});
                append_row(box_rows, -(ha * lj), {{bj, ha}, {aj, lj}, {wj, -one}});
                if (lf.use_Mb_core) {
                    for (int k_pos = j_pos + 1; k_pos < n_bk; ++k_pos) {
                        int k = branch_k[k_pos];
                        Ival lk = lf.box[k_pos].first.to_iv();
                        Ival hk = lf.box[k_pos].second.to_iv();
                        int bk = base.b0 + k - 1;
                        int mjk = base.mb_idx.at({std::min(j, k), std::max(j, k)});
                        append_row(box_rows, lj * lk, {{mjk, one}, {bk, -lj}, {bj, -lk}});
                        append_row(box_rows, hj * hk, {{mjk, one}, {bk, -hj}, {bj, -hk}});
                        append_row(box_rows, -(lj * hk), {{bk, lj}, {bj, hk}, {mjk, -one}});
                        append_row(box_rows, -(hj * lk), {{bk, hj}, {bj, lk}, {mjk, -one}});
                    }
                }
            }

            size_t total_rows = base.rows.size() + box_rows.size();
            if (lf.z_proj.size() != total_rows)
                throw std::runtime_error("z_proj length mismatch");

            auto specs = base.specs;
            specs.push_back({1, static_cast<int>(box_rows.size())});

            int off = 0;
            for (const auto& [ct, sz] : specs) {
                if (ct == 0) {
                    off += sz;
                } else if (ct == 1) {
                    for (int r = 0; r < sz; ++r) {
                        double zv = lf.z_proj[off + r];
                        if (!(zv >= 0.0)) throw std::runtime_error("Negative nonneg dual");
                        min_nn = std::min(min_nn, zv);
                    }
                    off += sz;
                } else if (ct == 2) {
                    Ival t = Ival::exact(lf.z_proj[off]);
                    Ival x0 = Ival::exact(lf.z_proj[off + 1]);
                    Ival x1 = Ival::exact(lf.z_proj[off + 2]);
                    Ival m = t - iv_sqrt(x0 * x0 + x1 * x1);
                    if (!(m.lo > 0.0)) throw std::runtime_error("SOC check failed");
                    min_soc = std::min(min_soc, m.lo);
                    off += 3;
                } else if (ct == 3) {
                    double m_psd = certify_psd_alg3_iv(lf.z_proj.data() + off, sz, iv_s2, 1e-10);
                    min_psd = std::min(min_psd, m_psd);
                    off += sz * (sz + 1) / 2;
                }
            }

            std::vector<Ival> grad(base.n_vars, Ival::exact(0.0));
            if (!lf.is_infeasible) grad[base.idx_Omega] = one;
            Ival neg_b_dot_z = Ival::exact(0.0);

            auto accum_rows = [&](const std::vector<SparseRow>& rvec, int start_off) {
                for (size_t ri = 0; ri < rvec.size(); ++ri) {
                    double zv = lf.z_proj[start_off + ri];
                    if (zv != 0.0) {
                        Ival ziv = Ival::exact(zv);
                        neg_b_dot_z = neg_b_dot_z - rvec[ri].rhs * ziv;
                        for (const auto& [col, aiv] : rvec[ri].terms)
                            grad[col] = grad[col] + aiv * ziv;
                    }
                }
            };
            accum_rows(base.rows, 0);
            accum_rows(box_rows, static_cast<int>(base.rows.size()));

            double r_up = 0.0;
            for (const Ival& g : grad) r_up = std::max(r_up, g.abs_max());
            Ival pen_iv = Ival::exact(r_up) * base.X_bound;
            Ival L_iv = neg_b_dot_z - pen_iv;

            if (lf.is_infeasible) {
                if (!(L_iv.lo > 0.0)) {
                    int max_c = 0; double max_g = -1.0;
                    for (int ci = 0; ci < base.n_vars; ++ci) {
                        if (grad[ci].abs_max() > max_g) { max_g = grad[ci].abs_max(); max_c = ci; }
                    }
                    std::fprintf(stderr, "FAIL inf leaf li=%d K=%d neg_bz=[%.6e,%.6e] r_up=%.6e (col=%d) pen=%.6e L_lo=%.6e\n",
                                 li, lf.K, neg_b_dot_z.lo, neg_b_dot_z.hi, r_up, max_c, pen_iv.hi, L_iv.lo);
                    throw std::runtime_error("Farkas margin <= 0");
                }
                min_farkas = std::min(min_farkas, L_iv.lo);
                n_inf += 1;
            } else {
                n_opt += 1;
                min_L = std::min(min_L, L_iv.lo);
            }
            worst_r = std::max(worst_r, r_up);
            worst_pen = std::max(worst_pen, pen_iv.hi);
        } catch (const std::exception& e) {
            #pragma omp critical
            { if (err_msg.empty()) err_msg = e.what(); }
        }
    }

    if (!err_msg.empty()) {
        std::cerr << "VERIFICATION FAILED: " << err_msg << "\n";
        return 1;
    }

    // The Sidon conversion and fixed-decimal output require a positive finite bound.
    if (!(std::isfinite(min_L) && min_L > 0.0 && min_L <= 2.0)) {
        std::cerr << "VERIFICATION FAILED: lower bound outside (0, 2]\n";
        return 1;
    }
    double sigma_up = up_sqrt(up_div(2.0, min_L));
    double dt = omp_get_wtime() - t0;

    // Directed 11-decimal truncation (C_1a) and 10-decimal ceiling (sigma) verified against exact IEEE-754 bounds
    const double scale11 = 1e11;
    int64_t min_L_q11 = static_cast<int64_t>(std::floor(dn_mul(min_L, scale11))) + 2;
    while (min_L < up_div(static_cast<double>(min_L_q11), scale11)) --min_L_q11;
    const double scale10 = 1e10;
    int64_t sigma_q10 = static_cast<int64_t>(std::ceil(up_mul(sigma_up, scale10))) - 2;
    while (dn_div(static_cast<double>(sigma_q10), scale10) < sigma_up) ++sigma_q10;

    std::printf("\n=== INDEPENDENT C++20 HARDWARE DIRECTED-ROUNDING REPORT ===\n");
    std::printf("  Total leaves verified       : %d (optimal=%d, Farkas-infeasible=%d)\n", n_opt + n_inf, n_opt, n_inf);
    std::printf("  Min nonneg dual margin      : %.3e (>= 0)\n", min_nn);
    std::printf("  Min SOC dual margin         : %.3e (> 0)\n", min_soc);
    std::printf("  Min PSD lambda_min (Alg 3)  : %.3e (> 0)\n", min_psd);
    std::printf("  Min Farkas infeas. margin   : %.3e (> 0)\n", min_farkas);
    std::printf("  Worst dual residual r_hat   : %.3e\n", worst_r);
    std::printf("  Worst total penalty Pi_hat  : %.3e\n", worst_pen);
    std::printf("  RIGOROUS CERTIFIED C_1a >=  : %lld.%011lld  (raw=%.17g)\n",
                static_cast<long long>(min_L_q11 / 100000000000LL),
                static_cast<long long>(min_L_q11 % 100000000000LL), min_L);
    std::printf("  Implied Sidon upper bound   : sigma <= %lld.%010lld  (raw=%.17g)\n",
                static_cast<long long>(sigma_q10 / 10000000000LL),
                static_cast<long long>(sigma_q10 % 10000000000LL), sigma_up);
    std::printf("  Verification wall time      : %.3fs\n", dt);

    const std::string claim_str = (argc >= 3) ? argv[2] : "1.36028952297";
    int64_t c_num = 0, c_den = 1;
    if (!parse_decimal_rational(claim_str, c_num, c_den)) {
        std::cerr << "Invalid rational claim string: " << claim_str << "\n";
        return 1;
    }
    // Split the binary64 bound into integer and fractional parts, then compare
    // the binary digits with exact long division of the decimal rational.
    auto meets_claim = [](double bound, int64_t num, int64_t den) {
        if (!std::isfinite(bound) || bound < 0.0) return false;
        if (bound >= 0x1p63) return true;
        const int64_t whole = static_cast<int64_t>(bound);
        if (whole != num / den) return whole > num / den;
        double fraction = bound - static_cast<double>(whole);
        uint64_t remainder = num % den;
        const uint64_t divisor = den;
        while (fraction > 0.0 && remainder != 0) {
            fraction *= 2.0;
            remainder *= 2;
            const bool binary_digit = fraction >= 1.0;
            const bool rational_digit = remainder >= divisor;
            if (binary_digit != rational_digit) return binary_digit;
            if (binary_digit) { fraction -= 1.0; remainder -= divisor; }
        }
        return remainder == 0;
    };
    if (!meets_claim(min_L, c_num, c_den)) {
        std::cerr << "Certified bound " << min_L << " < exact claim " << claim_str << "!\n";
        return 1;
    }
    std::printf("  Claim check C_1a >= %s : PASSED!\n", claim_str.c_str());
    return 0;
}
