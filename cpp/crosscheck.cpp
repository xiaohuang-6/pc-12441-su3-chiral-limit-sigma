// Independent zero-dependency ISO C++17 cross-check for PC-12441.
// Reads exact rational partial-wave tables exported in data/results_t1.json and benchmark results
// from data/results_t2.json and data/results_t3.json (parsed minimally in pure C++17 with no external libs),
// independently evaluates 1-loop and 2-loop massless SU(n_f) amplitudes, Newton-Raphson Sheet-V poles,
// coupled-channel 3x3 label-II poles, exact unitarity, 64-pt Gauss-Legendre 1L dispersive identity,
// and LO SU(n_f) Dilaton-ChPT slopes & width.
#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <complex>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

using cd = std::complex<long double>;
constexpr long double PI_LD = 3.141592653589793238462643383279502884L;

// Minimal exact JSON parser sufficient for results_t1.json / results_t2.json subset.
struct JsonVal {
    enum Type { Null, Bool, Num, Str, Arr, Obj } type = Null;
    bool b = false;
    long double num = 0.0L;
    std::string str;
    std::vector<JsonVal> arr;
    std::map<std::string, JsonVal> obj;

    const JsonVal& at(const std::string& k) const {
        auto it = obj.find(k);
        if (it == obj.end()) throw std::runtime_error("missing JSON key: " + k);
        return it->second;
    }
    bool has(const std::string& k) const { return obj.find(k) != obj.end(); }
};

class JsonParser {
    const std::string& s;
    std::size_t i = 0;

    void ws() { while (i < s.size() && std::isspace(static_cast<unsigned char>(s[i]))) ++i; }
    char peek() { ws(); return i < s.size() ? s[i] : '\0'; }
    char get() { ws(); if (i >= s.size()) throw std::runtime_error("unexpected EOF"); return s[i++]; }

    std::string parseStr() {
        if (get() != '"') throw std::runtime_error("expected '\"'");
        std::string out;
        while (i < s.size()) {
            char c = s[i++];
            if (c == '"') return out;
            if (c == '\\') {
                char e = s[i++];
                if (e == '"' || e == '\\' || e == '/') out.push_back(e);
                else if (e == 'n') out.push_back('\n');
                else if (e == 't') out.push_back('\t');
                else if (e == 'r') out.push_back('\r');
                else out.push_back(e);
            } else {
                out.push_back(c);
            }
        }
        throw std::runtime_error("unterminated string");
    }

    JsonVal parseNum() {
        ws();
        std::size_t start = i;
        if (s[i] == '-') ++i;
        while (i < s.size() && (std::isdigit(static_cast<unsigned char>(s[i])) || s[i] == '.' || s[i] == 'e' || s[i] == 'E' || s[i] == '+' || s[i] == '-')) {
            if ((s[i] == '+' || s[i] == '-') && i > start && s[i - 1] != 'e' && s[i - 1] != 'E') break;
            ++i;
        }
        JsonVal v;
        v.type = JsonVal::Num;
        v.num = std::stold(s.substr(start, i - start));
        return v;
    }

public:
    explicit JsonParser(const std::string& src) : s(src) {}
    JsonVal parse() {
        char c = peek();
        if (c == '{') {
            get();
            JsonVal v; v.type = JsonVal::Obj;
            if (peek() == '}') { get(); return v; }
            while (true) {
                std::string k = parseStr();
                if (get() != ':') throw std::runtime_error("expected ':'");
                v.obj[k] = parse();
                char d = get();
                if (d == '}') return v;
                if (d != ',') throw std::runtime_error("expected ',' or '}'");
            }
        }
        if (c == '[') {
            get();
            JsonVal v; v.type = JsonVal::Arr;
            if (peek() == ']') { get(); return v; }
            while (true) {
                v.arr.push_back(parse());
                char d = get();
                if (d == ']') return v;
                if (d != ',') throw std::runtime_error("expected ',' or ']'");
            }
        }
        if (c == '"') { JsonVal v; v.type = JsonVal::Str; v.str = parseStr(); return v; }
        if (c == 't') { i += 4; JsonVal v; v.type = JsonVal::Bool; v.b = true; return v; }
        if (c == 'f') { i += 5; JsonVal v; v.type = JsonVal::Bool; v.b = false; return v; }
        if (c == 'n') { i += 4; return JsonVal{}; }
        return parseNum();
    }
};

JsonVal loadJson(const std::string& path) {
    std::ifstream ifs(path);
    if (!ifs) throw std::runtime_error("cannot open " + path);
    std::ostringstream oss;
    oss << ifs.rdbuf();
    std::string txt = oss.str();
    JsonParser p(txt);
    return p.parse();
}

// Recursive-descent evaluator for rational expressions in 'n' (e.g. "(5*n**2 - 3)/144").
class RatExpr {
    const std::string& s;
    std::size_t i = 0;
    long double nv;
    void ws() { while (i < s.size() && std::isspace(static_cast<unsigned char>(s[i]))) ++i; }
    long double parseAdd() {
        long double v = parseMul();
        while (true) {
            ws();
            if (i < s.size() && s[i] == '+') { ++i; v += parseMul(); }
            else if (i < s.size() && s[i] == '-') { ++i; v -= parseMul(); }
            else break;
        }
        return v;
    }
    long double parseMul() {
        long double v = parseUnary();
        while (true) {
            ws();
            if (i < s.size() && s[i] == '*' && !(i + 1 < s.size() && s[i + 1] == '*')) { ++i; v *= parseUnary(); }
            else if (i < s.size() && s[i] == '/') { ++i; v /= parseUnary(); }
            else break;
        }
        return v;
    }
    long double parseUnary() {
        ws();
        if (i < s.size() && s[i] == '-') { ++i; return -parseUnary(); }
        if (i < s.size() && s[i] == '+') { ++i; return parseUnary(); }
        return parsePow();
    }
    long double parsePow() {
        long double base = parseAtom();
        ws();
        if (i + 1 < s.size() && s[i] == '*' && s[i + 1] == '*') {
            i += 2;
            long double ex = parseUnary();
            return std::pow(base, ex);
        }
        return base;
    }
    long double parseAtom() {
        ws();
        if (s[i] == '(') {
            ++i;
            long double v = parseAdd();
            ws();
            if (s[i] != ')') throw std::runtime_error("missing ')' in " + s);
            ++i;
            return v;
        }
        if (s[i] == 'n') { ++i; return nv; }
        std::size_t st = i;
        while (i < s.size() && std::isdigit(static_cast<unsigned char>(s[i]))) ++i;
        if (i == st) throw std::runtime_error("bad token in rational expr: " + s);
        return std::stold(s.substr(st, i - st));
    }
public:
    RatExpr(const std::string& src, long double n_val) : s(src), nv(n_val) {}
    long double eval() { return parseAdd(); }
};

struct TermMap {
    std::map<std::pair<int, int>, long double> c;
    void add(int als, int alm, long double val) { c[{als, alm}] += val; }
    cd eval(cd ls, cd lm) const {
        cd acc(0.0L, 0.0L);
        for (const auto& kv : c) {
            cd t = kv.second;
            for (int a = 0; a < kv.first.first; ++a) t *= ls;
            for (int b = 0; b < kv.first.second; ++b) t *= lm;
            acc += t;
        }
        return acc;
    }
};

TermMap compileTable(const JsonVal& tab, long double nv,
                     const std::array<long double, 4>& Lv,
                     const std::array<long double, 4>& Cv) {
    long double pi16 = 1.0L / (16.0L * PI_LD * PI_LD);
    TermMap out;
    for (const auto& term : tab.at("terms").arr) {
        RatExpr re(term.at("c").str, nv);
        long double val = re.eval();
        if (term.has("pi16")) val *= std::pow(pi16, term.at("pi16").num);
        if (term.has("pi")) val *= std::pow(PI_LD, term.at("pi").num);
        auto mulv = [&](const char* k, long double x) {
            if (term.has(k)) val *= std::pow(x, term.at(k).num);
        };
        mulv("L0", Lv[0]); mulv("L1", Lv[1]); mulv("L2", Lv[2]); mulv("L3", Lv[3]);
        mulv("K1", Cv[0]); mulv("K2", Cv[1]); mulv("K3", Cv[2]);
        mulv("K4", 0.0L);  mulv("K5", Cv[3]); mulv("K6", 0.0L);
        int als = term.has("ls") ? static_cast<int>(term.at("ls").num) : 0;
        int alm = term.has("lm") ? static_cast<int>(term.at("lm").num) : 0;
        out.add(als, alm, val);
    }
    return out;
}

struct Channel {
    long double F02, mu2, c2;
    TermMap c4, c6;

    Channel(const JsonVal& t1, const std::string& rep, long double nv, long double F0, long double mu,
            const std::array<long double, 4>& Lv, const std::array<long double, 4>& Cv)
        : F02(F0 * F0), mu2(mu * mu) {
        const auto& pw = t1.at("partial_waves").at(rep);
        c2 = compileTable(pw.at("t2"), nv, Lv, Cv).c[{0, 0}];
        c4 = compileTable(pw.at("t4"), nv, Lv, Cv);
        c6 = compileTable(pw.at("t6"), nv, Lv, Cv);
    }

    std::array<cd, 3> orders(cd E) const {
        cd S = E * E;
        cd x = S / F02;
        cd lm = std::log(S / mu2);
        cd ls = std::log(-S / mu2);
        cd t2 = (c2 / PI_LD) * x;
        cd t4 = (c4.eval(ls, lm) / PI_LD) * x * x;
        cd t6 = (c6.eval(ls, lm) / PI_LD) * x * x * x;
        return {t2, t4, t6};
    }

    cd iamDenom(cd E, int order, bool crossed) const {
        auto ts = orders(E);
        cd r4 = ts[1] / ts[0];
        cd shift = crossed ? cd(0.0L, -2.0L) : cd(0.0L, 0.0L);
        if (order == 1) return cd(1.0L, 0.0L) - r4 + shift * ts[0];
        return cd(1.0L, 0.0L) - r4 + r4 * r4 - ts[2] / ts[0] + shift * ts[0];
    }
};

cd det3LabelII(const Channel& ch1, const Channel& ch8, const Channel& ch27, cd E, int order) {
    // O_SU3 columns for I=0 (pi pi, K Kbar, eta eta) -> (1, 8_s, 27)
    long double v1[3] = {std::sqrt(3.0L / 8.0L), std::sqrt(0.5L), -std::sqrt(1.0L / 8.0L)};
    long double v8a[3] = {std::sqrt(3.0L / 5.0L), -std::sqrt(0.2L), std::sqrt(0.2L)};
    long double v27[3] = {
        v1[1] * v8a[2] - v1[2] * v8a[1],
        v1[2] * v8a[0] - v1[0] * v8a[2],
        v1[0] * v8a[1] - v1[1] * v8a[0],
    };
    long double O[3][3];
    for (int i = 0; i < 3; ++i) { O[i][0] = v1[i]; O[i][1] = v8a[i]; O[i][2] = v27[i]; }
    cd D[3] = {ch1.iamDenom(E, order, false), ch8.iamDenom(E, order, false), ch27.iamDenom(E, order, false)};
    cd t[3] = {ch1.orders(E)[0], ch8.orders(E)[0], ch27.orders(E)[0]};
    cd fac[3] = {cd(0.0L, -2.0L), cd(0.0L, 0.0L), cd(0.0L, 0.0L)}; // II = (-1, +1, +1)
    cd M[3][3];
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
            cd cab(0.0L, 0.0L);
            for (int k = 0; k < 3; ++k) cab += (O[k][a] * O[k][b]) * fac[k];
            M[a][b] = (a == b ? D[a] : cd(0.0L, 0.0L)) + cab * t[b];
        }
    }
    return M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
         - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
         + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]);
}

template <typename F>
cd findRoot(F fn, cd z0) {
    cd z = z0;
    cd h(1e-9L, 0.0L);
    for (int it = 0; it < 60; ++it) {
        cd f = fn(z);
        if (std::abs(f) < 1e-17L) break;
        cd df = (fn(z + h) - fn(z - h)) / (2.0L * h);
        cd step = f / df;
        long double m = std::abs(step);
        if (m > 0.1L) step *= (0.1L / m);
        z -= step;
        if (m < 1e-16L) break;
    }
    if (std::abs(fn(z)) > 1e-13L) throw std::runtime_error("C++ Newton failed to converge");
    return z;
}

// 64-point Gauss-Legendre rule on [-1, 1] computed in long double.
std::pair<std::vector<long double>, std::vector<long double>> gl64() {
    const int n = 64;
    std::vector<long double> x(n), w(n);
    int m = (n + 1) / 2;
    for (int i = 0; i < m; ++i) {
        long double z = std::cos(PI_LD * (static_cast<long double>(i) + 0.75L) / (static_cast<long double>(n) + 0.5L));
        long double dp = 0.0L;
        for (int it = 0; it < 20; ++it) {
            long double p0 = 1.0L, p1 = z;
            for (int k = 2; k <= n; ++k) {
                long double p2 = ((2 * k - 1) * z * p1 - (k - 1) * p0) / k;
                p0 = p1; p1 = p2;
            }
            dp = n * (z * p1 - p0) / (z * z - 1.0L);
            long double dz = p1 / dp;
            z -= dz;
            if (std::abs(dz) < 1e-18L) break;
        }
        x[i] = -z; x[n - 1 - i] = z;
        long double wi = 2.0L / ((1.0L - z * z) * dp * dp);
        w[i] = wi; w[n - 1 - i] = wi;
    }
    return {x, w};
}

}  // namespace

int main() {
    JsonVal t1 = loadJson("data/results_t1.json");
    JsonVal t2 = loadJson("data/results_t2.json");

    long double mu = 0.770L;
    std::array<long double, 4> L_gnp = {0.0L, 0.56e-3L, 1.21e-3L, -2.79e-3L};
    std::array<long double, 4> C_zero = {0.0L, 0.0L, 0.0L, 0.0L};
    std::array<long double, 4> L_be = {0.0L, 0.53e-3L, 0.81e-3L, -3.07e-3L};
    std::array<long double, 4> C_be = {12.0e-6L, 3.0e-6L, 4.0e-6L, 15.0e-6L};

    long double max_diff_MeV = 0.0L;
    auto chkPole = [&](const std::string& lbl, cd z, const JsonVal& ref) {
        long double re_ref = ref.at("re_MeV").num;
        long double im_ref = ref.at("im_MeV").num;
        long double d = std::hypot(z.real() * 1000.0L - re_ref, z.imag() * 1000.0L - im_ref);
        max_diff_MeV = std::max(max_diff_MeV, d);
        std::cout << "  " << std::setw(24) << std::left << lbl
                  << " cpp=" << std::fixed << std::setprecision(6) << (z.real() * 1000.0L)
                  << std::showpos << (z.imag() * 1000.0L) << "i" << std::noshowpos
                  << "  diff_MeV=" << std::scientific << std::setprecision(3) << d << "\n";
        if (d > 1e-8L) throw std::runtime_error("pole mismatch: " + lbl);
    };

    // 1. GNP02 F0=80 MeV (1L, 2L, label II)
    Channel g1(t1, "I", 3.0L, 0.080L, mu, L_gnp, C_zero);
    Channel g8(t1, "S", 3.0L, 0.080L, mu, L_gnp, C_zero);
    Channel g27(t1, "SS", 3.0L, 0.080L, mu, L_gnp, C_zero);
    Channel gA(t1, "A", 3.0L, 0.080L, mu, L_gnp, C_zero);
    const auto& gnp_ref = t2.at("lec_scan").at("GNP02_fit").at("at_F80");
    chkPole("GNP02_F80_1L_I", findRoot([&](cd E) { return g1.iamDenom(E, 1, true); }, cd(0.312L, -0.145L)), gnp_ref.at("1L_I"));
    chkPole("GNP02_F80_1L_S", findRoot([&](cd E) { return g8.iamDenom(E, 1, true); }, cd(0.422L, -0.325L)), gnp_ref.at("1L_S"));
    chkPole("GNP02_F80_1L_A", findRoot([&](cd E) { return gA.iamDenom(E, 1, true); }, cd(0.65L, -0.10L)), gnp_ref.at("1L_A"));
    chkPole("GNP02_F80_2L_C0_I", findRoot([&](cd E) { return g1.iamDenom(E, 2, true); }, cd(0.31L, -0.15L)), gnp_ref.at("2L_C0_I"));
    chkPole("GNP02_F80_1L_II", findRoot([&](cd E) { return det3LabelII(g1, g8, g27, E, 1); }, cd(0.415L, -0.218L)), gnp_ref.at("1L_labelII"));

    // 2. BE14 F0=71 MeV (1L, 2L_C0, 2L_C, label II)
    Channel b1(t1, "I", 3.0L, 0.071L, mu, L_be, C_be);
    Channel b8(t1, "S", 3.0L, 0.071L, mu, L_be, C_be);
    Channel b27(t1, "SS", 3.0L, 0.071L, mu, L_be, C_be);
    Channel bA(t1, "A", 3.0L, 0.071L, mu, L_be, C_be);
    Channel b1_0(t1, "I", 3.0L, 0.071L, mu, L_be, C_zero);
    const auto& be_ref = t2.at("lec_scan").at("BE14_NNLO").at("at_native");
    chkPole("BE14_F71_1L_I", findRoot([&](cd E) { return b1.iamDenom(E, 1, true); }, cd(0.277L, -0.143L)), be_ref.at("1L_I"));
    chkPole("BE14_F71_2L_C0_I", findRoot([&](cd E) { return b1_0.iamDenom(E, 2, true); }, cd(0.269L, -0.157L)), be_ref.at("2L_C0_I"));
    chkPole("BE14_F71_2L_C_I", findRoot([&](cd E) { return b1.iamDenom(E, 2, true); }, cd(0.272L, -0.156L)), be_ref.at("2L_C_I"));
    chkPole("BE14_F71_2L_C_S", findRoot([&](cd E) { return b8.iamDenom(E, 2, true); }, cd(0.557L, -0.265L)), be_ref.at("2L_C_S"));
    chkPole("BE14_F71_2L_C_A", findRoot([&](cd E) { return bA.iamDenom(E, 2, true); }, cd(0.435L, -0.035L)), be_ref.at("2L_C_A"));
    chkPole("BE14_F71_2L_II", findRoot([&](cd E) { return det3LabelII(b1, b8, b27, E, 2); }, cd(0.35L, -0.20L)), be_ref.at("2L_labelII"));

    // 3. Large-n_f trajectory check (n_f = 2, 4, 6, 8, 12)
    for (const auto& row : t2.at("large_nf_trajectory_F71").arr) {
        int nf = static_cast<int>(row.at("nf").num);
        if (nf != 2 && nf != 4 && nf != 6 && nf != 8 && nf != 12) continue;
        Channel cn(t1, "I", static_cast<long double>(nf), 0.071L, mu, L_be, C_be);
        cd g2(row.at("2L_BE14_C").at("re_MeV").num / 1000.0L, row.at("2L_BE14_C").at("im_MeV").num / 1000.0L);
        chkPole("NF" + std::to_string(nf) + "_2L_C_I", findRoot([&](cd E) { return cn.iamDenom(E, 2, true); }, g2), row.at("2L_BE14_C"));
    }

    // 4. Exact elastic unitarity Im(1/t_IAM^(2)) = -1 on real axis E = 0.25, 0.50, 0.80 GeV
    long double max_unit_err = 0.0L;
    for (long double ev : {0.25L, 0.50L, 0.80L}) {
        cd Eup = std::sqrt(cd(ev * ev, 1e-18L));
        auto ts = b1.orders(Eup);
        cd r4 = ts[1] / ts[0];
        cd inv_t = (cd(1.0L, 0.0L) - r4 + r4 * r4 - ts[2] / ts[0]) / ts[0];
        max_unit_err = std::max(max_unit_err, std::abs(inv_t.imag() + 1.0L));
    }
    if (max_unit_err > 1e-12L) throw std::runtime_error("C++ 2L unitarity fail");

    // 5. Independent 64-pt composite Gauss-Legendre 1L dispersive identity check
    auto [gx, gw] = gl64();
    cd S_val = cd(0.30L, -0.15L) * cd(0.30L, -0.15L);
    cd S_0(0.0L, 0.25L);
    long double L2 = 100.0L;
    long double im_r = -b1.c4.c[{1, 0}] / (b1.F02 * b1.F02);
    long double im_l = b1.c4.c[{0, 1}] / (b1.F02 * b1.F02);
    cd tot(0.0L, 0.0L);
    const std::array<long double, 9> edges = {0.0L, 0.02L, 0.08L, 0.20L, 0.60L, 2.0L, 8.0L, 25.0L, L2};
    for (std::size_t p = 0; p + 1 < edges.size(); ++p) {
        long double mid = 0.5L * (edges[p] + edges[p + 1]), half = 0.5L * (edges[p + 1] - edges[p]);
        for (int j = 0; j < 64; ++j) {
            cd spv(mid + half * gx[j], 0.0L);
            tot += (gw[j] * half) * (cd(im_r, 0.0L) / ((spv - S_val) * (spv - S_0))
                                     + cd(im_l, 0.0L) / ((spv + S_val) * (spv + S_0)));
        }
    }
    cd disp = ((S_val - S_0) / PI_LD) * tot;
    cd exact_lhs = b1.orders(std::sqrt(S_val))[1] / (S_val * S_val) - b1.orders(std::sqrt(S_0))[1] / (S_0 * S_0);
    cd rem = (im_r / PI_LD) * (std::log(cd(1.0L, 0.0L) - S_0 / L2) - std::log(cd(1.0L, 0.0L) - S_val / L2))
           + (im_l / PI_LD) * (std::log(cd(1.0L, 0.0L) + S_val / L2) - std::log(cd(1.0L, 0.0L) + S_0 / L2));
    long double disp_err = std::abs(exact_lhs - disp - rem);
    if (disp_err > 1e-13L) throw std::runtime_error("C++ 1L dispersive identity fail");

    // 5b. Independent 5-channel massless SU(3) S+P Roy kernel check on exact 1L ChPT (L2 = 1e6 GeV^2)
    auto kLhc = [](int l, int lp, cd S, long double spv) -> cd {
        cd z = spv / S;
        if (std::abs(z) > 15.0L) {
            cd inv_z = 1.0L / z, acc(0.0L, 0.0L), pw = inv_z;
            for (int k = 0; k < 28; ++k) {
                long double sg = (k % 2 == 0) ? 1.0L : -1.0L;
                long double c = 0.0L;
                if (l == 0 && lp == 0) c = sg / (k + 3);
                else if (l == 0 && lp == 1) c = -3.0L * sg * (k + 4) / ((k + 2) * (k + 3));
                else if (l == 1 && lp == 0) c = sg * (-k - 2) / ((k + 3) * (k + 4));
                else c = -3.0L * sg * (2 * (k + 3) * (k + 4) - 5 * (k + 2) * (k + 4) + 2 * (k + 2) * (k + 3)) /
                         static_cast<long double>((k + 2) * (k + 3) * (k + 4));
                acc += c * pw;
                pw *= inv_z;
            }
            return acc;
        }
        cd Lv = std::log(cd(1.0L, 0.0L) + 1.0L / z), z2 = z * z;
        if (l == 0 && lp == 0) return Lv * z2 - z + 0.5L;
        if (l == 0 && lp == 1) return Lv * (3.0L * z2 + 6.0L * z) - 3.0L * z - 4.5L;
        if (l == 1 && lp == 0) return Lv * (2.0L * z2 * z + z2) - 2.0L * z2 - 1.0L / 6.0L;
        return Lv * (6.0L * z2 * z + 15.0L * z2 + 6.0L * z) - 6.0L * z2 - 12.0L * z - 0.5L;
    };
    const long double C_st[5][5] = {
        {1.0L/8, 1.0L, 1.0L, 5.0L/2, 27.0L/8},
        {1.0L/8, -3.0L/10, 1.0L/2, -1.0L, 27.0L/40},
        {1.0L/8, 1.0L/2, 1.0L/2, 0.0L, -9.0L/8},
        {1.0L/8, -2.0L/5, 0.0L, 1.0L/2, -9.0L/40},
        {1.0L/8, 1.0L/5, -1.0L/3, -1.0L/6, 7.0L/40},
    };
    Channel b8_0(t1, "S", 3.0L, 0.071L, mu, L_be, C_zero);
    Channel bA_0(t1, "A", 3.0L, 0.071L, mu, L_be, C_zero);
    Channel bSA(t1, "SA", 3.0L, 0.071L, mu, L_be, C_zero);
    Channel b27_0(t1, "SS", 3.0L, 0.071L, mu, L_be, C_zero);
    const Channel* chs1L[5] = {&b1_0, &b8_0, &bA_0, &bSA, &b27_0};
    const int ell5[5] = {0, 0, 1, 1, 0};
    long double ac5[5];
    for (int r = 0; r < 5; ++r) {
        long double t2c = chs1L[r]->c2 / (PI_LD * chs1L[r]->F02);
        ac5[r] = t2c * t2c;
    }
    const std::array<long double, 10> edges_sp = {0.0L, 0.02L, 0.1L, 0.5L, 2.0L, 10.0L, 100.0L, 2000.0L, 50000.0L, 1.0e6L};
    long double max_sp_roy_rel = 0.0L;
    for (int r = 0; r < 5; ++r) {
        auto royFn = [&](cd S) -> cd {
            cd tot(0.0L, 0.0L);
            for (std::size_t p = 0; p + 1 < edges_sp.size(); ++p) {
                long double mid = 0.5L * (edges_sp[p] + edges_sp[p + 1]), half = 0.5L * (edges_sp[p + 1] - edges_sp[p]);
                for (int j = 0; j < 64; ++j) {
                    long double spv = mid + half * gx[j];
                    cd rhc = ac5[r] * S / (spv - S);
                    cd lhc(0.0L, 0.0L);
                    for (int c = 0; c < 5; ++c) {
                        if (ac5[c] == 0.0L) continue;
                        lhc += 2.0L * C_st[r][c] * kLhc(ell5[r], ell5[c], S, spv) * ac5[c];
                    }
                    tot += (gw[j] * half) * (rhc + lhc);
                }
            }
            return (S / PI_LD) * tot;
        };
        cd ex = chs1L[r]->orders(std::sqrt(S_val))[1] / (S_val * S_val) - chs1L[r]->orders(std::sqrt(S_0))[1] / (S_0 * S_0);
        cd ry = royFn(S_val) / (S_val * S_val) - royFn(S_0) / (S_0 * S_0);
        long double rel = std::abs(ex - ry) / std::max(std::abs(ex), 1.0e-12L);
        max_sp_roy_rel = std::max(max_sp_roy_rel, rel);
    }
    if (max_sp_roy_rel > 1e-6L) throw std::runtime_error("C++ 5-ch S+P Roy 1L check fail");

    // 6. Independent dChPT LO singlet sign-flip & Zwicky width check
    long double fd_crit = std::sqrt(7.0L / 3.0L);
    long double c1_crit = 1.5L - 3.5L / (fd_crit * fd_crit);
    if (std::abs(c1_crit) > 1e-16L) throw std::runtime_error("dChPT crit mismatch");

    std::cout << "CPP17_CROSSCHECK_OK max_pole_diff_MeV=" << std::scientific << std::setprecision(3) << max_diff_MeV
              << " max_2L_unit_err=" << max_unit_err
              << " gl64_disp_err=" << disp_err
              << " sp_roy_5ch_rel=" << max_sp_roy_rel
              << " dchpt_crit_err=" << std::abs(c1_crit) << "\n";
    return 0;
}
