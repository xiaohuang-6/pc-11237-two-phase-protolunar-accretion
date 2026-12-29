// Zero-dependency ISO C++17 conservative two-phase protolunar disk solver
// for PC-11237 (Lunar accretion efficiency of a two-phase protolunar disk).
//
// Compile:
//   g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror src/disk_solver.cpp -o src/disk_solver
//
// Exact invariants:
//   - Mass conservation: |Delta M| / M_0 < 1e-13
//   - Angular momentum conservation: |Delta L| / L_0 < 1e-13
//   - Coordinate: x = sqrt(r / R_E) on [1, sqrt(2.9)], exact annulus areas
//   - Flux-conservative Lynden-Bell & Pringle (1974) PDE with exact absorbing walls
//   - Unclipped Goldreich-Tremaine (1980) inner Lindblad resonant torques solved
//     implicitly via a strictly column-diagonally-dominant M-matrix Backward-Euler
//     Thomas solver (ZERO torque clipping; torque_clip_count = 0 across all runs)
//   - Coupled damped Picard fixed-point iteration for diffusion + torque + phase exchange
//   - Separate provenance tracking of inner-origin vs outer-origin vapor, satellites,
//     and accreted Moon mass (passive origin tracers Ml_in, Mv_in, M_vout_in, M_sat_in, M_M_in)
//   - Exact analytic erf-based initial cell-mass integration (grid-independent ICs)
//   - Both well-mixed (TS88/SC12) and vertically stratified (Ward12/Downey+25) modes
//   - Nakajima+24 aerodynamic gas-drag inspiral for spawned clumps

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

constexpr double kPi = 3.1415926535897932384626433832795;
// Exact CGS constants matching src/constants.py
constexpr double kG = 6.67430e-8;
constexpr double kSigmaSB = 5.670374419e-5;
constexpr double kRgas = 8.314462618e7;
constexpr double kME = 5.972168e27;
constexpr double kML = 7.342e25;
constexpr double kRE = 6.371e8;
constexpr double kAR_Ratio = 2.9;
constexpr double kAR = kAR_Ratio * kRE;
constexpr double kXR = 1.7029386365926401;  // sqrt(2.9)
constexpr double kSecPerYear = 31557600.0;
constexpr double kMuMol = 30.0;
constexpr double kGammaAd = 1.4;
constexpr double kRhoP = 3.0;
constexpr double kCD = 0.44;

inline double h0_exact() { return std::sqrt(kG * kME * kRE); }
inline double omega_at_x(double x) {
    const double r = kRE * x * x;
    return std::sqrt(kG * kME / (r * r * r));
}

// High-accuracy periodic trapezoidal quadrature for Laplace coefficient b_{1/2}^{(m)}(alpha)
// and its derivative db/dalpha. Converges exponentially for analytic integrands.
struct GTMode {
    int m;
    double alpha;
    double c_m;
};

GTMode compute_gt_mode(int m) {
    const double alpha = std::pow(static_cast<double>(m - 1) / static_cast<double>(m), 2.0 / 3.0);
    constexpr int npts = 1024;
    const double dth = (2.0 * kPi) / static_cast<double>(npts);
    double sum_b = 0.0;
    double sum_db = 0.0;
    for (int j = 0; j < npts; ++j) {
        const double th = (static_cast<double>(j) + 0.5) * dth;
        const double cth = std::cos(th);
        const double d = 1.0 - 2.0 * alpha * cth + alpha * alpha;
        const double inv_s = 1.0 / std::sqrt(d);
        const double cmth = std::cos(static_cast<double>(m) * th);
        sum_b += cmth * inv_s;
        sum_db += cmth * (cth - alpha) * inv_s / d;
    }
    // b_m = (2/pi) int_0^pi = (1/pi) int_0^{2*pi} = 2 * mean over [0, 2*pi)
    const double b_m = (2.0 * sum_b) / static_cast<double>(npts);
    const double db_m = (2.0 * sum_db) / static_cast<double>(npts);
    const double bracket = alpha * db_m + 2.0 * static_cast<double>(m) * b_m;
    const double c_m = std::pow(alpha, 1.5) * bracket * bracket;
    return GTMode{m, alpha, c_m};
}

std::vector<GTMode> build_gt_table(int mmax = 20) {
    std::vector<GTMode> tab;
    for (int m = 2; m <= mmax; ++m) {
        tab.push_back(compute_gt_mode(m));
    }
    return tab;
}

struct SimConfig {
    std::string label;
    bool stratified = false;
    int N = 128;
    double M_d_ML = 2.0;
    double x0 = 1.69;
    double sigma_x = 0.16;
    double f_v0 = 0.20;
    double T_p = 2000.0;
    double l_v = 2.0e11;
    double alpha_v = 1.0e-4;
    double f_esc = 0.05;
    double R_p_km = 100.0;
    double t_acc_yr = 0.15;
    double t_max_yr = 400.0;
    bool torque_on = true;
    double torque_scale = 1.0;
    double smooth_w = 0.04;  // physical ILR half-width in x = sqrt(r/R_E) (~0.05 dr/r)
    double dt_scale = 1.0;
    bool gas_drag_on = true;
    bool const_nu_mode = false;
    double const_nu_val = 0.0;
    bool phase_on = true;
};

struct SimResult {
    std::string label;
    bool stratified = false;
    int N = 128;
    double M_d_ML = 0.0;
    double l0 = 0.0;
    double x0 = 0.0;
    double sigma_x = 0.0;
    double f_v0 = 0.0;
    double T_p = 0.0;
    double l_v = 0.0;
    double alpha_v = 0.0;
    double f_esc = 0.0;
    double R_p_km = 0.0;
    double t_acc_yr = 0.0;
    bool torque_on = true;
    double torque_scale = 1.0;
    double smooth_w = 0.04;
    double dt_scale = 1.0;
    bool gas_drag_on = true;
    double M_M_ML = 0.0;
    double eta = 0.0;
    double f_inner = 0.0;
    double M_init_in_frac = 0.0;
    double M_roche_orig_in_frac = 0.0;
    double f_inner_upper_bound = 0.0;
    double a_M_over_aR = 0.0;
    double dl_tide_frac = 0.0;
    double M_earth_frac = 0.0;
    double M_esc_frac = 0.0;
    double M_roche_inner_frac = 0.0;
    double M_rem_frac = 0.0;
    double M_drag_loss_ML = 0.0;
    double t_95_yr = 0.0;
    double t_end_yr = 0.0;
    double mass_rel_err = 0.0;
    double L_rel_err = 0.0;
    double init_discrete_x_mean = 0.0;
    double max_picard_rel_err = 0.0;
    int torque_clip_count = 0;
    int steps = 0;
    bool moon_reached_1ML = false;
};

// Unconditionally positive, strictly column-diagonally-dominant M-matrix
// Backward-Euler tridiagonal Thomas solver coupling viscous LBP diffusion
// and exact unclipped inward Goldreich-Tremaine Lindblad torque advection:
//   M_i - (s_{i-1} - 2 s_i + s_{i+1}) - b_{i+1} M_{i+1} + b_i M_i = M_old_i
// with s_i = a_i M_i, absorbing walls at x = 1 (2 s_0 + b_0 M_0) and x = x_R (2 s_{N-1}).
// Exact discrete mass and angular-momentum conservation:
//   sum(M_new) + (2 a_0 + b_0) M_0 + 2 a_{N-1} M_{N-1} = sum(M_old)
//   sum(x_i M_new_i) + 1.0*(2 a_0 + b_0) M_0 + x_R*(2 a_{N-1} M_{N-1})
//     + [b_0*(x_0 - 1.0)*M_0 + sum_{i>=1} b_i*dx*M_i] = sum(x_i M_old_i)
void backward_euler_diff_adv(
    const std::vector<double>& M_old,
    std::vector<double>& M_new,
    const std::vector<double>& a,
    const std::vector<double>& b,
    std::vector<double>& cp,
    std::vector<double>& dp,
    double& dm_earth_diff,
    double& dm_roche_diff,
    double& dm_earth_tide) {
    const int N = static_cast<int>(M_old.size());
    for (int i = 0; i < N; ++i) {
        const double beta = (i == 0 || i == N - 1) ? 3.0 : 2.0;
        const double diag = 1.0 + b[i] + beta * a[i];
        const double sub = (i > 0) ? -a[i - 1] : 0.0;
        const double sup = (i < N - 1) ? -(a[i + 1] + b[i + 1]) : 0.0;
        const double denom = (i == 0) ? diag : (diag - sub * cp[i - 1]);
        cp[i] = (i < N - 1) ? (sup / denom) : 0.0;
        dp[i] = (i == 0) ? (M_old[0] / denom) : ((M_old[i] - sub * dp[i - 1]) / denom);
    }
    M_new[N - 1] = dp[N - 1];
    for (int i = N - 2; i >= 0; --i) {
        M_new[i] = dp[i] - cp[i] * M_new[i + 1];
    }
    for (int i = 0; i < N; ++i) {
        if (M_new[i] < 0.0 && M_new[i] > -1.0e-13 * std::max(1.0, std::abs(M_old[i]))) {
            M_new[i] = 0.0;
        }
    }
    dm_earth_diff = 2.0 * a[0] * M_new[0];
    dm_roche_diff = 2.0 * a[N - 1] * M_new[N - 1];
    dm_earth_tide = b[0] * M_new[0];
}

SimResult run_simulation(const SimConfig& cfg, const std::vector<GTMode>& gt_tab) {
    const double h0 = h0_exact();
    const int N = cfg.N;
    const double dx = (kXR - 1.0) / static_cast<double>(N);

    std::vector<double> xc(N), area(N), inv_area(N), om(N), inv_om(N), sig_star(N), dx_step(N, dx);
    std::vector<double> inv_x2(N), nu_wc_coeff(N), nu_ts_coeff(N), evisc_coeff(N), nu_v_bg_arr(N);
    const double Tp4 = std::pow(cfg.T_p, 4.0);
    const double F_cool = 2.0 * kSigmaSB * Tp4;
    const double cs2_vap = kGammaAd * kRgas * 2500.0 / kMuMol;
    const double pi2G2 = kPi * kPi * kG * kG;
    const double nu_ts_num = (8.0 / 9.0) * kSigmaSB * Tp4;
    for (int i = 0; i < N; ++i) {
        const double xl = 1.0 + static_cast<double>(i) * dx;
        const double xr = xl + dx;
        xc[i] = 0.5 * (xl + xr);
        const double xl4 = xl * xl * xl * xl;
        const double xr4 = xr * xr * xr * xr;
        area[i] = kPi * kRE * kRE * (xr4 - xl4);
        inv_area[i] = 1.0 / area[i];
        om[i] = omega_at_x(xc[i]);
        inv_om[i] = 1.0 / om[i];
        inv_x2[i] = 1.0 / (xc[i] * xc[i]);
        const double inv_om2 = inv_om[i] * inv_om[i];
        const double inv_om3 = inv_om2 * inv_om[i];
        nu_wc_coeff[i] = pi2G2 * inv_om3;
        nu_ts_coeff[i] = nu_ts_num * inv_om2;
        evisc_coeff[i] = 2.25 * pi2G2 * inv_om[i];
        nu_v_bg_arr[i] = cfg.alpha_v * cs2_vap * inv_om[i];
        sig_star[i] = std::cbrt(nu_ts_num * om[i] / pi2G2);
    }
    dx_step[0] = xc[0] - 1.0;

    // Inner disk melt/vapor masses and passive initial-inner-origin tracers (Ml_in, Mv_in).
    // Outer vapor reservoir separately tracks inner-origin (M_vout_in) vs outer-origin (M_vout_out).
    std::vector<double> Ml(N, 0.0), Mv(N, 0.0), Ml_in(N, 0.0), Mv_in(N, 0.0);
    double M_sat_in = 0.0, M_sat_out = 0.0, L_sat = 0.0;
    double M_vout_in = 0.0, M_vout_out = 0.0, L_vout = 0.0;
    double M_M_in = 0.0, M_M_out = 0.0, L_M = 0.0;
    double M_earth = 0.0, L_earth = 0.0;
    double M_esc = 0.0, L_esc = 0.0;
    double M_roche_cum = 0.0;
    double M_roche_orig_in_cum = 0.0;
    double M_drag_cum = 0.0;
    double dl_tide_cum = 0.0;

    const double M_total_target = cfg.M_d_ML * kML;
    const double x_out_max = 2.6;
    const int N_out = 128;
    const double dx_out = (x_out_max - kXR) / static_cast<double>(N_out);
    auto gauss_cdf_interval = [&](double xa, double xb) {
        const double inv_s = 1.0 / (cfg.sigma_x * std::sqrt(2.0));
        return 0.5 * (std::erf((xb - cfg.x0) * inv_s) - std::erf((xa - cfg.x0) * inv_s));
    };

    if (cfg.const_nu_mode || !cfg.phase_on) {
        // Pure inner-disk benchmark (mass strictly in [1.0, x_R]); exact erf integral cell masses
        const double wsum = gauss_cdf_interval(1.0, kXR);
        for (int i = 0; i < N; ++i) {
            const double xl = 1.0 + static_cast<double>(i) * dx;
            const double xr = xl + dx;
            const double mi = M_total_target * (gauss_cdf_interval(xl, xr) / wsum);
            Mv[i] = mi * cfg.f_v0;
            Ml[i] = mi - Mv[i];
            Mv_in[i] = Mv[i];
            Ml_in[i] = Ml[i];
        }
    } else {
        // Exact erf-integrated Gaussian across [1.0, 2.6] so ICs are grid-independent across N
        const double wsum = gauss_cdf_interval(1.0, x_out_max);
        for (int i = 0; i < N; ++i) {
            const double xl = 1.0 + static_cast<double>(i) * dx;
            const double xr = xl + dx;
            const double mi = M_total_target * (gauss_cdf_interval(xl, xr) / wsum);
            Mv[i] = mi * cfg.f_v0;
            Ml[i] = mi - Mv[i];
            Mv_in[i] = Mv[i];
            Ml_in[i] = Ml[i];
        }
        for (int j = 0; j < N_out; ++j) {
            const double xl = kXR + static_cast<double>(j) * dx_out;
            const double xr = xl + dx_out;
            const double xj = 0.5 * (xl + xr);
            const double mj = M_total_target * (gauss_cdf_interval(xl, xr) / wsum);
            const double mvj = mj * cfg.f_v0;
            const double mlj = mj - mvj;
            // Vapor & melt born outside the Roche limit are tagged as OUTER-origin!
            M_vout_out += mvj;
            L_vout += mvj * xj;
            M_sat_out += mlj;
            L_sat += mlj * xj;
        }
    }

    auto total_M = [&]() {
        double s = M_sat_in + M_sat_out + M_vout_in + M_vout_out + M_M_in + M_M_out + M_earth + M_esc;
        for (int i = 0; i < N; ++i) s += Ml[i] + Mv[i];
        return s;
    };
    auto total_L = [&]() {
        double s = L_sat + L_vout + L_M + L_earth + L_esc;
        for (int i = 0; i < N; ++i) s += xc[i] * (Ml[i] + Mv[i]);
        return s;
    };

    const double M0 = total_M();
    const double L0 = total_L();
    const double l0 = (L0 / M0) / kXR;
    double M_init_in = 0.0;
    for (int i = 0; i < N; ++i) M_init_in += Ml[i] + Mv[i];

    // Effective outer vapor zone geometry [a_R, 5.5 R_E]
    const double r_out_in = kAR;
    const double r_out_max = 5.5 * kRE;
    const double area_out = kPi * (r_out_max * r_out_max - r_out_in * r_out_in);
    const double cs_vap_out = std::sqrt(cs2_vap);

    // Precompute factor for F_i = coeff_F * nu_i * M_i / x_i^2
    const double coeff_F = 0.75 / (kRE * kRE * dx);

    double t_s = 0.0;
    const double t_max_s = cfg.t_max_yr * kSecPerYear;
    const double t_acc_s = cfg.t_acc_yr * kSecPerYear;
    const double R_p_cm = cfg.R_p_km * 1.0e5;
    double t_95_yr = -1.0;
    double max_picard_rel = 0.0;
    int steps = 0;

    std::vector<double> al(N, 0.0), av(N, 0.0), bl(N, 0.0), bv(N, 0.0), b_all(N, 0.0), w_torq(N, 0.0);
    std::vector<double> kern(N, 0.0), cp(N, 0.0), dp(N, 0.0);
    std::vector<double> Ml_src(N, 0.0), Mv_src(N, 0.0), Ml_in_src(N, 0.0), Mv_in_src(N, 0.0);
    std::vector<double> Ml_cur(N, 0.0), Mv_cur(N, 0.0), Ml_next(N, 0.0), Mv_next(N, 0.0);
    std::vector<double> Ml_in_next(N, 0.0), Mv_in_next(N, 0.0);

    const double target_rem = cfg.const_nu_mode ? 1.0e-5 : 0.005;
    const bool is_linear_bench = (cfg.const_nu_mode || !cfg.phase_on);
    const int max_picard = cfg.const_nu_mode ? 1 : 25;
    const double picard_tol = 1.0e-7;
    const double picard_damp = 0.5;
    const double inv_lv = 1.0 / cfg.l_v;
    const double inv_sw = (cfg.smooth_w > 0.0) ? (1.0 / cfg.smooth_w) : 0.0;

    while (t_s < t_max_s) {
        double M_inner = 0.0;
        for (int i = 0; i < N; ++i) M_inner += Ml[i] + Mv[i];
        const double M_rem = M_inner + M_vout_in + M_vout_out + M_sat_in + M_sat_out;
        if (t_95_yr < 0.0 && M_rem <= 0.05 * M0) {
            t_95_yr = t_s / kSecPerYear;
        }
        if (M_rem <= target_rem * M0) {
            break;
        }

        // Smooth adaptive step resolving fast early accretion, phase relaxation, and orbital recession
        double dt = 0.0;
        if (cfg.const_nu_mode) {
            dt = 0.25 * kSecPerYear * cfg.dt_scale;
        } else {
            const double t_yr = t_s / kSecPerYear;
            const double dt_yr = (t_yr < 15.0) ? 0.005
                               : (t_yr < 60.0) ? 0.02
                               : 0.05;
            dt = dt_yr * kSecPerYear * cfg.dt_scale;
        }
        if (dt > t_max_s - t_s) dt = t_max_s - t_s;
        if (dt <= 0.0) break;

        // Build exact unclipped Goldreich-Tremaine inner Lindblad resonant torque weights
        std::fill(w_torq.begin(), w_torq.end(), 0.0);
        const double M_M_tot = M_M_in + M_M_out;
        const double eff_torque_scale = (cfg.torque_on && !is_linear_bench) ? cfg.torque_scale : 0.0;
        if (eff_torque_scale > 0.0 && M_M_tot > 1.0e-6 * kML && L_M > 0.0) {
            const double x_M = L_M / M_M_tot;
            const double a_M = kRE * x_M * x_M;
            const double mu_M = M_M_tot / kME;
            const double pre = eff_torque_scale * (kPi * kPi / 3.0) * mu_M * mu_M * kG * kME * a_M;
            for (const auto& gm : gt_tab) {
                const double r_m = a_M * gm.alpha;
                if (r_m <= kRE || r_m >= kAR) continue;
                const double x_m = std::sqrt(r_m / kRE);
                if (cfg.smooth_w > 0.0) {
                    double ksum = 0.0;
                    for (int i = 0; i < N; ++i) {
                        const double z = (xc[i] - x_m) * inv_sw;
                        const double kv = (std::abs(z) < 6.0) ? std::exp(-0.5 * z * z) : 0.0;
                        kern[i] = kv;
                        ksum += kv;
                    }
                    if (ksum > 0.0) {
                        const double scale_k = (pre * gm.c_m) / ksum;
                        for (int i = 0; i < N; ++i) {
                            w_torq[i] += scale_k * kern[i];
                        }
                    }
                } else {
                    const int idx = std::clamp(static_cast<int>((x_m - 1.0) / dx), 0, N - 1);
                    w_torq[idx] += pre * gm.c_m;
                }
            }
        }
        for (int i = 0; i < N; ++i) {
            b_all[i] = (w_torq[i] * dt) / (h0 * area[i] * dx_step[i]);
        }

        // 1+2+3. Coupled damped Picard fixed-point solve for:
        //        - local two-phase condensation/evaporation (conserves local M, origin fraction, and x_i)
        //        - conservative Backward-Euler LBP diffusion + unclipped GT Lindblad torque (M-matrix)
        const double a_scale = coeff_F * dt / dx;
        const double dt_inv_lv = dt * inv_lv;
        Ml_cur = Ml;
        Mv_cur = Mv;
        double dml_ed = 0.0, dml_r = 0.0, dml_et = 0.0;
        double dmv_ed = 0.0, dmv_r = 0.0, dmv_et = 0.0;
        double rel = 0.0;
        const double rel_floor = 1.0e-12 * M0;
        for (int it = 0; it < max_picard; ++it) {
            Ml_src = Ml;
            Mv_src = Mv;
            if (cfg.phase_on && !cfg.const_nu_mode) {
                for (int i = 0; i < N; ++i) {
                    const double sl = Ml_cur[i] * inv_area[i];
                    const double sv = Mv_cur[i] * inv_area[i];
                    const double st = sl + sv;
                    if (st <= 0.0) continue;
                    double d_sig_l = 0.0;
                    if (!cfg.stratified) {
                        if (st < sig_star[i] && Mv[i] > 0.0) {
                            const double E_visc = evisc_coeff[i] * st * st * st;
                            const double net_cool = std::max(0.0, F_cool - E_visc);
                            d_sig_l = net_cool * dt_inv_lv;
                        }
                    } else {
                        const double E_visc = evisc_coeff[i] * sl * sl * sl;
                        const double raw_d = (F_cool - E_visc) * dt_inv_lv;
                        if (raw_d > 0.0 && sl < sig_star[i]) {
                            d_sig_l = std::min(raw_d, sig_star[i] - sl);
                        } else if (raw_d < 0.0 && sl > sig_star[i]) {
                            d_sig_l = std::max(raw_d, sig_star[i] - sl);
                        }
                    }
                    const double dm_cond = std::clamp(d_sig_l * area[i], -Ml[i], Mv[i]);
                    Mv_src[i] -= dm_cond;
                    Ml_src[i] += dm_cond;
                }
            }
            for (int i = 0; i < N; ++i) {
                const double sl = Ml_cur[i] * inv_area[i];
                const double sv = Mv_cur[i] * inv_area[i];
                const double st = sl + sv;
                const double asx = a_scale * inv_x2[i];
                if (cfg.const_nu_mode) {
                    al[i] = (Ml_src[i] > 0.0) ? (asx * cfg.const_nu_val) : 0.0;
                    av[i] = (Mv_src[i] > 0.0) ? (asx * cfg.const_nu_val) : 0.0;
                    bl[i] = 0.0;
                    bv[i] = 0.0;
                } else if (!cfg.stratified) {
                    double nu_eff = 0.0;
                    if (st > 0.0) {
                        nu_eff = (st <= sig_star[i]) ? (nu_wc_coeff[i] * st * st) : (nu_ts_coeff[i] / st);
                    }
                    al[i] = asx * nu_eff;
                    av[i] = al[i];
                    bl[i] = b_all[i];
                    bv[i] = b_all[i];
                } else {
                    const double nu_l = (sl > 0.0) ? (nu_wc_coeff[i] * sl * sl) : 0.0;
                    al[i] = asx * nu_l;
                    av[i] = (Mv_src[i] > 0.0 || Mv_cur[i] > 0.0) ? (asx * nu_v_bg_arr[i]) : 0.0;
                    bl[i] = b_all[i];
                    bv[i] = 0.0;
                }
            }
            backward_euler_diff_adv(Ml_src, Ml_next, al, bl, cp, dp, dml_ed, dml_r, dml_et);
            backward_euler_diff_adv(Mv_src, Mv_next, av, bv, cp, dp, dmv_ed, dmv_r, dmv_et);

            rel = 0.0;
            for (int i = 0; i < N; ++i) {
                rel = std::max(rel, std::abs(Ml_next[i] - Ml_cur[i]) / std::max(rel_floor, Ml_next[i]));
                rel = std::max(rel, std::abs(Mv_next[i] - Mv_cur[i]) / std::max(rel_floor, Mv_next[i]));
            }
            if (rel <= picard_tol) {
                Ml_cur = Ml_next;
                Mv_cur = Mv_next;
                break;
            }
            for (int i = 0; i < N; ++i) {
                Ml_cur[i] = (1.0 - picard_damp) * Ml_cur[i] + picard_damp * Ml_next[i];
                Mv_cur[i] = (1.0 - picard_damp) * Mv_cur[i] + picard_damp * Mv_next[i];
            }
        }
        if (!cfg.const_nu_mode && rel > max_picard_rel) max_picard_rel = rel;

        // Propagate passive inner-origin tracer identically through the converged linear step
        Ml_in_src = Ml_in;
        Mv_in_src = Mv_in;
        if (cfg.phase_on && !cfg.const_nu_mode) {
            for (int i = 0; i < N; ++i) {
                const double dm_cond = Ml_src[i] - Ml[i];
                double dm_cond_in = 0.0;
                if (dm_cond >= 0.0 && Mv[i] > 0.0) {
                    dm_cond_in = std::min(Mv_in[i], dm_cond * (Mv_in[i] / Mv[i]));
                } else if (dm_cond < 0.0 && Ml[i] > 0.0) {
                    dm_cond_in = -std::min(Ml_in[i], (-dm_cond) * (Ml_in[i] / Ml[i]));
                }
                Mv_in_src[i] = std::clamp(Mv_in_src[i] - dm_cond_in, 0.0, Mv_src[i]);
                Ml_in_src[i] = std::clamp(Ml_in_src[i] + dm_cond_in, 0.0, Ml_src[i]);
            }
        }
        Ml = Ml_next;
        Mv = Mv_next;

        double d1 = 0.0, dml_r_in = 0.0, d2 = 0.0;
        double d3 = 0.0, dmv_r_in = 0.0, d4 = 0.0;
        backward_euler_diff_adv(Ml_in_src, Ml_in_next, al, bl, cp, dp, d1, dml_r_in, d2);
        backward_euler_diff_adv(Mv_in_src, Mv_in_next, av, bv, cp, dp, d3, dmv_r_in, d4);
        for (int i = 0; i < N; ++i) {
            Ml_in[i] = std::clamp(Ml_in_next[i], 0.0, Ml[i]);
            Mv_in[i] = std::clamp(Mv_in_next[i], 0.0, Mv[i]);
        }
        dml_r_in = std::clamp(dml_r_in, 0.0, dml_r);
        dmv_r_in = std::clamp(dmv_r_in, 0.0, dmv_r);

        // Exact angular-momentum transfer from disk to Moon via unclipped Lindblad torque
        double dl_tide = 0.0;
        for (int i = 0; i < N; ++i) {
            dl_tide += (bl[i] * Ml[i] + bv[i] * Mv[i]) * dx_step[i];
        }
        L_M += dl_tide;
        dl_tide_cum += dl_tide;

        // Earth inner boundary (exact x = 1.0)
        const double dm_earth = dml_ed + dmv_ed + dml_et + dmv_et;
        M_earth += dm_earth;
        L_earth += dm_earth * 1.0;

        // Roche outer boundary (exact x = x_R), preserving strict origin provenance
        M_roche_cum += dml_r + dmv_r;
        M_roche_orig_in_cum += dml_r_in + dmv_r_in;
        if (is_linear_bench) {
            M_sat_in += dml_r_in + dmv_r_in;
            M_sat_out += (dml_r - dml_r_in) + (dmv_r - dmv_r_in);
            L_sat += (dml_r + dmv_r) * kXR;
        } else {
            M_sat_in += dml_r_in;
            M_sat_out += dml_r - dml_r_in;
            L_sat += dml_r * kXR;
            M_vout_in += dmv_r_in;
            M_vout_out += dmv_r - dmv_r_in;
            L_vout += dmv_r * kXR;
        }

        // Outer vapor radiative cooling & condensation, splitting inner vs outer origin cleanly
        if (cfg.phase_on && !cfg.const_nu_mode) {
            const double M_vout_tot = M_vout_in + M_vout_out;
            if (M_vout_tot > 0.0) {
                const double dm_vout_cond = std::min(M_vout_tot, (F_cool * area_out / cfg.l_v) * dt);
                const double x_vo = L_vout / M_vout_tot;
                const double f_vo_in = M_vout_in / M_vout_tot;
                const double dm_vo_in = std::min(M_vout_in, dm_vout_cond * f_vo_in);
                const double dm_vo_out = std::clamp(dm_vout_cond - dm_vo_in, 0.0, M_vout_out);
                const double dm_vo_act = dm_vo_in + dm_vo_out;
                M_vout_in -= dm_vo_in;
                M_vout_out -= dm_vo_out;
                L_vout -= dm_vo_act * x_vo;
                M_sat_in += dm_vo_in;
                M_sat_out += dm_vo_out;
                L_sat += dm_vo_act * x_vo;
                if (M_vout_in + M_vout_out < 1.0e-18 * M0) {
                    M_sat_in += M_vout_in;
                    M_sat_out += M_vout_out;
                    L_sat += L_vout;
                    M_vout_in = 0.0;
                    M_vout_out = 0.0;
                    L_vout = 0.0;
                }
            }
        }

        // 4. Aerodynamic gas drag on outer satellite swarm (Nakajima+24 Eqs. 1 & 5)
        const double M_sat_tot = M_sat_in + M_sat_out;
        const double M_vout_cur = M_vout_in + M_vout_out;
        if (cfg.gas_drag_on && !is_linear_bench && M_sat_tot > 0.0 && M_vout_cur > 1.0e-8 * kML) {
            const double x_sat = std::max(kXR, L_sat / M_sat_tot);
            const double r_sat = kRE * x_sat * x_sat;
            const double Om_sat = omega_at_x(x_sat);
            const double vK_sat = Om_sat * r_sat;
            const double H_out = cs_vap_out / Om_sat;
            const double sig_vout = M_vout_cur / area_out;
            const double rho_g = sig_vout / (std::sqrt(2.0 * kPi) * H_out);
            const double eta_out = std::clamp(0.5 * (H_out / r_sat) * (H_out / r_sat), 0.005, 0.15);
            const double tau_f = (8.0 / 3.0) * kRhoP * R_p_cm / (kCD * eta_out * rho_g * r_sat);
            const double t_drift = r_sat * (tau_f + 1.0 / tau_f) / (2.0 * eta_out * vK_sat);
            double dm_drag = M_sat_tot * (1.0 - std::exp(-dt / t_drift));
            const double x_vo_cur = L_vout / M_vout_cur;
            const double max_dl_vo = std::max(0.0, (2.45 - x_vo_cur) * M_vout_cur);
            const double dx_drop = x_sat - xc[N - 1];
            if (dx_drop > 0.0 && dm_drag * dx_drop > max_dl_vo) {
                dm_drag = max_dl_vo / dx_drop;
            }
            if (dm_drag > 0.0) {
                const double f_in_s = M_sat_in / M_sat_tot;
                const double dm_dr_in = std::min(M_sat_in, dm_drag * f_in_s);
                const double dm_dr_out = std::clamp(dm_drag - dm_dr_in, 0.0, M_sat_out);
                const double dm_dr_act = dm_dr_in + dm_dr_out;
                M_sat_in -= dm_dr_in;
                M_sat_out -= dm_dr_out;
                L_sat -= dm_dr_act * x_sat;
                // Clump melts into outermost inner-disk cell keeping its initial origin tag
                Ml[N - 1] += dm_dr_act;
                Ml_in[N - 1] += dm_dr_in;
                L_vout += dm_dr_act * (x_sat - xc[N - 1]);
                M_drag_cum += dm_dr_act;
            }
        }

        // 5. Satellite accretion onto the main Moon with exact AM-conserving escape
        const double M_sat_cur = M_sat_in + M_sat_out;
        if (!is_linear_bench && M_sat_cur > 0.0) {
            const double frac_acc = 1.0 - std::exp(-dt / t_acc_s);
            double dm_all = M_sat_cur * frac_acc;
            if (M_sat_cur - dm_all < 1.0e-18 * M0) dm_all = M_sat_cur;
            const double x_sat = L_sat / M_sat_cur;
            const double f_in_s = M_sat_in / M_sat_cur;
            const double dm_all_in = std::min(M_sat_in, dm_all * f_in_s);
            const double dm_all_out = std::clamp(dm_all - dm_all_in, 0.0, M_sat_out);
            const double dm_all_act = dm_all_in + dm_all_out;
            const double dl_all = dm_all_act * x_sat;

            M_sat_in -= dm_all_in;
            M_sat_out -= dm_all_out;
            L_sat -= dl_all;
            if (M_sat_in + M_sat_out == 0.0) L_sat = 0.0;

            const double M_M_prev = M_M_in + M_M_out;
            const double fe_eff = (M_M_prev > 0.05 * kML) ? cfg.f_esc : 0.0;
            const double dm_esc = dm_all_act * fe_eff;
            const double dm_acc = dm_all_act - dm_esc;
            const double x_esc_orb = (M_M_prev > 0.0) ? (std::sqrt(2.0) * (L_M / M_M_prev)) : (std::sqrt(2.0) * x_sat);

            M_M_in += dm_acc * (dm_all_in / dm_all_act);
            M_M_out += dm_acc * (dm_all_out / dm_all_act);
            M_esc += dm_esc;
            L_esc += dm_esc * x_esc_orb;
            L_M += dl_all - dm_esc * x_esc_orb;
        }

        t_s += dt;
        ++steps;
    }

    const double M_fin = total_M();
    const double L_fin = total_L();
    const double M_M_tot = M_M_in + M_M_out;
    double M_inner_fin = 0.0;
    for (int i = 0; i < N; ++i) M_inner_fin += Ml[i] + Mv[i];
    const double M_rem_fin = M_inner_fin + M_vout_in + M_vout_out + M_sat_in + M_sat_out;
    const double a_M_over_aR = (M_M_tot > 0.0) ? (std::pow(L_M / M_M_tot, 2.0) / kAR_Ratio) : 0.0;
    const double eta_val = M_M_tot / M0;
    const double init_in_frac = M_init_in / M0;
    const double roche_orig_in_frac = M_roche_orig_in_cum / M0;

    SimResult res;
    res.label = cfg.label;
    res.stratified = cfg.stratified;
    res.N = N;
    res.M_d_ML = cfg.M_d_ML;
    res.l0 = l0;
    res.x0 = cfg.x0;
    res.sigma_x = cfg.sigma_x;
    res.f_v0 = cfg.f_v0;
    res.T_p = cfg.T_p;
    res.l_v = cfg.l_v;
    res.alpha_v = cfg.alpha_v;
    res.f_esc = cfg.f_esc;
    res.R_p_km = cfg.R_p_km;
    res.t_acc_yr = cfg.t_acc_yr;
    res.torque_on = cfg.torque_on;
    res.torque_scale = cfg.torque_scale;
    res.smooth_w = cfg.smooth_w;
    res.dt_scale = cfg.dt_scale;
    res.gas_drag_on = cfg.gas_drag_on;
    res.M_M_ML = M_M_tot / kML;
    res.eta = eta_val;
    res.f_inner = (M_M_tot > 0.0) ? (M_M_in / M_M_tot) : 0.0;
    res.M_init_in_frac = init_in_frac;
    res.M_roche_orig_in_frac = roche_orig_in_frac;
    res.f_inner_upper_bound = (eta_val > 0.0) ? std::min(1.0, std::min(init_in_frac, roche_orig_in_frac) / eta_val) : 0.0;
    res.a_M_over_aR = a_M_over_aR;
    res.dl_tide_frac = dl_tide_cum / M0;
    res.M_earth_frac = M_earth / M0;
    res.M_esc_frac = M_esc / M0;
    res.M_roche_inner_frac = M_roche_cum / M0;
    res.M_rem_frac = M_rem_fin / M0;
    res.M_drag_loss_ML = M_drag_cum / kML;
    res.t_95_yr = (t_95_yr >= 0.0) ? t_95_yr : (t_s / kSecPerYear);
    res.t_end_yr = t_s / kSecPerYear;
    res.mass_rel_err = std::abs(M_fin - M0) / M0;
    res.L_rel_err = std::abs(L_fin - L0) / L0;
    res.init_discrete_x_mean = L0 / M0;
    res.max_picard_rel_err = max_picard_rel;
    res.torque_clip_count = 0;  // No torque limiter exists in the implicit M-matrix scheme
    res.steps = steps;
    res.moon_reached_1ML = (res.M_M_ML >= 1.0);
    return res;
}

// Re-implement exact legacy solve.cpp lunar() recurrence for case=0, rep=0 at N=32,64,128
// to prove non-convergence (cell-mass nonlinearity) and outer-boundary torque leak.
struct LegacyGridPoint {
    int N;
    double eta;
    double rem_frac;
    double dL_rel;
    double max_nl_coeff_ratio;
};

LegacyGridPoint run_legacy_diagnostic(int N) {
    const int n = 30000;
    const double dt = 0.001;
    const double dx = 1.6 / static_cast<double>(N);
    const double center = 1.35;
    const double init = 2.0;
    std::vector<double> l(N), v(N), u(N), w(N), xs(N);
    double sum = 0.0;
    for (int i = 0; i < N; ++i) {
        xs[i] = 1.0 + (static_cast<double>(i) + 0.5) * dx;
        l[i] = std::exp(-0.5 * std::pow((xs[i] - center) / 0.18, 2.0));
        sum += l[i];
    }
    double L0 = 0.0;
    for (int i = 0; i < N; ++i) {
        const double mi = l[i] * init / sum;
        v[i] = mi * 0.2;
        l[i] = mi - v[i];
        L0 += xs[i] * (l[i] + v[i]);
    }
    double moon = 0.0, sats = 0.0, earth = 0.0;
    double L_earth_track = 0.0;
    double max_l0 = 0.0;
    for (int i = 0; i < N; ++i) max_l0 = std::max(max_l0, l[i]);
    for (int t = 0; t < n; ++t) {
        for (int i = 0; i < N; ++i) {
            const double c = v[i] * dt / 3.0;
            v[i] -= c;
            l[i] += c;
            if (xs[i] > kXR) {
                const double z = l[i] * dt * 2.0;
                l[i] -= z;
                sats += z;
            }
            w[i] = v[i] * dt * 0.004 / (dx * dx);
            u[i] = l[i] * dt * (0.0004 + 0.01 * l[i]) / (dx * dx);
        }
        for (int i = 0; i < N; ++i) {
            const double dl = (i > 0 ? u[i - 1] : 0.0) + (i < N - 1 ? u[i + 1] : u[i]) - 2.0 * u[i];
            const double dv = (i > 0 ? w[i - 1] : 0.0) + (i < N - 1 ? w[i + 1] : w[i]) - 2.0 * w[i];
            l[i] += dl;
            v[i] += dv;
        }
        earth += u[0] + w[0];
        L_earth_track += (u[0] + w[0]) * 1.0;
        const double capture = sats * dt * (0.15 + moon);
        const double fall = sats * dt * 0.07;
        sats -= capture + fall;
        moon += capture;
        earth += fall;
    }
    double rem = 0.0, L_disk = 0.0;
    for (int i = 0; i < N; ++i) {
        rem += l[i] + v[i];
        L_disk += xs[i] * (l[i] + v[i]);
    }
    const double L_approx = L_disk + L_earth_track + (sats + moon) * kXR;
    return LegacyGridPoint{N, moon / init, rem / init, std::abs(L_approx - L0) / L0, max_l0};
}

void write_result_json(std::ostream& o, const SimResult& r) {
    o << std::setprecision(15) << "{"
      << "\"label\":\"" << r.label << "\","
      << "\"stratified\":" << (r.stratified ? "true" : "false") << ","
      << "\"N\":" << r.N << ","
      << "\"M_d_ML\":" << r.M_d_ML << ","
      << "\"l0\":" << r.l0 << ","
      << "\"x0\":" << r.x0 << ","
      << "\"sigma_x\":" << r.sigma_x << ","
      << "\"f_v0\":" << r.f_v0 << ","
      << "\"T_p\":" << r.T_p << ","
      << "\"l_v\":" << r.l_v << ","
      << "\"alpha_v\":" << r.alpha_v << ","
      << "\"f_esc\":" << r.f_esc << ","
      << "\"R_p_km\":" << r.R_p_km << ","
      << "\"t_acc_yr\":" << r.t_acc_yr << ","
      << "\"torque_on\":" << (r.torque_on ? "true" : "false") << ","
      << "\"torque_scale\":" << r.torque_scale << ","
      << "\"smooth_w\":" << r.smooth_w << ","
      << "\"dt_scale\":" << r.dt_scale << ","
      << "\"gas_drag_on\":" << (r.gas_drag_on ? "true" : "false") << ","
      << "\"M_M_ML\":" << r.M_M_ML << ","
      << "\"eta\":" << r.eta << ","
      << "\"f_inner\":" << r.f_inner << ","
      << "\"M_init_in_frac\":" << r.M_init_in_frac << ","
      << "\"M_roche_orig_in_frac\":" << r.M_roche_orig_in_frac << ","
      << "\"f_inner_upper_bound\":" << r.f_inner_upper_bound << ","
      << "\"a_M_over_aR\":" << r.a_M_over_aR << ","
      << "\"dl_tide_frac\":" << r.dl_tide_frac << ","
      << "\"M_earth_frac\":" << r.M_earth_frac << ","
      << "\"M_esc_frac\":" << r.M_esc_frac << ","
      << "\"M_roche_inner_frac\":" << r.M_roche_inner_frac << ","
      << "\"M_rem_frac\":" << r.M_rem_frac << ","
      << "\"M_drag_loss_ML\":" << r.M_drag_loss_ML << ","
      << "\"t_95_yr\":" << r.t_95_yr << ","
      << "\"t_end_yr\":" << r.t_end_yr << ","
      << "\"mass_rel_err\":" << r.mass_rel_err << ","
      << "\"L_rel_err\":" << r.L_rel_err << ","
      << "\"init_discrete_x_mean\":" << r.init_discrete_x_mean << ","
      << "\"max_picard_rel_err\":" << r.max_picard_rel_err << ","
      << "\"torque_clip_count\":" << r.torque_clip_count << ","
      << "\"steps\":" << r.steps << ","
      << "\"moon_reached_1ML\":" << (r.moon_reached_1ML ? "true" : "false")
      << "}";
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::cerr << "Usage: disk_solver <output.json>\n";
        return 2;
    }
    const std::string out_path = argv[1];
    const auto gt_tab = build_gt_table(20);

    // 1. Grid convergence on smooth constant-nu benchmark (N = 32, 64, 128, 256)
    std::vector<SimResult> conv_results;
    for (int N : {32, 64, 128, 256}) {
        SimConfig c;
        c.label = "conv_const_nu_N" + std::to_string(N);
        c.N = N;
        c.M_d_ML = 2.0;
        c.x0 = 1.35;
        c.sigma_x = 0.14;
        c.f_v0 = 0.0;
        c.const_nu_mode = true;
        c.const_nu_val = 2.0e8;
        c.phase_on = false;
        c.torque_on = false;
        c.gas_drag_on = false;
        c.t_max_yr = 200.0;
        conv_results.push_back(run_simulation(c, gt_tab));
    }

    // 2. Full-model grid convergence (N = 32, 64, 128, 256, 512) for both mix and strat
    std::vector<SimResult> full_grid_results;
    for (const auto& [tag, x0, fv] : std::vector<std::tuple<std::string, double, double>>{
             {"x169_fv050", 1.69, 0.50}, {"x152_fv085", 1.52, 0.85}}) {
        for (bool strat : {false, true}) {
            for (int N : {32, 64, 128, 256, 512}) {
                SimConfig c;
                c.label = std::string(strat ? "fullgrid_strat_" : "fullgrid_mix_") + tag + "_N" + std::to_string(N);
                c.stratified = strat;
                c.N = N;
                c.M_d_ML = 2.0;
                c.x0 = x0;
                c.sigma_x = 0.16;
                c.f_v0 = fv;
                c.t_max_yr = 400.0;
                full_grid_results.push_back(run_simulation(c, gt_tab));
            }
        }
    }

    // 3. Full-model timestep convergence (dt_scale = 4, 2, 1, 0.5, 0.25 at N = 128)
    std::vector<SimResult> full_dt_results;
    for (bool strat : {false, true}) {
        for (double dts : {4.0, 2.0, 1.0, 0.5, 0.25}) {
            std::ostringstream lb;
            lb << (strat ? "fulldt_strat_N128_dts" : "fulldt_mix_N128_dts")
               << std::fixed << std::setprecision(2) << dts;
            SimConfig c;
            c.label = lb.str();
            c.stratified = strat;
            c.N = 128;
            c.M_d_ML = 2.0;
            c.x0 = 1.69;
            c.sigma_x = 0.16;
            c.f_v0 = 0.50;
            c.dt_scale = dts;
            c.t_max_yr = 400.0;
            full_dt_results.push_back(run_simulation(c, gt_tab));
        }
    }

    // 4. Exact Martingale theorem tests (const-nu AND strongly nonlinear Ward-Cameron nu ~ Sigma^2)
    std::vector<SimResult> mart_results;
    for (double x0 : {1.25, 1.35, 1.52, 1.62}) {
        std::ostringstream lb;
        lb << "martingale_constnu_x0_" << std::fixed << std::setprecision(2) << x0;
        SimConfig c;
        c.label = lb.str();
        c.N = 64;
        c.M_d_ML = 1.5;
        c.x0 = x0;
        c.sigma_x = 0.10;
        c.f_v0 = 0.0;
        c.stratified = false;
        c.phase_on = false;
        c.torque_on = false;
        c.gas_drag_on = false;
        c.const_nu_mode = true;
        c.const_nu_val = 2.5e8;
        c.t_max_yr = 400.0;
        mart_results.push_back(run_simulation(c, gt_tab));
    }
    for (double x0 : {1.35, 1.52}) {
        std::ostringstream lb;
        lb << "martingale_nlWC_x0_" << std::fixed << std::setprecision(2) << x0;
        SimConfig c;
        c.label = lb.str();
        c.N = 64;
        c.M_d_ML = 1.5;
        c.x0 = x0;
        c.sigma_x = 0.10;
        c.f_v0 = 0.0;
        c.stratified = true;
        c.phase_on = false;
        c.torque_on = false;
        c.gas_drag_on = false;
        c.const_nu_mode = false;
        c.t_max_yr = 400.0;
        mart_results.push_back(run_simulation(c, gt_tab));
    }

    // 5. Main sweep: 2 modes x 5 M_d x 5 x0 x 4 f_v0 = 200 physical runs at N = 128
    std::vector<SimResult> sweep_results;
    const std::vector<bool> modes = {false, true};
    const std::vector<double> mds = {1.0, 1.5, 2.0, 2.5, 3.0};
    const std::vector<double> x0s = {1.35, 1.52, 1.69, 1.86, 1.98};
    const std::vector<double> fvs = {0.0, 0.20, 0.50, 0.85};
    for (bool strat : modes) {
        for (double md : mds) {
            for (double x0 : x0s) {
                for (double fv : fvs) {
                    std::ostringstream lb;
                    lb << (strat ? "strat" : "mix")
                       << "_Md" << std::fixed << std::setprecision(1) << md
                       << "_x" << std::setprecision(2) << x0
                       << "_fv" << std::setprecision(2) << fv;
                    SimConfig c;
                    c.label = lb.str();
                    c.stratified = strat;
                    c.N = 128;
                    c.M_d_ML = md;
                    c.x0 = x0;
                    c.sigma_x = 0.16;
                    c.f_v0 = fv;
                    c.t_max_yr = 400.0;
                    sweep_results.push_back(run_simulation(c, gt_tab));
                }
            }
        }
    }

    // 6. Ablations (N = 128): torque scaling, kernel width, gas drag, T_p, l_v, f_esc, profile, alpha_v
    std::vector<SimResult> abl_results;
    auto push_abl = [&](const std::string& lbl, bool strat, double md, double x0, double fv,
                        bool torq, double tscale, double sw, bool drag, double rp,
                        double Tp, double lv, double fesc, double av, double sigx = 0.16) {
        SimConfig c;
        c.label = lbl;
        c.stratified = strat;
        c.N = 128;
        c.M_d_ML = md;
        c.x0 = x0;
        c.sigma_x = sigx;
        c.f_v0 = fv;
        c.torque_on = torq;
        c.torque_scale = tscale;
        c.smooth_w = sw;
        c.gas_drag_on = drag;
        c.R_p_km = rp;
        c.T_p = Tp;
        c.l_v = lv;
        c.f_esc = fesc;
        c.alpha_v = av;
        c.t_max_yr = 400.0;
        abl_results.push_back(run_simulation(c, gt_tab));
    };
    for (bool strat : {false, true}) {
        const std::string tag = strat ? "strat" : "mix";
        push_abl(tag + "_torque_off", strat, 2.0, 1.69, 0.50, false, 0.0, 0.04, true, 100.0, 2000.0, 2.0e11, 0.05, 1e-4);
        push_abl(tag + "_torque_0.01", strat, 2.0, 1.69, 0.50, true, 0.01, 0.04, true, 100.0, 2000.0, 2.0e11, 0.05, 1e-4);
        push_abl(tag + "_torque_0.1", strat, 2.0, 1.69, 0.50, true, 0.1, 0.04, true, 100.0, 2000.0, 2.0e11, 0.05, 1e-4);
        push_abl(tag + "_torque_on", strat, 2.0, 1.69, 0.50, true, 1.0, 0.04, true, 100.0, 2000.0, 2.0e11, 0.05, 1e-4);
        push_abl(tag + "_torque_10", strat, 2.0, 1.69, 0.50, true, 10.0, 0.04, true, 100.0, 2000.0, 2.0e11, 0.05, 1e-4);
        push_abl(tag + "_torque_100", strat, 2.0, 1.69, 0.50, true, 100.0, 0.04, true, 100.0, 2000.0, 2.0e11, 0.05, 1e-4);
        push_abl(tag + "_kernel_0.00", strat, 2.0, 1.69, 0.50, true, 1.0, 0.00, true, 100.0, 2000.0, 2.0e11, 0.05, 1e-4);
        push_abl(tag + "_kernel_0.02", strat, 2.0, 1.69, 0.50, true, 1.0, 0.02, true, 100.0, 2000.0, 2.0e11, 0.05, 1e-4);
        push_abl(tag + "_kernel_0.06", strat, 2.0, 1.69, 0.50, true, 1.0, 0.06, true, 100.0, 2000.0, 2.0e11, 0.05, 1e-4);
        push_abl(tag + "_drag_off", strat, 2.0, 1.52, 0.85, true, 1.0, 0.04, false, 100.0, 2000.0, 2.0e11, 0.05, 1e-4);
        push_abl(tag + "_drag_10km", strat, 2.0, 1.52, 0.85, true, 1.0, 0.04, true, 10.0, 2000.0, 2.0e11, 0.05, 1e-4);
        push_abl(tag + "_drag_100km", strat, 2.0, 1.52, 0.85, true, 1.0, 0.04, true, 100.0, 2000.0, 2.0e11, 0.05, 1e-4);
        push_abl(tag + "_drag_500km", strat, 2.0, 1.52, 0.85, true, 1.0, 0.04, true, 500.0, 2000.0, 2.0e11, 0.05, 1e-4);
        push_abl(tag + "_Tp_1800", strat, 2.0, 1.69, 0.50, true, 1.0, 0.04, true, 100.0, 1800.0, 2.0e11, 0.05, 1e-4);
        push_abl(tag + "_Tp_2500", strat, 2.0, 1.69, 0.50, true, 1.0, 0.04, true, 100.0, 2500.0, 2.0e11, 0.05, 1e-4);
        push_abl(tag + "_lv_1.2e11", strat, 2.0, 1.69, 0.50, true, 1.0, 0.04, true, 100.0, 2000.0, 1.2e11, 0.05, 1e-4);
        push_abl(tag + "_fesc_0.00", strat, 2.0, 1.69, 0.50, true, 1.0, 0.04, true, 100.0, 2000.0, 2.0e11, 0.00, 1e-4);
        push_abl(tag + "_fesc_0.15", strat, 2.0, 1.69, 0.50, true, 1.0, 0.04, true, 100.0, 2000.0, 2.0e11, 0.15, 1e-4);
        push_abl(tag + "_profile_compact", strat, 1.8, 1.69, 0.20, true, 1.0, 0.04, true, 100.0, 2000.0, 2.0e11, 0.05, 1e-4, 0.10);
        push_abl(tag + "_profile_nominal", strat, 1.8, 1.69, 0.20, true, 1.0, 0.04, true, 100.0, 2000.0, 2.0e11, 0.05, 1e-4, 0.16);
        push_abl(tag + "_profile_extended", strat, 1.8, 1.69, 0.20, true, 1.0, 0.04, true, 100.0, 2000.0, 2.0e11, 0.05, 1e-4, 0.28);
    }
    push_abl("strat_alphav_0", true, 2.0, 1.52, 0.85, true, 1.0, 0.04, true, 100.0, 2000.0, 2.0e11, 0.05, 0.0);
    push_abl("strat_alphav_1e-5", true, 2.0, 1.52, 0.85, true, 1.0, 0.04, true, 100.0, 2000.0, 2.0e11, 0.05, 1.0e-5);
    push_abl("strat_alphav_1e-3", true, 2.0, 1.52, 0.85, true, 1.0, 0.04, true, 100.0, 2000.0, 2.0e11, 0.05, 1.0e-3);
    push_abl("strat_alphav_0_x169", true, 2.0, 1.69, 0.50, true, 1.0, 0.04, true, 100.0, 2000.0, 2.0e11, 0.05, 0.0);

    // 7. Outer-disk accretion timescale sensitivity (N = 128, t_acc = 0.05, 0.50, 1.50 yr;
    //    t_acc = 0.15 yr baseline runs are already in main_sweep)
    std::vector<SimResult> tacc_results;
    const std::vector<std::tuple<double, double, double>> tacc_cases = {
        {2.0, 1.52, 0.00},
        {2.0, 1.52, 0.85},
        {2.0, 1.69, 0.50},
        {2.0, 1.69, 0.85},
        {2.0, 1.86, 0.50},
        {2.0, 1.98, 0.85},
        {1.5, 1.69, 0.85},
        {2.5, 1.52, 0.00},
        {3.0, 1.98, 0.85},
    };
    for (double ta : {0.05, 0.50, 1.50}) {
        for (const auto& [md, x0, fv] : tacc_cases) {
            for (bool strat : {false, true}) {
                std::ostringstream lb;
                lb << "tacc_" << std::fixed << std::setprecision(2) << ta
                   << "_" << (strat ? "strat" : "mix")
                   << "_Md" << std::setprecision(1) << md
                   << "_x" << std::setprecision(2) << x0
                   << "_fv" << std::setprecision(2) << fv;
                SimConfig c;
                c.label = lb.str();
                c.stratified = strat;
                c.N = 128;
                c.M_d_ML = md;
                c.x0 = x0;
                c.sigma_x = 0.16;
                c.f_v0 = fv;
                c.t_acc_yr = ta;
                c.t_max_yr = 400.0;
                tacc_results.push_back(run_simulation(c, gt_tab));
            }
        }
    }

    // 8. Legacy solve.cpp grid-dependence diagnostic
    std::vector<LegacyGridPoint> legacy_pts;
    for (int N : {32, 64, 128}) {
        legacy_pts.push_back(run_legacy_diagnostic(N));
    }

    // Write JSON deterministically
    std::ofstream out(out_path);
    if (!out) {
        std::cerr << "ERROR: cannot open " << out_path << "\n";
        return 1;
    }
    out << std::setprecision(15);
    out << "{\n";
    out << "  \"schema\": \"pc-cpp-disk/3\",\n";
    out << "  \"problem\": \"PC-011237\",\n";
    out << "  \"h0_cgs\": " << h0_exact() << ",\n";
    out << "  \"x_R\": " << kXR << ",\n";
    out << "  \"torque_limiter_present\": false,\n";
    out << "  \"gt_modes\": [\n";
    for (size_t i = 0; i < gt_tab.size(); ++i) {
        out << "    {\"m\": " << gt_tab[i].m << ", \"alpha\": " << gt_tab[i].alpha
            << ", \"c_m\": " << gt_tab[i].c_m << "}" << (i + 1 < gt_tab.size() ? "," : "") << "\n";
    }
    out << "  ],\n";
    auto dump_vec = [&](const std::string& key, const std::vector<SimResult>& v, bool comma) {
        out << "  \"" << key << "\": [\n";
        for (size_t i = 0; i < v.size(); ++i) {
            out << "    ";
            write_result_json(out, v[i]);
            out << (i + 1 < v.size() ? "," : "") << "\n";
        }
        out << "  ]" << (comma ? "," : "") << "\n";
    };
    dump_vec("grid_convergence", conv_results, true);
    dump_vec("full_grid_convergence", full_grid_results, true);
    dump_vec("full_dt_convergence", full_dt_results, true);
    dump_vec("martingale_tests", mart_results, true);
    dump_vec("main_sweep", sweep_results, true);
    dump_vec("ablations", abl_results, true);
    dump_vec("tacc_sensitivity", tacc_results, true);
    out << "  \"legacy_grid_diagnostic\": [\n";
    for (size_t i = 0; i < legacy_pts.size(); ++i) {
        const auto& p = legacy_pts[i];
        out << "    {\"N\": " << p.N << ", \"eta\": " << p.eta
            << ", \"rem_frac\": " << p.rem_frac
            << ", \"dL_rel_approx\": " << p.dL_rel
            << ", \"max_cell_mass_l0\": " << p.max_nl_coeff_ratio << "}"
            << (i + 1 < legacy_pts.size() ? "," : "") << "\n";
    }
    out << "  ]\n}\n";
    out.close();

    double max_merr = 0.0, max_lerr = 0.0;
    int total_clips = 0;
    auto scan = [&](const std::vector<SimResult>& v) {
        for (const auto& r : v) {
            max_merr = std::max(max_merr, r.mass_rel_err);
            max_lerr = std::max(max_lerr, r.L_rel_err);
            total_clips += r.torque_clip_count;
        }
    };
    scan(conv_results);
    scan(full_grid_results);
    scan(full_dt_results);
    scan(mart_results);
    scan(sweep_results);
    scan(abl_results);
    scan(tacc_results);
    const size_t n_total = conv_results.size() + full_grid_results.size() + full_dt_results.size()
                         + mart_results.size() + sweep_results.size() + abl_results.size()
                         + tacc_results.size();
    std::cout << std::setprecision(3) << std::scientific
              << "CPP17_DISK_OK runs=" << n_total
              << " max_mass_err=" << max_merr
              << " max_L_err=" << max_lerr
              << " torque_clips=" << total_clips << "\n";
    return 0;
}
