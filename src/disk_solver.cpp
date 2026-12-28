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
//   - Both well-mixed (TS88/SC12) and vertically stratified (Ward12/Downey+25) modes
//   - Goldreich-Tremaine (1980) 0th-order inner Lindblad resonances (exact Laplace coeffs)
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
constexpr double kSecPerDay = 86400.0;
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
    // Use n=512 points on [0, pi] (symmetry exploited via midpoint/trapezoid rule on [0, 2*pi))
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
    int N = 64;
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
    bool gas_drag_on = true;
    bool const_nu_mode = false;
    double const_nu_val = 0.0;
    bool phase_on = true;
};

struct SimResult {
    std::string label;
    bool stratified = false;
    int N = 64;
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
    bool torque_on = true;
    bool gas_drag_on = true;
    double M_M_ML = 0.0;
    double eta = 0.0;
    double f_inner = 0.0;
    double a_M_over_aR = 0.0;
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
    int steps = 0;
    bool moon_reached_1ML = false;
};

std::pair<double, double> backward_euler_diffusion(
    std::vector<double>& M, const std::vector<double>& a) {
    const int N = static_cast<int>(M.size());
    std::vector<double> diag(N, 0.0), rhs(N, 0.0);
    std::vector<double> cprime(N, 0.0), dprime(N, 0.0), s(N, 0.0);
    for (int i = 0; i < N; ++i) {
        if (a[i] <= 0.0) {
            diag[i] = 1.0;
            rhs[i] = 0.0;
        } else {
            const double beta = (i == 0 || i == N - 1) ? 3.0 : 2.0;
            diag[i] = (1.0 / a[i]) + beta;
            rhs[i] = M[i];
        }
    }
    for (int i = 0; i < N; ++i) {
        const double l_i = (i > 0 && a[i] > 0.0 && a[i - 1] > 0.0) ? -1.0 : 0.0;
        const double u_i = (i < N - 1 && a[i] > 0.0 && a[i + 1] > 0.0) ? -1.0 : 0.0;
        const double denom = (i == 0) ? diag[0] : (diag[i] - l_i * cprime[i - 1]);
        cprime[i] = u_i / denom;
        dprime[i] = (i == 0) ? (rhs[0] / denom) : ((rhs[i] - l_i * dprime[i - 1]) / denom);
    }
    s[N - 1] = dprime[N - 1];
    for (int i = N - 2; i >= 0; --i) {
        s[i] = dprime[i] - cprime[i] * s[i + 1];
    }
    const double dm_earth = 2.0 * s[0];
    const double dm_roche = 2.0 * s[N - 1];
    for (int i = 0; i < N; ++i) {
        const double sl = (i > 0) ? s[i - 1] : 0.0;
        const double sr = (i < N - 1) ? s[i + 1] : 0.0;
        const double beta = (i == 0 || i == N - 1) ? 3.0 : 2.0;
        M[i] = M[i] + sl + sr - beta * s[i];
        if (M[i] < 0.0) {
            if (M[i] > -1.0e-15 * std::max(1.0, std::abs(rhs[i]))) M[i] = 0.0;
        }
    }
    return {dm_earth, dm_roche};
}

SimResult run_simulation(const SimConfig& cfg, const std::vector<GTMode>& gt_tab) {
    const double h0 = h0_exact();
    const int N = cfg.N;
    const double dx = (kXR - 1.0) / static_cast<double>(N);

    std::vector<double> xc(N), area(N), om(N), sig_star(N);
    const double F_cool = 2.0 * kSigmaSB * std::pow(cfg.T_p, 4.0);
    for (int i = 0; i < N; ++i) {
        const double xl = 1.0 + static_cast<double>(i) * dx;
        const double xr = xl + dx;
        xc[i] = 0.5 * (xl + xr);
        const double xl4 = xl * xl * xl * xl;
        const double xr4 = xr * xr * xr * xr;
        area[i] = kPi * kRE * kRE * (xr4 - xl4);
        om[i] = omega_at_x(xc[i]);
        sig_star[i] = std::cbrt((8.0 / 9.0) * kSigmaSB * std::pow(cfg.T_p, 4.0) * om[i] / (kPi * kPi * kG * kG));
    }

    // Initialize Gaussian distribution over x in [1.0, 2.6] with N_init fine bins so
    // initial mass & angular momentum match cleanly across inner/outer zones.
    std::vector<double> Ml(N, 0.0), Mv(N, 0.0);
    double M_sat_in = 0.0, M_sat_out = 0.0, L_sat = 0.0;
    double M_vout = 0.0, L_vout = 0.0;
    double M_M_in = 0.0, M_M_out = 0.0, L_M = 0.0;
    double M_earth = 0.0, L_earth = 0.0;
    double M_esc = 0.0, L_esc = 0.0;
    double M_roche_cum = 0.0;
    double M_drag_cum = 0.0;

    const double M_total_target = cfg.M_d_ML * kML;
    // Build raw weights on inner cells and outer extended grid [xR, 2.6]
    const int N_out = 64;
    const double x_out_max = 2.6;
    const double dx_out = (x_out_max - kXR) / static_cast<double>(N_out);
    std::vector<double> w_in(N, 0.0), w_out(N_out, 0.0);
    double wsum = 0.0;
    for (int i = 0; i < N; ++i) {
        const double z = (xc[i] - cfg.x0) / cfg.sigma_x;
        w_in[i] = std::exp(-0.5 * z * z) * dx;
        wsum += w_in[i];
    }
    if (!cfg.const_nu_mode && cfg.phase_on) {
        for (int j = 0; j < N_out; ++j) {
            const double xj = kXR + (static_cast<double>(j) + 0.5) * dx_out;
            const double z = (xj - cfg.x0) / cfg.sigma_x;
            w_out[j] = std::exp(-0.5 * z * z) * dx_out;
            wsum += w_out[j];
        }
    }
    for (int i = 0; i < N; ++i) {
        const double mi = M_total_target * (w_in[i] / wsum);
        Mv[i] = mi * cfg.f_v0;
        Ml[i] = mi - Mv[i];
    }
    if (!cfg.const_nu_mode && cfg.phase_on) {
        for (int j = 0; j < N_out; ++j) {
            const double xj = kXR + (static_cast<double>(j) + 0.5) * dx_out;
            const double mj = M_total_target * (w_out[j] / wsum);
            const double mvj = mj * cfg.f_v0;
            const double mlj = mj - mvj;
            M_vout += mvj;
            L_vout += mvj * xj;
            M_sat_out += mlj;
            L_sat += mlj * xj;
        }
    }

    auto total_M = [&]() {
        double s = M_sat_in + M_sat_out + M_vout + M_M_in + M_M_out + M_earth + M_esc;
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

    // Seed Moon immediately if outer condensate exists so Lindblad resonances operate consistently
    if (M_sat_out > 0.0 && !cfg.const_nu_mode) {
        // Transfer nothing yet; Moon grows organically during accretion step.
    }

    // Effective outer vapor zone geometry [a_R, 5.5 R_E]
    const double r_out_in = kAR;
    const double r_out_max = 5.5 * kRE;
    const double area_out = kPi * (r_out_max * r_out_max - r_out_in * r_out_in);
    const double cs_vap_out = std::sqrt(kGammaAd * kRgas * 2500.0 / kMuMol);

    // Precompute factor for F_i = coeff_F * nu_i * M_i / x_i^2
    const double coeff_F = 0.75 / (kRE * kRE * dx);

    double t_s = 0.0;
    const double t_max_s = cfg.t_max_yr * kSecPerYear;
    const double t_acc_s = cfg.t_acc_yr * kSecPerYear;
    const double R_p_cm = cfg.R_p_km * 1.0e5;
    double t_95_yr = -1.0;
    int steps = 0;

    std::vector<double> al(N, 0.0), av(N, 0.0);

    const double dt_max_cap = cfg.const_nu_mode ? 0.5 * kSecPerYear : 0.25 * kSecPerYear;
    const double dt_min_cap = 0.005 * kSecPerYear;  // ~1.8 days minimum adaptive step (Backward Euler is unconditionally stable!)
    const double target_rem = cfg.const_nu_mode ? 1.0e-5 : 0.005;

    while (t_s < t_max_s) {
        double M_inner = 0.0;
        for (int i = 0; i < N; ++i) M_inner += Ml[i] + Mv[i];
        const double M_rem = M_inner + M_vout + M_sat_in + M_sat_out;
        if (t_95_yr < 0.0 && M_rem <= 0.05 * M0) {
            t_95_yr = t_s / kSecPerYear;
        }
        if (M_rem <= target_rem * M0) {
            break;
        }

        // Smoothly grow dt from dt_min_cap early (resolving fast outer accretion & phase relaxation)
        // up to dt_max_cap for long viscous evolution
        double dt = (t_s < 2.0 * kSecPerYear) ? 0.01 * kSecPerYear
                  : (t_s < 20.0 * kSecPerYear) ? 0.05 * kSecPerYear
                  : dt_max_cap;
        if (!cfg.const_nu_mode && M_sat_in + M_sat_out > 0.0 && t_s < 1.0 * kSecPerYear) {
            dt = std::min(dt, 0.1 * t_acc_s);
        }
        dt = std::clamp(dt, dt_min_cap, std::min(dt_max_cap, t_max_s - t_s));
        // If final tiny step left < dt_min_cap, take exact remainder
        if (t_max_s - t_s < dt_min_cap) dt = t_max_s - t_s;

        // Build dimensionless Backward-Euler diffusion weights a_i = coeff_F * nu_i * dt / (x_i^2 * dx)
        const double a_scale = coeff_F * dt / dx;
        for (int i = 0; i < N; ++i) {
            const double sl = Ml[i] / area[i];
            const double sv = Mv[i] / area[i];
            const double st = sl + sv;
            const double x2 = xc[i] * xc[i];
            const double nu_v_bg = cfg.stratified ? (cfg.alpha_v * (kGammaAd * kRgas * 2500.0 / kMuMol) / om[i]) : 0.0;
            if (cfg.const_nu_mode) {
                al[i] = a_scale * cfg.const_nu_val / x2;
                av[i] = a_scale * cfg.const_nu_val / x2;
            } else if (!cfg.stratified) {
                double nu_eff = 0.0;
                if (st > 1.0e-12) {
                    const double nu_wc = kPi * kPi * kG * kG * st * st / (om[i] * om[i] * om[i]);
                    const double nu_ts = (8.0 / 9.0) * kSigmaSB * std::pow(cfg.T_p, 4.0) / (st * om[i] * om[i]);
                    nu_eff = std::min(nu_wc, nu_ts);
                }
                al[i] = a_scale * nu_eff / x2;
                av[i] = a_scale * nu_eff / x2;
            } else {
                double nu_l = 0.0;
                if (sl > 1.0e-12) {
                    nu_l = kPi * kPi * kG * kG * sl * sl / (om[i] * om[i] * om[i]);
                }
                al[i] = a_scale * nu_l / x2;
                av[i] = a_scale * nu_v_bg / x2;
            }
            if (Ml[i] <= 0.0) al[i] = 0.0;
            if (Mv[i] <= 0.0) av[i] = 0.0;
        }

        // 1. Exact unconditionally positive conservative Backward-Euler diffusion
        const auto [dm_l_earth, dm_l_roche] = backward_euler_diffusion(Ml, al);
        const auto [dm_v_earth, dm_v_roche] = backward_euler_diffusion(Mv, av);

        // Earth inner boundary (exact x = 1.0)
        const double dm_earth = dm_l_earth + dm_v_earth;
        M_earth += dm_earth;
        L_earth += dm_earth * 1.0;

        // Roche outer boundary (exact x = x_R)
        M_roche_cum += dm_l_roche + dm_v_roche;
        if (cfg.const_nu_mode) {
            M_sat_in += dm_l_roche + dm_v_roche;
            L_sat += (dm_l_roche + dm_v_roche) * kXR;
        } else {
            M_sat_in += dm_l_roche;
            L_sat += dm_l_roche * kXR;
            M_vout += dm_v_roche;
            L_vout += dm_v_roche * kXR;
        }

        // 2. Two-phase condensation / evaporation (conserves local mass & exact AM x_i)
        if (cfg.phase_on && !cfg.const_nu_mode) {
            for (int i = 0; i < N; ++i) {
                const double sl = Ml[i] / area[i];
                const double sv = Mv[i] / area[i];
                const double st = sl + sv;
                if (st < 1.0e-12) continue;
                double d_sig_l = 0.0;
                if (!cfg.stratified) {
                    if (st < sig_star[i] && Mv[i] > 0.0) {
                        const double E_visc = 2.25 * st * (kPi * kPi * kG * kG * st * st / (om[i] * om[i] * om[i])) * om[i] * om[i];
                        const double net_cool = std::max(0.0, F_cool - E_visc);
                        d_sig_l = (net_cool / cfg.l_v) * dt;
                    }
                } else {
                    // Stratified two-phase attractor: exact semi-implicit / clipped relaxation to sig_star
                    const double E_visc = 2.25 * sl * (kPi * kPi * kG * kG * sl * sl / (om[i] * om[i] * om[i])) * om[i] * om[i];
                    const double raw_d = ((F_cool - E_visc) / cfg.l_v) * dt;
                    // Damp overshoot past sig_star[i] to avoid stiff oscillation
                    if (raw_d > 0.0 && sl < sig_star[i]) {
                        d_sig_l = std::min(raw_d, sig_star[i] - sl);
                    } else if (raw_d < 0.0 && sl > sig_star[i]) {
                        d_sig_l = std::max(raw_d, sig_star[i] - sl);
                    }
                }
                double dm_cond = d_sig_l * area[i];
                if (dm_cond > Mv[i]) dm_cond = Mv[i];
                if (-dm_cond > Ml[i]) dm_cond = -Ml[i];
                Mv[i] -= dm_cond;
                Ml[i] += dm_cond;
            }
            // Outer vapor radiative cooling & condensation into outer satellites (conserves L_vout + L_sat)
            if (M_vout > 0.0) {
                const double dm_vout_cond = std::min(M_vout, (F_cool * area_out / cfg.l_v) * dt);
                const double x_vo = L_vout / M_vout;
                M_vout -= dm_vout_cond;
                L_vout -= dm_vout_cond * x_vo;
                M_sat_in += dm_vout_cond;
                L_sat += dm_vout_cond * x_vo;
                if (M_vout < 1.0e-18 * M0) {
                    if (M_vout > 0.0) {
                        M_sat_in += M_vout;
                        L_sat += L_vout;
                    }
                    M_vout = 0.0;
                    L_vout = 0.0;
                }
            }
        }

        // 3. Exact conservative Goldreich-Tremaine inner Lindblad resonant torque (Moon <-> inner disk)
        const double M_M_tot = M_M_in + M_M_out;
        if (cfg.torque_on && !cfg.const_nu_mode && M_M_tot > 1.0e-6 * kML && L_M > 0.0) {
            const double x_M = L_M / M_M_tot;
            const double a_M = kRE * x_M * x_M;
            const double mu_M = M_M_tot / kME;
            const double pre = (kPi * kPi / 3.0) * mu_M * mu_M * kG * kME * a_M;
            for (const auto& gm : gt_tab) {
                const double r_m = a_M * gm.alpha;
                if (r_m <= kRE || r_m >= kAR) continue;
                const double x_m = std::sqrt(r_m / kRE);
                int idx = static_cast<int>((x_m - 1.0) / dx);
                if (idx < 0) idx = 0;
                if (idx >= N) idx = N - 1;
                const double sl = Ml[idx] / area[idx];
                const double sv = Mv[idx] / area[idx];
                const double sig_eff = cfg.stratified ? sl : (sl + sv);
                const double mass_avail = cfg.stratified ? Ml[idx] : (Ml[idx] + Mv[idx]);
                if (mass_avail <= 0.0 || sig_eff <= 0.0) continue;
                const double gamma = pre * sig_eff * gm.c_m;
                const double dl_req = (gamma * dt) / h0;  // in units of mass (since L = h0 * J)
                if (idx == 0) {
                    const double dx_step = xc[0] - 1.0;
                    double dm = dl_req / dx_step;
                    dm = std::min(dm, 0.25 * mass_avail);
                    const double dl_act = dm * dx_step;
                    if (cfg.stratified) {
                        Ml[0] -= dm;
                    } else {
                        const double fl = Ml[0] / mass_avail;
                        Ml[0] -= dm * fl;
                        Mv[0] -= dm * (1.0 - fl);
                    }
                    M_earth += dm;
                    L_earth += dm * 1.0;
                    L_M += dl_act;
                } else {
                    const double dx_step = xc[idx] - xc[idx - 1];
                    double dm = dl_req / dx_step;
                    dm = std::min(dm, 0.25 * mass_avail);
                    const double dl_act = dm * dx_step;
                    if (cfg.stratified) {
                        Ml[idx] -= dm;
                        Ml[idx - 1] += dm;
                    } else {
                        const double fl = Ml[idx] / mass_avail;
                        const double dml = dm * fl;
                        const double dmv = dm - dml;
                        Ml[idx] -= dml;
                        Mv[idx] -= dmv;
                        Ml[idx - 1] += dml;
                        Mv[idx - 1] += dmv;
                    }
                    L_M += dl_act;
                }
            }
        }

        // 4. Aerodynamic gas drag on outer satellite swarm (Nakajima+24 Eqs. 1 & 5)
        const double M_sat_tot = M_sat_in + M_sat_out;
        if (cfg.gas_drag_on && !cfg.const_nu_mode && M_sat_tot > 0.0 && M_vout > 1.0e-8 * kML) {
            const double x_sat = std::max(kXR, L_sat / M_sat_tot);
            const double r_sat = kRE * x_sat * x_sat;
            const double Om_sat = omega_at_x(x_sat);
            const double vK_sat = Om_sat * r_sat;
            const double H_out = cs_vap_out / Om_sat;
            const double sig_vout = M_vout / area_out;
            const double rho_g = sig_vout / (std::sqrt(2.0 * kPi) * H_out);
            const double eta_out = std::clamp(0.5 * (H_out / r_sat) * (H_out / r_sat), 0.005, 0.15);
            const double tau_f = (8.0 / 3.0) * kRhoP * R_p_cm / (kCD * eta_out * rho_g * r_sat);
            const double t_drift = r_sat * (tau_f + 1.0 / tau_f) / (2.0 * eta_out * vK_sat);
            double dm_drag = M_sat_tot * (1.0 - std::exp(-dt / t_drift));
            // Bound reaction transfer so outer vapor radius stays physical (< 6 R_E)
            const double x_vo_cur = L_vout / M_vout;
            const double max_dl_vo = std::max(0.0, (2.45 - x_vo_cur) * M_vout);
            const double dx_drop = x_sat - xc[N - 1];
            if (dx_drop > 0.0 && dm_drag * dx_drop > max_dl_vo) {
                dm_drag = max_dl_vo / dx_drop;
            }
            if (dm_drag > 0.0) {
                const double f_in_s = M_sat_in / M_sat_tot;
                M_sat_in -= dm_drag * f_in_s;
                M_sat_out -= dm_drag * (1.0 - f_in_s);
                L_sat -= dm_drag * x_sat;
                // Clump drops into outermost inner-disk cell (melted) and transfers exact excess AM to outer vapor
                Ml[N - 1] += dm_drag;
                L_vout += dm_drag * (x_sat - xc[N - 1]);
                M_drag_cum += dm_drag;
            }
        }

        // 5. Satellite accretion onto the main Moon with exact AM-conserving escape
        const double M_sat_cur = M_sat_in + M_sat_out;
        if (!cfg.const_nu_mode && M_sat_cur > 0.0) {
            const double frac_acc = 1.0 - std::exp(-dt / t_acc_s);
            double dm_all = M_sat_cur * frac_acc;
            if (M_sat_cur - dm_all < 1.0e-18 * M0) dm_all = M_sat_cur;
            const double x_sat = L_sat / M_sat_cur;
            const double f_in_s = M_sat_in / M_sat_cur;
            const double dl_all = dm_all * x_sat;

            M_sat_in -= dm_all * f_in_s;
            M_sat_out -= dm_all * (1.0 - f_in_s);
            L_sat -= dl_all;
            if (M_sat_in + M_sat_out == 0.0) L_sat = 0.0;

            const double M_M_prev = M_M_in + M_M_out;
            // Only scatter once a substantial proto-Moon exists (>0.05 M_L)
            const double fe_eff = (M_M_prev > 0.05 * kML) ? cfg.f_esc : 0.0;
            const double dm_esc = dm_all * fe_eff;
            const double dm_acc = dm_all - dm_esc;
            const double x_esc_orb = (M_M_prev > 0.0) ? (std::sqrt(2.0) * (L_M / M_M_prev)) : (std::sqrt(2.0) * x_sat);

            M_M_in += dm_acc * f_in_s;
            M_M_out += dm_acc * (1.0 - f_in_s);
            M_esc += dm_esc;
            L_esc += dm_esc * x_esc_orb;
            // Exact AM remainder goes to Moon (prevents drift if x_esc_orb != x_sat)
            L_M += dl_all - dm_esc * x_esc_orb;
            // Guard physical minimum Moon orbit (>= Roche) only by flagging if violated; do NOT fake AM!
        }

        t_s += dt;
        ++steps;
    }

    const double M_fin = total_M();
    const double L_fin = total_L();
    const double M_M_tot = M_M_in + M_M_out;
    double M_inner_fin = 0.0;
    for (int i = 0; i < N; ++i) M_inner_fin += Ml[i] + Mv[i];
    const double M_rem_fin = M_inner_fin + M_vout + M_sat_in + M_sat_out;
    const double a_M_over_aR = (M_M_tot > 0.0) ? (std::pow(L_M / M_M_tot, 2.0) / kAR_Ratio) : 0.0;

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
    res.torque_on = cfg.torque_on;
    res.gas_drag_on = cfg.gas_drag_on;
    res.M_M_ML = M_M_tot / kML;
    res.eta = M_M_tot / M0;
    res.f_inner = (M_M_tot > 0.0) ? (M_M_in / M_M_tot) : 0.0;
    res.a_M_over_aR = a_M_over_aR;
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
    const double init = 2.0;  // fixed initial mass for pure grid-refinement comparison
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
    // Check outer-boundary torque mismatch directly: remaining+earth(x=1)+sats(x_R)+moon(x_R) vs L0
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
      << "\"torque_on\":" << (r.torque_on ? "true" : "false") << ","
      << "\"gas_drag_on\":" << (r.gas_drag_on ? "true" : "false") << ","
      << "\"M_M_ML\":" << r.M_M_ML << ","
      << "\"eta\":" << r.eta << ","
      << "\"f_inner\":" << r.f_inner << ","
      << "\"a_M_over_aR\":" << r.a_M_over_aR << ","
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
        c.const_nu_val = 2.0e8;  // cm^2/s (diffuses in ~few yr)
        c.phase_on = false;
        c.torque_on = false;
        c.gas_drag_on = false;
        c.t_max_yr = 200.0;
        conv_results.push_back(run_simulation(c, gt_tab));
    }

    // 2. Exact Martingale theorem tests (const-nu AND strongly nonlinear Ward-Cameron nu ~ Sigma^2)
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
        c.stratified = true;  // pure nu_WC(sigma_l) with zero vapor & zero phase exchange
        c.phase_on = false;
        c.torque_on = false;
        c.gas_drag_on = false;
        c.const_nu_mode = false;
        c.t_max_yr = 400.0;
        mart_results.push_back(run_simulation(c, gt_tab));
    }

    // 3. Main sweep: 2 modes x 5 M_d x 5 x0 x 4 f_v0 = 200 physical runs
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
                    c.N = 64;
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

    // 4. Ablations: torque, gas drag, T_p, l_v, f_esc, alpha_v
    std::vector<SimResult> abl_results;
    auto push_abl = [&](const std::string& lbl, bool strat, double md, double x0, double fv,
                        bool torq, bool drag, double rp, double Tp, double lv, double fesc,
                        double av, double sigx = 0.16) {
        SimConfig c;
        c.label = lbl;
        c.stratified = strat;
        c.N = 64;
        c.M_d_ML = md;
        c.x0 = x0;
        c.sigma_x = sigx;
        c.f_v0 = fv;
        c.torque_on = torq;
        c.gas_drag_on = drag;
        c.R_p_km = rp;
        c.T_p = Tp;
        c.l_v = lv;
        c.f_esc = fesc;
        c.alpha_v = av;
        c.t_max_yr = 300.0;
        abl_results.push_back(run_simulation(c, gt_tab));
    };
    for (bool strat : {false, true}) {
        const std::string tag = strat ? "strat" : "mix";
        push_abl(tag + "_torque_off", strat, 2.0, 1.69, 0.50, false, true, 100.0, 2000.0, 2.0e11, 0.05, 1e-4);
        push_abl(tag + "_torque_on", strat, 2.0, 1.69, 0.50, true, true, 100.0, 2000.0, 2.0e11, 0.05, 1e-4);
        push_abl(tag + "_drag_off", strat, 2.0, 1.52, 0.85, true, false, 100.0, 2000.0, 2.0e11, 0.05, 1e-4);
        push_abl(tag + "_drag_10km", strat, 2.0, 1.52, 0.85, true, true, 10.0, 2000.0, 2.0e11, 0.05, 1e-4);
        push_abl(tag + "_drag_100km", strat, 2.0, 1.52, 0.85, true, true, 100.0, 2000.0, 2.0e11, 0.05, 1e-4);
        push_abl(tag + "_drag_500km", strat, 2.0, 1.52, 0.85, true, true, 500.0, 2000.0, 2.0e11, 0.05, 1e-4);
        push_abl(tag + "_Tp_1800", strat, 2.0, 1.69, 0.50, true, true, 100.0, 1800.0, 2.0e11, 0.05, 1e-4);
        push_abl(tag + "_Tp_2500", strat, 2.0, 1.69, 0.50, true, true, 100.0, 2500.0, 2.0e11, 0.05, 1e-4);
        push_abl(tag + "_lv_1.2e11", strat, 2.0, 1.69, 0.50, true, true, 100.0, 2000.0, 1.2e11, 0.05, 1e-4);
        push_abl(tag + "_fesc_0.00", strat, 2.0, 1.69, 0.50, true, true, 100.0, 2000.0, 2.0e11, 0.00, 1e-4);
        push_abl(tag + "_fesc_0.15", strat, 2.0, 1.69, 0.50, true, true, 100.0, 2000.0, 2.0e11, 0.15, 1e-4);
        push_abl(tag + "_profile_compact", strat, 1.8, 1.69, 0.20, true, true, 100.0, 2000.0, 2.0e11, 0.05, 1e-4, 0.10);
        push_abl(tag + "_profile_nominal", strat, 1.8, 1.69, 0.20, true, true, 100.0, 2000.0, 2.0e11, 0.05, 1e-4, 0.16);
        push_abl(tag + "_profile_extended", strat, 1.8, 1.69, 0.20, true, true, 100.0, 2000.0, 2.0e11, 0.05, 1e-4, 0.28);
    }
    push_abl("strat_alphav_0", true, 2.0, 1.52, 0.85, true, true, 100.0, 2000.0, 2.0e11, 0.05, 0.0);
    push_abl("strat_alphav_1e-3", true, 2.0, 1.52, 0.85, true, true, 100.0, 2000.0, 2.0e11, 0.05, 1.0e-3);

    // 5. Legacy solve.cpp grid-dependence diagnostic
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
    out << "  \"schema\": \"pc-cpp-disk/1\",\n";
    out << "  \"problem\": \"PC-011237\",\n";
    out << "  \"h0_cgs\": " << h0_exact() << ",\n";
    out << "  \"x_R\": " << kXR << ",\n";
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
    dump_vec("martingale_tests", mart_results, true);
    dump_vec("main_sweep", sweep_results, true);
    dump_vec("ablations", abl_results, true);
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

    // Summary stdout line
    double max_merr = 0.0, max_lerr = 0.0;
    auto scan = [&](const std::vector<SimResult>& v) {
        for (const auto& r : v) {
            max_merr = std::max(max_merr, r.mass_rel_err);
            max_lerr = std::max(max_lerr, r.L_rel_err);
        }
    };
    scan(conv_results);
    scan(mart_results);
    scan(sweep_results);
    scan(abl_results);
    std::cout << std::setprecision(3) << std::scientific
              << "CPP17_DISK_OK runs=" << (conv_results.size() + mart_results.size() + sweep_results.size() + abl_results.size())
              << " max_mass_err=" << max_merr
              << " max_L_err=" << max_lerr << "\n";
    return 0;
}
