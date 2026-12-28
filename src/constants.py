#!/usr/bin/env python3
"""Exact physical constants (CGS) for PC-11237 two-phase protolunar disk proofs.

Uses exact rational / decimal string values convertible to mpmath (80 dps) and
python-flint Arb balls, avoiding duplicate literals across theorem scripts.
"""

if not __debug__:
    raise SystemExit("ERROR: python3 -O is refused by constants.py")

# Fundamental & planetary constants (CGS), string-exact for arbitrary precision
G_CGS = "6.67430e-8"          # cm^3 g^-1 s^-2 (CODATA 2018/2022)
SIGMA_SB_CGS = "5.670374419e-5"  # erg cm^-2 s^-1 K^-4 (exact SI -> CGS)
R_GAS_CGS = "8.314462618e7"   # erg mol^-1 K^-1 (exact SI -> CGS)
K_B_CGS = "1.380649e-16"      # erg K^-1 (exact SI -> CGS)

M_EARTH_G = "5.972168e27"     # g
M_MOON_G = "7.342e25"         # g (M_L / M_E = 0.0122937...)
R_EARTH_CM = "6.371e8"        # cm (mean Earth radius; Couturier 2026 uses 6371 km)
R_ROCHE_RATIO = "2.9"         # a_R / R_E for lunar-density silicates (SC12, Canup+21)
A_M_SC12_RATIO = "2.15"       # a_1 / a_R in Salmon & Canup (2012) Eq. (24)
A_M_ICS97_RATIO = "1.3"       # typical a_M / a_R in Ida, Canup & Stewart (1997)

# Silicate thermodynamics (exact printed benchmark values from SC12 & Nakajima+24)
L_V_SC12_CGS = "2.0e11"       # erg g^-1 (Salmon & Canup 2012 Sec. 2.1.2: l_v ~ 2e11 erg/g)
L_V_MELOSH07_CGS = "1.2e11"   # erg g^-1 (Nakajima+24 Sec. 1.2: L = 1.2e7 J/kg = 1.2e11 erg/g)
C_P_SILICATE_CGS = "1.0e7"    # erg g^-1 K^-1 (Nakajima+24: 10^3 J/kg/K)
T_PHOT_DEFAULT_K = "2000"     # K (Thompson & Stevenson 1988; Salmon & Canup 2012)
MU_SILICATE_G_MOL = "30"      # g mol^-1 (SC12 Eq. 3)
GAMMA_AD = "1.4"              # adiabatic index (SC12 Eq. 3)
RHO_PARTICLE_CGS = "3.0"      # g cm^-3 (3000 kg/m^3, Nakajima+24)

# Time conversion
SEC_PER_DAY = "86400"
SEC_PER_YEAR = "31557600"     # Julian year (365.25 d)

# Reference benchmark values for Salmon & Canup (2012) Eq. (3)-(8)
SC12_SIGMA_REF = "1.0e7"      # g cm^-2
SC12_M_E_APPROX = "5.972e27"  # g (matches Couturier 2026: 5.972e24 kg)
SC12_A_R_SQRT_APPROX = "1.7"  # printed sqrt(a_R / R_E) ~ 1.7 in SC12 Eq. (23)
SC12_A1_RE_APPROX = "6.2"     # printed a_1 / R_E ~ 6.2 in SC12 Eq. (24)

# Nakajima et al. (2024, arXiv:2404.18145) benchmark parameters (SI converted to CGS)
NAK24_RHO_G0_CGS = "0.04"     # 40 kg/m^3 = 0.04 g/cm^3
NAK24_RHO_P_CGS = "3.0"       # 3000 kg/m^3 = 3.0 g/cm^3
NAK24_R_RATIO = "3.0"         # r = 3 R_E
NAK24_ETA = "0.04"            # pressure gradient parameter
NAK24_T_K = "5200"            # K
NAK24_D_MOL_CM = "3.0e-8"     # 300 pm = 3e-10 m = 3e-8 cm
NAK24_CD_NEWTON = "0.44"      # Newton drag coefficient (Re > 800)
NAK24_M_DISK_FRAC = "0.015"   # 0.015 M_E (Nakajima+24 Sec. 1.2)
NAK24_DT_K = "2000"           # K
