# =============================================================================
# Tao et al. (2026) TC Wind Profile Model — Wind-Only R Implementation
# =============================================================================
#
# Reference:
#   Tao, D., Nystrom, R. G., Chavas, D. R., & Avenas, A. (2026).
#   A fast analytical model for the complete radial structure of tropical
#   cyclone low-level wind field. Geophysical Research Letters, 53.
#
# =============================================================================


# ─────────────────────────────────────────────────────────────────────────────
# CONSTANTS
# ─────────────────────────────────────────────────────────────────────────────

# To adjust the asymmetric wind field  
OMEGA    <- 7.2921e-5   # Earth's angular velocity [rad/s]

# Basic conversion
KT_TO_MS <- 0.5144444   # knots → m/s
KM_TO_M  <- 1000        # km → m

# ─────────────────────────────────────────────────────────────────────────────
# 1st Part: find_intercept
# ─────────────────────────────────────────────────────────────────────────────



# ─────────────────────────────────────────────────────────────────────────────
# CORE: tc_wind_profile
# ─────────────────────────────────────────────────────────────────────────────
#
# Four-segment piecewise wind profile:
#   Segment 1 (Eye):       V(r) = Vm × (r / rm)           [solid body rotation]
#   Segment 2 (Inner, T23): Linear angular momentum slope  [SL model]
#   Segment 3 (Transition): Modified Rankine V = A × r^-α  [angular momentum conservation]
#   Segment 4 (Outer, E04): Emanuel (2004) Ekman balance   [boundary layer physics]
#
# Inputs:
#   Vm    — Azimuthal-mean max wind speed [m/s]
#   rm    — Radius of max wind [m]
#   r17_5 — Radius of 17.5 m/s wind [m]
#   f     — Coriolis parameter [1/s]
#
# The model needs only two anchor points: (rm, Vm) and (r17.5, 17.5 m/s).

tc_wind_profile <- function(Vm, rm, r17_5, f, alpha = 1, chi = 1.5) {
  
  dr <- 100
  V34kt_ms <- 34 * KT_TO_MS   # 17.4911, as in the package
  
  # Angular momentum at the two anchor points
  Mm    <- Vm * rm + 0.5 * f * rm^2
  M17_5 <- V34kt_ms * r17_5 + 0.5 * f * r17_5^2
  SL17_5 <- (M17_5 / Mm - 1) / (r17_5 / rm - 1)
  
  # --- First merging point (SL -> modified Rankine) ---
  A  <- (0.5 / f) * (SL17_5 * Mm / rm)^2 + Mm * (1 - SL17_5)
  ra <- SL17_5 * Mm / (f * rm)
  Va <- A * ra^(-alpha)
  
  if (!is.finite(ra) || ra <= rm || !is.finite(Va)) return(NULL)
  
  # --- Second merging point and outer radius (closed form) ---
  sqrt_term <- sqrt(2 * A / f)
  core <- 0.5 * sqrt(chi * A * sqrt_term + A / (2 * f))
  rb <- core - 0.25 * sqrt_term
  r0 <- core + 0.75 * sqrt_term
  Vb <- A * rb^(-alpha)
  
  if (!is.finite(r0) || r0 <= rb || rb <= ra) return(NULL)
  
  # --- Radius vector: stops at r0 ---
  RR <- seq(0, r0, by = dr)
  
  # --- Segment expressions ---
  V_eye <- Vm * (RR / rm)
  V_SL  <- ((SL17_5 * (RR / rm - 1) + 1) * Mm - 0.5 * f * RR^2) / RR
  V_mR  <- A * RR^(-alpha)
  V_E04 <- (A - 0.5 * f * rb^2) / RR + f * rb - 0.5 * f * RR
  
  # --- Assembly by radius masks (not indices) ---
  V_wind <- numeric(length(RR))
  m1 <- RR < rm
  m2 <- RR >= rm & RR <= ra
  m3 <- RR > ra  & RR <= rb
  m4 <- RR > rb  & RR <= r0
  
  V_wind[m1] <- V_eye[m1]
  V_wind[m2] <- V_SL[m2]
  V_wind[m3] <- V_mR[m3]
  V_wind[m4] <- V_E04[m4]
  
  list(r_km = RR / 1000, v_ms = V_wind,
       r0_km = r0 / 1000, ra_km = ra / 1000, rb_km = rb / 1000,
       Va = Va, Vb = Vb)
}

# ─────────────────────────────────────────────────────────────────────────────
# WRAPPER: tc_wind_profile_km (inputs in km and degrees)
# ─────────────────────────────────────────────────────────────────────────────

tc_wind_profile_km <- function(Vm_ms, Rmax_km, R34_mean_km, lat_deg,
                               alpha = 1, chi = 1.5) {
  f <- 2 * OMEGA * sin(abs(lat_deg) * pi / 180)
  tc_wind_profile(
    Vm    = Vm_ms,
    rm    = Rmax_km * KM_TO_M,
    r17_5 = R34_mean_km * KM_TO_M,
    f     = f,
    alpha = alpha,
    chi   = chi
  )
}


# ─────────────────────────────────────────────────────────────────────────────
# PIPELINE: run_wind_model (wind-only, no pressure)
# ─────────────────────────────────────────────────────────────────────────────
#
# Takes NHC-style 1-min kt inputs and returns the wind profile.
#
# Key unit conversions applied internally:
#   Vmax [1-min kt] → [m/s]:  Vmax_ms = Vmax_1m_kt × 0.5144
#   Subtract translation:     Vmaxmean = Vmax_ms - 0.55 × Vtrans_ms
#   (the 0.55 factor removes the translational contribution from Vmax
#    so the profile represents the symmetric vortex)
#
# Penv_mb is accepted but NOT used — kept for backward compatibility
# with calling code that passes it.

run_wind_model <- function(Vmax_1m_kt, Vtrans_kt, R34_mean_km, lat_deg,
                           Rmax_km,
                           alpha = 1, chi = 1.5) {
  
  # --- Input validation ---
  if (any(is.na(c(Vmax_1m_kt, Vtrans_kt, R34_mean_km, lat_deg, Rmax_km)))) {
    return(NULL)
  }
  if (Vmax_1m_kt < 34) return(NULL)
  if (R34_mean_km <= 0 || Rmax_km <= 0) return(NULL)
  if (R34_mean_km <= Rmax_km) return(NULL)
  
  # --- Unit conversions ---
  Vmax_ms     <- Vmax_1m_kt * KT_TO_MS
  Vtrans_ms   <- Vtrans_kt * KT_TO_MS
  Vmaxmean_ms <- Vmax_ms - 0.55 * Vtrans_ms
  
  if (Vmaxmean_ms < 17.49) return(NULL)
  
  # Subsequent Try catch has been run and reports 0 errors, meaning all errors are
  # catched by pre-defined condition, not needed, just here "in case"
  
  # --- Wind profile ---
  wind <- tryCatch(
    tc_wind_profile_km(
      Vm_ms       = Vmaxmean_ms,
      Rmax_km     = Rmax_km,
      R34_mean_km = R34_mean_km,
      lat_deg     = lat_deg,
      alpha       = alpha,
      chi         = chi
    ),
    warning = function(w) NULL,
    error   = function(e) NULL
  )
  if (is.null(wind)) return(NULL)
  
  # --- Return ---
  list(
    # Profiles
    rr_km  = wind$r_km,
    vv_ms  = wind$v_ms,
    
    # Segment boundaries
    R0_km  = wind$r0_km,
    ra_km  = wind$ra_km,
    rb_km  = wind$rb_km,
    Va     = wind$Va,
    Vb     = wind$Vb,
    
    # Input/derived values
    Vmaxmean_ms  = Vmaxmean_ms,
    Vmax_1m_kt   = Vmax_1m_kt,
    V34kt_ms     = 17.49,
    Rmax_km      = Rmax_km,
    R34ktmean_km = R34_mean_km,
    lat          = lat_deg
  )
}

