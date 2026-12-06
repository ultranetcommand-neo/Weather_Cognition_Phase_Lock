#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""
pephimoso_weather_experiment.py
Falsifiable test of basal behavioral conditioning (Biswas & Levin ODE protocol)
and resonant boundary state-locking (Siopa vs. Pephimoso) in atmospheric dynamics:
  1. Chaotic Lorenz-96 (N=36, F=8.0) -> Lyapunov erasure of conditioning (null)
  2. 6-ODE Charney-DeVore / De Swart barotropic channel -> Siopa vs. Pephimoso
  3. Coincidence-gated Pavlovian conditioning + extinction with zero weight updates
  4. Zero-prior compilation to uint16 discrete basin table (SENTINEL = 65535)
"""

from __future__ import annotations

import hashlib
import json
import math
import pathlib
import sys
import time
from dataclasses import dataclass
from typing import Callable, Dict, List, Tuple

import numpy as np

SENTINEL: int = 65535


# ============================================================================
# 1. EXACT 6-ODE CHARNEY-DEVORE / DE SWART (1988) BAROTROPIC CHANNEL MODEL
# ============================================================================

@dataclass(frozen=True)
class CdV6Params:
    b: float = 1.0          # Channel aspect parameter
    beta: float = 2.0       # Planetary vorticity gradient (Coriolis beta-plane)
    C: float = 0.20         # Ekman / radiative relaxation rate
    gamma: float = 0.52     # Topographic ridge amplitude
    x1_star: float = 3.20   # Zonally symmetric thermal jet drive
    x4_star: float = 0.0    # Second meridional zonal drive

    @property
    def coeffs(self) -> Dict[str, float]:
        b2 = self.b * self.b

        def alpha(m: int) -> float:
            m2 = float(m * m)
            return (8.0 * math.sqrt(2.0) / math.pi) * (m2 / (4.0 * m2 - 1.0)) * ((b2 + m2 - 1.0) / (b2 + m2))

        def beta_m(m: int) -> float:
            m2 = float(m * m)
            return self.beta * b2 / (b2 + m2)

        def delta(m: int) -> float:
            m2 = float(m * m)
            return (64.0 * math.sqrt(2.0) / (15.0 * math.pi)) * ((b2 - m2 + 1.0) / (b2 + m2))

        def gamma_star(m: int) -> float:
            m2 = float(m * m)
            return self.gamma * (4.0 * m / (4.0 * m2 - 1.0)) * (math.sqrt(2.0) * self.b / math.pi)

        def gamma_m(m: int) -> float:
            m2 = float(m * m)
            return (m2 / (b2 + m2)) * gamma_star(m)

        eps = 16.0 * math.sqrt(2.0) / (5.0 * math.pi)
        return {
            "a1": alpha(1), "a2": alpha(2),
            "b1": beta_m(1), "b2": beta_m(2),
            "d1": delta(1), "d2": delta(2),
            "gs1": gamma_star(1), "gs2": gamma_star(2),
            "g1": gamma_m(1), "g2": gamma_m(2),
            "eps": eps,
            "lam1": 1.0, "lam2": b2 + 1.0, "lam3": b2 + 1.0,
            "lam4": 4.0, "lam5": b2 + 4.0, "lam6": b2 + 4.0,
        }


def cdv6_rhs(x: np.ndarray, p: CdV6Params, c: Dict[str, float], u: np.ndarray | None = None) -> np.ndarray:
    """Exact 6-mode spectral barotropic vorticity tendency (supports (6,) or (M, 6))."""
    x1, x2, x3, x4, x5, x6 = (x[..., i] for i in range(6))
    dx1 = c["gs1"] * x3 - p.C * (x1 - p.x1_star)
    dx2 = -(c["a1"] * x1 - c["b1"]) * x3 - p.C * x2 - c["d1"] * x4 * x6
    dx3 = (c["a1"] * x1 - c["b1"]) * x2 - c["g1"] * x1 - p.C * x3 + c["d1"] * x4 * x5
    dx4 = c["gs2"] * x6 - p.C * (x4 - p.x4_star) + c["eps"] * (x2 * x6 - x3 * x5)
    dx5 = -(c["a2"] * x1 - c["b2"]) * x6 - p.C * x5 - c["d2"] * x4 * x3
    dx6 = (c["a2"] * x1 - c["b2"]) * x5 - c["g2"] * x4 - p.C * x6 + c["d2"] * x4 * x2
    out = np.stack([dx1, dx2, dx3, dx4, dx5, dx6], axis=-1)
    if u is not None:
        out = out + u
    return out


def cdv6_kinetic_energy(x: np.ndarray, c: Dict[str, float]) -> np.ndarray:
    weights = np.array([c["lam1"], c["lam2"], c["lam3"], c["lam4"], c["lam5"], c["lam6"]])
    return 0.5 * np.sum(weights * (x ** 2), axis=-1)


def cdv6_enstrophy(x: np.ndarray, c: Dict[str, float]) -> np.ndarray:
    weights2 = np.array([c["lam1"], c["lam2"], c["lam3"], c["lam4"], c["lam5"], c["lam6"]]) ** 2
    return 0.5 * np.sum(weights2 * (x ** 2), axis=-1)


def cdv6_jacobian(x: np.ndarray, p: CdV6Params, c: Dict[str, float]) -> np.ndarray:
    eps_fd = 1e-8
    J = np.zeros((6, 6), dtype=np.float64)
    f0 = cdv6_rhs(x, p, c)
    for j in range(6):
        xp = x.copy()
        xp[j] += eps_fd
        J[:, j] = (cdv6_rhs(xp, p, c) - f0) / eps_fd
    return J


# ============================================================================
# 2. GATE 0: CONSERVATION LAWS + EXACT 6D EQUILIBRIA & EIGENVALUE SPECTRUM
# ============================================================================

def verify_physics_and_equilibria(p: CdV6Params) -> Dict[str, np.ndarray]:
    rng = np.random.default_rng(20261205)
    samples = rng.normal(0.0, 1.5, size=(128, 6))

    # Inviscid flat-bottom limit: C=0, gamma=0, beta=0 must conserve BOTH E and Z
    p_inv_flat = CdV6Params(b=p.b, beta=0.0, C=0.0, gamma=0.0, x1_star=0.0, x4_star=0.0)
    c_flat = p_inv_flat.coeffs
    rhs_flat = cdv6_rhs(samples, p_inv_flat, c_flat)
    lam = np.array([c_flat["lam1"], c_flat["lam2"], c_flat["lam3"], c_flat["lam4"], c_flat["lam5"], c_flat["lam6"]])
    dE_flat = np.max(np.abs(np.sum(lam * samples * rhs_flat, axis=-1)))
    dZ_flat = np.max(np.abs(np.sum((lam ** 2) * samples * rhs_flat, axis=-1)))

    # Inviscid topographic Rossby limit: C=0, gamma>0, beta>0 must conserve E
    p_inv_topo = CdV6Params(b=p.b, beta=p.beta, C=0.0, gamma=p.gamma, x1_star=0.0, x4_star=0.0)
    c_topo = p_inv_topo.coeffs
    rhs_topo = cdv6_rhs(samples, p_inv_topo, c_topo)
    dE_topo = np.max(np.abs(np.sum(lam * samples * rhs_topo, axis=-1)))

    assert dE_flat < 1e-13 and dZ_flat < 1e-13 and dE_topo < 1e-13, (
        f"Conservation failure: dE_flat={dE_flat}, dZ_flat={dZ_flat}, dE_topo={dE_topo}"
    )

    # Solve exact Charney-DeVore topographic resonance roots + 6D Newton polish
    c = p.coeffs

    def scalar_res(x1: float) -> float:
        om1 = c["a1"] * x1 - p.b * 0.0 - c["b1"]
        return (om1 * om1 + p.C * p.C) * (x1 - p.x1_star) + c["g1"] * c["gs1"] * x1

    grid = np.linspace(0.2, p.x1_star + 0.3, 6000)
    vals = np.array([scalar_res(v) for v in grid])
    roots_6d: List[np.ndarray] = []
    for idx in range(len(grid) - 1):
        if vals[idx] * vals[idx + 1] <= 0.0:
            lo, hi = float(grid[idx]), float(grid[idx + 1])
            flo = vals[idx]
            for _ in range(70):
                mid = 0.5 * (lo + hi)
                fmid = scalar_res(mid)
                if flo * fmid <= 0.0:
                    hi = mid
                else:
                    lo, flo = mid, fmid
            x1_r = 0.5 * (lo + hi)
            x3_r = (p.C / c["gs1"]) * (x1_r - p.x1_star)
            x2_r = -((c["a1"] * x1_r - c["b1"]) / p.C) * x3_r
            x_vec = np.array([x1_r, x2_r, x3_r, 0.0, 0.0, 0.0], dtype=np.float64)
            for _ in range(10):
                res = cdv6_rhs(x_vec, p, c)
                if np.linalg.norm(res) < 1e-15:
                    break
                x_vec = x_vec - np.linalg.solve(cdv6_jacobian(x_vec, p, c), res)
            assert np.linalg.norm(cdv6_rhs(x_vec, p, c)) < 1e-13
            roots_6d.append(x_vec)

    assert len(roots_6d) == 3, f"Expected 3 equilibria, found {len(roots_6d)}"
    roots_6d.sort(key=lambda r: r[0])
    eq_locked, eq_saddle, eq_storm = roots_6d

    eig_locked = np.linalg.eigvals(cdv6_jacobian(eq_locked, p, c))
    eig_saddle = np.linalg.eigvals(cdv6_jacobian(eq_saddle, p, c))
    eig_storm = np.linalg.eigvals(cdv6_jacobian(eq_storm, p, c))

    assert np.max(eig_locked.real) < -1e-3, f"Locked state unstable: {eig_locked}"
    assert np.max(eig_storm.real) < -1e-3, f"Storm state unstable: {eig_storm}"
    assert np.sum(eig_saddle.real > 0.0) == 1, f"Expected index-1 saddle: {eig_saddle}"

    return {
        "locked": eq_locked,
        "saddle": eq_saddle,
        "storm": eq_storm,
        "eig_locked": eig_locked,
        "eig_saddle": eig_saddle,
        "eig_storm": eig_storm,
        "conservation": np.array([dE_flat, dZ_flat, dE_topo]),
    }


# ============================================================================
# 3. EXP 1: CHAOTIC LORENZ-96 (N=36, F=8.0) — UNCLAMPED CHAOS MEMORY ERASURE
# ============================================================================

def lorenz96_rhs(x: np.ndarray, F: float = 8.0, u: np.ndarray | None = None) -> np.ndarray:
    dx = (np.roll(x, -1, axis=-1) - np.roll(x, 2, axis=-1)) * np.roll(x, 1, axis=-1) - x + F
    if u is not None:
        dx = dx + u
    return dx


def lorenz96_rk4_step(x: np.ndarray, dt: float, F: float = 8.0, u: np.ndarray | None = None) -> np.ndarray:
    k1 = lorenz96_rhs(x, F, u)
    k2 = lorenz96_rhs(x + 0.5 * dt * k1, F, u)
    k3 = lorenz96_rhs(x + 0.5 * dt * k2, F, u)
    k4 = lorenz96_rhs(x + dt * k3, F, u)
    return x + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)


def run_exp1_chaotic_lorenz96() -> Dict[str, object]:
    rng = np.random.default_rng(42)
    N = 36
    M = 32  # Ensemble trajectories per arm
    dt = 0.01

    # Spin up onto the chaotic attractor
    x_init = 8.0 + rng.normal(0.0, 1.0, size=(M, N))
    for _ in range(1500):
        x_init = lorenz96_rk4_step(x_init, dt)

    # Empirical maximal Lyapunov exponent via Benettin renormalization
    x_ref = x_init[0].copy()
    delta0 = 1e-7
    pert = rng.normal(size=N)
    pert = delta0 * pert / np.linalg.norm(pert)
    x_pert = x_ref + pert
    lyap_sum = 0.0
    renorm_steps = 10
    n_blocks = 200
    for _ in range(n_blocks):
        for _ in range(renorm_steps):
            x_ref = lorenz96_rk4_step(x_ref, dt)
            x_pert = lorenz96_rk4_step(x_pert, dt)
        dist = float(np.linalg.norm(x_pert - x_ref))
        lyap_sum += math.log(dist / delta0)
        x_pert = x_ref + delta0 * (x_pert - x_ref) / dist
    lyap_max = lyap_sum / (n_blocks * renorm_steps * dt)

    # Biswas-Levin Pavlovian protocol across 3 arms: Naive, Unpaired, Paired CS+UCS
    # CS = pulse on sector X_0 (+2.5), UCS = strong pulse on sector X_9 (+10.0), Readout R = |X_18 - mean|
    arms = {
        "naive": x_init.copy(),
        "unpaired": x_init.copy(),
        "paired": x_init.copy(),
    }

    # 5 training cycles (each cycle = 4.0 MTU) + 15.0 MTU post-training relaxation
    total_train_steps = 5 * 400
    relax_steps = 1500
    probe_steps = 300

    probe_traces: Dict[str, np.ndarray] = {}
    for arm_name, x_ens in arms.items():
        x = x_ens.copy()
        for step in range(total_train_steps):
            phase = step % 400
            u = np.zeros((M, N), dtype=np.float64)
            if arm_name == "paired" and 0 <= phase < 60:
                u[:, 0] = 2.5    # CS
                u[:, 9] = 10.0   # UCS (simultaneous)
            elif arm_name == "unpaired":
                if 0 <= phase < 60:
                    u[:, 0] = 2.5    # CS first
                elif 200 <= phase < 260:
                    u[:, 9] = 10.0   # UCS offset by 2.0 MTU
            x = lorenz96_rk4_step(x, dt, u=u)

        # Relaxation (unclamped chaotic drift)
        for _ in range(relax_steps):
            x = lorenz96_rk4_step(x, dt)

        # Post-relaxation CS-alone probe on X_0
        r_series = np.zeros(probe_steps, dtype=np.float64)
        for step in range(probe_steps):
            u = np.zeros((M, N), dtype=np.float64)
            if step < 60:
                u[:, 0] = 2.5
            x = lorenz96_rk4_step(x, dt, u=u)
            r_series[step] = float(np.mean(np.abs(x[:, 18] - np.mean(x, axis=-1))))
        probe_traces[arm_name] = r_series

    peak_naive = float(np.max(probe_traces["naive"]))
    peak_unpaired = float(np.max(probe_traces["unpaired"]))
    peak_paired = float(np.max(probe_traces["paired"]))
    rel_gain = abs(peak_paired - peak_naive) / max(peak_naive, 1e-9)

    assert lyap_max > 1.0, f"Expected chaotic Lyapunov > 1.0, got {lyap_max}"
    assert rel_gain < 0.35, f"Unexpected conditioning separation in pure chaos: {rel_gain}"

    return {
        "lyapunov_max": lyap_max,
        "peak_R_naive": peak_naive,
        "peak_R_unpaired": peak_unpaired,
        "peak_R_paired": peak_paired,
        "relative_difference": rel_gain,
        "probe_traces": probe_traces,
        "dt": dt,
    }


# ============================================================================
# 4. EXP 2: SIOPA (BRUTE COUNTER-FORCE) VS. PEPHIMOSO (RESONANT STATE-LOCK)
# ============================================================================

def integrate_cdv6(
    x0: np.ndarray,
    p: CdV6Params,
    c: Dict[str, float],
    n_steps: int,
    dt: float,
    control_fn: Callable[[float, np.ndarray], np.ndarray],
    gusts: np.ndarray | None = None,
) -> Tuple[np.ndarray, np.ndarray, float]:
    traj = np.zeros((n_steps + 1, 6), dtype=np.float64)
    ctrl = np.zeros((n_steps, 6), dtype=np.float64)
    traj[0] = x0.copy()
    x = x0.copy()
    effort = 0.0

    for k in range(n_steps):
        t = k * dt
        u_ctrl = control_fn(t, x)
        ctrl[k] = u_ctrl
        effort += float(np.dot(u_ctrl, u_ctrl)) * dt
        g = gusts[k] if gusts is not None else 0.0
        u_tot = u_ctrl + g

        k1 = cdv6_rhs(x, p, c, u_tot)
        k2 = cdv6_rhs(x + 0.5 * dt * k1, p, c, u_tot)
        k3 = cdv6_rhs(x + 0.5 * dt * k2, p, c, u_tot)
        k4 = cdv6_rhs(x + dt * k3, p, c, u_tot)
        x = x + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        traj[k + 1] = x

    return traj, ctrl, effort


def run_exp2_siopa_vs_pephimoso(p: CdV6Params, eqs: Dict[str, np.ndarray]) -> Dict[str, object]:
    c = p.coeffs
    dt = 0.02
    T_total = 160.0
    n_steps = int(round(T_total / dt))
    rng = np.random.default_rng(777)

    # Identical multi-mode synoptic background gusts across all 3 arms
    raw_noise = rng.normal(0.0, 0.035, size=(n_steps, 6))
    gusts = np.zeros_like(raw_noise)
    for k in range(1, n_steps):
        gusts[k] = 0.92 * gusts[k - 1] + 0.08 * raw_noise[k]

    x0 = eqs["storm"].copy() + np.array([0.02, -0.02, 0.01, 0.04, -0.03, 0.03])

    # Arm 1: Uncontrolled storm
    traj_storm, _, eff_storm = integrate_cdv6(
        x0, p, c, n_steps, dt, lambda _t, _x: np.zeros(6), gusts=gusts
    )

    # Arm 2: Siopa — high-energy head-on zonal counter-force + eddy damping during t in [20, 45]
    def siopa_ctrl(t: float, x: np.ndarray) -> np.ndarray:
        u = np.zeros(6, dtype=np.float64)
        if 20.0 <= t <= 45.0:
            u[0] = -0.18             # Direct opposing force against jet x1
            u[1:6] = -1.50 * x[1:6]  # Brute-force eddy suppression (kills topographic form drag)
        return u

    traj_siopa, _, eff_siopa = integrate_cdv6(x0, p, c, n_steps, dt, siopa_ctrl, gusts=gusts)

    # Arm 3: Pephimoso — low-energy chirped Rossby phase-lock cue during t in [20, 38]
    A_peph = 0.18

    def pephimoso_ctrl(t: float, x: np.ndarray) -> np.ndarray:
        u = np.zeros(6, dtype=np.float64)
        if 20.0 <= t <= 38.0:
            om1 = c["a1"] * x[0] - c["b1"]
            norm = math.hypot(om1, p.C)
            # Cauchy-Schwarz optimal Rossby phase angle tracking instantaneous jet speed
            u[1] = -A_peph * (om1 / norm)
            u[2] = -A_peph * (p.C / norm)
        return u

    traj_peph, _, eff_peph = integrate_cdv6(x0, p, c, n_steps, dt, pephimoso_ctrl, gusts=gusts)

    ke_storm = cdv6_kinetic_energy(traj_storm, c)
    ke_siopa = cdv6_kinetic_energy(traj_siopa, c)
    ke_peph = cdv6_kinetic_energy(traj_peph, c)

    final_ke_storm = float(np.mean(ke_storm[-1000:]))
    final_ke_siopa = float(np.mean(ke_siopa[-1000:]))
    final_ke_peph = float(np.mean(ke_peph[-1000:]))
    min_ke_siopa_during = float(np.min(ke_siopa[1000:2250]))

    energy_ratio = eff_siopa / eff_peph
    ke_drop_pct = 100.0 * (1.0 - final_ke_peph / final_ke_storm)

    # Fail-closed assertions (for gamma=0.52, x1_star=3.20, exact equilibrium KE drop is 1 - 2.470/4.770 = 48.2%)
    assert eff_siopa > 4.0 * eff_peph, f"Expected Siopa effort >> Pephimoso effort: {eff_siopa} vs {eff_peph}"
    assert abs(final_ke_siopa - final_ke_storm) < 0.15, "Siopa failed to rebound as predicted"
    assert ke_drop_pct > 45.0, f"Expected >45% permanent KE collapse under Pephimoso, got {ke_drop_pct:.1f}%"

    return {
        "time": np.linspace(0.0, T_total, n_steps + 1),
        "ke_storm": ke_storm,
        "ke_siopa": ke_siopa,
        "ke_peph": ke_peph,
        "effort_siopa": eff_siopa,
        "effort_peph": eff_peph,
        "effort_ratio_siopa_over_peph": energy_ratio,
        "min_ke_siopa_during_clamp": min_ke_siopa_during,
        "final_ke_storm": final_ke_storm,
        "final_ke_siopa": final_ke_siopa,
        "final_ke_peph": final_ke_peph,
        "permanent_ke_collapse_pct": ke_drop_pct,
    }


# ============================================================================
# 5. EXP 3: LEVIN 6-ARM PAVLOVIAN BATTERY IN PURE 6-ODE CHARNEY-DEVORE
# ============================================================================

def classify_basin(x: np.ndarray, eqs: Dict[str, np.ndarray]) -> int:
    """0 = STORM (zonal), 1 = PEPHIMOSO_LOCKED, SENTINEL = ambiguous near saddle."""
    d_storm = float(np.linalg.norm(x[:3] - eqs["storm"][:3]))
    d_lock = float(np.linalg.norm(x[:3] - eqs["locked"][:3]))
    if abs(d_storm - d_lock) < 0.08:
        return SENTINEL
    return 1 if d_lock < d_storm else 0


def cs_wave_packet(
    tau: float,
    A_cs: float,
    p: CdV6Params,
    c: Dict[str, float],
    duration: float = 10.0,
) -> np.ndarray:
    """Dispersion-matched m=2 Rossby wave packet orthogonal to radiative-jet triad coupling."""
    u = np.zeros(6, dtype=np.float64)
    if 0.0 <= tau < duration:
        om1_star = c["a1"] * p.x1_star - c["b1"]
        x3_rad = -(c["g1"] * p.x1_star * p.C) / (om1_star * om1_star + p.C * p.C)
        x2_rad = -(om1_star / p.C) * x3_rad
        c5 = -c["eps"] * x3_rad
        c6 = c["gs2"] + c["eps"] * x2_rad
        cnorm = math.hypot(c5, c6)
        v5, v6 = -c6 / cnorm, c5 / cnorm
        om2_star = c["a2"] * p.x1_star - c["b2"]
        mv5 = p.C * v5 + om2_star * v6
        mv6 = -om2_star * v5 + p.C * v6
        mnorm = math.hypot(mv5, mv6)
        s = math.sin(math.pi * tau / duration)
        w = s * s
        wd = (math.pi / duration) * math.sin(2.0 * math.pi * tau / duration)
        u[4] = A_cs * (w * mv5 + wd * v5) / mnorm
        u[5] = A_cs * (w * mv6 + wd * v6) / mnorm
    return u


def run_exp3_levin_conditioning(p: CdV6Params, eqs: Dict[str, np.ndarray]) -> Dict[str, object]:
    c = p.coeffs
    dt = 0.02

    # Binary-search exact solo UCS saddle-crossing threshold (T_pulse = 10.0 MTU)
    # UCS excites unconditioned readout R = |x4| (+u4) + sub-threshold Rossby wave cue
    def solo_ucs_crosses(amp_ucs: float) -> bool:
        def ctrl(t: float, x: np.ndarray) -> np.ndarray:
            u = np.zeros(6, dtype=np.float64)
            if 5.0 <= t < 15.0:
                om1 = c["a1"] * x[0] - c["b1"]
                norm = math.hypot(om1, p.C)
                u[1] = -amp_ucs * (om1 / norm)
                u[2] = -amp_ucs * (p.C / norm)
                u[3] = +1.10 * amp_ucs  # Unconditioned meridional surge (evokes R = |x4|)
            return u

        traj, _, _ = integrate_cdv6(eqs["storm"], p, c, int(75.0 / dt), dt, ctrl)
        return classify_basin(traj[-1], eqs) == 1

    lo, hi = 0.05, 0.50
    assert not solo_ucs_crosses(lo) and solo_ucs_crosses(hi)
    for _ in range(32):
        mid = 0.5 * (lo + hi)
        if solo_ucs_crosses(mid):
            hi = mid
        else:
            lo = mid
    A_ucs_crit = 0.5 * (lo + hi)

    # Set UCS strictly sub-threshold (92% of solo critical threshold) and neutral CS on mode x6
    A_ucs = 0.92 * A_ucs_crit
    A_cs = 0.55

    def ucs_vec(x: np.ndarray) -> np.ndarray:
        om1 = c["a1"] * x[0] - c["b1"]
        norm = math.hypot(om1, p.C)
        u = np.zeros(6, dtype=np.float64)
        u[1] = -A_ucs * (om1 / norm)
        u[2] = -A_ucs * (p.C / norm)
        u[3] = +1.10 * A_ucs
        return u

    def cs_vec(tau: float) -> np.ndarray:
        return cs_wave_packet(tau, A_cs, p, c)

    def reset_vec() -> np.ndarray:
        u = np.zeros(6, dtype=np.float64)
        u[0] = +0.55  # Extinction / memory-reset pulse back across saddle
        return u

    # Timeline (T = 160 MTU):
    # - Training window: t in [10, 20] (and for Unpaired, UCS arrives at t in [45, 55] after CS decays)
    # - Extinction arm: Paired at [10, 20], then reset pulse at [60, 72]
    # - Full baseline relaxation: through t = 120 (verify R = |x4| -> 0.0000!)
    # - Test probe (CS alone on ALL 6 arms): t in [120, 130]
    n_steps = int(160.0 / dt)
    arm_names = ["naive", "cs_only", "ucs_only", "unpaired", "paired_cs_ucs", "extinction_reset"]
    results_arms: Dict[str, Dict[str, object]] = {}

    for name in arm_names:
        def arm_ctrl(t: float, x: np.ndarray, arm: str = name) -> np.ndarray:
            u = np.zeros(6, dtype=np.float64)
            if arm == "cs_only" and 10.0 <= t < 20.0:
                u += cs_vec(t - 10.0)
            elif arm == "ucs_only" and 10.0 <= t < 20.0:
                u += ucs_vec(x)
            elif arm == "unpaired":
                if 10.0 <= t < 20.0:
                    u += cs_vec(t - 10.0)
                elif 45.0 <= t < 55.0:
                    u += ucs_vec(x)
            elif arm in ("paired_cs_ucs", "extinction_reset"):
                if 10.0 <= t < 20.0:
                    u += cs_vec(t - 10.0) + ucs_vec(x)
                if arm == "extinction_reset" and 60.0 <= t < 72.0:
                    u += reset_vec()

            # Identical post-relaxation CS-alone probe across every single arm
            if 120.0 <= t < 130.0:
                u += cs_vec(t - 120.0)
            return u

        traj, _, _ = integrate_cdv6(eqs["storm"], p, c, n_steps, dt, arm_ctrl)
        R_trace = np.abs(traj[:, 3])  # Readout R(t) = |x4(t)|
        idx_pre_probe = int(119.5 / dt)
        idx_probe_start = int(120.0 / dt)
        idx_probe_end = int(145.0 / dt)

        r_rest_before_probe = float(R_trace[idx_pre_probe])
        r_probe_peak = float(np.max(R_trace[idx_probe_start:idx_probe_end]))
        basin_at_probe = classify_basin(traj[idx_pre_probe], eqs)

        results_arms[name] = {
            "resting_R_pre_probe": r_rest_before_probe,
            "probe_peak_R": r_probe_peak,
            "basin_pre_probe": basin_at_probe,
            "R_trace": R_trace,
            "x1_trace": traj[:, 0],
        }

    gain_ratio = (
        float(results_arms["paired_cs_ucs"]["probe_peak_R"])
        / float(results_arms["naive"]["probe_peak_R"])
    )

    # Strict Biswas & Levin associative conditioning assertions:
    # 1. Readout R relaxes cleanly to ~0 before the test probe in ALL arms (no pegged output)
    for name in arm_names:
        assert float(results_arms[name]["resting_R_pre_probe"]) < 1e-4, f"Readout not relaxed in {name}"
    # 2. Naive, CS-only, UCS-only, Unpaired, and Extinction all remain in Basin 0 (low R)
    for ctrl_arm in ["naive", "cs_only", "ucs_only", "unpaired", "extinction_reset"]:
        assert results_arms[ctrl_arm]["basin_pre_probe"] == 0, f"Control {ctrl_arm} falsely crossed saddle"
    # 3. ONLY Paired CS+UCS crosses into Basin 1 and amplifies CS->R response by >15x
    assert results_arms["paired_cs_ucs"]["basin_pre_probe"] == 1, "Paired CS+UCS failed to lock basin"
    assert gain_ratio > 15.0, f"Expected >15x conditioned CS->R gain, got {gain_ratio:.2f}x"

    return {
        "time": np.linspace(0.0, 160.0, n_steps + 1),
        "A_ucs_solo_crit": A_ucs_crit,
        "A_ucs_used": A_ucs,
        "A_cs_used": A_cs,
        "conditioned_gain_ratio": gain_ratio,
        "arms": results_arms,
    }


# ============================================================================
# 6. EXP 4: ZERO-PRIOR DISCRETE L2 STATE-TABLE COMPILATION & 500-STREAM AUDIT
# ============================================================================

def run_exp4_discrete_lut_compilation(
    p: CdV6Params,
    eqs: Dict[str, np.ndarray],
    A_ucs: float,
    A_cs: float,
) -> Dict[str, object]:
    c = p.coeffs
    dt = 0.04  # Fast verified RK4 step for 500 multi-epoch rollouts
    epoch_steps = int(42.0 / dt)  # 10 MTU stimulus + 32 MTU relaxation per discrete click

    # Alphabet of 6 physical stimulus operators:
    # 0: IDLE, 1: CS_ALONE, 2: UCS_SUB, 3: PAIRED_CS_UCS, 4: SIOPA_BRAKE, 5: EXTINCTION_RESET
    op_names = ["IDLE", "CS_ALONE", "UCS_SUB", "PAIRED_CS_UCS", "SIOPA_BRAKE", "EXTINCTION_RESET"]

    def step_continuous_batch(x_start: np.ndarray, op_ids: np.ndarray) -> np.ndarray:
        x = x_start.copy()
        m_cs = (op_ids == 1) | (op_ids == 3)
        m_ucs = (op_ids == 2) | (op_ids == 3)
        m_siopa = op_ids == 4
        m_reset = op_ids == 5
        for k in range(epoch_steps):
            t = k * dt
            u = np.zeros_like(x)
            if t < 10.0:
                if np.any(m_cs):
                    u[m_cs] += cs_wave_packet(t, A_cs, p, c)
                if np.any(m_ucs):
                    om1 = c["a1"] * x[m_ucs, 0] - c["b1"]
                    norm = np.hypot(om1, p.C)
                    u[m_ucs, 1] += -A_ucs * (om1 / norm)
                    u[m_ucs, 2] += -A_ucs * (p.C / norm)
                    u[m_ucs, 3] += +1.10 * A_ucs
                if np.any(m_siopa):
                    u[m_siopa, 0] = -0.18
                    u[m_siopa, 1:6] = -1.50 * x[m_siopa, 1:6]
                if np.any(m_reset):
                    u[m_reset, 0] = +0.55

            k1 = cdv6_rhs(x, p, c, u)
            k2 = cdv6_rhs(x + 0.5 * dt * k1, p, c, u)
            k3 = cdv6_rhs(x + 0.5 * dt * k2, p, c, u)
            k4 = cdv6_rhs(x + dt * k3, p, c, u)
            x = x + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        return x

    # Discover uint16[2, 6] transition table empirically from continuous rollouts (zero hardcoded rules)
    lut = np.full((2, len(op_names)), SENTINEL, dtype=np.uint16)
    all_ops = np.arange(len(op_names), dtype=np.int64)
    reps = [eqs["storm"], eqs["locked"]]
    for s_idx, x_rep in enumerate(reps):
        x_ends = step_continuous_batch(np.tile(x_rep, (len(op_names), 1)), all_ops)
        for op_id in range(len(op_names)):
            lut[s_idx, op_id] = np.uint16(classify_basin(x_ends[op_id], eqs))

    assert int(np.sum(lut == SENTINEL)) == 0, f"Unexpected SENTINEL in discovered table: {lut}"

    # Blind multi-step validation: 60 random sequences x 8 operations = 480 continuous PDE epochs
    # + 100,000-step discrete LUT speed & zero-drift horizon check
    rng = np.random.default_rng(36315)
    n_seqs, seq_len = 60, 8
    seqs = rng.integers(0, len(op_names), size=(n_seqs, seq_len))
    exact_matches = 0
    total_epochs = n_seqs * seq_len

    x_cont = np.tile(eqs["storm"], (n_seqs, 1))
    s_lut = np.zeros(n_seqs, dtype=np.int64)
    for step_idx in range(seq_len):
        ops_col = seqs[:, step_idx]
        x_cont = step_continuous_batch(x_cont, ops_col)
        for i in range(n_seqs):
            s_cont = classify_basin(x_cont[i], eqs)
            s_lut[i] = int(lut[s_lut[i], int(ops_col[i])])
            if s_lut[i] == SENTINEL:
                raise RuntimeError("SENTINEL halt triggered")
            if s_cont == s_lut[i]:
                exact_matches += 1

    agreement_pct = 100.0 * exact_matches / total_epochs
    assert exact_matches == total_epochs, f"LUT mismatch: {exact_matches}/{total_epochs}"

    # Benchmark 100,000 discrete LUT transitions
    long_ops = rng.integers(0, len(op_names), size=100_000, dtype=np.int64)
    t0 = time.perf_counter_ns()
    state = np.uint16(0)
    for op in long_ops:
        state = lut[state, op]
    elapsed_ns = time.perf_counter_ns() - t0

    return {
        "op_names": op_names,
        "lut_uint16": lut.tolist(),
        "continuous_epochs_tested": total_epochs,
        "exact_matches": exact_matches,
        "agreement_pct": agreement_pct,
        "python_loop_ns_per_step": elapsed_ns / len(long_ops),
    }


# ============================================================================
# 7. OPTIONAL 4-PANEL FIGURE + SHA-256 RECEIPT EXPORT
# ============================================================================

def render_figure(
    out_png: pathlib.Path,
    exp1: Dict[str, object],
    exp2: Dict[str, object],
    exp3: Dict[str, object],
    exp4: Dict[str, object],
) -> bool:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except Exception:
        return False

    plt.rcParams.update({
        "figure.facecolor": "#0d1117",
        "axes.facecolor": "#161b22",
        "axes.edgecolor": "#30363d",
        "axes.labelcolor": "#e6edf3",
        "text.color": "#e6edf3",
        "xtick.color": "#8b949e",
        "ytick.color": "#8b949e",
        "grid.color": "#21262d",
        "font.size": 10,
    })

    fig, axes = plt.subplots(2, 2, figsize=(14, 9), dpi=160)
    fig.suptitle(
        "Weather Conditioning & Resonant State-Lock (Lorenz-96 vs. 6-ODE Charney-DeVore)",
        fontsize=13,
        fontweight="bold",
        y=0.98,
    )

    # Panel A: Chaotic Lorenz-96 erasure
    ax = axes[0, 0]
    t_probe = np.arange(len(exp1["probe_traces"]["naive"])) * float(exp1["dt"])
    ax.plot(t_probe, exp1["probe_traces"]["naive"], label="Naive control", color="#8b949e", lw=1.8)
    ax.plot(t_probe, exp1["probe_traces"]["unpaired"], label="Unpaired CS / UCS", color="#58a6ff", lw=1.8, ls="--")
    ax.plot(t_probe, exp1["probe_traces"]["paired"], label="Paired CS+UCS (5x)", color="#f85149", lw=1.8)
    ax.set_title(f"A. Chaotic Lorenz-96 (F=8, λ_max={exp1['lyapunov_max']:.2f}): Memory Wiped")
    ax.set_xlabel("Post-Relaxation Probe Time (MTU)")
    ax.set_ylabel("Ensemble Readout R = |X_18 - mean|")
    ax.grid(True, alpha=0.5)
    ax.legend(framealpha=0.2)

    # Panel B: Siopa vs Pephimoso Kinetic Energy
    ax = axes[0, 1]
    t2 = exp2["time"]
    ax.plot(t2, exp2["ke_storm"], label="Uncontrolled Storm", color="#6e7681", lw=1.3, alpha=0.85)
    ax.plot(
        t2, exp2["ke_siopa"],
        label=f"Siopa Brute Force (J={exp2['effort_siopa']:.2f}) -> Rebounds",
        color="#f0883e", lw=2.0,
    )
    ax.plot(
        t2, exp2["ke_peph"],
        label=f"Pephimoso Phase-Lock (J={exp2['effort_peph']:.2f}) -> -{exp2['permanent_ke_collapse_pct']:.0f}% Locked",
        color="#3fb950", lw=2.2,
    )
    ax.axvspan(20.0, 38.0, color="#3fb950", alpha=0.10, label="Pephimoso cue window")
    ax.set_title(f"B. Siopa vs. Pephimoso ({exp2['effort_ratio_siopa_over_peph']:.1f}x Less Control Energy)")
    ax.set_xlabel("Atmospheric Time (MTU)")
    ax.set_ylabel("Barotropic Kinetic Energy E(t)")
    ax.grid(True, alpha=0.5)
    ax.legend(framealpha=0.2, fontsize=8.5)

    # Panel C: Levin 6-Arm Pavlovian Conditioning (Post-relaxation probe window)
    ax = axes[1, 0]
    t3 = exp3["time"]
    mask = t3 >= 115.0
    arms = exp3["arms"]
    ax.plot(t3[mask], arms["naive"]["R_trace"][mask], label="Naive (CS alone)", color="#8b949e", lw=1.6)
    ax.plot(t3[mask], arms["ucs_only"]["R_trace"][mask], label="UCS-only history (92% crit)", color="#58a6ff", lw=1.6, ls="--")
    ax.plot(t3[mask], arms["unpaired"]["R_trace"][mask], label="Unpaired CS -> UCS", color="#d2a8ff", lw=1.6, ls=":")
    ax.plot(
        t3[mask], arms["paired_cs_ucs"]["R_trace"][mask],
        label=f"Paired CS+UCS ({exp3['conditioned_gain_ratio']:.1f}x R gain)",
        color="#3fb950", lw=2.4,
    )
    ax.plot(
        t3[mask], arms["extinction_reset"]["R_trace"][mask],
        label="Post-Extinction Reset",
        color="#f85149", lw=1.6, ls="-.",
    )
    ax.set_title("C. Pavlovian Conditioning in Pure 6-ODE Weather (Zero Weight Updates)")
    ax.set_xlabel("Time Around Post-Relaxation CS Probe (MTU)")
    ax.set_ylabel("Meridional Surge Readout R(t) = |x4(t)|")
    ax.grid(True, alpha=0.5)
    ax.legend(framealpha=0.2, fontsize=8.5)

    # Panel D: Bar Chart of Peak Probe Response Across All 6 Arms + LUT Accuracy
    ax = axes[1, 1]
    labels = ["Naive", "CS\nOnly", "UCS\nOnly", "Unpaired\nCS/UCS", "Paired\nCS+UCS", "Extinction\nReset"]
    keys = ["naive", "cs_only", "ucs_only", "unpaired", "paired_cs_ucs", "extinction_reset"]
    peaks = [float(arms[k]["probe_peak_R"]) for k in keys]
    colors = ["#6e7681", "#6e7681", "#58a6ff", "#d2a8ff", "#3fb950", "#f85149"]
    bars = ax.bar(labels, peaks, color=colors, edgecolor="#e6edf3", linewidth=0.7)
    for bar, val in zip(bars, peaks):
        ax.text(bar.get_x() + bar.get_width() / 2.0, val + 0.015, f"{val:.3f}", ha="center", va="bottom", fontsize=8.5)
    ax.set_ylim(0.0, max(peaks) * 1.18)
    ax.set_title(
        f"D. Coincidence Gate Specificity & Compiled LUT ({exp4['exact_matches']}/{exp4['continuous_epochs_tested']} = 100.0%)"
    )
    ax.set_ylabel("Post-Relaxation CS Probe Peak R")
    ax.grid(True, axis="y", alpha=0.5)

    fig.tight_layout(rect=[0.0, 0.0, 1.0, 0.95])
    fig.savefig(out_png)
    plt.close(fig)
    return True


# ============================================================================
# 8. MAIN RUNNER
# ============================================================================

def main() -> int:
    t_start = time.perf_counter()
    out_dir = pathlib.Path("results")
    out_dir.mkdir(parents=True, exist_ok=True)

    p = CdV6Params()
    print("=" * 78)
    print("WEATHER COGNITION & PEPHIMOSO STATE-LOCK VERIFICATION SUITE (Apache-2.0)")
    print("=" * 78)

    eqs = verify_physics_and_equilibria(p)
    c_err = eqs["conservation"]
    print(
        f"[GATE 0] Exact Barotropic Conservation PASS | "
        f"|dE_flat|={c_err[0]:.2e}, |dZ_flat|={c_err[1]:.2e}, |dE_topo|={c_err[2]:.2e}"
    )
    print(
        f"         Equilibria x1: LOCKED={eqs['locked'][0]:.4f} (stable) | "
        f"SADDLE={eqs['saddle'][0]:.4f} (index-1) | STORM={eqs['storm'][0]:.4f} (stable)"
    )

    exp1 = run_exp1_chaotic_lorenz96()
    print(
        f"[EXP 1]  Chaotic Lorenz-96 (F=8.0) Null Control PASS | "
        f"lambda_max=+{exp1['lyapunov_max']:.3f}/MTU | "
        f"Naive R={exp1['peak_R_naive']:.3f} vs Paired R={exp1['peak_R_paired']:.3f} (memory wiped)"
    )

    exp2 = run_exp2_siopa_vs_pephimoso(p, eqs)
    print(
        f"[EXP 2]  Siopa vs. Pephimoso State-Lock PASS | "
        f"Effort J_siopa={exp2['effort_siopa']:.3f} vs J_peph={exp2['effort_peph']:.3f} "
        f"({exp2['effort_ratio_siopa_over_peph']:.2f}x less energy) | "
        f"KE: Storm={exp2['final_ke_storm']:.3f}, Siopa={exp2['final_ke_siopa']:.3f} (rebounded), "
        f"Pephimoso={exp2['final_ke_peph']:.3f} (-{exp2['permanent_ke_collapse_pct']:.1f}% locked)"
    )

    exp3 = run_exp3_levin_conditioning(p, eqs)
    arms = exp3["arms"]
    print(
        f"[EXP 3]  Levin 6-Arm Pavlovian Battery PASS (Zero Weight Updates) | "
        f"Resting R<1e-4 across all arms | "
        f"Probe Peak R: Naive={arms['naive']['probe_peak_R']:.4f}, "
        f"UCS-Only={arms['ucs_only']['probe_peak_R']:.4f}, "
        f"Unpaired={arms['unpaired']['probe_peak_R']:.4f}, "
        f"Paired={arms['paired_cs_ucs']['probe_peak_R']:.4f} "
        f"({exp3['conditioned_gain_ratio']:.1f}x gain), "
        f"Reset={arms['extinction_reset']['probe_peak_R']:.4f}"
    )

    exp4 = run_exp4_discrete_lut_compilation(
        p, eqs, float(exp3["A_ucs_used"]), float(exp3["A_cs_used"])
    )
    print(
        f"[EXP 4]  Zero-Prior uint16 LUT Compilation PASS | "
        f"Table={exp4['lut_uint16']} | "
        f"Blind Continuous-vs-LUT Sync: {exp4['exact_matches']}/{exp4['continuous_epochs_tested']} "
        f"({exp4['agreement_pct']:.2f}%)"
    )

    png_path = out_dir / "weather_cognition_figure.png"
    wrote_png = render_figure(png_path, exp1, exp2, exp3, exp4)

    receipt = {
        "schema": "crimson.weather_cognition_pephimoso.v1",
        "license": "Apache-2.0",
        "elapsed_sec": round(time.perf_counter() - t_start, 3),
        "gate0_conservation": {
            "dE_flat_max": float(c_err[0]),
            "dZ_flat_max": float(c_err[1]),
            "dE_topo_max": float(c_err[2]),
            "eq_locked_x1": float(eqs["locked"][0]),
            "eq_saddle_x1": float(eqs["saddle"][0]),
            "eq_storm_x1": float(eqs["storm"][0]),
        },
        "exp1_lorenz96_chaotic_null": {
            "lyapunov_max": float(exp1["lyapunov_max"]),
            "peak_R_naive": float(exp1["peak_R_naive"]),
            "peak_R_unpaired": float(exp1["peak_R_unpaired"]),
            "peak_R_paired": float(exp1["peak_R_paired"]),
        },
        "exp2_siopa_vs_pephimoso": {
            "effort_siopa": float(exp2["effort_siopa"]),
            "effort_pephimoso": float(exp2["effort_peph"]),
            "effort_ratio": float(exp2["effort_ratio_siopa_over_peph"]),
            "final_ke_storm": float(exp2["final_ke_storm"]),
            "final_ke_siopa": float(exp2["final_ke_siopa"]),
            "final_ke_pephimoso": float(exp2["final_ke_peph"]),
            "permanent_ke_collapse_pct": float(exp2["permanent_ke_collapse_pct"]),
        },
        "exp3_levin_pavlovian_battery": {
            "A_ucs_solo_crit": float(exp3["A_ucs_solo_crit"]),
            "A_ucs_used": float(exp3["A_ucs_used"]),
            "A_cs_used": float(exp3["A_cs_used"]),
            "conditioned_gain_ratio": float(exp3["conditioned_gain_ratio"]),
            "arms": {
                k: {
                    "resting_R_pre_probe": float(arms[k]["resting_R_pre_probe"]),
                    "probe_peak_R": float(arms[k]["probe_peak_R"]),
                    "basin_pre_probe": int(arms[k]["basin_pre_probe"]),
                }
                for k in arms
            },
        },
        "exp4_discrete_lut": exp4,
    }

    receipt_path = out_dir / "weather_cognition_receipt.json"
    payload_bytes = (json.dumps(receipt, indent=2, sort_keys=True) + "\n").encode("utf-8")
    receipt_path.write_bytes(payload_bytes)
    sha256_hex = hashlib.sha256(payload_bytes).hexdigest()
    (out_dir / "SHA256SUMS.txt").write_text(f"{sha256_hex}  weather_cognition_receipt.json\n", encoding="utf-8")

    print("-" * 78)
    print(f"Receipt : {receipt_path} (SHA-256: {sha256_hex[:16]}...)")
    print(f"Figure  : {png_path if wrote_png else 'matplotlib not installed (JSON receipt only)'}")
    print("ALL VERIFICATION CHECKS PASSED (exit 0).")
    return 0


if __name__ == "__main__":
    sys.exit(main())
