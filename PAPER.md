# Associative Conditioning, Spontaneous Extinction, and Resonant Topographic Phase-Lock in Unmodified Atmospheric Vorticity Equations: A Falsification Study in Lorenz-96 Chaos vs. Bistable Charney–DeVore Flow

**Matthew Scott Gibson**  
Independent Researcher · ORCID: [0009-0001-4167-201X](https://orcid.org/0009-0001-4167-201X)  
Date: 5 December 2026 · License: Apache-2.0 · DOI: [10.5281/zenodo.24882657](https://doi.org/10.5281/zenodo.24882657)  
Code & Receipts: [github.com/ultranetcommand-neo/Weather_Cognition_Phase_Lock](https://github.com/ultranetcommand-neo/Weather_Cognition_Phase_Lock)

---

## Abstract

Computational studies of non-neural biological networks have demonstrated that ordinary differential equation (ODE) models of gene-regulatory and biochemical pathways can exhibit operational signatures of associative memory—including Pavlovian conditioning—through attractor switching rather than synaptic weight modification (Biswas et al., 2021; Biswas, Clawson, & Levin, 2022). Here we test whether **unmodified geophysical fluid dynamics equations with zero parameter or weight updates** exhibit analogous behavioral dynamics, and establish the exact dynamical boundary separating memory erasure from associative conditioning. First, we **falsify** associative retention in open, single-attractor atmospheric chaos: across $M = 32$ ensemble trajectories of the 36-sector Lorenz-96 model ($F = 8.0$, empirical maximal Lyapunov exponent $\lambda_{\max} = +1.644\text{ MTU}^{-1}$), five cycles of simultaneous Conditioned + Unconditioned Stimulus (`CS + UCS`) pairing are completely erased during $15.0\text{ MTU}$ of unclamped chaotic mixing (`Paired R = 3.326` vs. `Naive R = 3.397`, `Unpaired R = 3.372`).

Second, we evaluate the exact 6-mode spectral Charney–DeVore / De Swart barotropic $\beta$-plane channel over topography (inviscid energy and enstrophy conservation verified to $< 6 \times 10^{-14}$), which possesses two asymptotically stable Rossby wave–mean flow equilibria (`STORM` at $x_1^* = 2.9810, E = 4.7695$ and `LOCKED` at $x_1^* = 1.5437, E = 2.4699$) separated by a Morse index-1 saddle ($x_1^* = 2.0075$, unique unstable eigenvalue $+0.1683$). Under continuous AR(1) synoptic gusts, direct zonal counter-force plus eddy damping spends $\mathcal{J} = 3.136$ control effort yet rebounds completely to the high-energy storm regime ($E = 4.731$) upon release, whereas a Cauchy–Schwarz phase-optimal $m=1$ Rossby cue spends **`5.37×` less control energy** ($\mathcal{J} = 0.584$) to cross the topographic separatrix and permanently lock the low-energy basin ($E = 2.463$, **`-47.93%`** vs. the **`48.21%`** analytical equilibrium ceiling). Subjected to a strict 6-arm Pavlovian battery (`naive`, `cs_only`, sub-threshold `ucs_only` at $92\%$ critical amplitude, temporally `unpaired`, `paired_cs_ucs`, and `extinction_reset`), all readouts $R(t) = |x_4(t)|$ relax below $3.2 \times 10^{-6}$ prior to probing; all four unconditioned/unpaired controls and post-reset remain in `Basin 0` at $R = 0.0163$, whereas simultaneous `paired_cs_ucs` gates the quadratic Reynolds-stress triad across the saddle and amplifies subsequent solo-`CS` probe readout to **`R = 0.7141` (`43.79×` conditioned gain)**. Finally, compiling continuous ODE rollouts with zero hardcoded rules into a discrete `uint16[2, 6]` lookup table (`SENTINEL = 65535`) achieves **`480/480` (`100.00%`)** blind multi-step synchronization and uncovers **emergent one-trial Pavlovian extinction**: reinforced `CS + UCS` maintains `Basin 1` (`1 -> 1`), whereas unreinforced `CS` alone fires the `43.79×` conditioned surge and spontaneously extinguishes the flow back to `Basin 0` (`1 -> 0`).

---

## 1. Motivation and Falsifiable Dynamical Hypotheses

Recent work in basal cognition has shown that deterministic biochemical networks governed by fixed ODEs can satisfy operational behavioral benchmarks—habituation, sensitization, and classical Pavlovian conditioning—without parameter plasticity, provided the phase space supports multistable attractors coupled by nonlinear interaction terms (Biswas, Manicka, Hoel, & Levin, 2021; Biswas, Clawson, & Levin, 2022). Extending this test to **computational weather models** raises a sharp physical question: atmospheric flows combine conservative quadratic advection triads (capable of nonlinear coincidence gating) with positive-Lyapunov baroclinic/advective instabilities (which exponentially scramble initial conditions). Under fixed governing equations and zero weight updates, which fluid regimes erase stimulus history, and which regimes store, read out, and extinguish associative state?

To avoid post-hoc curve fitting or anthropomorphic overinterpretation, we pre-register two falsifiable dynamical hypotheses tested under identical numerical integration (`RK4`) and strict baseline-relaxation gates:

1. **Hypothesis H1 (Chaotic Mixing Null):** In an ergodic, single-attractor chaotic fluid lattice with $\lambda_{\max} > 0$ (`Lorenz-96`, $N = 36, F = 8.0$), perturbations induced by repeated `CS + UCS` pairings disperse across the strange attractor over $\tau_{\text{mix}} \gg \lambda_{\max}^{-1}$, leaving post-relaxation `CS`-probe responses statistically indistinguishable from `Naive` and `Unpaired` controls.
2. **Hypothesis H2 (Topographic Multistability & Quadratic Triad Coincidence Gate):** In a damped-driven barotropic channel over topography (`Charney–DeVore 1979; De Swart 1988`) operating in its bistable Rossby resonance regime, (a) phase-coherent wave forcing crosses the index-1 saddle at substantially lower control effort $\mathcal{J} = \int \|\mathbf{u}\|_2^2\,dt$ than brute-force kinetic damping, (b) conservative Reynolds-stress triads gate simultaneous sub-threshold `UCS` + neutral `CS` inputs across the separatrix while rejecting solo or temporally offset presentations, and (c) the shifted stationary topographic wave in the locked basin breaks triad orthogonality to amplify subsequent `CS`-alone probes after the readout mode itself has relaxed to zero.

---

## 2. Governing Atmospheric Equations and Conservation Verification (`[GATE 0]`)

### 2.1 Six-Mode Spectral Charney–DeVore / De Swart Barotropic Channel
Following Charney & DeVore (1979) and the 6-mode spectral expansion of De Swart (1988), dimensionless quasi-geostrophic barotropic vorticity in a $\beta$-plane channel $[0, 2\pi] \times [0, \pi b]$ over sinusoidal topography $h(x, y) = \gamma \cos(x)\sin(y/b)$ with Ekman relaxation $C$ and zonal thermal drive $x_1^*$ evolves on six orthogonal eigenmodes $\mathbf{x} = (x_1, x_2, x_3, x_4, x_5, x_6)^T \in \mathbb{R}^6$ (zonal modes $x_1, x_4$; $m=1$ topographic Rossby wave modes $x_2, x_3$; $m=2$ synoptic wave modes $x_5, x_6$) with optional external forcing $\mathbf{u}(t)$:

$$\dot{x}_1 = \gamma_1^* x_3 - C(x_1 - x_1^*) + u_1, \qquad \dot{x}_4 = \gamma_2^* x_6 - C(x_4 - x_4^*) + \epsilon(x_2 x_6 - x_3 x_5) + u_4,$$

$$\dot{x}_2 = -(\alpha_1 x_1 - \beta_1) x_3 - C x_2 - \delta_1 x_4 x_6 + u_2, \qquad \dot{x}_3 = (\alpha_1 x_1 - \beta_1) x_2 - \gamma_1 x_1 - C x_3 + \delta_1 x_4 x_5 + u_3,$$

$$\dot{x}_5 = -(\alpha_2 x_1 - \beta_2) x_6 - C x_5 - \delta_2 x_4 x_3 + u_5, \qquad \dot{x}_6 = (\alpha_2 x_1 - \beta_2) x_5 - \gamma_2 x_4 - C x_6 + \delta_2 x_4 x_2 + u_6.$$

For standard channel parameters $b = 1.0, \beta = 2.0, C = 0.20, \gamma = 0.52, x_1^* = 3.20, x_4^* = 0.0$, the exact spectral interaction coefficients are $\alpha_1 = 0.600211$, $\alpha_2 = 0.768270$, $\beta_1 = 1.000000$, $\beta_2 = 0.400000$, $\delta_1 = +0.960337$, $\delta_2 = -0.768270$, $\gamma_1^* = 0.312110$, $\gamma_2^* = 0.124844$, $\gamma_1 = 0.156055$, $\gamma_2 = 0.099875$, and $\epsilon = 1.440506$, with modal Laplacian eigenvalues $\boldsymbol{\lambda} = (1, 2, 2, 4, 5, 5)$.

### 2.2 Exact Conservation Laws and Equilibrium Eigenvalue Spectra
With kinetic energy $E(\mathbf{x}) = \frac{1}{2}\sum_{i=1}^6 \lambda_i x_i^2$ and enstrophy $Z(\mathbf{x}) = \frac{1}{2}\sum_{i=1}^6 \lambda_i^2 x_i^2$, `[GATE 0]` evaluates $\dot{E}$ and $\dot{Z}$ across 128 random Gaussian states ($\sigma = 1.5$). In the inviscid flat-bottom limit ($C = \gamma = \beta = 0$), both invariants vanish to machine precision ($\max|\dot{E}_{\text{flat}}| = 2.13 \times 10^{-14}$, $\max|\dot{Z}_{\text{flat}}| = 5.68 \times 10^{-14}$); in the inviscid topographic $\beta$-plane limit ($C = 0, \gamma = 0.52, \beta = 2.0$), topographic coupling conserves kinetic energy identically ($\max|\dot{E}_{\text{topo}}| = 2.49 \times 10^{-14}$). Root bracketing followed by 6D Newton polishing (`||f(x*)||_2 < 10^-13`) yields the exact stationary structure in Table 1.

#### Table 1: Exact 6D Equilibria, Invariants, and Jacobian Spectra (`b=1.0, beta=2.0, C=0.20, gamma=0.52, x1*=3.20`)
| Equilibrium Regime | Stationary Coordinates `(x1, x2, x3, x4, x5, x6)` | Kinetic Energy `E` | Enstrophy `Z` | Complete 6D Jacobian Eigenvalue Spectrum |
|---|---|---:|---:|---|
| **`LOCKED` (Basin 1)** | `(1.5437, -0.3898, -1.0614, 0, 0, 0)` | **`2.4699`** | `3.7483` | `-0.1472 ± 0.3681i, -0.1795, -0.2102 ± 1.3971i, -0.3056` *(stable)* |
| **`SADDLE` (Index-1)** | `(2.0075, +0.7830, -0.7642, 0, 0, 0)` | `3.2120` | `4.4090` | **`+0.1683`**, `-0.1852, -0.2074 ± 1.6822i, -0.3841 ± 0.2139i` *(1 unstable)* |
| **`STORM` (Basin 0)** | `(2.9810, +0.5539, -0.1404, 0, 0, 0)` | **`4.7695`** | `5.0960` | `-0.1635, -0.1969, -0.2016 ± 2.0197i, -0.2182 ± 0.7542i` *(stable)* |

Notably, Table 1 establishes an exact analytical upper bound on permanent unforced kinetic energy reduction between the two stable attractors: $1 - E(\text{LOCKED})/E(\text{STORM}) = 1 - 2.4699/4.7695 = \mathbf{48.21\%}$.

---

## 3. Experiment 1: Chaotic Mixing Falsification in Lorenz-96 (`[EXP 1]`)

To test Hypothesis H1, we integrate the 36-sector Lorenz-96 lattice $\dot{X}_k = (X_{k+1} - X_{k-2}) X_{k-1} - X_k + F + u_k$ at $F = 8.0$ ($\Delta t = 0.01$, spun up for $15.0\text{ MTU}$ across $M = 32$ ensemble members per arm). Two-trajectory Benettin renormalization over 200 blocks measures an empirical maximal Lyapunov exponent $\lambda_{\max} = +1.644\text{ MTU}^{-1}$ (error-doubling time $\ln 2 / \lambda_{\max} \approx 0.42\text{ MTU}$).

Across three matched ensemble arms (`naive`, `unpaired`, and `paired`), we apply 5 training cycles ($4.0\text{ MTU}$ per cycle): `CS` perturbs sector $X_0$ ($+2.5$ for $0.60\text{ MTU}$), `UCS` perturbs orthogonal sector $X_9$ ($+10.0$ for $0.60\text{ MTU}$, simultaneous in `paired` and offset by $2.0\text{ MTU}$ in `unpaired`), and antipodal sector anomaly $R(t) = \langle |X_{18} - \bar{X}| \rangle$ serves as readout. After $15.0\text{ MTU}$ of unclamped relaxation ($\approx 24.7$ Lyapunov e-foldings), an identical solo `CS` probe on $X_0$ yields indistinguishable responses across all three arms (Table 2), confirming **Hypothesis H1**: positive-Lyapunov mixing destroys associative stimulus history.

#### Table 2: Lorenz-96 (`N = 36, F = 8.0`) Post-Relaxation Pavlovian Probe Summary
| Experimental Arm (`M = 32` Ensemble) | Maximal Lyapunov `lambda_max` | Relaxation Horizon | Post-Relaxation `CS` Probe Peak `R` | Relative Shift vs. `Naive` |
|---|---:|---:|---:|---:|
| `Naive` (untrained chaos) | `+1.644 / MTU` | `15.0 MTU` (`24.7` e-folds) | `3.3974` | `0.00%` |
| `Unpaired` (`CS` and `UCS` offset `2.0 MTU`, 5×) | `+1.644 / MTU` | `15.0 MTU` (`24.7` e-folds) | `3.3718` | `-0.75%` |
| `Paired` (simultaneous `CS + UCS`, 5×) | `+1.644 / MTU` | `15.0 MTU` (`24.7` e-folds) | `3.3262` | **`-2.09%` *(Memory Wiped)*** |

---

## 4. Experiment 2: Brute Counter-Force vs. Resonant Rossby Phase-Lock (`[EXP 2]`)

Starting from perturbed `STORM` initial conditions under identical 6-mode correlated AR(1) synoptic gusts ($\sigma = 0.035, \rho = 0.92$, $T = 160\text{ MTU}, \Delta t = 0.02$), we compare two bounded interventions measured by total quadratic control effort $\mathcal{J} = \int_0^T \|\mathbf{u}(t)\|_2^2\,dt$:

1. **Brute Counter-Force Damping (`Siopa` arm, $t \in [20, 45]$):** Applies direct head-on jet braking $u_1 = -0.18$ combined with broad-spectrum eddy suppression $\mathbf{u}_{2:6} = -1.50\,\mathbf{x}_{2:6}$. Although this clamps kinetic energy down to $E_{\min} = 2.088$ while active, suppressing $x_3 \to 0$ eliminates the topographic form drag $\gamma_1^* x_3$ required to sustain sub-resonant jet balance; once released at $t = 45$, radiative forcing $-C(x_1 - x_1^*)$ drives the jet straight back to `STORM` ($E_{\text{final}} = 4.731$).
2. **Resonant Rossby Phase-Lock (`Pephimoso` arm, $t \in [20, 38]$):** Tracks the instantaneous $m=1$ Rossby dispersion $\omega_1(x_1) = \alpha_1 x_1 - \beta_1$ and applies the Cauchy–Schwarz optimal phase vector $(u_2, u_3) = -A_{\text{peph}} (\omega_1, C)/\sqrt{\omega_1^2 + C^2}$ at $A_{\text{peph}} = 0.18$. Rather than fighting the zonal jet directly, this aligns the stationary topographic trough to extract zonal momentum via conservative form drag $\gamma_1^* x_3 < 0$, crossing the index-1 saddle at **`5.37×` lower control energy** and remaining locked in `Basin 1` indefinitely through continuous gusts ($E_{\text{final}} = 2.463$, **`-47.93%`**, matching the $48.21\%$ theoretical equilibrium ceiling).

#### Table 3: Control Effort and Asymptotic Kinetic Energy Under Continuous Synoptic Gusts
| Control Protocol | Active Window | Control Effort `J` | Minimum Clamp `KE` | Final Asymptotic `KE` (`t in [140, 160]`) | Permanent `KE` Change |
|---|---|---:|---:|---:|---:|
| Uncontrolled `Storm` | — | `0.0000` | — | `4.7310` (`Basin 0`) | `0.00%` |
| Brute Counter-Force (`Siopa`) | `t in [20, 45]` (`25 MTU`) | `3.1356` | `2.0877` | `4.7310` (`Basin 0`) | `0.00%` *(Rebounds)* |
| **Resonant Phase-Lock (`Pephimoso`)** | **`t in [20, 38]` (`18 MTU`)** | **`0.5838` (`5.37×` less)** | `2.6512` | **`2.4634` (`Basin 1`)** | **`-47.93%` *(Locked)*** |

---

## 5. Experiment 3: Six-Arm Pavlovian Conditioning Battery (`[EXP 3]`)

### 5.1 Zero-Free-Parameter Dispersion-Matched `CS` and Sub-Threshold `UCS`
A valid Pavlovian conditioning test requires three strict structural guards: (i) the readout $R(t) = |x_4(t)|$ (second meridional zonal shear surge) must relax to $\approx 0$ in **both** attractors when unforced so conditioning is not trivial output clamping; (ii) the `UCS` must unconditionally evoke $R$ while remaining strictly sub-threshold for solo basin switching; and (iii) the `CS` must be dispersion-neutral in the naive flow without peeking at numerical equilibrium coordinates.

1. **Sub-threshold `UCS` ($t_{\text{on}} = 10\text{ MTU}$):** Combines an unconditioned meridional surge $u_4 = +1.10\,A_{\text{ucs}}$ with a sub-threshold $m=1$ Rossby cue $(u_2, u_3) = -A_{\text{ucs}}(\omega_1, C)/\sqrt{\omega_1^2 + C^2}$. Binary search establishes the exact solo saddle-crossing threshold $A_{\text{ucs,crit}} = 0.343013$; we fix $A_{\text{ucs}} = 0.92\,A_{\text{ucs,crit}} = 0.315572$ so solo `UCS` always relaxes back to `Basin 0`.
2. **Neutral `CS` wave packet ($A_{\text{cs}} = 0.55$):** Using **only** the external radiative parameter $x_1^* = 3.20$ ($\omega_1^* = \alpha_1 x_1^* - \beta_1$), linear radiative-topographic balance predicts $x_{3,\text{rad}} = -\gamma_1 x_1^* C / ({\omega_1^*}^2 + C^2)$ and $x_{2,\text{rad}} = -(\omega_1^*/C)x_{3,\text{rad}}$, defining the radiative triad coupling vector $\mathbf{c}_{\text{rad}} = (-\epsilon x_{3,\text{rad}},\,\gamma_2^* + \epsilon x_{2,\text{rad}})^T$ in $\dot{x}_4$. Choosing the unit orthogonal vector $\mathbf{v}_\perp \perp \mathbf{c}_{\text{rad}}$ and $m=2$ dispersion matrix $M_* = \bigl[\begin{smallmatrix}C & \omega_2^*\\ -\omega_2^* & C\end{smallmatrix}\bigr]$ ($\omega_2^* = \alpha_2 x_1^* - \beta_2$) yields the Hann-windowed $m=2$ Rossby packet $(u_5, u_6)^T = A_{\text{cs}} (w(\tau) M_* \mathbf{v}_\perp + \dot{w}(\tau)\mathbf{v}_\perp)/\|M_* \mathbf{v}_\perp\|_2$ for $w(\tau) = \sin^2(\pi\tau/10)$.

### 5.2 Physical Mechanism of Coincidence Gating and `43.8×` Readout Amplification
In all 6 arms (`T = 160 MTU`), training occurs during $t \in [10, 20]$ (with `unpaired` `UCS` delayed to $t \in [45, 55]$ and `extinction_reset` applying a zonal reset $u_1 = +0.55$ during $t \in [60, 72]$), followed by unclamped relaxation through $t = 120$ and an identical solo-`CS` probe during $t \in [120, 130]$:

- **Why coincidence gating works:** During solo `CS`, $x_4 \approx 0.016$, so the feedback triads $-\delta_1 x_4 x_6$ and $+\delta_1 x_4 x_5$ in $(\dot{x}_2, \dot{x}_3)$ are negligible ($O(10^{-2})$). During solo `UCS`, $x_4 > 0$ is large, but $x_5 = x_6 = 0$, so those exact same triads vanish identically. **Only when `CS` and `UCS` arrive simultaneously** are both $x_4 > 0$ and $x_6 > 0$ nonzero at the same instant, generating the negative Reynolds-stress torque $-\delta_1 x_4 x_6 < 0$ that tips $(x_1, x_2, x_3)$ across the saddle into `Basin 1`.
- **Why conditioned readout amplifies by `43.79×`:** By $t = 119.5$, $R(t) = |x_4(t)|$ has decayed below $3.2 \times 10^{-6}$ in every arm (zero pegged output). Yet in `paired_cs_ucs`, the stationary background sits at `LOCKED` ($x_1 = 1.5437, x_2 = -0.3898, x_3 = -1.0614$), shifting both the $m=2$ Rossby frequency ($\omega_2: 1.890 \to 0.786$) and the triad coupling vector $(-\epsilon x_3,\,\gamma_2^* + \epsilon x_2)$ from $(+0.202, +0.923)$ to $(+1.529, -0.437)$. When solo `CS` arrives at $t = 120$, triad orthogonality is strongly broken, driving $R_{\text{peak}} = \mathbf{0.7141}$ vs. $0.0163$ across all five control/reset arms (**`43.79×` gain**, Table 4 and Figure 1).

#### Table 4: Six-Arm Biswas–Levin Pavlovian Conditioning Battery (`Zero Weight Updates`)
| Arm | Training History (`t < 75 MTU`) | Resting `R(119.5)` Pre-Probe | Basin at `t = 119.5` | Solo-`CS` Probe Peak `R` | Gain vs. `Naive` |
|---|---|---:|---:|---:|---:|
| `naive` | None | `0.00e+00` | `0` (`STORM`) | `0.0163` | `1.00×` |
| `cs_only` | `CS` at `[10, 20]` | `4.51e-11` | `0` (`STORM`) | `0.0163` | `1.00×` |
| `ucs_only` | Sub-threshold `UCS` (`92% crit`) at `[10, 20]` | `3.43e-09` | `0` (`STORM`) | `0.0163` | `1.00×` |
| `unpaired` | `CS` at `[10, 20]`, `UCS` at `[45, 55]` | `3.11e-06` | `0` (`STORM`) | `0.0163` | `1.00×` |
| **`paired_cs_ucs`** | **Simultaneous `CS + UCS` at `[10, 20]`** | **`4.08e-09`** | **`1` (`LOCKED`)** | **`0.7141`** | **`43.79×`** |
| `extinction_reset` | `CS + UCS` at `[10, 20]`, Reset at `[60, 72]` | `2.38e-09` | `0` (`STORM`) | `0.0163` | `1.00×` |

![Figure 1: Four-panel verification of chaotic memory erasure in Lorenz-96, resonant Rossby state-locking, 6-arm Pavlovian conditioning, and discrete uint16 LUT compilation.](results/weather_cognition_figure.png)

---

## 6. Experiment 4: Zero-Prior Discrete `uint16` Compilation & Emergent Extinction (`[EXP 4]`)

Following the continuous-discovery / discrete-execution compilation paradigm of Gibson (2026), we test whether the continuous 6-ODE atmospheric dynamics over $42.0\text{ MTU}$ epochs ($10\text{ MTU}$ stimulus + $32\text{ MTU}$ relaxation) close cleanly into a deterministic `uint16[2, 6]` transition table (`SENTINEL = 65535` reserved for ambiguous trajectories near the saddle, $|d_{\text{storm}} - d_{\text{lock}}| < 0.08$) across 6 physical operators: `0: IDLE`, `1: CS_ALONE`, `2: UCS_SUB`, `3: PAIRED_CS_UCS`, `4: SIOPA_BRAKE`, and `5: EXTINCTION_RESET`.

Querying one continuous rollout per `(basin, operator)` pair with **zero hardcoded transition rules** yields `0` sentinel ambiguity slots and discovers the exact $2 \times 6$ automaton in Table 5. Evaluated blindly across 60 random 8-operator sequences (`480` continuous ODE epochs spanning $20{,}160\text{ MTU}$), the compiled `uint16` table matches the continuous 6-ODE differential equations on **`480 / 480` (`100.00%`)** transitions (`~92.6 ns/step` in pure Python loop; `0 bytes` state growth).

#### Table 5: Empirically Compiled `uint16[2, 6]` Atmospheric Automaton (`480/480 = 100.00%` Blind Sync)
| Initial Basin State | `0: IDLE` | `1: CS_ALONE` | `2: UCS_SUB` | `3: PAIRED_CS_UCS` | `4: SIOPA_BRAKE` | `5: EXTINCTION_RESET` |
|---|---:|---:|---:|---:|---:|---:|
| **Row `0` (`STORM`)** | `0` | `0` | `0` | **`1` *(Acquisition)*** | `0` *(Rebounds)* | `0` |
| **Row `1` (`LOCKED`)** | **`1` *(Retention)*** | **`0` *(Spontaneous Extinction)*** | `1` *(Maintained)* | **`1` *(Reinforced)*** | `1` | `0` *(Explicit Reset)* |

Row `1` of Table 5 reveals an emergent phenomenon that was **not specified in the experiment design**: classical **unreinforced Pavlovian extinction** (Pavlov, 1927). When the conditioned channel (`State 1`) receives reinforced `PAIRED_CS_UCS` (`op = 3`) or `UCS_SUB` (`op = 2`), topographic phase-locking is sustained (`1 -> 1`). Conversely, when `State 1` receives an **unreinforced `CS_ALONE` (`op = 1`)**, generating the large $R = 0.7141$ meridional surge drains energy from the stationary topographic wave via $+\delta_1 x_4 x_5$ and $-\delta_1 x_4 x_6$, kicking the flow back across the index-1 saddle into `State 0` (`1 -> 0`) once the surge subsides.

---

## 7. Scope, Limitations, and Geophysical Boundary Conditions

1. **Low-order truncation vs. multiscale baroclinic turbulence:** The 6-ODE Charney–DeVore / De Swart system isolates planetary-scale topographic Rossby bistability by truncating sub-synoptic baroclinic eddies. In high-dimensional primitive-equation general circulation models (GCMs), baroclinic instability introduces positive-Lyapunov synoptic fluctuations analogous to internal stochastic forcing, turning infinite-horizon retention into finite Kramers mean-first-passage residence times (atmospheric blocking episodes lasting days to weeks). Quantifying conditioned signal-to-noise ratios as a function of baroclinic eddy diffusivity in multi-layer quasi-geostrophic models is the immediate next experimental boundary.
2. **Dynamical isomorphism vs. cognitive agency:** Demonstrating associative acquisition, coincidence gating, hysteretic retention, and unreinforced extinction in fixed vorticity equations establishes an exact **dynamical isomorphism** between multistable fluid mechanics and non-neural biochemical conditioning models (Biswas et al., 2021, 2022). It makes **no claim** of subjective awareness, intentionality, or teleological agency in weather systems, nor any departure from standard Newtonian geophysical fluid mechanics.
3. **One-command reproducibility:** Running `python pephimoso_weather_experiment.py` executes all conservation assertions, Lyapunov checks, 6-arm conditioning rollouts, 480-epoch blind LUT audits, figure rendering, and SHA-256 receipt verification fail-closed on CPU (`exit 0`).

## References
- Biswas, S., Manicka, S., Hoel, E., & Levin, M. (2021). *Gene regulatory networks exhibit several kinds of memory: quantification of memory in biological and random transcriptional networks*. iScience, 24(3), 102131. `https://doi.org/10.1016/j.isci.2021.102131`
- Biswas, S., Clawson, W., & Levin, M. (2022). *Learning in transcriptional network models: computational discovery of pathway-level memory and effective interventions*. International Journal of Molecular Sciences, 24(1), 285. `https://doi.org/10.3390/ijms24010285`
- Charney, J. G., & DeVore, J. G. (1979). *Multiple flow equilibria in the atmosphere and blocking*. Journal of the Atmospheric Sciences, 36(7), 1205–1216. `https://doi.org/10.1175/1520-0469(1979)036<1205:MFEITA>2.0.CO;2`
- De Swart, H. E. (1988). *Low-order spectral models of the atmospheric circulation: A survey*. Acta Applicandae Mathematicae, 11(1), 49–96. `https://doi.org/10.1007/BF00047114`
- Gibson, M. S. (2026). *Continuous Geometric Discovery, Discrete L2 Execution: Zero-Prior Block-$SO(3)$ Compilation to Cache-Resident State Tables for 1,000× Non-Abelian Extrapolation*. Zenodo. `https://doi.org/10.5281/zenodo.24850413`
- Lorenz, E. N. (1996). *Predictability: A problem partly solved*. Proceedings of a Seminar on Predictability, Vol. 1, European Centre for Medium-Range Weather Forecasts (ECMWF), Reading, UK, 1–18.
- Pavlov, I. P. (1927). *Conditioned Reflexes: An Investigation of the Physiological Activity of the Cerebral Cortex* (Trans. G. V. Anrep). Oxford University Press.
