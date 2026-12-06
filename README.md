# Weather Conditioning & Topographic Rossby Phase-Lock

Reproducible dynamical-systems test of the Biswas & Levin ODE associative-conditioning protocol on two unmodified atmospheric models with **zero parameter/weight updates**:

1. **Unclamped Chaotic Null (`Lorenz-96`, $N = 36, F = 8.0$):** Positive Lyapunov mixing ($\lambda_{\max} = +1.644/\text{MTU}$) erases 5-cycle `CS + UCS` pairing after relaxation (`Paired R = 3.326` vs. `Naive R = 3.397`).
2. **Bistable Topographic Channel (`Charney–DeVore 1979 / De Swart 1988` 6-ODE barotropic vorticity equations):**
   - **`[GATE 0]` Exact Conservation & Equilibria:** Inviscid flat-bottom energy/enstrophy and topographic energy conservation verified to `< 6e-14`, with two stable attractors (`LOCKED` $x_1 = 1.5437$, `STORM` $x_1 = 2.9810$) separated by an index-1 saddle ($x_1 = 2.0075$).
   - **`[EXP 2]` Brute Damping vs. Resonant Phase-Lock:** Direct counter-force + eddy suppression (`J = 3.136`) rebounds to `STORM` (`KE = 4.731`) upon release; a phase-matched $m=1$ Rossby cue (`J = 0.584`, **`5.37x` less control energy**) crosses the saddle into the `LOCKED` topographic basin (`KE = 2.463`, **`-47.9%`** permanent `KE` reduction vs. `48.21%` analytical equilibrium ceiling).
   - **`[EXP 3]` 6-Arm Pavlovian Conditioning Battery:** Resting readout $R(t) = |x_4(t)|$ relaxes to `< 3.2e-6` prior to probing in all 6 arms (`naive`, `cs_only`, `ucs_only` at `92%` solo critical amplitude, `unpaired`, `paired_cs_ucs`, `extinction_reset`). All 4 unconditioned/unpaired controls and post-reset remain at `R = 0.0163`; only simultaneous `paired_cs_ucs` gates the quadratic Reynolds-stress triad across the saddle, amplifying subsequent solo-`CS` probe readout to **`R = 0.7141` (`43.8x` gain)**.
   - **`[EXP 4]` Empirical `uint16` State-Table Compilation:** Continuous 6-ODE rollouts compile with zero hardcoded rules into `LUT = [[0, 0, 0, 1, 0, 0], [1, 0, 1, 1, 1, 0]]` (`SENTINEL = 65535`), capturing acquisition (`0 -> 1` under `PAIRED_CS_UCS`), hysteretic retention (`1 -> 1` under `IDLE`), and spontaneous unreinforced extinction (`1 -> 0` under `CS_ALONE`), achieving **`480/480` (`100.00%`)** blind multi-step synchronization.

![4-Panel Verification Figure](results/weather_cognition_figure.png)

## Quick Run

```bash
pip install -r requirements.txt
python pephimoso_weather_experiment.py
```

All conservation checks, Lyapunov/conditioning bounds, and SHA-256 receipts (`results/weather_cognition_receipt.json`, `results/SHA256SUMS.txt`) run fail-closed on CPU (`exit 0`).

## Paper & Preprint

- Zenodo DOI: [10.5281/zenodo.24882657](https://doi.org/10.5281/zenodo.24882657)
- Full Manuscript (Markdown): [PAPER.md](PAPER.md)
- Compiled Preprint (PDF): [PAPER.pdf](PAPER.pdf)
- Zenodo Metadata: [.zenodo.json](.zenodo.json)

## References

- Charney, J. G., & DeVore, J. G. (1979). Multiple flow equilibria in the atmosphere and blocking. *Journal of the Atmospheric Sciences*, 36(7), 1205–1216. https://doi.org/10.1175/1520-0469(1979)036<1205:MFEITA>2.0.CO;2
- De Swart, H. E. (1988). Low-order spectral models of the atmospheric circulation: A survey. *Acta Applicandae Mathematicae*, 11(1), 49–96. https://doi.org/10.1007/BF00047114
- Lorenz, E. N. (1996). Predictability: A problem partly solved. *Proceedings of a Seminar on Predictability*, Vol. 1, ECMWF, Reading, UK, 1–18.
- Biswas, S., Manicka, S., Hoel, E., & Levin, M. (2021). Gene regulatory networks exhibit several kinds of memory: quantification of memory in biological and random transcriptional networks. *iScience*, 24(3), 102131. https://doi.org/10.1016/j.isci.2021.102131
- Biswas, S., Clawson, W., & Levin, M. (2022). Learning in transcriptional network models: computational discovery of pathway-level memory and effective interventions. *International Journal of Molecular Sciences*, 24(1), 285. https://doi.org/10.3390/ijms24010285
- Gibson, M. S. (2026). Continuous Geometric Discovery, Discrete L2 Execution: Zero-Prior Block-$SO(3)$ Compilation to Cache-Resident State Tables for 1,000× Non-Abelian Extrapolation. Zenodo. https://doi.org/10.5281/zenodo.24850413

## License

Apache-2.0 (`SPDX-License-Identifier: Apache-2.0`).
