# Modular energy of massive scalar fields in large Minkowski and de Sitter diamonds

![python](https://img.shields.io/badge/python-3.9%2B-blue) ![license](https://img.shields.io/badge/license-MIT-green) ![tests](https://img.shields.io/badge/tests-12%20passing-brightgreen)

Codes and data for the paper by H. Hertault (2026). The results concern quantum field theory in a fixed background.

📄 **Paper:** [`paper/massive_modular_energy.pdf`](paper/massive_modular_energy.pdf) (source [`paper/massive_modular_energy.tex`](paper/massive_modular_energy.tex))

🔗 **Preprint:** [doi:10.5281/zenodo.25008808](https://doi.org/10.5281/zenodo.25008808)

<p align="center">
  <img src="figures/fig1_beta.png" width="90%" alt="Phase-averaged inverse temperature of a spherical probe in a ball">
  <br><em>Phase-averaged inverse temperature β(r)/2πR of a spherical probe in a ball of radius R (free scalar, 3+1 dimensions, ℓ = 0).
  Dashed: conformal weight. Solid: tangent-wedge weight (R − r)/R. Left: flat spacetime. Right: de Sitter space, ball of Hubble radius.</em>
</p>

## The question and the three levels of the answer

For a conformal field the modular Hamiltonian of a ball is 2π∫(R² − r²)/2R · T₀₀. How does a massive field respond to
the modular Hamiltonian of a ball much larger than its Compton wavelength? The paper keeps three levels apart.

**Proved, for any quantum field theory.**

- For an excitation of the Minkowski vacuum by a unitary of the algebra of the ball, with energy E and first moment
  **M** = ∫**x** Δ⟨T₀₀⟩: 0 ≤ Δ⟨K⟩ ≤ 2π(RE − |**M**|). For an excitation localised within δ of radius r this gives
  Δ⟨K⟩ ≤ 2π(R − r + δ)E, the weight of the tangent Rindler wedge.
- The bound compares the state with one half-space at a time. It does not give a pointwise weight 2π∫(R − r)Δ⟨T₀₀⟩ for
  an extended coherent excitation (two packets at ±**x₀** have **M** = 0). It does for an incoherent mixture of
  localised excitations.
- In de Sitter space the Killing charge of a comoving mass in any static patch is an affine function of its position
  on a flat slice, and its minimum over the patches that contain a diamond of radius R < L is exactly m(R − r).

**Computed, for a free minimally coupled scalar on a radial lattice in 3+1 dimensions** (multiprecision).

- *Spherical probes, flat spacetime.* The phase-averaged response divided by 2π(R − r)E is constant across the ball
  and equals, to 10⁻⁴, the momentum coefficient c(ma) = (2/π)K(−(ma)²/4) = 1 − (ma)²/16 + … of a massive harmonic
  half-chain with the same lattice mass. The deficit below one is a lattice effect whose continuum limit is one.
- *Spherical probes, de Sitter space, ball of Hubble radius.* The phase average lies between 0.980 and 0.992 at
  ma = 0.4 and 0.6. At fixed phase the response oscillates (0.934 to 1.050 at mL = 24): the mixed block of the kernel
  is not zero. Its coefficient C agrees with 3B/(2ωL), where B is the momentum coefficient and 3/(2L) comes from the
  rescaled field a^{3/2}φ, to 10⁻³ for mL = 24 to 48 (1 % at mL = 12), so the oscillation is an effect of relative
  order 1/mL. The relation holds for quadratic forms on smooth probes, not element by element.
- *Packets localised in three dimensions* (Gaussian, sectors ℓ = 0 to 32 summed, n = 40, mR = 24.3). The phase
  average divided by the triangular-weight integral 2π∫(R − r)T₀₀ is 0.929 to 0.967 in flat spacetime and 0.905 to
  0.964 for the Hubble-sized ball, for widths 1.8 ≤ ms ≤ 3.9. The deficit decreases with the momentum spread
  ⟨p²⟩ = 3/2s²; extrapolated to cold packets (quadratic in 1/(ms)²) the ratio is 0.9773 to 0.9781 (flat) and 0.9786
  to 0.9808 (de Sitter), against the half-chain coefficient 0.9786. The cold limit is reached by extrapolation only.
- *Whole ball, uniform momentum density* (no locality assumed, all off-diagonal elements of the kernel included).
  At mR = 24 on five lattices (30 to 80 sites) the response divided by the conformal value extrapolates to 1.249 in
  flat spacetime and 1.248 in de Sitter space. The triangular weight 2π(R − r) gives 5/4.

<p align="center">
  <img src="figures/fig2_phase_uniform.png" width="90%" alt="Phase dependence in de Sitter space and whole-ball response">
</p>

**Conditional.**

- If the triangular weight applies additively to a uniform density of cold matter, its modular energy is
  (D+1)/D = 5/4 times the conformal value.
- A coherent displacement has ΔS = 0, so it carries no linear first-law term. A first law is defined on a statistical
  family ρ(t) = (1 − t)σ + tτ, with τ an incoherent mixture of localised excitations; then dS/dt = Σ pᵢ Δ⟨K⟩ᵢ.
- For the spherical mode in flat spacetime, the reduction to the odd sector of the interval turns the strong
  convergence stated in Z. He's preprint (Theorem 2) into the limit Δ⟨K⟩ → π∫(R − r)p², which gives 5/4 for a uniform
  momentum. That theorem has not been verified independently here.

## Main numbers

| quantity | value |
|---|---|
| β/2π(R − r), flat, s = 5, all centres, ma = 0.3 / 0.4 / 0.6 | 0.9922–0.9942 / 0.9890–0.9902 / 0.9784–0.9785 |
| half-chain coefficient c(ma), ma = 0.3 / 0.4 / 0.6 | 0.9944 / 0.9902 / 0.9786 |
| probe of fixed shape (mR = 24, r/R = 0.46, s/R = 1/8), intercept in (ma)² | flat 0.9993 (five lattices), 0.9998 (three finest); de Sitter 0.9999, 0.9998 |
| phase average, de Sitter, R = L, mL = 24.2 and 36.3, s = 5 | 0.980 to 0.992 |
| phase-resolved, de Sitter, site 28: min / average / max | 0.934 / 0.992 / 1.050 (mL = 24.2), 0.944 / 0.984 / 1.023 (mL = 36.3) |
| mixed coefficient C, measured / 3B/(2ωL), s = 5, mL = 12 / 24.2 / 36.3 / 48 | 0.1004 / 0.1015, 0.0579 / 0.0580, 0.0394 / 0.0395, 0.0298 / 0.0298 |
| 3D packets, ratio to the triangular integral, r₀ = 20, ms = 1.8 / 2.4 / 3.0 / 3.6 | flat 0.934 / 0.951 / 0.960 / 0.965; de Sitter 0.919 / 0.942 / 0.954 / 0.962 |
| same, extrapolated to cold packets, r₀ = 16 / 20 / 24 | flat 0.9781 / 0.9779 / 0.9773; de Sitter 0.9808 / 0.9804 / 0.9786; c(ma) = 0.9786 |
| uniform momentum, mR = 24, flat: n = 30, 40, 50, 60, 80 | 1.20474, 1.22333, 1.23248, 1.23760, 1.24283 |
| same, de Sitter, R = L | 1.21074, 1.22674, 1.23438, 1.23859, 1.24283 |
| extrapolations (linear, three finest, quadratic in (ma)²) | flat 1.24887, 1.24953, 1.24972; de Sitter 1.24810, 1.24831, 1.24838 |
| uniform momentum divided by c(ma), flat, mR = 24 | 1.2493 to 1.2497 on the five lattices |
| same, extrapolated, mR = 6 / 12 / 24 / 36 / 48 | 1.2418 / 1.2485 / 1.2497 / 1.2499 / 1.2499 |
| min over static patches of the Killing charge of a comoving mass | m(R − r), all R < L |

The extrapolations are taken at fixed mR and are not confidence intervals.

## Layout

```
modular/            Python package
  lattice.py        modular kernel of a ball (3+1, radial lattice) or an interval (1+1) for a free massive scalar,
                    Minkowski vacuum or Bunch-Davies state (mpmath); kernels stored in double precision
  response.py       quadratic forms of a stored kernel: phase-resolved probes, uniform momentum, half-chain coefficient
  desitter.py       Killing charge of a comoving mass in a static patch (affine formula, embedding space, witness wedge)
analyses/
  run_lattice.py    probe profiles of one lattice              -> results/*.json
  run_kernel.py     one modular kernel                         -> results/kernels/*.npz
  packets.py        packets localised in 3D from the kernels l = 0..lmax -> results/packets_*.json
  derive.py         every number and table of the paper        -> results/derived.json, paper/tables/*.tex
  desitter_bound.py check of the de Sitter minimum             -> results/desitter_bound.json
results/            outputs of all the runs quoted in the paper
figures/            paper figures (make_figures.py)
paper/              LaTeX source, generated tables and PDF
tests/              regression tests (pytest)
```

## Reproduce

```bash
pip install -e .                       # numpy, scipy, mpmath, matplotlib (sympy for one test; gmpy2 speeds mpmath up)
pytest -q tests/                       # 13 tests, about two minutes
python analyses/desitter_bound.py
# geometry  n  mass  R/L  digits  total sites  probe widths  [l]
python analyses/run_lattice.py ball 40 0.6 0   260 160 3,5          # flat, mR = 24.3
python analyses/run_lattice.py ball 60 0.6 1.0 440 240 3,5,8        # de Sitter, R = L
python analyses/run_lattice.py interval 60 0.4 0 220 240 3          # 1+1 dimensions
# geometry  n  mass (or mR=...)  R/L  digits  total sites  [l]  [layout]
python analyses/run_kernel.py ball 80 mR=24 0   580 320             # about 20 min with gmpy2
python analyses/run_kernel.py ball 80 mR=24 1.0 580 320             # about 30 min
python analyses/run_kernel.py interval 60 mR=24 0 520 240 0 end     # homogeneous chain with a Dirichlet end
for l in $(seq 0 32); do python analyses/run_kernel.py ball 40 0.6 0 500 160 $l; done   # 2 to 4 min each
python analyses/packets.py 40 0.6 0                                 # 3D packets from the kernels l = 0..32
python analyses/derive.py                                           # tables and numbers of the paper
python make_figures.py
```

The symplectic eigenvalues of the reduced state approach 1/2 exponentially fast (10⁻¹⁵⁰ for 40 sites, 10⁻²⁷² for 80 at
mR = 24), so the number of digits must grow with the size of the ball; the code stops if the precision is too low.
Positions are r/R = j/(n + 1/2) with j the site at the centre of the probe; the tables are generated without
interpolation. A probe of width s is used at centres 3s < j ≤ n − 3s, so s = 8 at n = 40 and s = 12 at n = 60 have no
admissible centre and those series are empty.

## Limits

- The bounds are rigorous. The lattice results are for a free scalar, spherical shells (ℓ = 0; ℓ = 2 and 6 in the
  survey) at mR ≤ 36, Gaussian packets localised in three dimensions at mR = 24, and mR ≤ 48 for the uniform momentum.
- For packets localised in three dimensions the triangular weight is reached only by extrapolation to cold packets;
  at the widths that fit in the ball the response is 3 to 7 % below it in flat spacetime.
- The whole-ball test uses a pure momentum profile; the limit mR → ∞ is not taken.
- Interacting fields and thermal states have not been computed.
- Nothing here fixes the entropy of a horizon or a gravitational equation, and there is no computation in a spacetime
  that contains the matter itself.

## License

MIT.

## Acknowledgements

The codes and derivations of this repository were developed with the assistance of Claude (Anthropic). The author is responsible for the content.
