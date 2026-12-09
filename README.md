# Cold matter sees the nearest horizon

**The modular energy of massive fields in large diamonds, in flat and de Sitter space**

![python](https://img.shields.io/badge/python-3.9%2B-blue) ![license](https://img.shields.io/badge/license-MIT-green) ![tests](https://img.shields.io/badge/tests-4%20passing-brightgreen)

Codes for the paper by H. Hertault (2026). Related to
[The conformal mode as the trace sector](https://doi.org/10.5281/zenodo.24891030) ([code](https://github.com/hugohertault/conformal-trace-equilibrium)) and
[Closing the dark clock](https://doi.org/10.5281/zenodo.24894299) ([code](https://github.com/hugohertault/dark-clock-closure)),
but independent of them: the results concern quantum field theory in a fixed background.

📄 **Paper:** [`paper/massive_modular_energy.pdf`](paper/massive_modular_energy.pdf) (source [`paper/massive_modular_energy.tex`](paper/massive_modular_energy.tex))

<p align="center">
  <img src="figures/fig1_beta.png" width="90%" alt="Local inverse temperature seen by cold matter in a ball">
  <br><em>Local inverse temperature β(r)/2πR seen by cold matter at rest in a ball of radius R (free scalar, 3+1 dimensions).
  Dashed: conformal weight. Solid: the bound (R − r)/R. Left: flat spacetime. Right: de Sitter space, ball of Hubble radius.</em>
</p>

## The result in one paragraph

For a conformal field the modular Hamiltonian of a ball is 2π∫(R² − r²)/2R · T₀₀. For a massive field in a ball much
larger than its Compton wavelength no closed form is known. For matter at rest, monotonicity of relative entropy and the
Bisognano–Wichmann theorem give the bound Δ⟨K⟩ ≤ 2π∫(R − r) T₀₀, for any quantum field theory. A multiprecision lattice
computation for a free scalar in 3+1 dimensions shows that the bound is saturated: the ratio β/2π(R − r) is constant
across the ball to four digits and equals 1 − 0.06 (ma)², which extrapolates to 1.000 in the continuum. Cold matter is in
equilibrium with the nearest piece of the horizon. For a uniform density the modular energy is (D+1)/D = 5/4 times the
conformal value. In de Sitter space the Killing energy of comoving dust in any static patch is an affine function on a
flat slice, its minimum over the patches containing a diamond is exactly m(R − r), and the lattice in the Bunch–Davies
state shows the same saturation, within two per cent, up to a ball of Hubble radius.

## Layout

```
modular/            Python package
  lattice.py        modular Hamiltonian of a ball (3+1, radial lattice) or an interval (1+1) for a free massive scalar,
                    Minkowski vacuum or Bunch-Davies state; local inverse temperature seen by a lump at rest (mpmath)
  desitter.py       Killing energy of comoving dust in a static patch (affine formula and embedding space), minimum
analyses/
  run_lattice.py    one lattice computation -> results/*.json
  desitter_bound.py check of the exact de Sitter bound
results/            JSON outputs of all the runs quoted in the paper
figures/            paper figure (make_figures.py)
paper/              LaTeX source and PDF
tests/              regression tests (pytest)
```

## Reproduce

```bash
pip install -e .                       # numpy, scipy, mpmath, matplotlib
pytest -q tests/                       # about one minute
python analyses/desitter_bound.py
# geometry  n  m  R/L  digits  total sites  probe widths  [l]
python analyses/run_lattice.py ball 40 0.6 0   260 160 3,5          # flat, mR = 24      (about 10 min)
python analyses/run_lattice.py ball 40 0.6 1.0 260 160 3,5          # de Sitter, R = L
python analyses/run_lattice.py ball 60 0.6 1.0 440 240 3,5,8        # finer lattice      (about 40 min)
python analyses/run_lattice.py interval 60 0.4 0 220 240 3          # 1+1 dimensions
python make_figures.py
```

The symplectic eigenvalues of the reduced state approach 1/2 exponentially fast (10⁻¹³⁰ for 40 sites, 10⁻²³⁰ for 60), so
the number of digits must grow with the size of the ball; the code stops if the precision is too low.

## Main results reproduced

| quantity | value |
|---|---|
| β/2π(R − r), flat, cold probe, ma = 0.6 / 0.4 / 0.3 | 0.9785 / 0.9902 / 0.994, constant in r |
| continuum extrapolation | 0.9996 |
| β/2π(R − r), de Sitter, R = L, mL = 24 and 36, cold probe | 0.980 to 0.993 |
| min over static patches of the Killing energy of dust | m(R − r), all R < L |
| coefficient of cold matter relative to the conformal weight | (D+1)/D = 5/4 |

## Limits

The bounds are rigorous. The saturation is numerical, for a free scalar, spherical shells of angular momentum l ≤ 6 and
mR ≤ 36. There is no proof, and no computation in a universe that contains the matter itself.

## License

MIT.
