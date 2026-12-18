# GPH — Gravitational Prism Hypothesis

**An open research initiative on gravitational-wave storage and energy harvesting**

Concept and proposer: **Eugene Numata**  
Research initiated: 2026-12-18  
[日本語](README.md) · [Research vision](RESEARCH_VISION.md) · [Research backlog](RESEARCH_BACKLOG_98.md) · [Contributing](CONTRIBUTING.md)

> Can gravitational waves be captured, stored as waves, released, and ultimately used as an energy resource?

**Status: exploratory hypothesis and numerical studies. No artificial gravitational-wave storage, controlled release, practical power generation or time control has been demonstrated.** This is not a peer-reviewed paper. AI assistance is used in mathematical organization, software development and documentation.

**Phase VII — Conditions for temporary trapping** · [O01 mechanism](docs/PHASE_VII_O01_JA.md) · [O07 inverse design](docs/PHASE_VII_O07_JA.md) · [Stellar structure](results/phase_vii_o07/structure.png) · [Retention and excitation](results/phase_vii_o07/performance.png)

**O07 numerical cross-check** · [Report in Japanese](docs/O07_INDEPENDENT_JA.md) · [Independent implementation](verification/o07/) · [Comparison](results/o07_independent/comparison.csv) · [Test log](results/o07_independent/tests.txt)

**Phase VI — Temporary trapping and leakage of axial waves** · [Report in Japanese](docs/PHASE_VI_REVIEW_JA.md) · [Second-pulse comparison](results/phase_vi/retention.png) · [Results and logs](results/phase_vi/)

**Phase V — Wavefront alignment and mass requirements** · [Report in Japanese](docs/PHASE_V_REVIEW_JA.md) · [Comparison figure](results/phase_v/mass.png) · [Numerical results and run logs](results/phase_v/)

**Phase IV — Gravitational-wave focusing by distributed masses** · [Report in Japanese](docs/PHASE_IV_REVIEW_JA.md) · [Comparison figure](results/phase_iv/comparison.png) · [Numerical results and run logs](results/phase_iv/)

## Research vision

GPH explores whether gravitational-wave propagation could be controlled in ways analogous to optical dispersion, focusing, waveguiding and resonance. Its central concept is a hypothetical **Gravitational-Wave Capacitor**: an energy reservoir intended to capture, retain and release gravitational waves as waves. The name describes a desired function, not an established mechanism or an electrical capacitor.

Earth is considered as a natural test medium for studying propagation. This is an initial observational direction, not the ultimate goal. Direct wave storage and indirect energy conversion through mechanical resonators are distinct research routes. Possible effects on relative proper time are a separate, speculative long-term question.

Ordinary matter couples extremely weakly to gravitational waves. No known material mechanism has been demonstrated to provide the required strong reflection or low-loss confinement for this project. A successful scalar-wave simulation is not evidence of actual gravitational-wave storage.

## Open science

We aim to publish assumptions, equations, code, reproducible logs, failed tests and negative results where permitted. Independent reproduction, criticism, falsification, prior-art references and collaboration are welcome. Public visibility does not itself grant a reuse license; licensing is pending. Respect third-party data and software terms.

## Research results

### Results available in the public v0.5 baseline

| Study | Result |
|---|---|
| Synthetic injection/recovery | 1,600 white-noise and 1,600 design-PSD-approximation trials |
| Bandwidth dependence | Approximately 35.8-fold uncertainty ratio, 30–300 vs 80–120 Hz, white noise at fixed SNR 20 |
| Colored-noise impact | Approximately 45.4% larger Fisher uncertainty at fixed SNR and 30–300 Hz |
| Illustrative terrestrial dispersion | A ≈ 1.56 × 10⁻⁸ Hz, using a limited model extrapolated to uniform Earth |
| Sensitivity gap | At SNR 100, σ_A ≈ 3.16 Hz, approximately 2.02 × 10⁸ times the illustrative value |
| GW170817 straight-ray geometry | H1 ≈ 11,261 km, L1 ≈ 9,293 km, V1 ≈ 0 km inside Earth |

The Fisher uncertainty is not a measured upper limit. The terrestrial estimate is not a validated prediction of the response of the actual Earth. No observed-strain dispersion measurement has been completed. See [the archived v0.5 research note](RESEARCH_V0.5.md) for methods and references.

### Results in GPH Laboratory

- Of 11 GWTC-1 events, GW170817 H1–L1 ranked first under the specified metric. The GW170814 strain study remains a conditional diagnostic. [Analysis and limits](docs/REVIEW_JA.md)
- A cone focused more flux into a fixed aperture than either spiral in a 100 Hz scalar simulation. [Negative result and conditions](docs/E05_E08_NEGATIVE_RESULT.md)
- In a separate pulse experiment the square shell retained 3.74% at about 90 ms at 48 points per reference wavelength. None of 64 search conditions met the joint retention and release targets, or qualified for a single-mode Q. [Controls and grid dependence](docs/CAPACITOR_REVIEW_JA.md)
- A resonant-bar model at 898.85 Hz and peak strain 10⁻²¹ delivered 4.79×10⁻²⁴ W to the load in steady state, with about −1.001 W net under assumed auxiliary loads. A 0.1 s chirp delivered 1.30×10⁻²⁹ J including ring-down. [Phase II and validity limits](docs/PHASE_II_REVIEW_JA.md)

At 100 Hz, the linear tidal amplitude scaled with strain and the averaged Ricci source with its square. A separate Brill-wave benchmark solves the initial constraint. Collapse, stability and controlled storage remain open. [Curvature and geons](docs/CURVATURE.md)

**Follow-up studies in Phases IV and V** retain the 98 registered questions. M01–M08 remain proposed additions.

- **Phase IV.** For aligned incidence, a uniform disk with a radius of one Einstein radius gives a constant total delay across its interior, aligning phases on axis. With equal incident energy at 13 frequencies from 80 to 560 Hz, the energy received within a radius of about 4.06 au summed to **4.998 times** that of a point lens of equal mass. [Band comparison](results/phase_iv/band.csv)
- **Phase V.** Five annular planes spanning 1.8 kpc used **371.6 solar masses, 54% less** than the reference point lens (about 807.8 solar masses). They delivered more energy to the fixed receiver in all eight held-out cases (four frequencies and two directions). The minimum mass remains unknown. [Eight evaluation cases](results/phase_v/maximin_test.csv)
- **Low-mass bound.** For an axisymmetric single thin lens with nonnegative surface density and outer radius at most 1.5 Einstein radii, the fixed receiver can gain at most 0.0112% over an equal-mass point lens at about 0.808 solar masses and 100 Hz. This bound does not cover the five-plane array. [Derivation](docs/PHASE_V_REVIEW_JA.md) and [bounds by mass](results/phase_v/bounds.csv)

These weak-field simulations describe the spatial redistribution of energy. **Gravitational-wave resonance, storage and controlled release remain undemonstrated in GPH.**

### Phases VI and VII · When does wave energy remain inside a star?

- **Phase VI.** The middle quadrupole mode (ℓ = 2) of an idealized uniform-density star had an energy e-folding time of 684.8 M. The star violates the dominant energy condition, and incompressibility raises a causality problem. A phase-selected second pulse accelerated leakage at an additional energy cost. [Energy balance](results/phase_vi/release.csv)
- **Phase VII, O01.** Removing the exterior curvature barrier above its surface value shortened the lifetime to 36.4 M. This diagnostic directly edits the potential. A corresponding physical star has yet to be established. [Barrier and surface controls](results/phase_vii/controls.csv)
- **Phase VII, O07.** Across nine equations of state, 145 of 207 static stellar models passed the density, dominant energy, causality, radial stability and horizon checks. **The quadrupole search did not reproduce 684.8 M.** At ℓ = 40, three equations of state yielded that lifetime. With 600 M packets tuned separately to each mode, about 25.3% of the input energy remained inside at 100 M after the reference end of the pulse and 6.8% at 1,000 M. [Inverse solutions](results/phase_vii_o07/inverse.csv) · [Excitation](results/phase_vii_o07/excitation.csv) · [Quadrupole controls](results/phase_vii_o07/quadrupoles.csv)

One time unit M is GM/c³. Fractions use only the energy incident in the selected axial multipole. At equal mass the representative inverse solution oscillates about 22.6 times faster than the Phase VI middle mode. Capture efficiency for generic astrophysical signals, engineered storage and controlled release remain unverified.

**Numerical cross-check.** The same AI assistant implemented a separate calculation starting with the stellar backgrounds. Classifications agreed for all 207 backgrounds and 384 modes. Of 84 grid candidates with central frequencies below the barrier, 68 remained in the interval when allowing one damping rate γ on each side. All three inverse solutions also passed this supplemental check. [Margins by candidate](results/o07_independent/margins.csv). External peer review and observational validation remain open. N01–N10 and O01–O10 are proposals outside the 98 registered questions.

## Roadmap

The 98 research questions include the original 74 (A–H), 14 on physical coupling and energy harvesting (I), and 10 on nonlinear waves and backreaction (L). We will compare physical material response against hypothetical device requirements, explicitly separating numerical boosts from physical values. Resonant-mass detectors provide a benchmark for indirect energy transfer; absorption cross section, finite signal duration, electrical loading and net energy balance must be evaluated.

## Reproduce the public baseline

```bash
git clone https://github.com/EugeneNumata/gravitational-prism-hypothesis.git
cd gravitational-prism-hypothesis
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python gph_01e.py --trials 200 --seed 20261218
python gph_01e_colored.py --trials 200 --seed 20261218
python geometry.py
```

Logs: [white noise](gph_01e_results.txt), [colored noise](gph_01e_colored_results.txt), [geometry](geometry_results.txt). Numerical results can vary with software versions. The static laboratory lets readers browse 98 research items and 30 archived runs offline. The local Python laboratory supports new runs. See the [setup, export and replay instructions](docs/LABORATORY.md), [research index](results/research_index.csv) and [data credits](docs/DATA_SOURCES.md).

## Participate and cite

Use [GitHub Issues](https://github.com/EugeneNumata/gravitational-prism-hypothesis/issues) for corrections, reproduction reports, negative findings and research proposals. See [contribution guidelines](CONTRIBUTING.md) and [citation metadata](CITATION.cff). For Phases VI–VII and the numerical cross-check, cite the full commit ID of the revision used. When citing v0.6 (Phases I–V), include the full commit ID from `git rev-parse 'v0.6^{commit}'`. For another checkout, use `git rev-parse HEAD`. Public observational data are available through [GWOSC](https://gwosc.org/).

**Science belongs to everyone.**
