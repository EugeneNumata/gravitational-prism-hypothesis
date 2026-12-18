# GPH — Gravitational Prism Hypothesis

**An open research initiative on gravitational-wave storage and energy harvesting**

Concept and proposer: **Eugene Numata**  
Research initiated: 2026-12-18  
[日本語](README.md) · [Research vision](RESEARCH_VISION.md) · [Research backlog](RESEARCH_BACKLOG_88.md) · [Contributing](CONTRIBUTING.md)

> Can gravitational waves be captured, stored as waves, released, and ultimately used as an energy resource?

**Status: exploratory hypothesis and numerical studies. No artificial gravitational-wave storage, controlled release, practical power generation or time control has been demonstrated.** This is not a peer-reviewed paper. AI assistance is used in mathematical organization, software development and documentation.

## Research vision

GPH explores whether gravitational-wave propagation could be controlled in ways analogous to optical dispersion, focusing, waveguiding and resonance. Its central concept is a hypothetical **Gravitational-Wave Capacitor**: an energy reservoir intended to capture, retain and release gravitational waves as waves. The name describes a desired function, not an established mechanism or an electrical capacitor.

Earth is considered as a natural test medium for studying propagation. This is an initial observational direction, not the ultimate goal. Direct wave storage and indirect energy conversion through mechanical resonators are distinct research routes. Possible effects on relative proper time are a separate, speculative long-term question.

Ordinary matter couples extremely weakly to gravitational waves. No known material mechanism has been demonstrated to provide the required strong reflection or low-loss confinement for this project. A successful scalar-wave simulation is not evidence of actual gravitational-wave storage.

## Open science

We aim to publish assumptions, equations, code, reproducible logs, failed tests and negative results where permitted. Independent reproduction, criticism, falsification, prior-art references and collaboration are welcome. Public visibility does not itself grant a reuse license; licensing is pending. Respect third-party data and software terms.

## Results available in the public v0.5 baseline

| Study | Result |
|---|---|
| Synthetic injection/recovery | 1,600 white-noise and 1,600 design-PSD-approximation trials |
| Bandwidth dependence | Approximately 35.8-fold uncertainty ratio, 30–300 vs 80–120 Hz, white noise at fixed SNR 20 |
| Colored-noise impact | Approximately 45.4% larger Fisher uncertainty at fixed SNR and 30–300 Hz |
| Illustrative terrestrial dispersion | A ≈ 1.56 × 10⁻⁸ Hz, using a limited model extrapolated to uniform Earth |
| Sensitivity gap | At SNR 100, σ_A ≈ 3.16 Hz, approximately 2.02 × 10⁸ times the illustrative value |
| GW170817 straight-ray geometry | H1 ≈ 11,261 km, L1 ≈ 9,293 km, V1 ≈ 0 km inside Earth |

The Fisher uncertainty is not a measured upper limit. The terrestrial estimate is not a validated prediction of the response of the actual Earth. No observed-strain dispersion measurement has been completed. See [the archived v0.5 research note](RESEARCH_V0.5.md) for methods and references.

## Subsequent work — reported locally, pending integration

A local development report describes a ranking of 11 GWTC-1 events, with GW170817 H1–L1 first under the chosen metric. In hypothetical scalar media, a cone outperformed both spiral geometries in a 100 Hz focusing comparison, while a closed square-shell geometry retained more energy in a separate four-shape comparison. At 48 points per wavelength, its reported retention at about 90 ms was 3.74%.

The report describes 64 conditions and 56 controls. The maximum reported retention changed from 7.98% on a coarse grid to 4.94% with a finer grid and expanded boundary. No single-mode Q was accepted (0/64). Grid dependence remains. The report also describes reproduction of the v0.5 logs and nine passing tests. These claims have not been independently audited here; the underlying local branch is pending integration. See [the research update](RESEARCH_UPDATE_2026-12-18.md).

## Roadmap

The backlog contains 88 proposed tasks, not 88 completed experiments: 74 original tasks (A–H) and 14 proposed tasks (I) on physical coupling and energy harvesting. We will compare physical material response against hypothetical device requirements, explicitly separating numerical boosts from physical values. Resonant-mass detectors provide a benchmark for indirect energy transfer; absorption cross section, finite signal duration, electrical loading and net energy balance must be evaluated.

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

Logs: [white noise](gph_01e_results.txt), [colored noise](gph_01e_colored_results.txt), [geometry](geometry_results.txt). Numerical results can vary with software versions. GPH Laboratory is under local development; public launch instructions will be provided once integrated.

## Participate and cite

Use [GitHub Issues](https://github.com/EugeneNumata/gravitational-prism-hypothesis/issues) for corrections, reproduction reports, negative findings and research proposals. See [contribution guidelines](CONTRIBUTING.md) and [citation metadata](CITATION.cff). Cite the exact commit when possible. Public observational data are available through [GWOSC](https://gwosc.org/).

**Science belongs to everyone.**
