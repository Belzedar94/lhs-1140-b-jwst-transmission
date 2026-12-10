# LHS 1140 b | Nine Webb visits constrain two infrared bands


[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25070199.svg)](https://doi.org/10.5281/zenodo.25070199) [![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
**Zenodo Archive (v1.0.0):** https://doi.org/10.5281/zenodo.25070199 (Concept DOI: https://doi.org/10.5281/zenodo.25070198)
**Mission BIO-3B · JWST Round 2 · Calibrated null result · v1.0.0 · 10 December 2026**

Nine public Webb visits sampled this temperate habitable-zone super-Earth, a candidate ocean world. Four visits covered both predefined carbon bands. The other five help constrain the shorter-wavelength spectrum and the stellar model. The most recent included product became public on 23 July 2026.

| Primary transmission measurement | CH₄ at 3.3 µm | CO₂ at 4.3 µm |
| --- | --- | --- |
| Informative visits | 4 | 4 |
| Signed peak ± 1σ (ppm) | +33.2 ± 16.0 | +1.8 ± 13.9 |
| Conditional one-sided 95% upper limit (ppm) | **59.6** | **24.7** |
| 100 ppm, full-stack recovery | 64,878/65,536 (99.00%) | 65,508/65,536 (99.96%) |
| 100 ppm, full stack plus two visits | 60,289/65,536 (91.99%) | 65,484/65,536 (99.92%) |
| Zero injection, full-stack / two-visit hits | 0 / 0 | 0 / 0 |

Each injected level used 65,536 correlated blank trials. The full-stack criterion requires a signed score of at least 4σ against both the flat and stellar models. The two-visit criterion also requires at least two informative visits at 2σ or higher. At zero injection, **0 of 65,536** trials met the two-visit criterion in either primary band.

The atmosphere-family H2 improves on a flat spectrum by 23.1 BIC units, yet the stellar-only model fits at lower BIC than H2 by 7.0. Across visits, a shared spectrum leaves χ² = 452.3 for 66 degrees of freedom. Stellar correction leaves χ² = 302.2/46, with no held-out blank as extreme (p = 1/65,537). The scatter limits any claim about broadband composition.

![Combined spectrum, visit contrasts, model comparison and injection recovery for LHS 1140 b](referee_bundle/ADVERSARIAL_REFEREE_TESTS.png)

## Observations and priority

GO 2334 supplied one G235H and one G395H transit. DD 6543 supplied two NIRISS/SOSS transits. GO 7073 added two SOSS and three G395M visits. The 3.3 and 4.3 µm peaks are informed by G395H observation 001 and G395M observations 024, 025 and 026. The fit includes planet c's overlapping transit in DD 6543/002. [JWST 2334](https://www.stsci.edu/jwst-program-info/program/?program=2334) · [JWST 6543](https://www.stsci.edu/jwst-program-info/program/?program=6543) · [JWST 7073](https://www.stsci.edu/jwst-program-info/program/?program=7073)

Damiano et al. published the G235H/G395H spectrum. Cadieux et al. reported NIRISS broadband transmission and Gressier et al. analyzed four SOSS transits around the helium line. Rhys Sullivan's Skydex entry lhs-1140-b-miri-eclipse3 measures the planet's 15 µm thermal emission during secondary eclipse. This release measures wavelength-dependent starlight blocked during transit. [Damiano et al., arXiv 2403.13265](https://arxiv.org/abs/2403.13265) · [Cadieux et al., arXiv 2406.15136](https://arxiv.org/abs/2406.15136) · [Gressier et al., arXiv 2608.19120](https://arxiv.org/abs/2608.19120) · [Rhys Sullivan's Skydex finding](https://github.com/macrogrants/skydex/blob/main/findings/lhs-1140-b-miri-eclipse3.md)

The same host also has a Skydex transmission study of planet c. The two reductions share the double-transit visit DD 6543/002. [Sibling c transmission study](https://github.com/macrogrants/skydex/blob/main/findings/lhs-1140-c-jwst.md)

Priority is scoped to the combined nine-visit broadband transmission stack incorporating all three GO 7073 G395M visits. The archived query returned 20 records for the host through 10 December 2026. Its coverage is limited to the recorded aliases, search fields and cutoff. The two carbon limits depend on the stellar model and measured noise. The observations leave room for an atmosphere with weak bands. Their peak contrasts alone cannot establish an ocean or distinguish a surface from a cloud deck.

## Reproduce the numbers offline

From this directory or an extracted Zenodo ZIP, run with Python 3.10 or later. The verifier uses only the standard library and returns exit code 0 when all comparisons pass.

~~~sh
python scripts/reproduce_all_numbers.py
~~~

The calculation starts at the released visit spectra, covariance matrices, fitted model predictions and held-out control products. It rebuilds the two limits and the full set of template tests, computes χ² and BIC for H0–H3, and scores the 9 leave-one-out stellar fits. It recounts injection recovery and noise-only triggers from the separate stack and visit decisions. The original telescope extraction and nonlinear optimizations precede these compact inputs. MAST URIs, product hashes and the Round 2 source fingerprints identify that upstream work.

| File in data/ | Measurements or checks |
| --- | --- |
| transmission_spectra.csv | 103 target-only spectral rows in the source order, with wavelengths in µm and all depths in ppm. Includes parity, mock and any paired depths. |
| white_light.csv.gz | Source light curves with BJD_TDB, fitted and observed flux, inclusion, out-of-transit and activity flags. Gzip-compressed CSV. |
| visit_qc.json.gz | Original visit records, band ordering, white-light fits, time-averaging noise inflation, per-channel refit checks and any overlapping transit models. |
| covariance.npz | Original float64 covariance matrices in ppm², indexed by visit and ordered as in visit_qc. Suffixes 0, 1, 2 and 3 denote depth, mock, odd minus even and paired ratio where available. |
| blank_trials.npz | 65,536 aligned float64 samples of target_max_z, CH4.3.3 and CO2.4.3. The last two columns are signed stellar-profiled blank z scores. |
| control_inputs.json.gz | GLS projection weights, omission-fit predictions, control distributions and injection responses. Each trial retains its original identity in the threshold masks. |
| lhs1140b_summary.json | Full-precision target record from the frozen Round 2 summary, including every template, model, injection, control and detection criterion. |
| triage_summary.csv, mast_manifest.json, SHA256SUMS | Target ledger, original MAST URIs and hashes, J2000 astrometry, dated literature query, parent product hashes and release-data checksums. |

**Limit convention.** For a signed peak A, correlated standard error σ and fifth percentile q₀.₀₅ of its signed blank z score, the bound is max(0, A) + σ × max(1.644854, −q₀.₀₅). Each trial resamples contiguous out-of-transit blocks jointly across wavelengths. The empirical tail is (1 + number at least as extreme) / 65,537. Target and 308-test sweep tail probabilities are recorded separately. Peak contrast in ppm describes extra starlight blocked by the fitted shape. Inferring a gas abundance requires an atmospheric model.

**Control file format.** The compressed JSON stores 2,048-bin histograms with exact sorted samples in every bin needed for a published tail or quantile. The sweep histogram is a shared calibration reference. Each injection includes channel responses and separate 4σ flat, 4σ stellar and per-visit 2σ decisions, in original trial order. Base64 encodes zlib-compressed bit vectors with the first trial in the high bit of the first byte. The verifier combines these decisions and checks each carbon-band stellar threshold against its full signed trial vector.

## Manuscript, figures and citation

The research note gives the observing log, statistical construction and limits of interpretation. Use a local Chromium, Chrome or Edge installation to regenerate the graphics or the paper. The renderer includes D3 locally. [Manuscript](MANUSCRIPT_RNAAS_DRAFT.md) · [Three-page PDF](MANUSCRIPT_RNAAS_DRAFT.pdf) · [D3 license](scripts/vendor/D3-LICENSE.txt)

~~~sh
python scripts/render_figures.py
python scripts/render_manuscript.py
~~~

Credit the observing teams of GO 2334, DD 6543 and GO 7073, NASA/ESA/CSA JWST and STScI/MAST for the observations. Cite David Jimenez Alba, *Carbon-band limits from nine JWST transmission visits of LHS 1140 b*, v1.0.0, for this analysis. The MIT license covers the author's release materials. [Citation metadata](CITATION.cff) · [License](LICENSE) · [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/overview/LHS%201140%20b)

The intended GitHub tag is v1.0.0. The Zenodo DOI is pending assignment. For Skydex, place the staged Markdown in findings/ and the accompanying thumbnail in findings/assets/lhs-1140-b-jwst-transmission/. [Versioned repository](https://github.com/Belzedar94/lhs-1140-b-jwst-transmission/tree/v1.0.0)
