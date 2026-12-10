# Carbon-band limits from nine JWST transmission visits of LHS 1140 b

**David Jimenez Alba** · Independent Researcher, Spain  
Research Note draft · Mission BIO-3B · 10 December 2026 · v1.0.0

## Abstract

Nine public Webb visits sampled this temperate habitable-zone super-Earth, a candidate ocean world. Four visits covered both predefined carbon bands. The other five help constrain the shorter-wavelength spectrum and the stellar model. The most recent included product became public on 23 July 2026. The combined nine-visit broadband stack gives conditional one-sided 95% upper limits of 59.6 and 24.7 ppm on the 3.3 µm methane and 4.3 µm carbon-dioxide band shapes. Four visits directly inform both peaks. Spectra, band limits and calibration tests are available as a compact, offline-reproducible dataset.

## Observations and earlier work

| Program | Mode | Observation IDs | Last public release in group |
| --- | --- | --- | --- |
| 2334 | G395H | 001 | 2024-07-31 |
| 2334 | G235H | 002 | 2024-07-06 |
| 6543 | NIRISS/SOSS | 001, 002 | 2024-04-08 |
| 7073 | NIRISS/SOSS | 021, 022 | 2026-07-23 |
| 7073 | G395M | 024, 025, 026 | 2026-06-30 |

GO 2334 supplied one G235H and one G395H transit. DD 6543 supplied two NIRISS/SOSS transits. GO 7073 added two SOSS and three G395M visits. The 3.3 and 4.3 µm peaks are informed by G395H observation 001 and G395M observations 024, 025 and 026. The fit includes planet c's overlapping transit in DD 6543/002. [JWST 2334](https://www.stsci.edu/jwst-program-info/program/?program=2334) · [JWST 6543](https://www.stsci.edu/jwst-program-info/program/?program=6543) · [JWST 7073](https://www.stsci.edu/jwst-program-info/program/?program=7073)

Damiano et al. published the G235H/G395H spectrum. Cadieux et al. reported NIRISS broadband transmission and Gressier et al. analyzed four SOSS transits around the helium line. Rhys Sullivan's Skydex entry lhs-1140-b-miri-eclipse3 measures the planet's 15 µm thermal emission during secondary eclipse. This release measures wavelength-dependent starlight blocked during transit. [Damiano et al., arXiv 2403.13265](https://arxiv.org/abs/2403.13265) · [Cadieux et al., arXiv 2406.15136](https://arxiv.org/abs/2406.15136) · [Gressier et al., arXiv 2608.19120](https://arxiv.org/abs/2608.19120) · [Rhys Sullivan's Skydex finding](https://github.com/macrogrants/skydex/blob/main/findings/lhs-1140-b-miri-eclipse3.md)

The same host also has a Skydex transmission study of planet c. The two reductions share the double-transit visit DD 6543/002. [Sibling c transmission study](https://github.com/macrogrants/skydex/blob/main/findings/lhs-1140-c-jwst.md)

Priority is scoped to the combined nine-visit broadband transmission stack incorporating all three GO 7073 G395M visits. Our date-bounded literature query and MAST file identifiers are recorded in the release manifest.

<!-- page -->

## Band measurements and model tests

The extraction starts from calibrated per-integration JWST spectra. We fit exposure-integrated transits in near-infrared channels of nominal width 0.2 µm, accounting for overlapping events and masking positive white- or blue-light excursions. Each visit has its own detector/order levels. A covariance estimate from 2,048 training resamples uses joint wavelength blocks and a time-averaging error floor.

The peak templates localize CH₄ to 3.10–3.55 µm and CO₂ to 4.08–4.52 µm. Generalized least squares profiles visit offsets, spot and facula colors and the joint stellar fit. Positive amplitude deepens the template band. Both peaks are informed by 4 independent visits.

| Primary band | Signed peak (ppm) | z vs flat / stellar | 95% upper (ppm) | Sweep p |
| --- | --- | --- | --- | --- |
| CH₄ 3.3 µm | +33.2 ± 16.0 | +0.93 / +2.07 | **59.6** | 0.866 |
| CO₂ 4.3 µm | +1.8 ± 13.9 | -1.36 / +0.13 | **24.7** | 1.000 |

For amplitude A and standard error σ, we use max(0, A) + σ × max(1.644854, −q₀.₀₅), where q₀.₀₅ is the fifth percentile of stellar-profiled blank z scores. We compute this bound before rounding. Global probabilities compare each observed score with the maximum over 308 primary and paired tests in the ten-target survey. The finite-trial tail adds one to the exceedance count and to the number of draws.

| Joint model | χ² / dof | Fitted parameters | BIC | ΔBIC vs H1 |
| --- | --- | --- | --- | --- |
| H0, grey offsets | 542.70 / 88 | 15 | 612.22 | +30.08 |
| H1, stellar spots and faculae | 419.93 / 68 | 35 | 582.14 | +0.00 |
| H2, abiotic-allowed gas mixture | 385.24 / 59 | 44 | 589.16 | +7.02 |
| H3, CO/NH₃-depleted mixture | 397.72 / 57 | 46 | 610.92 | +28.78 |

The model comparison uses all 103 spectral measurements, the full within-visit covariance, and BIC = χ² + k ln(n). The count k includes fitted grey offsets and one term for selecting the discrete molecular weight in H2 and H3. H1 has the smallest BIC. The H2 and H3 fits include stellar contamination and a common planetary spectrum. The grid for mean molecular weight and the limited temperature and composition families condition these comparisons.

The atmosphere-family H2 improves on a flat spectrum by 23.1 BIC units, yet the stellar-only model fits at lower BIC than H2 by 7.0. Across visits, a shared spectrum leaves χ² = 452.3 for 66 degrees of freedom. Stellar correction leaves χ² = 302.2/46, with no held-out blank as extreme (p = 1/65,537). The scatter limits any claim about broadband composition.

<!-- page -->

## Recovery, controls and interpretation

![LHS 1140 b combined spectrum, band contrasts, model comparisons and injection tests](referee_bundle/ADVERSARIAL_REFEREE_TESTS.png)

*Figure 1.* A gives shared relative colors after fitting grey levels. B compares the measurements that distinguish this target. C compares four models on identical bins. D shows the fraction of injected signals recovered in the stack and repeated in at least two visits. Lines connect the four tested strengths.

| Injected peak | CH₄ stack | CH₄ incl. repeat | CO₂ stack | CO₂ incl. repeat |
| --- | --- | --- | --- | --- |
| 0 ppm | 0 | 0 | 0 | 0 |
| 50 ppm | 11,896 | 8,370 | 20,794 | 19,745 |
| 100 ppm | 64,878 | 60,289 | 65,508 | 65,484 |
| 200 ppm | 65,536 | 65,536 | 65,536 | 65,536 |

Entries are counts out of 65,536 held-out correlated trials at each strength. A stack recovery requires both local z scores ≥4. A repeat also needs ≥2 informative visits at ≥2σ. The zero row measures false positives. At +200 ppm, direct nonlinear refits of the 103 observed channel light curves differed from their kernel projections by a median absolute 0.069 ppm and a maximum of 0.679 ppm.

The two carbon limits depend on the stellar model and measured noise. The observations leave room for an atmosphere with weak bands. Their peak contrasts alone cannot establish an ocean or distinguish a surface from a cloud deck.

**Data and code.** Run the bundled standard-library verifier on the derived inputs. The program teams, NASA/ESA/CSA and STScI/MAST provided the observations. [GitHub v1.0.0](https://github.com/Belzedar94/lhs-1140-b-jwst-transmission/tree/v1.0.0)
