# A Five-Kilobyte Model of Global Near-Surface Air Temperature

### Physical rules, residual maps as rule finders, and the limits of compression: a literature review and empirical study

**Dr. Belabar Mohamed Yassine**

December 2026

---

## Abstract

This thesis describes and evaluates a compact model that returns the climatological daily-mean near-surface air temperature for any position on Earth and any day of the year. The model is built for a procedural game world that must run on an 8 GB laptop, so storage and query cost matter as much as accuracy. It starts from a nine-constant closed-form solar formula derived from insolation, land–sea heat capacity and lapse rate. Sixty-four physically motivated rules are added on top, together with a heat-diffusion coastline term, a second "mixing and drainage" pass and a coarse 7.5° correction grid. The yearly phase follows the true solar calendar (solar longitude and Earth–Sun distance averaged over 1991–2020). The whole model is stored in **4,922 bytes**. It loads in 0.2–0.5 s and answers a query in 40–80 ns per cell, or about 100–200 ns for an interpolated, height-corrected point.

Against the NCEP/NCAR Reanalysis 1 daily climatology for 1991–2020, the model explains **99.501%** of daily variance (area-weighted R², rms 1.06 °C), or **99.580%** once NCEP's own T62 spectral smoothing is applied. Refitted to the ERA5 1990–2019 climatology, it reaches **99.715%** at 2.5° and **99.578%** at 0.25° when the terrain height at each point is used. At 0.25° that beats a perfect 2.5° lookup table that is three thousand times larger. Without the correction grid, the rules alone reach 97.5% (NCEP) and 97.9% (ERA5) on longitudes withheld from fitting.

A central methodological device is the **correction map**, used as a diagnostic rather than as stored data. After each model revision, the map of what the model still gets wrong is averaged over cells of the same physical kind, which cancels cell noise and isolates the patterns. Twelve successive maps produced, and then exhausted, the rule set.

The thesis reviews the climatological literature behind each rule. It reports a long list of negative results, including moisture advection, lunar tides, cloud cover, distance-to-shore kernels, high-resolution land masks, a variable-conductance heat circuit, coastal Ekman upwelling and a more precise solar calendar. It compares the model with reanalyses, station-based climatologies, energy-balance models and machine-learned forecast models. The main conclusion is that a few kilobytes of physics reach the level at which two independent reanalyses disagree with each other (99.10%). The remaining error sits on coastlines and is specific to each coast, not to any general rule.

---

## Contents

1. [Introduction](#1-introduction)
2. [Literature review](#2-literature-review)
3. [Data](#3-data)
4. [The solar formula](#4-the-solar-formula)
5. [Correction maps as a rule-finding instrument](#5-correction-maps-as-a-rule-finding-instrument)
6. [The rule set](#6-the-rule-set)
7. [Results](#7-results)
8. [Approaches that did not work](#8-approaches-that-did-not-work)
9. [Comparison with other models](#9-comparison-with-other-models)
10. [Discussion](#10-discussion)
11. [Conclusion](#11-conclusion)
12. [Data and licences](#12-data-and-licences)
13. [References](#13-references)

---

## 1. Introduction

### 1.1 Problem

A procedural world needs a temperature for every place and day. The obvious solution is to store a climatology, such as a 2.5° daily table. That costs 15.3 MB as 32-bit floats, and a 0.25° table costs 1.5 GB. Neither fits the 1 GB budget of the whole world, which must also hold terrain, roads, buildings and vegetation. The question this thesis asks is how much of the Earth's temperature climate can be **computed from first principles plus a handful of constants**, and how much must be stored.

### 1.2 Requirements

- **Inputs:** latitude, longitude, day of year and terrain height. The land mask and height come from the terrain pack the game already ships (ETOPO 2022 at 15″ [Ref 20]).
- **Output:** the daily-mean near-surface air temperature in °C.
- **Storage:** a few kilobytes. No per-cell corrections finer than a coarse grid may be stored.
- **Speed:** load in well under a second, and answer queries in nanoseconds to fractions of a microsecond.
- **Honesty:** every result is scored daily and area-weighted. Rules are validated on longitude blocks withheld from fitting, and every result is reported with its size and speed.

### 1.3 Contributions

1. A nine-constant closed-form temperature formula, obtained by collapsing a delayed-insolation model analytically (§4).
2. The correction map used as a rule finder: denoised by cell class, read for patterns, never stored (§5).
3. A 64-rule physical model with an energy-balance diffusion coastline and a second mixing pass, at 4.9 KB (§6).
4. A systematic evaluation against two reanalyses at two resolutions, with an observation operator that removes NCEP's spectral artefacts (§7).
5. A catalogue of negative results that bounds what further rules can achieve (§8).

---

## 2. Literature review

### 2.1 Energy-balance climate models

The physical core of this work belongs to the line of energy-balance models (EBMs) begun independently by Budyko [Ref 1] and Sellers [Ref 2]. In these models the zonal-mean temperature follows from absorbed sunlight, outgoing longwave radiation (linearised as A + B·T) and a meridional heat transport. North, Cahalan and Coakley [Ref 3] reviewed the family and gave the diffusive form

> C ∂T/∂t = Q·S(x,t)·a(x) − (A + B·T) + ∇·(D∇T),

with B ≈ 2 W m⁻² K⁻¹. They showed that the seasonal response of each harmonic follows from the ratio of heat capacity to damping. Two parts of our model come directly from this framework. The phase lag and amplitude of land and sea follow lag = atan(ωC/B)/ω, and the coastline term is the diffusion term D∇²T, with only D fitted (§6.3).

The EBM literature is also frank about its limits. Simple advective EBMs are unlikely to be "practically useful" without non-local stationary-wave effects (Held, Ting and Wang [Ref 4]). Their own estimate puts the Tibetan orographic response at only about 30% of the observed low off the Asian coast. Seager et al. [Ref 5] attribute almost half of the winter temperature contrast across the Atlantic to orographically forced stationary waves. Kaspi and Schneider [Ref 6] show that heating over western-boundary currents cools the region upstream. These findings set an upper bound on what any local geometric rule can achieve, and §10 returns to them.

### 2.2 Continentality, advection and coasts

The idea that distance from the sea controls the size of the seasonal swing goes back to Brooks's continentality index of 1917. Our model's "land share within 800 km" term is a modern version of it. Later work showed that the asymmetry between mild west coasts and cold east coasts comes from advection, not diffusion. Seager et al. [Ref 5] found the European–North American winter contrast, which can exceed 15 °C, to be caused mainly by "advection by the mean winds" of heat stored in the ocean mixed layer. McKinnon et al. [Ref 7] built a mixing model from 25-day back-trajectories that explains 84% of extratropical space–time variance in the annual cycle. Stine, Huybers and Fung [Ref 8] showed that coastal annual cycles lie on a mixing arc between land and ocean end-members, and that signed distance to the coast to the west explains 75% of their seasonal-response index. Linacre and Geerts [Ref 9] reproduced annual means worldwide to about 0.7 K using only latitude, elevation and distance inland from the west coast.

At the coastline itself, Garratt [Ref 10] gives closed forms for internal boundary layers. Marine air crossing warm land is converted within 5–50 km, while continental air over cool sea keeps its identity for hundreds of km. Spall and Schneider [Ref 11] give the offshore decay length of upwelled cold water as L = τ₀c_p/(f₀Γ) ≈ 400 km, and a near-surface air–sea coupling of Γ ≈ 10 W m⁻² K⁻¹.

### 2.3 Polar and mountain climatology

In polar night the surface cools until longwave loss balances downward heat flux. The result is a near-constant "coreless winter" under a strong inversion: about 2 K at exposed coasts, about 10 K on ice shelves and up to 25 K on the East Antarctic plateau (van den Broeke [Ref 12]; Connolley [Ref 13]). Katabatic winds mix the inversion out on slopes and warm them. In mountains, lapse rates vary with season (Rolland [Ref 14]), and winter cold-air pools make basins colder than the lapse rate predicts (Daly [Ref 15]).

### 2.4 Reanalyses and their artefacts

Our reference data are reanalyses, and their construction matters. NCEP/NCAR Reanalysis 1 (R1) [Ref 16] uses a T62 spectral model (about 210 km) with a binary land–sea mask, interpolated to a 2.5° grid. It did not assimilate station 2 m temperature (Fan and van den Dool [Ref 17]). Spectral truncation produces Gibbs ripples near sharp contrasts. Bromwich and Fogt [Ref 18] found R1's smoothed orography places Antarctic coastal stations 200–750 m too high, with cold biases of 2–11 K. ERA5 [Ref 19] is ECMWF's fifth-generation reanalysis: hourly output at about 31 km, using the IFS Cy41r2 model. The two reanalyses therefore have different coastlines, different terrains and different physics, and §7.3 measures how much they disagree.

### 2.5 Station-based climatologies

Gridded climatologies built by interpolating station records reach very high fits because they are fitted to the stations. WorldClim 2 (Fick and Hijmans [Ref 21]) reports global cross-validation correlations of at least 0.99 for temperature at 1 km. CRU CL 2.0 (New et al. [Ref 22]) gives 10′ monthly climatologies for 1961–1990 over land, excluding Antarctica. These products store their grids (hundreds of MB to GB) and cover land only. In that respect they are the large-storage end of the same spectrum on which our correction grid sits at the small end.

### 2.6 Machine-learned weather models

Data-driven forecast models such as GraphCast (Lam et al. [Ref 23]) now beat ECMWF's deterministic HRES on 90.0% of 2,760 variable and lead-time targets at 0.25°. HRES is still better for 2 m temperature near the poles and over many land areas. WeatherBench 2 (Rasp et al. [Ref 24]) provides the ERA5 1990–2019 climatology used here and uses it as a baseline. These are forecast models with multi-gigabyte weights that predict the weather days ahead from the current state. Our model instead predicts the climate (the expected day) from position alone. §9 compares the two honestly.

### 2.7 Procedural world generators

Game and hobbyist world generators usually assign temperature from latitude and height, sometimes with a wind-belt smoothing (for example, the Frozen Fractal series [Ref 25], which warns that latitude-constant winds produce streaks). We found no generator that reports error statistics against real data. This thesis aims to fill that gap.

---

## 3. Data

| Dataset | Use | Resolution | Size |
|---|---|---|---|
| NCEP/NCAR R1 `air.sig995` daily long-term mean, 1991–2020 [Ref 16] | primary fitting target | 2.5°, 365 days | — |
| NCEP/NCAR R1 `air.sig995` 2023 daily | real-weather test | 2.5° daily | — |
| NCEP/NCAR R1 monthly means 1948–2025 | warming-trend test | 2.5° monthly | 29.6 MB |
| NCEP R1 `land.nc`, `hgt.sfc.nc` | observation-operator tests | 2.5° | 74 KB |
| ERA5 2 m temperature climatology 1990–2019 (WeatherBench 2) [Ref 19, Ref 24] | second target | 1.5° → 2.5°; 0.25° | 98 MB; 3.29 GB |
| ERA5 total cloud cover climatology (WeatherBench 2) | cloud test | 1.5° | 127 MB |
| ETOPO 2022 15″ [Ref 20] | land mask and terrain height (shipped with the game) | 15″ | 205 MB packed |

**Scoring.** The score is the area-weighted (cos φ) coefficient of determination R² over all cells and all 365 days, with the rms error in °C. Rules are validated on held-out longitude blocks: the fit uses blocks where (j mod 8) < 4 and the score uses the rest. Real-weather tests use the 2023 daily fields. Sizes are bytes stored; load and query times are measured on the target laptop (i7-12650H).

---

## 4. The solar formula

### 4.1 From delayed insolation to a closed form

The first models (M1–M9) computed daily top-of-atmosphere insolation, passed it through a first-order delay filter for land and for sea, and added lapse rate and continentality. Two observations collapsed them analytically:

1. A first-order delay filter applied to the yearly insolation cycle is exactly a phase-shifted yearly wave.
2. The yearly-mean insolation at latitude φ is almost exactly ∝ 1 − 0.482·P₂(sin φ), and its yearly harmonic is ∝ sin φ.

The whole model therefore reduces to nine constants:

```
T = 26.6 + 2.0·land − 17.8·sin²φ − 27.3·sin⁴φ − 6.8·h_km
    + sin φ · [ k·(21.1·cos t + 8.6·sin t) + (1−k)·(2.0·cos t + 4.3·sin t) ]
t = 2π(day − 172)/365,   k = land share within ~800 km
```

Read physically, land swings 22.8 °C × sin φ and peaks about 22 days after the June solstice. Sea swings 4.7 °C × sin φ and peaks about 65 days after. Height cools 6.8 °C/km. These values agree in order of magnitude with the land and ocean end-member lags in McKinnon et al. [Ref 7] (22 and 96 days) and Stine et al. [Ref 8] (29 and 56 days).

Two refinements were tested later (§7.7). Replacing t with the true solar longitude λ (t = λ − π/2, from the NOAA/Meeus low-precision solar position, averaged over 1991–2020 [Ref 27]) and 1/R² with the true Earth–Sun distance changes the phase by up to 2.35 days against the uniform 365-day form [Ref 26]. With its own refitted constants the formula reads 26.66 + 1.96·land − 18.11·sin²φ − 26.97·sin⁴φ, land wave 21.31 cos + 8.53 sin (peak 22.1 days after the solstice), sea wave 2.11 cos + 4.27 sin (peak 64.6 days). This exact calendar is the locked default.

### 4.2 Accuracy of the formula family

| Model | Constants | R² vs climatology (rms) | R² vs 2023 weather |
|---|---|---|---|
| M1 sunlight with one delay | 2 | 58.9% (9.6 °C) | 56.4% |
| M2 + land/sea respond differently | 4 | 75.0% (7.5) | 72.0% |
| M3 + height | 5 | 81.4% (6.4) | 78.6% |
| M4 + separate gains for mean and season | 7 | 93.1% (3.9) | 90.0% |
| M5 + continentality | 8 | 94.0% (3.65) | 90.8% |
| M6–M9 + upwind land, currents, ice, deserts | 9–13 | 93.5–94.0% | no gain |
| **S4 closed form** | **9** | **93.9% (3.7)** | **90.8%** |

![Yearly-mean error of the nine-constant formula](figures/weather_best_error.png)

*Figure 1. Yearly-mean error of the S4 formula against NCEP R1. The Norwegian Sea is up to about 10 °C too cold (Gulf Stream heat), Antarctica too warm, Siberian winters too warm, the Sahara and Arabia too cold, and the Peru coast too warm.*

**Is the formula precise enough?** An upper bound was measured directly: the leftover of the full model averaged by latitude × day × land/sea (anything any better solar formula could change) removes only 8.4% of the remaining error against NCEP (rms 1.057 → 1.012 °C), 5.6% against ERA5 and 2.3% for rules only, on held-out longitudes. The fitted rules already absorb what a more exact solar term would add.

### 4.3 The ceiling set by weather

The real 1991–2020 climatology explains only **96.3%** of the actual 2023 days (rms 2.9 °C). The rest is weather. No function of position and day can exceed that ceiling against real days, so a "99%" target is meaningful only against a climatology.

---

## 5. Correction maps as a rule-finding instrument

### 5.1 Definition

After each model version, the **correction map** is the per-cell difference real − model, stored as three numbers per cell: yearly mean, cos and sin of the yearly wave (phase 0 at day 172). Stored in full, such a map would itself be a compressed climatology: a 2.5° map with two waves costs about 31 KB and reaches 99.5%. Early on we did store one, and the project lead rightly objected that this is data, not rules. From then on the map was used **only as a diagnostic**.

### 5.2 Denoising by cell class

A raw correction map is dominated by cell-to-cell noise: 62% of map 5's variance was single-cell spikes. To read patterns, each map was averaged over cells of the same physical kind (land share, coast side, height band, valley/ridge, enclosed sea), each split by hemisphere and latitude band. That is up to 125 classes. Averaging cancels the noise and leaves the shared signal. A class average that held up on held-out longitudes became a candidate rule. When all classes together explained almost nothing held-out, the search was declared exhausted.

![Correction map 1, January and July](figures/weather_corr_jan_jul.png)

*Figure 2. First correction map (real − formula), January and July.*

### 5.3 Time arrows

To check whether correction patterns move, we drew each cell's peak month as a clock arrow (Figure 3) and the gradient of that timing as a travel arrow (Figure 4). The arrows lined up with the ocean gyres and the warm and cold boundary currents (Figure 5). That led to the current, basin-side and rotation rules, which were later replaced by a Sverdrup-gyre formulation from the literature (§6.2).

![Clock arrows](figures/weather_corr_clock.png)

*Figure 3. Peak month and size of the correction per cell (clock arrows).*

![Travel arrows](figures/weather_corr_travel.png)

*Figure 4. Direction in which the correction's timing travels.*

![Currents over correction map 2](figures/weather_corr2_currents.png)

*Figure 5. Major warm and cold surface currents drawn over correction map 2.*

On the last map (map 12, §5.4) the same arrows no longer show transport. The median apparent speed is 3 km/day, against hundreds of km/day on map 1. Neighbouring travel arrows agree only weakly (alignment +0.28, where 1 means all pointing the same way; a shuffled map gives +0.01). They point north 37%, south 37%, east 14% and west 13% of the time. The north–south excess comes from latitude stripes in the polar seas: 12–18% of the map there is constant along each row (3–5% elsewhere), and its sign and peak month flip from one 2.5° row to the next. That is ringing in the fitted latitude terms, not a moving signal. Clock arrows lean toward winter (37% of cells peak in December–February against 25% by chance; 45% north of 60°N).

![Travel arrows on map 12](figures/weather_corr12_travel.png)

*Figure 12. Travel arrows on correction map 12 (grey: seasonal swing under 0.4 °C).*

![Clock arrows on map 12](figures/weather_corr12_clock.png)

*Figure 13. Clock arrows on correction map 12 (January up, clockwise; shading = size of the seasonal swing).*

### 5.4 The sequence of maps

| Map | Model it measures | What denoising revealed | Rule added |
|---|---|---|---|
| 1–2 | formula | ocean currents, basin sides, polar errors | tilt/orbit harmonics, snow, ice sheets, currents, basin rotation |
| 3 | 48 rule constants | warm band too far south over the Americas; subtropical dryness | dryness and equatorial cold-tongue rules |
| 4 | 123 constants + grid | paired red/blue lines on coasts and mountains = height vs neighbours | valley/ridge × latitude × land/sea; coast crossing |
| 5 | + coast rules | latitude stripes over Siberia and Canada | land × Legendre P1–P12 |
| 6 | + polar rules | single places only (Black Sea, Tarim); classes exhausted (0.1% held-out) | none |
| 7 | literature rule set | coastal cells take part of the other side's temperature | coastline mixing, later diffusion |
| 8 | + diffusion | katabatic and drainage patterns at the poles | katabatic + second pass |
| 9 | + second pass | second pass over-mixes at steep height changes | height-corrected mixing |
| 10 | locked model | remaining error is a coastal band | led to the coastal studies in §7–§8 |
| 11 | ERA5-fitted model vs ERA5 | same places, less noise (rms 0.69 °C; all classes 2.8% held-out) | none |
| 12 | exact-sun locked model vs NCEP | identical to map 10 (rms 0.79 °C, 61% single-cell spikes, 3.6% held-out); no travelling signal | none |

![Correction map 3](figures/weather_corr3_mean_jan_jul.png)

*Figure 6. Correction map 3: yearly mean, January and July.*

![Denoised map 4](figures/weather_map4_denoised.png)

*Figure 7. Map 4 after averaging by cell class: only the shared signal remains.*

![Denoised map 5](figures/weather_map5_denoised.png)

*Figure 8. Map 5 denoised, showing the coast-side pattern that became the coast rules.*

![Correction map 10](figures/weather_corr10_mean_jan_jul.png)

*Figure 9. Correction map 10 (what the locked model leaves): yearly mean, January and July, with numbered regions. Most remaining structure lies on coastlines, the Andes and the polar margins.*

![Correction map 10 polar views](figures/weather_corr10_poles.png)

*Figure 10. Correction map 10, polar views.*

![Correction map 12](figures/weather_corr12_mean_jan_jul.png)

*Figure 14. Correction map 12 (exact-sun locked model): yearly mean, January and July. Biggest places: Dronning Maud Land coast (+2.3 °C, July +3.3), Irminger Sea (+3.0, January +4.5), Ross and Ronne ice shelves (−3.0, July −4.5), central Chile (−2.3), Pampas (+2.4).*

![Map 12 denoised](figures/weather_map12_denoised.png)

*Figure 15. Map 12 averaged by cell class. Only Antarctic classes remain strong.*

---

## 6. The rule set

### 6.1 Classes of rules

The project lead asked a fair question: are the "rules" any different from correction maps? To answer it, each rule was classified and its contribution measured with the grid switched off.

- **Physics with one fitted constant:** the insolation and orbit harmonics, land/sea heat capacity, lapse rate, snow, sea-ice and ice-sheet albedo, upwelling, the equatorial cold tongue, coastal diffusion and polar-night inversion.
- **Geometry derived from the land mask and terrain:** continentality, upwind fetch, valley/ridge, basin side.
- **Empirical shape fits:** Legendre latitude curves and half-year waves.
- **Stored correction:** the 7.5° grid, 25 × 48 × 3 values at 1 byte each, 3,600 B.

### 6.2 The literature rule set

A literature review ([Overlooked climate temperature rules], our internal report, summarised in §2) proposed physical replacements for empirical terms. Each replacement was tested with the rule it replaces removed:

| Rule set | Rules | R² rules only | Held-out |
|---|---|---|---|
| Physics base | 18 | 96.08% | 96.05% |
| + upwind fetch (L = 2,000 km) | 22 | 96.59% | 96.55% |
| Physics + 7 literature rules | 40 | 96.89% | 96.82% |
| Old empirical set | 84 | 97.48% | 97.35% |
| **Literature rules replacing empirical ones** | **60** | **97.50%** | **97.40%** |

These replacements kept the score with fewer, more physical terms:
- a polar-night floor (3 rules) replaced 10 polar fits [Ref 12, Ref 13];
- Sverdrup gyres (4) replaced 113 hand-drawn current points;
- a seasonal lapse rate plus cold pools (4) replaced 10 height terms [Ref 14, Ref 15];
- Conrad continentality (2) replaced two seasonal fits.

A 40-rule "physics only" set with no curve fits is kept as an option.

### 6.3 Coastline as heat diffusion

The correction maps showed that coastal cells take on part of the other side's temperature, and that the pull grows with the amount of contact. This is the diffusion term of the EBM [Ref 3]. ∇²T is computed as the area-weighted mean, over cells within 300 km, of (formula there − formula here). Each harmonic's response follows from physics: D/B for the mean and D/(B + i·nωC) for the seasons, with B = 2 W m⁻² K⁻¹ and C = 1.2×10⁷ (land) or 2.1×10⁸ (sea, 50 m mixed layer) J m⁻² K⁻¹. Only D is fitted (D = 0.7).

| Coastline rule | Fitted numbers | Literature: no grid / grid |
|---|---|---|
| none | 0 | 97.500 / 99.451 |
| nearest other-kind cell | 10 | 97.506 / 99.454 |
| diffusion, strength per wave | 10 | 97.525 / 99.469 |
| **diffusion, one D, physics response** | **1** | **97.520 / 99.471** |

One physical constant beats ten fitted ones once the grid is included.

### 6.4 Katabatic flow, second pass and drainage

After the first pass, a second pass mixes coastal cells with their 300 km surroundings, using the model's own result. In polar night it also lets land cells take air from higher neighbours, warmed at the dry adiabatic 9.8 °C/km (a no-fit drainage rule). Mixing height-corrected rather than raw temperature removed a spurious sideways spreading of height differences. The final locked model therefore has 64 rules, a second-pass strength D2, and the grid.

### 6.5 Size and speed of the locked model

| Model | File | Load | Query per cell-day | R² NCEP, no grid (held-out) | R² NCEP, grid |
|---|---|---|---|---|---|
| Literature 64 (default, exact sun, file v5) | 4,922 B | 0.19–0.48 s | 38–80 ns | 97.526% (97.485%) | **99.501%** (rms 1.06 °C) |
| Physics 44 (option) | 4,522 B | similar | same | 96.946% (96.886%) | 99.469% |

A point query interpolated between cells cost 94–185 ns, and 115–195 ns when corrected to the local terrain height (3 runs on a busy CPU). The yearly phase is read from a 366-entry cos/sin table (17.7 ns, against 40.6 ns for computing cos and sin), and the half-year wave uses the double-angle identities, which made queries about twice as fast with bit-identical results. Version 3–4 files still load and reproduce their old output exactly.

---

## 7. Results

### 7.1 Progression

| Layer | Stored | R² vs NCEP | rms |
|---|---|---|---|
| Solar formula | 9 constants | 93.89% | 3.69 °C |
| + rules, yearly wave | +255 constants | 97.18% | 2.51 °C |
| + half-year wave | +170 constants | 97.48% | 2.37 °C |
| + 7.5° grid | +3,600 B | 99.44% | 1.12 °C |
| Literature 64 + diffusion + second pass + grid | 4,921 B | 99.498% | 1.05 °C |
| + exact solar calendar (locked) | 4,922 B | **99.501%** | 1.06 °C |
| Ceiling: exact 2.5° yearly + half-year wave per cell | 52,560 numbers | 99.46% (2-wave form) | — |

![Real and generated temperature fields](figures/weather_real_vs_generated.png)

*Figure 11. Real (NCEP R1) and generated temperature fields for January (top) and July (bottom).*

### 7.2 An observation operator for NCEP

Map 10's error is concentrated in a band about 800 km wide on both sides of coasts (coast cells: 23.6% of area, rms 1.15 °C). Following the coastal literature review (our internal report [Coastal temperature error correction]), four tests were run against R1's own mask and terrain:

| Test | Fitted strength | Error removed: all / coast / polar coast |
|---|---|---|
| R1 land mask vs ours | 0.05–0.10 | ≤ 1.4% / 1.4% / 3.3%: not the cause |
| R1 terrain height vs ours (lapse) | 3.4 °C/km | 16.6% / 18.6% / 12.7% |
| **Our model truncated to T62** | **1.00 (physics value: 1)** | **28.1% / 36.2% / 35.9%** |

Truncating our field to spherical-harmonic degree 62 reproduces R1's spectral ringing with no fitting (fitted k = 1.00). About a third of the "coastal error" is therefore an artefact of R1's grid, as expected from spectral truncation at R1's T62 resolution [Ref 16]. Gibbs ringing is a general property of truncated spherical-harmonic fields. Applying the operator only at comparison time costs 0 bytes and no game runtime, and raises the score to **99.578%**. Refitting through the operator gained only a further 0.01–0.016 points. A free refit changed the game field by up to 12 °C, using detail R1 cannot see, so it was rejected.

### 7.3 ERA5 as a second reference

| Model, compared against | R² | rms all | coast | polar coast | open sea |
|---|---|---|---|---|---|
| fitted to NCEP, vs NCEP | 99.498% | 1.06 | 1.42 | 2.03 | 0.70 |
| fitted to NCEP, vs ERA5 | 99.144% | 1.38 | 1.61 | 2.48 | 0.83 |
| **fitted to ERA5, vs ERA5** | **99.715%** | **0.80** | **1.09** | **1.44** | **0.44** |
| NCEP's own climatology vs ERA5 | 99.101% | 1.42 | 1.60 | 2.61 | 0.84 |

Swapping rules and grids between the two fits showed that each **grid** is specific to its source, while the **rules** are nearly source-neutral. NCEP-fitted rules score 97.58% on NCEP and 97.51% on ERA5. The two reanalyses disagree with each other at the 99.10% level, so beyond that point a higher score against one mostly means copying it.

### 7.4 Scoring at 0.25°

Against ERA5's 0.25° climatology (1,038,240 points × 365 days):

| rms °C at 0.25° | R² | all | land | sea | coast | polar coast | mountains > 1.5 km |
|---|---|---|---|---|---|---|---|
| NCEP-fitted, no height | 98.747% | 1.68 | 2.67 | 0.82 | 2.08 | 2.97 | 4.54 |
| NCEP-fitted + point height | 99.024% | 1.48 | 2.24 | 0.82 | 1.86 | 2.73 | 3.77 |
| ERA5-fitted, no height | 99.291% | 1.26 | 2.08 | 0.44 | 1.75 | 2.10 | 3.52 |
| **ERA5-fitted + point height (4,921 B)** | **99.578%** | **0.97** | **1.46** | 0.44 | **1.45** | 1.81 | **2.07** |
| perfect 2.5° table (15.3 MB), no height | 99.542% | 1.02 | 1.77 | 0.12 | 1.46 | 1.61 | 3.21 |

At fine scale, the 4.9 KB model with terrain height beats a perfect 2.5° table more than three thousand times larger, because temperature follows terrain that a coarse table cannot see. The table still wins at sea and on polar coasts.

### 7.5 Real weather and persistence

Against actual 2023 days, the climatological model scores 96.0% (rms 3.03 °C), close to the 96.3% ceiling of §4.3. Starting from the previous day's observed anomaly and letting it fade back toward the model with one fitted constant (0.78 per day) gives:

| Lead | 1 day | 2 | 3 | 5 | 7 | 15 | 60 |
|---|---|---|---|---|---|---|---|
| R² vs 2023 | 98.41% | 97.25% | 96.79% | 96.44% | 96.30% | 96.19% | 96.04% |
| rms °C | 1.91 | 2.51 | 2.71 | 2.85 | 2.91 | 2.95 | 3.01 |

### 7.6 Warming trend

Fitted on 1979–2012 and tested on unseen 2013–2025, one global slope (+0.164 °C per decade, 4 bytes) reduces the per-cell annual-mean error from 0.749 to 0.671 °C. Six slopes by latitude band and land/sea (+0.08 per decade for tropical sea to +0.50 for polar land, 24 bytes) give 0.662. On 2023 daily weather the score moves only from 96.00% to 96.10%. 2023 (+0.55 °C) and 2024 (+0.63 °C) ran warmer than the linear trend predicts (+0.29 °C).

### 7.7 Exact solar calendar

The formula's yearly phase was first t = 2π(day − 172)/365, one value per calendar day of the data (29 February is dropped). Against the true solar longitude, that uniform phase is off by up to 2.35 days, mostly because the Earth moves faster near perihelion; a single year sits within 0.3–0.5 days of the 30-year mean. The heat-response physics already used a 365.2422-day year.

| Version | Formula alone | Rules only (held-out) | With grid | After T62 | vs 2023 |
|---|---|---|---|---|---|
| 365-day phase | 93.89% | 97.549% (97.512%) | 99.498% | 99.578% | 96.00% |
| exact calendar, refitted formula and rules | 94.00% | 97.526% (97.485%) | **99.501%** | **99.580%** | 96.00% |

The fitted yearly and half-year waves absorb the timing difference, so the exact calendar gains almost nothing in accuracy. It is kept because it is the correct physics and costs one byte, and the cos/sin table makes it as fast as the old form. Sections 7.2–7.6 were measured with the 365-day version; the differences there are within 0.003 points.

---

## 8. Approaches that did not work

Negative results are reported with the same care as positive ones. Each was tested on held-out longitudes.

| Approach | Basis | Result |
|---|---|---|
| Hand-made terms: upwind land, upwelling, sea ice, desert belt on the formula | physical intuition | no gain at 2.5° |
| Moisture advection: wind-carried sea air e^(−x/800 km), latent heat, moist lapse rate | Garratt [Ref 10]; bulk transfer | +0.004 points with grid; +340 ms load; at full physical strength 90.9% (double-counting) |
| Mountain valley/ridge rule after corrected mixing | Daly [Ref 15] | +0.005 without grid, 0 with |
| R1 land mask as cause of the coast error | Kalnay et al. [Ref 16] | ≤ 1.4%; masks differ on 1.7% of area |
| Lunar cycles (14.77, 13.66, 27.55, 29.53 days) in 2023 coastal residuals | tidal mixing hypothesis | at the level of 40 random cycles; 29.53-day signal stronger inland than on coasts |
| Free-form coastal regression (gradient-boosted trees, 18 features) | machine learning | held-out coast rms 0.81–0.85 °C at 40 KB–2.6 MB; training error falls to 0.02 °C, pure memorisation |
| Cloud cover (ERA5): sunlight blocked + heat trapped | radiative forcing | coast rms 2.743 → 2.730 (rules only), 1.108 → 1.108 (with grid); correlation with residual −0.04 to −0.15 |
| Point land/sea term from the 15″ mask at 0.25° | resolution | coast rms 1.46 → 1.43 °C |
| Exact solar calendar (§7.7) | Meeus [Ref 27]; Spencer [Ref 26] | +0.003 with grid, −0.03 rules only; kept for correctness |
| Better solar formula, upper bound | any function of latitude, day, land/sea | ≤ 8.4% of the remaining error (NCEP), 2.3% rules only |
| Heat circuit: conductance per link (sea–sea, land–land, coast crossing, ÷ (1 + height step / H)) | Kirchhoff network analogy of EBM diffusion [Ref 3] | 47 settings; none beats equal conductance by more than 0.003 points; mountain resistance always worse (97.513–97.523% vs 97.526%) |
| Coastal Ekman upwelling and onshore-wind friction, real NCEP wind stress | Ekman [Ref 28]; Bakun [Ref 29] | right sign (cooling) but 0.9% of the coastal leftover held-out (0.7% of the map); 1.6% even before the coast rules; idealised wind belts −0.2% |
| Distance-to-shore coast rule (e-folding 10 km sea, 25 km land) | Garratt [Ref 10]; Stine et al. [Ref 8] | coast 1.46 → 1.43 °C. Upper bound for any distance-band correction: 1.06 → 1.03 (annual), 1.62 → 1.49 (July) |

**What the negative results show together.** The remaining coastal error is real but specific to each coast. A west coast over a cold current and an east coast under a monsoon have opposite errors at the same distance from shore, so their average by distance is small. Every general rule we tried (by distance, cloud, moisture, resolution, link conductance or wind-driven upwelling) averages over coasts and therefore cancels. This matches the stationary-wave limit in the EBM literature [Ref 4, Ref 5].

The irreducible floor against NCEP was also measured directly. NCEP's own climatology, compared with its smooth three-wave seasonal fit, leaves 0.57 °C rms on coasts (0.50 °C with six waves). That is noise in a 30-year mean.

---

## 9. Comparison with other models

The metrics are not identical across families. Climatologies are scored against climatologies, and forecasts against observed weather. The table states the metric for each entry.

| Model | Type | Storage | Coverage | Reported accuracy | Source |
|---|---|---|---|---|---|
| **This work, literature 64 + grid** | physical rules + coarse grid | **4.9 KB** | global, daily | R² 99.501% vs NCEP (99.580% after T62); 99.715% vs ERA5 at 2.5°; 99.578% vs ERA5 at 0.25° with height | this thesis |
| This work, rules only | physical rules | ~1.3 KB | global, daily | R² 97.49% (NCEP), 97.86% (ERA5), held-out | this thesis |
| This work, solar formula | closed form | 9 constants | global, daily | R² 93.9% vs NCEP | this thesis |
| Linacre & Geerts formula | empirical (latitude, elevation, distance inland) | a few constants | global, annual mean | ≈ 0.7 K on annual means | [Ref 9] |
| NCEP/NCAR R1 climatology | reanalysis | 15.3 MB at 2.5° daily | global | R² 99.10% vs ERA5 (our measurement) | [Ref 16] |
| ERA5 climatology | reanalysis | 1.5 GB at 0.25° daily | global | reference | [Ref 19] |
| WorldClim 2 | station interpolation | GB-scale grids, 1 km monthly | land only | cross-validation correlation ≥ 0.99 for temperature | [Ref 21] |
| CRU CL 2.0 | station interpolation | 10′ monthly grids | land, excluding Antarctica | (not quantified here) | [Ref 22] |
| EBMs (Budyko/Sellers/North) | zonal-mean physics | a few constants | zonal means | qualitative; no longitude structure | [Ref 1–3] |
| GraphCast | learned forecast | multi-GB weights + current state | global, 0.25°, 6-hourly to 10 days | beats HRES on 90.0% of targets; HRES better for 2 m temperature near poles and over many land areas | [Ref 23] |
| This work + 1-day persistence | climatology + fade-back | 4.9 KB + 1 constant + previous day | global | R² 98.41% vs 2023 at 1-day lead | this thesis |

**Reading the comparison.** Station-based climatologies and reanalyses reach higher fits by storing their fields, at 10⁴ to 10⁶ times our storage. Among models that store almost nothing, we found none in the literature with reported global daily skill near 97–99%. The closest analogue, Linacre and Geerts's formula, reports about 0.7 K on annual means only. Forecast models solve a different problem, the weather of the next days. The persistence experiment shows that our climatology is a sound base state for that: a single fade constant turns it into a 1-day forecast scoring 98.4% against real 2023 weather.

---

## 10. Discussion

**Where the model stands.** The two reanalyses disagree with each other at 99.10% (rms 1.42 °C). Fitted to either one, the model exceeds that level, so it is now as close to "the truth" as the references can define it at 2.5°. Higher scores against a single reanalysis mostly reproduce that reanalysis's own artefacts, as the NCEP T62 experiment showed.

**Where detail matters.** Detail pays off on land, not in the 2.5° score. With the terrain height at each point, mountain error at 0.25° falls from 3.5 to 2.1 °C. This is the main reason a 4.9 KB model can beat a 15 MB table at fine scale.

**What remains.** The coastal error is the last major term. The negative results bound it: no general rule removes more than a few percent of it, because its sign depends on which coast it is. Upstream cooling by western-boundary currents (Kaspi and Schneider [Ref 6]) and orographic stationary waves (Seager et al. [Ref 5]; Held et al. [Ref 4]) are the likely causes. Both are non-local and lie beyond local geometric rules, which is where a small stored grid remains honestly justified.

**Rules versus maps.** The distinction the project lead raised is real but graded. The 7.5° grid is stored correction. The empirical shape fits are regressions. Physics rules with a single constant generalise to unseen longitudes and to a second reanalysis almost unchanged. The source-swap experiment in §7.3 provides the evidence: rules transfer between datasets and grids do not.

**Limitations.**
- All targets are reanalysis climatologies, not station observations.
- Daily means only; the day–night swing is not modelled.
- Weather is modelled only by persistence.
- Timings were measured on a shared CPU and vary by up to a factor of two.

---

## 11. Conclusion

A global daily temperature climatology can be computed, not stored, to the level at which two independent reanalyses disagree, using 4,922 bytes. A nine-constant solar formula supplies 93.9%. Sixty-four physical rules, including an energy-balance diffusion coastline with a single constant, bring the rules-only score to about 97.5–97.9% on unseen longitudes. A 3.6 KB grid closes the rest to 99.5–99.7%. Used as diagnostics rather than storage and denoised by cell class, correction maps proved an efficient way to discover rules, and to recognise when the discovery was exhausted. The remaining error is a coast-specific band that general rules cannot reach: a more exact solar calendar, a variable-conductance heat network and wind-driven coastal upwelling each moved it by under 1%.

---

## 12. Data and licences

- **NCEP/NCAR Reanalysis 1:** data provided by the NOAA PSL, Boulder, Colorado, USA, from their website at https://psl.noaa.gov. Public domain.
- **ERA5:** contains modified Copernicus Climate Change Service information (2026). Neither the European Commission nor ECMWF is responsible for any use of the Copernicus information or data it contains. Accessed through the WeatherBench 2 public bucket [Ref 24].
- **ETOPO 2022:** NOAA National Centers for Environmental Information [Ref 20].
- All figures are the author's own, derived from the data above.

*Acknowledgement: analysis code and drafting were assisted by an AI system (Claude, Anthropic).*

---

## 13. References

[Ref 1] Budyko, M. I. (1969). The effect of solar radiation variations on the climate of the Earth. *Tellus*, 21(5), 611–619. https://doi.org/10.3402/tellusa.v21i5.10109

[Ref 2] Sellers, W. D. (1969). A global climatic model based on the energy balance of the Earth–atmosphere system. *Journal of Applied Meteorology*, 8(3), 392–400. https://doi.org/10.1175/1520-0450(1969)008<0392:AGCMBO>2.0.CO;2

[Ref 3] North, G. R., Cahalan, R. F., & Coakley, J. A. (1981). Energy balance climate models. *Reviews of Geophysics*, 19(1), 91–121. https://doi.org/10.1029/RG019i001p00091 (PDF: https://eisenman.ucsd.edu/courses/2024-sioc224/files/north-1981.pdf)

[Ref 4] Held, I. M., Ting, M., & Wang, H. (2002). Northern winter stationary waves: Theory and modeling. *Journal of Climate*, 15(16), 2125–2144. https://www.lmd.ens.fr/muller/TEACHING_METEO/8-Held2002.pdf

[Ref 5] Seager, R., Battisti, D. S., Yin, J., Gordon, N., Naik, N., Clement, A. C., & Cane, M. A. (2002). Is the Gulf Stream responsible for Europe's mild winters? *Quarterly Journal of the Royal Meteorological Society*, 128(586), 2563–2586. https://ocp.ldeo.columbia.edu/res/div/ocp/gs/pubs/Seager_etal_QJ_2002.pdf

[Ref 6] Kaspi, Y., & Schneider, T. (2011). Winter cold of eastern continental boundaries induced by warm ocean waters. *Nature*, 471, 621–624. https://courses.seas.harvard.edu/climate/seminars/pdfs/KaspiSchneider2011.pdf

[Ref 7] McKinnon, K. A., Stine, A. R., & Huybers, P. (2013). The spatial structure of the annual cycle in surface temperature: Amplitude, phase, and Lagrangian history. *Journal of Climate*, 26(20), 7852–7862. https://phuybers.sites.fas.harvard.edu/Doc/McKinnon_JC2013.pdf

[Ref 8] Stine, A. R., Huybers, P., & Fung, I. Y. (2009). Changes in the phase of the annual cycle of surface temperature. *Nature*, 457, 435–440. https://doi.org/10.1038/nature07675

[Ref 9] Linacre, E., & Geerts, B. (2002). Estimating the annual mean screen temperature empirically. *Theoretical and Applied Climatology*, 71, 43–61. https://doi.org/10.1007/s704-002-8207-4

[Ref 10] Garratt, J. R. (1994). Review: the atmospheric boundary layer. *Earth-Science Reviews*, 37(1–2), 89–134. https://ftp.soest.hawaii.edu/kelvin/OCN665/papers/garratt94.pdf

[Ref 11] Spall, M. A., & Schneider, N. (2016). Coupled ocean–atmosphere offshore decay scale of cold SST signals along upwelling eastern boundaries. *Journal of Climate*, 29(23), 8317–8331. https://doi.org/10.1175/JCLI-D-16-0109.1 (PDF: https://www2.whoi.edu/staff/mspall/wp-content/uploads/sites/162/2018/02/2016_Spall_CoupledOcean.pdf)

[Ref 12] van den Broeke, M. R. (2000). The semi-annual oscillation and Antarctic climate. Part 3: The role of near-surface wind speed and cloudiness. *International Journal of Climatology*, 20(2), 117–130. https://webspace.science.uu.nl/~broek112/home.php_files/Publications_MvdB/2000a_VanDenBroeke_IJC.pdf

[Ref 13] Connolley, W. M. (1996). The Antarctic temperature inversion. *International Journal of Climatology*, 16(12), 1333–1342. https://doi.org/10.1002/(SICI)1097-0088(199612)16:12<1333::AID-JOC96>3.0.CO;2-6 (abstract: https://www.antarctica.ac.uk/met/wmc/papers/inv.ijc.abs.html)

[Ref 14] Rolland, C. (2003). Spatial and seasonal variations of air temperature lapse rates in Alpine regions. *Journal of Climate*, 16(7), 1032–1046. https://bibbase.org/network/publication/rolland-spatialandseasonalvariationsofairtemperaturelapseratesinalpineregions

[Ref 15] Daly, C. (2006). Guidelines for assessing the suitability of spatial climate data sets. *International Journal of Climatology*, 26(6), 707–721. https://www.esf.edu/quest/documents/Daly2006.pdf

[Ref 16] Kalnay, E., Kanamitsu, M., Kistler, R., et al. (1996). The NCEP/NCAR 40-year reanalysis project. *Bulletin of the American Meteorological Society*, 77(3), 437–471. https://doi.org/10.1175/1520-0477(1996)077<0437:TNYRP>2.0.CO;2 (text: https://www.cpc.ncep.noaa.gov/products/tools/cdrom/bams96/BAMSPAPR.ASC)

[Ref 17] Fan, Y., & van den Dool, H. (2008). A global monthly land surface air temperature analysis for 1948–present. *Journal of Geophysical Research*, 113, D01103. https://www.cpc.ncep.noaa.gov/soilmst/glb/2007JD008470.pdf

[Ref 18] Bromwich, D. H., & Fogt, R. L. (2004). Strong trends in the skill of the ERA-40 and NCEP–NCAR reanalyses in the high and midlatitudes of the Southern Hemisphere, 1958–2001. *Journal of Climate*, 17(23), 4603–4619. https://polarmet.osu.edu/PolarMet/PMGFulldocs/bromwich_fogt_jc_2004.pdf

[Ref 19] Hersbach, H., Bell, B., Berrisford, P., et al. (2020). The ERA5 global reanalysis. *Quarterly Journal of the Royal Meteorological Society*, 146(730), 1999–2049. https://doi.org/10.1002/qj.3803

[Ref 20] NOAA National Centers for Environmental Information (2022). ETOPO 2022 15 Arc-Second Global Relief Model. https://doi.org/10.25921/fd45-gt74

[Ref 21] Fick, S. E., & Hijmans, R. J. (2017). WorldClim 2: new 1-km spatial resolution climate surfaces for global land areas. *International Journal of Climatology*, 37(12), 4302–4315. https://doi.org/10.1002/joc.5086

[Ref 22] New, M., Lister, D., Hulme, M., & Makin, I. (2002). A high-resolution data set of surface climate over global land areas. *Climate Research*, 21(1), 1–25. https://crudata.uea.ac.uk/cru/data/hrg/tmc/new_et_al_10minute_climate_CR.pdf

[Ref 23] Lam, R., Sanchez-Gonzalez, A., Willson, M., et al. (2023). Learning skillful medium-range global weather forecasting. *Science*, 382(6677), 1416–1421. https://doi.org/10.1126/science.adi2336 (preprint: https://arxiv.org/abs/2212.12794)

[Ref 24] Rasp, S., Hoyer, S., Merose, A., et al. (2024). WeatherBench 2: A benchmark for the next generation of data-driven global weather models. *Journal of Advances in Modeling Earth Systems*, 16, e2023MS004019. https://doi.org/10.1029/2023MS004019 (preprint: https://arxiv.org/abs/2308.15560)

[Ref 25] Frozen Fractal (2023). Around the world, part 7: Temperature and rain. https://frozenfractal.com/blog/2023/12/15/around-the-world-7-temperature-and-rain/

[Ref 26] Spencer, J. W. (1971). Fourier series representation of the position of the sun. *Search*, 2(5), 172.

[Ref 27] Meeus, J. (1998). *Astronomical Algorithms* (2nd ed.). Willmann-Bell, Richmond, VA.

[Ref 28] Ekman, V. W. (1905). On the influence of the earth's rotation on ocean-currents. *Arkiv för Matematik, Astronomi och Fysik*, 2(11), 1–52.

[Ref 29] Bakun, A. (1990). Global climate change and intensification of coastal ocean upwelling. *Science*, 247(4939), 198–201. https://doi.org/10.1126/science.247.4939.198

Internal reports (available on request): *Overlooked climate temperature rules* (2026); *Coastal temperature error correction* (2026).
