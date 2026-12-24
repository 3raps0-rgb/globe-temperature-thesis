# A Five-Kilobyte Model of Global Near-Surface Air Temperature

### Physical rules, residual maps as rule finders, and the limits of compression: a literature review and empirical study

**Dr. Belabar Mohamed Yassine**

December 2026

---

## Abstract

This thesis describes and evaluates a compact model that returns the climatological daily-mean near-surface air temperature for any position on Earth and any day of the year. The model is built for a procedural game world that must run on an 8 GB laptop, so storage and query cost matter as much as accuracy. It starts from a nine-constant closed-form solar formula derived from insolation, land–sea heat capacity and lapse rate. Sixty-five rules are added on top: physical and geometric terms, a heat-diffusion coastline, sine waves around the globe, and an energy equation driven by the exact daily sunlight. A second "mixing and drainage" pass, a box-average step and a coarse 7.5° correction grid complete it. The model file is **4,689 bytes**, plus 67 fitted or chosen numbers (268 bytes) kept in the program. It loads in 130 ms and answers a query in 19 ns per cell, or 62 ns for a point interpolated between cells.

Against the NCEP/NCAR Reanalysis 1 daily climatology for 1991–2020, the model explains **99.565%** of daily variance (area-weighted R², rms 0.98 °C), or **99.616%** once NCEP's own T62 spectral smoothing is applied. Refitted to the ERA5 1990–2019 climatology, it reaches **99.752%** at 2.5° and **99.611%** at 0.25° when the terrain height at each point is used. At 0.25° that beats a perfect 2.5° lookup table that is three thousand times larger. Without the correction grid, the rules alone reach **98.52%** (NCEP) and **98.83%** (ERA5) on longitudes withheld from fitting, up from 97.40% and 97.75% in the version before the waves. With whole 30° stretches hidden they reach 98.18% and 98.55%.

A central methodological device is the **correction map**, used as a diagnostic rather than as stored data. After each model revision, the map of what the model still gets wrong is averaged over cells of the same physical kind, which cancels cell noise and isolates the patterns. A second device came later: when a fitted curve turns out to contain something a physical function explains, the curve's numbers are **replaced by the function that originated them**. Replacing fitted half-year numbers by the sun equation removed half of them at no loss on unseen longitudes, and the strength of the sun's wave over Antarctica then came out at 0.94 (NCEP) and 1.04 (ERA5), where 1 is the unscaled equation.

The thesis reviews the climatological literature behind each rule. It reports a long list of negative results, including moisture advection, lunar tides, cloud cover, distance-to-shore kernels, high-resolution land masks, a variable-conductance heat circuit, coastal Ekman upwelling and a more precise solar calendar. It compares the model with reanalyses, station-based climatologies, energy-balance models and machine-learned forecast models. The main conclusion is that a few kilobytes reach the level at which two independent reanalyses disagree with each other (99.10%).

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
3. A 65-rule model with an energy-balance diffusion coastline, waves around the globe and a second mixing pass, at 4.7 KB (§6).
4. A sun-driven energy equation that replaces fitted seasonal numbers, and a test of when such a replacement is justified (§6.9).
5. A systematic evaluation against two reanalyses at two resolutions, with an observation operator that removes NCEP's spectral artefacts (§7).
6. A catalogue of negative results that bounds what further rules can achieve (§8).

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

In polar night the surface cools until longwave loss balances downward heat flux. The result is a near-constant "coreless winter" under a strong inversion: about 2 K at exposed coasts, about 10 K on ice shelves and up to 25 K on the East Antarctic plateau (van den Broeke [Ref 12]; Connolley [Ref 13]). Katabatic winds mix the inversion out on slopes and warm them. The southern high latitudes also carry a strong twice-yearly rhythm: van Loon [Ref 30] linked the half-yearly oscillation and the coreless winter to the different surface heat balances of Antarctica and the ocean around it. Around the continent, the path of the cold water is not a circle: the satellite-mapped Antarctic Polar Front wanders between about 44°S and 64°S (Freeman and Lovenduski [Ref 31]). Sea ice adds its own memory and a melting limit, which climate models represent with thermodynamic ice models such as Semtner's [Ref 32]. In mountains, lapse rates vary with season (Rolland [Ref 14]), and winter cold-air pools make basins colder than the lapse rate predicts (Daly [Ref 15]).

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

**Scoring.** The score is the area-weighted (cos φ) coefficient of determination R² over all cells and all 365 days, with the rms error in °C. Rules are validated on held-out longitude blocks: the fit uses blocks where (j mod 8) < 4 and the score uses the rest. Unseen longitudes do not test a rule that depends on latitude alone, because both halves share the same latitudes; such rules are checked on ERA5 and against randomly placed versions of themselves.

**Correction to the first version of this thesis.** The rules-only scores labelled "held-out" for the models of §6.5 (first version) and §7.7, 97.485% and 97.512% for Literature and 96.886% for Physics, as well as the 97.86% quoted for ERA5, were scored on the withheld blocks but fitted on all longitudes. Fitted properly on half the longitudes, the later box-average version of the same models scores 97.404%, 96.832% and 97.746%. The cross-validated scores of §6.2 are not affected. All held-out scores for versions after map 12 are true ones. Real-weather tests use the 2023 daily fields. Sizes are bytes stored; load and query times are measured on the target laptop (i7-12650H).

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

*Figure 6. Travel arrows on correction map 12 (grey: seasonal swing under 0.4 °C).*

![Clock arrows on map 12](figures/weather_corr12_clock.png)

*Figure 7. Clock arrows on correction map 12 (January up, clockwise; shading = size of the seasonal swing).*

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
| 13 | + box averages | the *stored grid* holds broad winter waves: waves 1–3 around the globe carry 63% of it (13% by chance) | tilt, southern current, then sine waves (§6.6) |
| 14 | + tilt and current | no whole-planet shape left; the north rises over oceans and falls over continents | northern sine waves (§6.6) |
| 15–16 | + sine/cosine curves | band averages near the poles turn at the same latitudes in both datasets | polar wave (§6.8) |
| 17 | + freezing curve | the sea-ice edge was too soft; leftover correlates 0.81 between NCEP and ERA5 before the grid, 0.55 after | freezing curve, sun equation (§6.8–6.9) |
| 18 | locked model | 53% of what the rules miss is in the yearly mean; places, not shapes | none |

![Correction map 3](figures/weather_corr3_mean_jan_jul.png)

*Figure 8. Correction map 3: yearly mean, January and July.*

![Denoised map 4](figures/weather_map4_denoised.png)

*Figure 9. Map 4 after averaging by cell class: only the shared signal remains.*

![Denoised map 5](figures/weather_map5_denoised.png)

*Figure 10. Map 5 denoised, showing the coast-side pattern that became the coast rules.*

![Correction map 10](figures/weather_corr10_mean_jan_jul.png)

*Figure 11. Correction map 10 (what the locked model leaves): yearly mean, January and July, with numbered regions. Most remaining structure lies on coastlines, the Andes and the polar margins.*

![Correction map 10 polar views](figures/weather_corr10_poles.png)

*Figure 12. Correction map 10, polar views.*

![Correction map 12](figures/weather_corr12_mean_jan_jul.png)

*Figure 13. Correction map 12 (exact-sun locked model): yearly mean, January and July. Biggest places: Dronning Maud Land coast (+2.3 °C, July +3.3), Irminger Sea (+3.0, January +4.5), Ross and Ronne ice shelves (−3.0, July −4.5), central Chile (−2.3), Pampas (+2.4).*

![Map 12 denoised](figures/weather_map12_denoised.png)

*Figure 14. Map 12 averaged by cell class. Only Antarctic classes remain strong.*

From map 13 on, the stored 7.5° grid itself was read as a map: whatever the grid has to correct is a pattern the rules have not found yet.

![Stored grid and map 13](figures/weather_grid13_maps.png)

*Figure 15. Left: the stored 7.5° grid of the box-average model. Right: what is left after it (map 13). The broad winter waves on the left led to the wave rules of §6.6.*

![Grid and leftover of the locked model](figures/weather_grid18_maps.png)

*Figure 16. The locked model (map 18): the corrections grid, what the rules miss before the grid, and what remains after it, January and July.*

![Polar views of the locked model](figures/weather_grid18_poles.png)

*Figure 17. The same at the poles, with the version before the freezing curve on the left. What is left after the grid is mostly small-scale.*

---

## 6. The rule set

### 6.1 Classes of rules

The project lead asked a fair question: are the "rules" any different from correction maps? To answer it, each rule was classified and its contribution measured with the grid switched off.

- **Physics with one fitted constant:** the insolation and orbit harmonics, land/sea heat capacity, lapse rate, snow, sea-ice and ice-sheet albedo, upwelling, the equatorial cold tongue, coastal diffusion and polar-night inversion.
- **Geometry derived from the land mask and terrain:** continentality, upwind fetch, valley/ridge, basin side.
- **Empirical shape fits:** latitude curves (first Legendre, now sines and cosines), waves around the globe, and the half-year numbers the sun does not explain.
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

After the first pass, a second pass mixes coastal cells with their 300 km surroundings, using the model's own result. In polar night it also lets land cells take air from higher neighbours, warmed at the dry adiabatic 9.8 °C/km (a no-fit drainage rule). Mixing height-corrected rather than raw temperature removed a spurious sideways spreading of height differences. The model of map 12 therefore had 64 rules, a second-pass strength D2, and the grid.

### 6.5 The data are box averages

The leftover of map 12 rang from row to row, about three times more strongly at coasts than over open sea. Free north–south and east–west mixing removed 12% of the leftover on NCEP and 5% on ERA5 (17% and 9% at the poles), but its strength was constant *per cell*, not per kilometre, so it could not be air physics. It is how the data are made: a reanalysis value on a 2.5° grid stands for its whole box (ERA5 was regridded conservatively, in the sense of Jones [Ref 33]), while the model gives the value at the box centre. For a smooth field the two differ by Δ²/24 times the second derivative in each direction. With the curvature written as the value minus the mean of its two neighbours, this becomes

> box mean = centre − (north–south curvature + east–west curvature) / 12.

There is nothing to fit. Left free, ERA5 asks for 0.077 against the theoretical 1/12 = 0.083; NCEP asks for 0.147, because its T62 smoothing comes on top. The step costs one flag byte and 0.23 ms per load, and raised the score with the grid from 99.501% to 99.522%. One exact duplicate rule ("snow season" = snow over land + snow over sea) was dropped at the same time without any change in score.

### 6.6 Waves around the globe

The grid of map 13 held broad winter waves (Figure 15). They were turned into rules in steps, each scored on unseen longitudes:

| Version (rules only, unseen longitudes) | Literature | Physics | Literature on ERA5 |
|---|---|---|---|
| box-average model | 97.404% | 96.832% | 97.746% |
| + tilt: size × sin 2φ × cos(λ − λ₀) | 97.767% | 97.185% | — |
| + tilt in the north, current around Antarctica | 97.964% | 97.391% | 98.345% |
| + zigzag: warming eastward over oceans, cooling over continents | 98.186% | 97.667% | 98.584% |
| + the same shape solved as sine waves on the sphere | 98.199% | 97.690% | 98.605% |
| + five sine waves read from the data | 98.240% | 97.739% | 98.624% |
| + waves that change with latitude (5+3) and fade at the pole | 98.373% | 97.894% | 98.731% |
| **+ sines in both hemispheres (5+3+3 each)** | **98.477%** | **98.018%** | **98.805%** |

- **The tilt** is the equator-to-pole pattern turned by about 2.5° off the axis. Its crest, fitted independently, is 20.0°E in NCEP and 20.3°E in ERA5.
- **The southern current.** The rules knew only latitude around Antarctica, while the air there has a wave of about 3 °C following the circumpolar current. Tracing where the yearly air is 2, 4 and 6 °C gave the path. Three sine waves describe it better (97%) than a straight drift (76%) or four hand-placed corners (95%). Sea-floor depth alone did not predict the path (r = 0.19).
- **Zigzag or sine?** The first northern shape was a zigzag with corners at the coasts. The project lead objected that on a sphere it should be a sine, and then that the first sine version merely copied the zigzag. Both objections were right: waves read directly from the data beat both earlier versions.
- **How many waves?** Inside hidden 30° stretches of longitude, skill stops growing at about 11–17 waves. More waves keep fitting ERA5 too, so they describe real geography, but particular places rather than a rule.

These waves are **fitted shapes**. Their 44 sizes and crests were read from NCEP on half the longitudes, and they are counted as stored numbers in §6.10. They are consistent with the stationary-wave literature [Ref 4, Ref 5, Ref 6] but are not derived from it.

![Zigzag against sine waves](figures/weather_zigzag_vs_sine.png)

*Figure 18. The January corrections grid with the zigzag, its three-sine copy and the waves solved on the sphere; below, the same curves against the grid's 50–70°N averages.*

![Path of the cold water and sines in both hemispheres](figures/weather_sines_both.png)

*Figure 19. Top: the path of the cold water around Antarctica and three descriptions of it. Below: what the rules miss before ("locked model" at that time) and after the sine waves in both hemispheres.*

### 6.7 Rules that fight

Two rules, "seasonal sunlight" and the first latitude curve, had constants of about ±100,000 °C and cancelled each other almost exactly, because both are nearly sin φ. The model carried 980 °C of rule for each 1 °C of effect. Removing the two twin curves brought that to 1.7.

For the remaining overlaps, removal and rewriting were compared:

| Treatment (Literature) | Rules | File | Unseen longitudes, NCEP / ERA5 |
|---|---|---|---|
| starting point | 64 | 4,924 B | 98.477 / 98.805% |
| remove the 20 weakest and one empty slot | 43 | 4,504 B | 98.412 / 98.734% |
| fold opposing pairs into one formula | 44 | 4,524 B + 58 weights | 98.456 / 98.766% |
| **rewrite only the 18 fitted latitude curves as sines and cosines** | 63 | 4,904 B | **98.482 / 98.807%** |

Removing rules lost accuracy: two opposing rules often draw a difference neither draws alone. Rewriting the *fitted* curves as sines and cosines of latitude kept the score and halved the total size of the rules (361 → 162 °C), while rewriting the sunlight terms, which are physics, lost 0.015 points. The physics was therefore kept and only the curves were rewritten.

![Latitude waves over the data](figures/weather_latitude_waves.png)

*Figure 20. The sine and cosine waves in latitude over the data they were fitted to: 7 for the whole globe and 11 over land.*

### 6.8 The poles: a pinned wave and a freezing curve

**Polar wave.** Beyond 50°, the band averages of the leftover turn at about 57.5°, 65°, 72.5°, 80° and 90° at both poles, in both datasets. One wave per pole changes direction exactly there. It beat all 40 random placements of the turning points on NCEP and on ERA5. Unseen score: 98.482 → 98.494% (Literature), 98.018 → 98.041% (Physics).

![Polar wave pinned to the peaks](figures/weather_polar_peaks.png)

*Figure 21. The polar wave and the band averages it follows, NCEP and ERA5. It follows the southern bands well and the northern ones only partly.*

**The sea-ice edge.** Walking from each pole to the continents showed the weak spot: in winter the air falls from −5 to −12 °C within 2.5–3.8° of latitude at the ice edge, and the rules took 3.8–4.7°.

![Crossing the sea-ice edge](figures/weather_pole_edge.png)

*Figure 22. Crossing the winter −5 °C line. Left: where the real line and the rules' line lie. Right: air temperature over water by distance from the real line.*

A freezing curve, the mean of an NCEP and an ERA5 fit, corrects the air over water according to the rules' own temperature that day: warmer just above freezing-over, colder once iced. Width of the step, mean of both datasets:

| | Real | Before | With the freezing curve |
|---|---|---|---|
| South | 3.16° | 4.23° | 3.40° |
| North | 3.52° | 4.55° | 4.05° |

### 6.9 The sun equation as the origin of fitted numbers

The two poles need different seasonal waves, although the sun treats them almost alike. The surfaces explain most of the difference: temperature runs 28–35 days behind the sun at 70–85°N, over sea ice, and 8–22 days at 70–85°S, over land ice. One energy equation, the local form of the EBM of §2.1, contains this:

> τ·dT/dt = a + G·Q(t) − T,

where Q is the exact daily sunlight, and a, G and τ follow from a place's yearly mean and yearly wave. The half-year and third-of-a-year waves are then **predictions**. Over sea ice one line is added: the temperature may not rise above 0 °C, since the extra heat melts ice, as in thermodynamic sea-ice models [Ref 32].

![The sun equation against real data](figures/weather_sun_equation.png)

*Figure 23. The sun equation against real data. Its three constants use only the yearly mean and yearly wave of NCEP. Left: the flat "coreless" Antarctic winter appears because the sun is gone; row-mean rms 1.18 °C against 4.48 °C for the yearly wave alone. Right: over Arctic ice the equation overshoots in summer unless the melting limit is added.*

| Half-year wave, amplitude (NCEP / ERA5) | Real | Sun alone | Sun + 0 °C limit |
|---|---|---|---|
| land at 80°S | 6.4 / 4.5 °C | 5.9 / 4.3 °C | — |
| sea at 80°N | 1.8 / 1.4 °C | 3.9 / 3.2 °C | 1.9 / 1.9 °C |

**Adding is not replacing.** Adding this wave on top of all fitted rules gained almost nothing (+0.002 points), because the fitted half-year numbers already contained it. The project lead's suggestion was to stop fitting those numbers and let the function that originated them take their place. The strength the data then ask for is the test of that idea (1 = the equation exactly as derived):

| Strength of the sun's half-year wave over Antarctic land | NCEP | ERA5 |
|---|---|---|
| all fitted numbers kept | 0.83 | 0.39 |
| **redundant ones removed** | **0.94** | **1.04** |

The equation is therefore used unscaled there. In the locked model the half-year numbers fall from 132 to 64 (Literature) and from 96 to 52 (Physics):

| Unseen longitudes, rules only | Literature | Physics | Literature on ERA5 | File (Literature / Physics) |
|---|---|---|---|---|
| polar wave | 98.494% | 98.041% | 98.820% | 4,944 / 4,584 B |
| + freezing curve + sun equation on sea ice | 98.520% | 98.072% | 98.830% | 4,944 / 4,584 B |
| **sun replaces fitted half-year numbers (locked)** | **98.520%** | **98.073%** | **98.828%** | **4,689 / 4,422 B** |

Limits: over freezing sea the equation is about three times too strong for the half-year wave and is scaled to 0.32, and its melting part to 0.67. The Physics set uses only about 0.3 of the sun's half-year wave, because its polar-night rules already carry sunlight. A third-of-a-year wave over Antarctic land is 5.5 times larger than the sun predicts and remains unexplained.

**Next step, tested but not adopted: the yearly wave.** The same idea was applied to the yearly wave, T₁ = G·Q₁/(1 + iωτ), with G and τ given by what the ground is (sea, land, distance inland, ice, height; 16 numbers per model). Fitted separately on the two datasets, the heat memory agrees closely:

| Heat memory τ | NCEP | ERA5 |
|---|---|---|
| base (equatorial sea) | 113 days | 114 days |
| land | −70 | −74 |
| freezing sea | −81 | −82 |

| Locked → sun-driven yearly wave | Literature | Physics | Literature on ERA5 |
|---|---|---|---|
| rules only, unseen longitudes | 98.520 → **98.561%** | 98.073 → **98.141%** | 98.828 → **98.841%** |
| with grid, all data | 99.565 → 99.562% | 99.535 → 99.534% | 99.752 → 99.746% |
| yearly numbers in the file | 132 → 88 | 96 → 60 | 132 → 88 |
| file | 4,689 → 4,530 B | 4,422 → 4,292 B | 4,689 → 4,530 B |

It is not locked yet because it is worse in September (+0.03 to +0.05 °C) and over the sea around Antarctica on ERA5 (1.62 → 1.70 °C), possibly because the ice there is treated as fixed through the year.

### 6.10 Size and speed of the locked model

| Model | File | Load | Query per cell-day | Interpolated point | R² NCEP, rules only, all data (unseen longitudes) | R² NCEP, with grid |
|---|---|---|---|---|---|---|
| Literature, 65 rules (default) | 4,689 B | 130 ms | 19 ns | 62 ns | 98.652% (98.520%) | **99.565%** (rms 0.98 °C) |
| Physics, 47 rules (option) | 4,422 B | 119 ms | 19 ns | 62 ns | 98.190% (98.073%) | 99.535% |

Of the file, 3,600 bytes are the grid and about 1.1 KB the rules. The program also holds 67 fitted or chosen numbers that a fair count must include: 44 for the waves, 6 polar turning points, 14 for the freezing curve and 3 sun strengths, or 268 bytes. The table's times are medians of interleaved runs on a calm machine; on a busy one, loads of 170–250 ms were measured. The sun step takes about 11 ms of each load when timed alone. The yearly phase is read from a 366-entry cos/sin table, and the half-year wave uses the double-angle identities. Older model files still load and reproduce their old output.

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
| + exact solar calendar | 4,922 B | 99.501% | 1.06 °C |
| + box averages | 4,903 B | 99.522% | — |
| + north tilt and southern current | 4,944 B | 99.531% | — |
| + sines in both hemispheres | 4,924 B + 176 B in the program | 99.546% | — |
| + sine/cosine latitude curves and polar wave | 4,944 B + 200 B | 99.549% | 1.00 °C |
| **+ freezing curve, sun equation replaces half-year numbers (locked)** | **4,689 B + 268 B** | **99.565%** | **0.98 °C** |
| Ceiling: exact 2.5° yearly + half-year wave per cell | 52,560 numbers | 99.46% (2-wave form) | — |

![Real and generated temperature fields](figures/weather_real_vs_generated.png)

*Figure 24. Real (NCEP R1) and generated temperature fields for January (top) and July (bottom).*

The gain with the grid looks small because the grid was already filling these patterns in as stored data. Without the grid, on unseen longitudes, the same steps raised the score from 97.404% to 98.520%. That removes 43% of the error variance the rules had left.

| Rules only, all data, rms °C | Before the freezing curve | Locked |
|---|---|---|
| sea north of 60°N | 2.54 | **2.41** |
| sea south of 60°S | 2.50 | **2.34** |
| land north of 60°N | 2.61 | 2.60 |
| Antarctic land | 2.94 | 2.94 |
| land 30–60°N | 2.23 | 2.24 |

**A stricter test: 30° stretches.** The withheld blocks above are 10° wide, and a slow wave can bridge such a gap. The locked 4,689-byte model was therefore refitted three times, each time hiding every third 30° stretch of longitude:

| Locked model, rules only | 10° blocks hidden | 30° stretches hidden (mean of three) |
|---|---|---|
| Literature | 98.520% | 98.179% |
| Physics (4,422 B) | 98.073% | 97.685% |
| Literature on ERA5 | 98.828% | 98.553% |

The rules lose 0.28 to 0.39 points, so part of the 10° score is interpolation between neighbours. Even the 30° figures are slightly flattering, because the wave numbers of §6.6 were read from alternate 10° blocks that overlap the hidden stretches.

### 7.2 An observation operator for NCEP

Map 10's error is concentrated in a band about 800 km wide on both sides of coasts (coast cells: 23.6% of area, rms 1.15 °C). Following the coastal literature review (our internal report [Coastal temperature error correction]), four tests were run against R1's own mask and terrain:

| Test | Fitted strength | Error removed: all / coast / polar coast |
|---|---|---|
| R1 land mask vs ours | 0.05–0.10 | ≤ 1.4% / 1.4% / 3.3%: not the cause |
| R1 terrain height vs ours (lapse) | 3.4 °C/km | 16.6% / 18.6% / 12.7% |
| **Our model truncated to T62** | **1.00 (physics value: 1)** | **28.1% / 36.2% / 35.9%** |

Truncating our field to spherical-harmonic degree 62 reproduces R1's spectral ringing with no fitting (fitted k = 1.00). About a third of the "coastal error" is therefore an artefact of R1's grid, as expected from spectral truncation at R1's T62 resolution [Ref 16]. Gibbs ringing is a general property of truncated spherical-harmonic fields. Applying the operator only at comparison time costs 0 bytes and no game runtime, and raised the score of that version to 99.578%; the locked model reaches **99.616%**. Refitting through the operator gained only a further 0.01–0.016 points. A free refit changed the game field by up to 12 °C, using detail R1 cannot see, so it was rejected.

### 7.3 ERA5 as a second reference

| Locked model, compared against | R² | rms all | coast | polar coast | open sea |
|---|---|---|---|---|---|
| fitted to NCEP, vs NCEP | 99.565% | 0.98 | 1.27 | 1.79 | 0.63 |
| fitted to NCEP, vs ERA5 | 99.176% | 1.36 | 1.52 | 2.39 | 0.82 |
| **fitted to ERA5, vs ERA5** | **99.752%** | **0.74** | **0.97** | **1.21** | **0.39** |
| fitted to ERA5, vs NCEP | 99.016% | 1.48 | 1.71 | 2.68 | 0.94 |
| NCEP rules only, vs NCEP | 98.669% | 1.72 | 2.11 | 2.71 | 1.30 |
| NCEP rules only, vs ERA5 | 98.519% | 1.82 | 2.13 | 2.97 | 1.31 |
| NCEP's own climatology vs ERA5 | 99.101% | 1.42 | 1.60 | 2.61 | 0.84 |

The rules-only rows include the second pass. The first version of the model scored 99.498% and 99.715% on its own references, with coast errors of 1.42 and 1.09 °C.

Swapping rules and grids between the two fits showed that each **grid** is specific to its source, while the **rules** are nearly source-neutral. In the first version, NCEP-fitted rules scored 97.58% on NCEP and 97.51% on ERA5; the locked ones score 98.67% and 98.52%. The two reanalyses disagree with each other at the 99.10% level, so beyond that point a higher score against one mostly means copying it.

### 7.4 Scoring at 0.25°

Against ERA5's 0.25° climatology (1,038,240 points × 365 days):

| rms °C at 0.25° | R² | all | land | sea | coast | polar coast | mountains > 1.5 km |
|---|---|---|---|---|---|---|---|
| NCEP-fitted, no height | 98.734% | 1.69 | 2.71 | 0.81 | 2.08 | 2.93 | 4.66 |
| NCEP-fitted + point height | 99.052% | 1.46 | 2.22 | 0.81 | 1.80 | 2.67 | 3.76 |
| ERA5-fitted, no height | 99.283% | 1.27 | 2.13 | 0.40 | 1.75 | 2.03 | 3.66 |
| **ERA5-fitted + point height (4,689 B)** | **99.611%** | **0.94** | **1.43** | 0.40 | **1.38** | 1.69 | **2.02** |
| perfect 2.5° table (15.3 MB), no height | 99.542% | 1.02 | 1.77 | 0.12 | 1.46 | 1.61 | 3.21 |

At fine scale, the 4.7 KB model with terrain height beats a perfect 2.5° table more than three thousand times larger, because temperature follows terrain that a coarse table cannot see. The table still wins at sea and on polar coasts.

### 7.5 Real weather and persistence

Against actual 2023 days, the locked model scores 96.07%, close to the 96.3% ceiling of §4.3. The persistence test below was run with the first version (96.0%, rms 3.03 °C). Starting from the previous day's observed anomaly and letting it fade back toward the model with one fitted constant (0.78 per day) gives:

| Lead | 1 day | 2 | 3 | 5 | 7 | 15 | 60 |
|---|---|---|---|---|---|---|---|
| R² vs 2023 | 98.41% | 97.25% | 96.79% | 96.44% | 96.30% | 96.19% | 96.04% |
| rms °C | 1.91 | 2.51 | 2.71 | 2.85 | 2.91 | 2.95 | 3.01 |

### 7.6 Warming trend

Fitted on 1979–2012 and tested on unseen 2013–2025, one global slope (+0.164 °C per decade, 4 bytes) reduces the per-cell annual-mean error from 0.749 to 0.671 °C. Six slopes by latitude band and land/sea (+0.08 per decade for tropical sea to +0.50 for polar land, 24 bytes) give 0.662. On 2023 daily weather the score of the first version moves only from 96.00% to 96.10%. 2023 (+0.55 °C) and 2024 (+0.63 °C) ran warmer than the linear trend predicts (+0.29 °C).

### 7.7 Exact solar calendar

The formula's yearly phase was first t = 2π(day − 172)/365, one value per calendar day of the data (29 February is dropped). Against the true solar longitude, that uniform phase is off by up to 2.35 days, mostly because the Earth moves faster near perihelion; a single year sits within 0.3–0.5 days of the 30-year mean. The heat-response physics already used a 365.2422-day year.

| Version | Formula alone | Rules only (scored on alternate blocks, fitted on all) | With grid | After T62 | vs 2023 |
|---|---|---|---|---|---|
| 365-day phase | 93.89% | 97.549% (97.512%) | 99.498% | 99.578% | 96.00% |
| exact calendar, refitted formula and rules | 94.00% | 97.526% (97.485%) | **99.501%** | **99.580%** | 96.00% |

The fitted yearly and half-year waves absorb the timing difference, so the exact calendar gains almost nothing in accuracy. It is kept because it is the correct physics and costs one byte, and the cos/sin table makes it as fast as the old form. This section, the four tests of §7.2, the persistence table of §7.5 and §7.6 describe the first version of the model; the tables of §7.3 and §7.4 were re-measured with the locked one. The later sun equation (§6.9) needs the exact calendar, so keeping it paid off.

---

## 8. Approaches that did not work

Negative results are reported with the same care as positive ones. Unless noted, each was tested on held-out longitudes.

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
| Free north–south / east–west mixing (30 constants) | anisotropic eddy mixing | +0.018 points over the constant-free box average, with grid; not worth 120 B |
| Steady southward drift, or f/H contours, for the southern current | steering by the sea floor | drift matches 76% of the real path; f/H contours r −0.03 to 0.22 |
| Physical causes of the polar leftover: flat ground, distance to open water, real mean winds, frozen sea as land | boundary-layer physics | none reaches 1% |
| Removing the 6 or 20 weakest rules | parsimony | −0.02 / −0.07 points; no faster |
| Separate height for each polar turning point | free fit | no better than random points |
| The north's own turning points | the two poles differ | ±0.001 points after a full refit |
| Coast-jump multiplier | winter coasts too soft | NCEP wants 0.64, ERA5 0.00 |
| Sun's half-year wave *added* to all rules | §6.9 | +0.002 points; replacing worked, adding did not |
| More cosine waves along longitude (15 or 30 terms, cos/sin mλ × cos/sin nφ) | waves 1–5 carry 59% of what the rules miss | +0.23 to +0.45 points with 10° blocks hidden, but −0.07 to +0.01 with 30° stretches hidden and the waves chosen without them: a description of places, not a rule |
| Longitude equations: standing Rossby waves, and air carried downwind, forced by mountains or land/sea | stationary-wave theory [Ref 4] | no better than the same map turned to a wrong longitude |

**What the negative results show together.** The remaining coastal error is real but specific to each coast. A west coast over a cold current and an east coast under a monsoon have opposite errors at the same distance from shore, so their average by distance is small. Every general rule we tried (by distance, cloud, moisture, resolution, link conductance or wind-driven upwelling) averages over coasts and therefore cancels. This matches the stationary-wave limit in the EBM literature [Ref 4, Ref 5].

The irreducible floor against NCEP was also measured directly. NCEP's own climatology, compared with its smooth three-wave seasonal fit, leaves 0.57 °C rms on coasts (0.50 °C with six waves). That is noise in a 30-year mean.

---

## 9. Comparison with other models

The metrics are not identical across families. Climatologies are scored against climatologies, and forecasts against observed weather. The table states the metric for each entry.

| Model | Type | Storage | Coverage | Reported accuracy | Source |
|---|---|---|---|---|---|
| **This work, literature + grid (locked)** | rules + coarse grid | **4.7 KB** + 268 B in the program | global, daily | R² 99.565% vs NCEP (99.616% after T62); 99.752% vs ERA5 at 2.5°; 99.611% vs ERA5 at 0.25° with height | this thesis |
| This work, rules only | physical rules + fitted waves | ~1.4 KB | global, daily | R² 98.52% (NCEP), 98.83% (ERA5), unseen longitudes | this thesis |
| This work, solar formula | closed form | 9 constants | global, daily | R² 93.9% vs NCEP | this thesis |
| Linacre & Geerts formula | empirical (latitude, elevation, distance inland) | a few constants | global, annual mean | ≈ 0.7 K on annual means | [Ref 9] |
| NCEP/NCAR R1 climatology | reanalysis | 15.3 MB at 2.5° daily | global | R² 99.10% vs ERA5 (our measurement) | [Ref 16] |
| ERA5 climatology | reanalysis | 1.5 GB at 0.25° daily | global | reference | [Ref 19] |
| WorldClim 2 | station interpolation | GB-scale grids, 1 km monthly | land only | cross-validation correlation ≥ 0.99 for temperature | [Ref 21] |
| CRU CL 2.0 | station interpolation | 10′ monthly grids | land, excluding Antarctica | (not quantified here) | [Ref 22] |
| EBMs (Budyko/Sellers/North) | zonal-mean physics | a few constants | zonal means | qualitative; no longitude structure | [Ref 1–3] |
| GraphCast | learned forecast | multi-GB weights + current state | global, 0.25°, 6-hourly to 10 days | beats HRES on 90.0% of targets; HRES better for 2 m temperature near poles and over many land areas | [Ref 23] |
| This work (first version) + 1-day persistence | climatology + fade-back | 4.9 KB + 1 constant + previous day | global | R² 98.41% vs 2023 at 1-day lead | this thesis |

**Reading the comparison.** Station-based climatologies and reanalyses reach higher fits by storing their fields, at 10⁴ to 10⁶ times our storage. Among models that store almost nothing, we found none in the literature with reported global daily skill near 98–99%. The closest analogue, Linacre and Geerts's formula, reports about 0.7 K on annual means only. Forecast models solve a different problem, the weather of the next days. The persistence experiment shows that our climatology is a sound base state for that: a single fade constant turns it into a 1-day forecast scoring 98.4% against real 2023 weather.

---

## 10. Discussion

**Where the model stands.** The two reanalyses disagree with each other at 99.10% (rms 1.42 °C). Fitted to either one, the model exceeds that level, so it is now as close to "the truth" as the references can define it at 2.5°. Higher scores against a single reanalysis mostly reproduce that reanalysis's own artefacts, as the NCEP T62 experiment showed.

**Where detail matters.** Detail pays off on land, not in the 2.5° score. With the terrain height at each point, mountain error at 0.25° falls from 3.7 to 2.0 °C. This is the main reason a 4.7 KB model can beat a 15 MB table at fine scale.

**What remains.** Before the grid, coast cells hold 34% of the rules' error on 22% of the area, and the polar regions beyond 60° hold 30% on 14%. Just over half of it (53%) is in the yearly mean, at particular places: the Ross Ice Shelf and the ice on the Weddell side of Antarctica, north-east Greenland, southern China and the sea off Newfoundland are colder than the rules say, and the Persian Gulf and interior Alaska warmer, in both reanalyses. The negative results bound it: no general rule removes more than a few percent of it, because its sign depends on which coast it is. Upstream cooling by western-boundary currents (Kaspi and Schneider [Ref 6]) and orographic stationary waves (Seager et al. [Ref 5]; Held et al. [Ref 4]) are the likely causes. Both are non-local and lie beyond local geometric rules, which is where a small stored grid remains honestly justified.

**Rules versus maps.** The distinction the project lead raised is real but graded. The 7.5° grid is stored correction. The empirical shape fits are regressions. Physics rules with a single constant generalise to unseen longitudes and to a second reanalysis almost unchanged. The source-swap experiment in §7.3 provides the evidence: rules transfer between datasets and grids do not.

**From fitted numbers back to their cause.** The sun equation suggests a practical test for any fitted term. If a physical function is only *added*, the fitted numbers hide it and its strength looks wrong and differs between datasets. If the numbers it should explain are removed, a true cause returns to its theoretical strength in both datasets, as over Antarctica (0.94 and 1.04). Where it does not, as over freezing sea (0.32), the physics is incomplete. The waves around the globe have not passed this test: they remain a fitted description.

**Limitations.**
- All targets are reanalysis climatologies, not station observations.
- The 44 wave numbers and the freezing curve are fitted, and choices such as the number of waves were made while looking at these datasets.
- Daily means only; the day–night swing is not modelled.
- Weather is modelled only by persistence.
- Timings were measured on a shared CPU and vary by up to a factor of two.

---

## 11. Conclusion

A global daily temperature climatology can largely be computed rather than stored, to the level at which two independent reanalyses disagree, using a 4,689-byte file and 268 bytes of constants. A nine-constant solar formula supplies 93.9%. Sixty-five rules, including an energy-balance diffusion coastline with a single constant, waves around the globe and a sun-driven energy equation, bring the rules-only score to 98.5% (NCEP) and 98.8% (ERA5) on unseen 10° blocks of longitude, and to 98.2% and 98.6% when whole 30° stretches are hidden. A 3.6 KB grid closes the rest to 99.57% and 99.75%.

Three lessons generalise beyond this model. Correction maps, denoised by cell class and never stored, are an efficient way to discover rules and to recognise when the discovery is exhausted. Overlapping rules are better rewritten than removed. And a fitted number should be replaced by the function that originated it, not joined by it: done this way, the sun equation halved the half-year numbers at no loss on unseen longitudes, and returned to its theoretical strength over Antarctica. The first test on the yearly wave points the same way. What remains sits at particular coasts and polar places, where no general rule tested here moved the error by more than a few percent.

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

[Ref 29] Bakun, A. (1990). Global climate change and intensification of coastal ocean upwelling. *Science*, 247(4939), 198–201. https://doi.org/10.1126/science.247.4939.198 (PDF: https://swfsc-publications.fisheries.noaa.gov/publications/CR/1990/9003.PDF)

[Ref 30] van Loon, H. (1967). The half-yearly oscillations in middle and high southern latitudes and the coreless winter. *Journal of the Atmospheric Sciences*, 24, 472–486.

[Ref 31] Freeman, N. M., & Lovenduski, N. S. (2016). Mapping the Antarctic Polar Front: weekly realizations from 2002 to 2014. *Earth System Science Data*, 8, 191–198. https://doi.org/10.5194/essd-8-191-2016

[Ref 32] Semtner, A. J. (1976). A model for the thermodynamic growth of sea ice in numerical investigations of climate. *Journal of Physical Oceanography*, 6(3), 379–389.

[Ref 33] Jones, P. W. (1999). First- and second-order conservative remapping schemes for grids in spherical coordinates. *Monthly Weather Review*, 127(9), 2204–2210. https://doi.org/10.1175/1520-0493(1999)127<2204:FASOCR>2.0.CO;2

Internal reports (available on request): *Overlooked climate temperature rules* (2026); *Coastal temperature error correction* (2026).
