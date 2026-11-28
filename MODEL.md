# Model description: steady-state PM10 dispersion from wind-eroded fields

This document describes every sub-model in `aq_model.py` and how they fit together. It aims to be detailed enough to rebuild a model that gives near-identical numbers. Numbers in brackets, like (1), refer to `SOURCES.md`. Units are SI throughout: metres, seconds, grams. Concentrations are computed in g/m³ and displayed in µg/m³.

---

## 1. What the model computes

For any receptor point (x, y) at ground level, the model estimates the **long-term average PM10 concentration**. It splits that concentration into **three particle-size bins**: 1–2.5 µm, 2.5–5 µm and 5–10 µm. Sources are of two kinds:

- **Field (area) emitters:** circular patches of erodible ground, such as tailings, that emit dust at a rate depending on wind speed.
- **Point emitters:** sources with a fixed emission rate in g/s.

The answer is an average over wind direction, weighted by a user-supplied wind-direction distribution. Wind speed is either one value or a distribution of (speed, frequency) pairs, averaged exactly by collapsing it to one effective speed per source type (§3). The model is steady-state. It has no time dimension, no terrain and no chemistry, and it assumes neutral atmospheric stability.

The calculation chains seven sub-models:

```
wind speed(s) ──► effective U per source type ──► emission flux F(U) ──► PM10 flux ──► split into size bins
                                                          │
wind direction distribution ──► weighting of each upwind direction
                                                          │
distance travelled x ──► mixing height H(x) ──► dilution (box model)
                     └─► settling loss per bin (source depletion)
                                                          │
                     sum over sources, directions, bins ──► C_bin(x, y), C_total(x, y)
                                                          │
                     adaptive grid ──► 2-D maps (total, and per bin)
```

---

## 2. Coordinate and direction conventions

- The plane is Cartesian, with x and y in metres.
- Angles are in degrees, measured counter-clockwise from the +x axis, the same as `atan2(dy, dx)`.
- A **direction θ always means the direction the wind comes from**, as seen from the receptor. Equivalently, it is the direction from the receptor towards an upwind source. A ray cast from the receptor at angle θ therefore points upwind, and anything on that ray is carried towards the receptor when the wind blows from θ.
- The point emitter uses the same convention: θ = atan2(y_source − y_receptor, x_source − x_receptor).

---

## 3. Wind-direction distribution

**Input.** A list `windDist` of N non-negative numbers, for any N. Entry i is the relative frequency of wind from angle θ_i = i · 360/N degrees. Entry 0 is wind from +x.

**Normalisation.** When the simulator is built, the list is divided by its sum so the entries add to 1. If they sum to zero, every entry becomes 1/N, a uniform distribution.

**Interpolation.** For an arbitrary angle θ, the occurrence g(θ) is interpolated linearly between the two neighbouring entries, wrapping around the circle:

```
θ ← θ mod 360
spacing = 360 / N
i = floor(θ / spacing) mod N,   j = (i + 1) mod N
w = (θ mod spacing) / spacing
g(θ) = windDist[i]·(1 − w) + windDist[j]·w
```

**Turning occurrence into a probability density.** The interpolated curve is piecewise linear, so its integral over the full circle in radians is Σ windDist · (2π/N) = 2π/N, because the entries sum to 1. The probability density per radian is therefore

```
p(θ) = g(θ) · N / (2π)          [1/rad], with ∫ p dθ = 1
```

The point emitter uses p(θ) directly. Area emitters use g(θ) as weights in a discrete average, described in §9.

**Wind speed.** Either one value, `windSpeedAvg` (U) in m/s, or a distribution given as a list of (speed, frequency) pairs, for example a met-station histogram. Speeds are measured at `windHeight` (10 m by default). The speed distribution is the same for every direction.

**Collapsing the speed distribution to one effective speed.** Emission is nonlinear in U, so the mean of Uⁿ is not (mean U)ⁿ (18)(19). Every source's concentration is a power of U:
- Field: emission c·Uⁿ, diluted by 1/U, so C ∝ U^(n−1).
- Point: C ∝ 1/U.

The distribution-averaged concentration is therefore exact if each source uses the **power mean of the matching order**:

```
U_eff(m) = ( Σ w_k · U_k^m )^(1/m)        w_k = normalised frequencies
           m = n − 1 for field emitters (1.1 for n = 2.1), m = −1 for point emitters (harmonic mean)
           m = 0 → geometric mean, exp(Σ w_k ln U_k)
```

That speed is then passed to the emitter in place of U. Speeds below `minWindSpeed` (default 1 m/s) are raised to it, because the box model and the neutral-stability spread both break down in calm air (this is an assumption). The settling factor also depends on U, but only by a few percent, so it uses the same U_eff; that is the only approximation.

For example, take the distribution [(2, 0.2), (5, 0.3), (8, 0.25), (11, 0.15), (15, 0.1)] m/s, whose mean is 7.05 m/s:
- **Field sources:** U_eff = 7.16 m/s, so using the plain mean is off by only ~2%.
- **Point sources:** U_eff = 4.73 m/s, so using the plain mean under-predicts by ~33%.

Checked against running every speed separately and weighting the results, the power-mean results agree to within 0.1%.

---

## 4. Emission sub-model (field emitters)

**Total eroded mass flux.** This is a power law in wind speed, from wind-tunnel data on water-sprayed copper tailings (11):

```
F(U) = c · U^n          [g m⁻² s⁻¹]
```

- n = 2.1. The data give 0.90 g m⁻² min⁻¹ at 4.5 m/s and 4.80 at 10 m/s. Fitting a power law through those two points gives n = 2.10 and a coefficient of 0.038 g m⁻² min⁻¹ (m/s)^-2.1, rounded to 0.04.
- The coefficient c is in per-second units: 0.04/60 ≈ 6.67×10⁻⁴. The demo uses this value.
- Wind-tunnel results for other surface treatments, which could replace (c, n), are: CaCl₂ ≈ 0.02·U^1.65, PAM ≈ 0.003·U^2.4 and the "optimized" mix ≈ 0.02·U^1.65 (all per minute).

**PM10 fraction.** A constant fraction of the eroded mass is taken to be PM10:

```
F_PM10 = f_PM10 · F(U),     f_PM10 = pm10Fraction, an input to each field (default 0.1)
```

The default of 0.1 comes from field measurements on silt loam, where PM10 was 5–12% of soil loss (20). Fine tailings are probably higher: in (14), 48% of the bulk material was below 10 µm. The fraction does not depend on wind speed. This follows from the finding that the size distribution of emitted dust is roughly independent of wind speed (13), which the wind-tunnel results in (14) also support.

**Point emitters** skip this sub-model. They have a fixed rate Q [g/s] and a PM10 fraction, `pm10Fraction`, which defaults to 1.

---

## 5. Particle-size bins

PM10 is split into three bins. Each bin has a fixed mass fraction and one representative aerodynamic diameter. The PM2.5 share comes from the AP-42 13.2.5 wind-erosion multipliers (22): k(<2.5 µm)/k(<10 µm) = 0.075/0.5 = 0.15. Section 13.2.5 has no 5 µm cut, so the 2.5–5 / 5–10 µm split uses the AP-42 13.2.4 multipliers (5), which give the same 15% for PM2.5:

| cut size (aerodynamic) | k |
|---|---|
| < 2.5 µm | 0.053 |
| < 5 µm | 0.20 |
| < 10 µm | 0.35 |

Dividing each step by k(<10 µm) gives each bin's share of PM10:

| bin | mass fraction of PM10 | edges | representative diameter (geometric mean of edges) |
|---|---|---|---|
| PM1–2.5 | 0.053/0.35 = **0.15** | 1–2.5 µm* | √(1·2.5) = **1.6 µm** |
| PM2.5–5 | (0.20−0.053)/0.35 = **0.42** | 2.5–5 µm | √(2.5·5) = **3.5 µm** |
| PM5–10 | (0.35−0.20)/0.35 = **0.43** | 5–10 µm | √(5·10) = **7.1 µm** |

\*The 1 µm lower edge is an assumption, made only so a geometric mean can be taken.

- **Normalisation:** the fractions are divided by their sum, so any user-supplied bins also sum to 1.
- **Same split everywhere:** every source emits with the same split.
- **How the split changes downwind:** it changes only through size-dependent settling (§7).
- **Uncertainty:** the split is the least certain input. Tailings wind-tunnel data (14) give PM2.5/PM10 ratios of about 0.25–1 depending on surface condition, against 0.15 here.

**Why the diameters are aerodynamic.** Aerodynamic diameter is defined as the diameter of a unit-density sphere (1000 kg/m³) with the same settling velocity (7). AP-42 sizes and PM10/PM2.5 cut-offs are aerodynamic, so the settling calculation uses **ρ_p = 1000 kg/m³**, not the mineral density. Using 2650 kg/m³ with these diameters would overstate settling by a factor of 2.65.

---

## 6. Settling velocity

Each bin's terminal velocity comes from Stokes' law with the Cunningham slip correction (6)(7):

```
Kn = 2λ / d
C_c = 1 + Kn · (1.257 + 0.4 · exp(−1.1 / Kn))
v_s = ρ_p · d² · g · C_c / (18 μ)
```

Constants: λ = 0.068 µm (mean free path of air) and μ = 1.81×10⁻⁵ Pa·s (air viscosity), both for air near 20 °C at sea level, and g = 9.81 m/s². λ and μ are inputs (`meanFreePath`, `airViscosity`), because they change with temperature and altitude.

The deposition velocity per bin is v_d = v_s + v_extra, where v_extra (`surfaceDepositionVelocity`) is an optional size-independent term for impaction and diffusion onto surfaces. It defaults to 0, so by default only gravitational settling removes dust.

Reference values (ρ_p = 1000 kg/m³):

| bin | d | v_d |
|---|---|---|
| PM1–2.5 | 1.6 µm | 8.5×10⁻⁵ m/s (0.009 cm/s) |
| PM2.5–5 | 3.5 µm | 3.9×10⁻⁴ m/s (0.039 cm/s) |
| PM5–10 | 7.1 µm | 1.55×10⁻³ m/s (0.155 cm/s) |

---

## 7. Vertical mixing sub-model: effective height H(x)

The vertical mixing model turns "distance travelled" into "how deep a layer the dust is spread through". It has four steps.

### 7.1 Friction velocity from the log wind law (3)(14)

```
u* = κ · U / ln(z_ref / z0),     κ = 0.4, z_ref = windHeight = 10 m, z0 = roughnessLength = 0.005 m
```

### 7.2 Vertical turbulence (3)

In a neutral surface layer, the standard deviation of vertical wind velocity is

```
σ_w = 1.25 · u*
```

### 7.3 Plume growth: Taylor's short-time limit (2)

For travel times shorter than the Lagrangian time scale, the vertical spread grows linearly with travel time, σ_z = σ_w · t. Travel time is t = x/U, so

```
σ_z growth rate  b = σ_w / U = 1.25 · κ / ln(z_ref / z0)
```

Wind speed cancels out. The growth rate depends only on roughness: with the defaults, **b = 0.0658 m per metre**.

**Initial spread.** Dust is not released from a mathematical point; it starts spread over a height σ_z0 (`initialSigmaZ`, default 1 m). For a volume source, ISC3 sets this to release height / 2.15 (1). It is added using the ISC3 "virtual source" idea: the plume is treated as if it had already travelled the distance needed to reach σ_z0. With linear growth this is a straight sum:

```
σ_z(x) = σ_z0 + b · x
```

### 7.4 From σ_z to a box height (1)

For a Gaussian plume from a ground-level source, with full reflection at the ground, the ground-level concentration downwind of a line source of strength q (g m⁻¹ s⁻¹) is

```
C(x, z=0) = 2 q / (√(2π) · σ_z · U) = q / (U · √(π/2) · σ_z)
```

That is the same as a well-mixed box of height √(π/2) · σ_z. Once the plume reaches the top of the boundary layer it cannot grow further and becomes well mixed, so

```
H(x) = min( √(π/2) · (σ_z0 + b·x),  H_mix ),     H_mix = mixingHeight = 1000 m by default. Typical values are under 200 m at night, about 1 km mid-morning and about 2.5 km on summer afternoons (21).
```

The cap is reached at

```
x_cap = max(0, (H_mix / √(π/2) − σ_z0) / b)  ≈ 12.1 km with the defaults
```

Reference values with the defaults:

| x | 0 | 10 m | 100 m | 1 km | 5 km | 10 km | ≥ 12.1 km |
|---|---|---|---|---|---|---|---|
| H(x) | 1.25 m | 2.1 m | 9.5 m | 84 m | 413 m | 826 m | 1000 m |

**Validity.**
- **Neutral stability only.** This is justified for winds above about 6 m/s, which are classed as neutral regardless of insolation (4). In light winds, especially at night, the model over-spreads.
- **Over-spreading at mid range.** Taylor's linear regime over-states spread beyond the Lagrangian time scale, where real growth is closer to √t. Between about 1 and 12 km the plume is deeper than it should be, so concentrations there are biased low. For comparison, the empirical Briggs class-D curve gives H ≈ 130 m at 5 km and 190 m at 10 km. Beyond x_cap both approaches are bounded by H_mix.

---

## 8. Settling loss: source-depletion sub-model (1)

Dust settling out on the way to the receptor is removed from the plume by depleting the source. This is the ISC3 source-depletion approach.

**Derivation.** Take a column of PM moving downwind at speed U, carrying q (g m⁻¹ s⁻¹) per unit crosswind width, well mixed through height H(x). Its ground-level concentration is C = q/(U·H). Deposition removes mass at v_d·C per unit area, so

Over a downwind step dx, the strip of ground under the column (width 1, length dx) removes v_d · C · dx per second:

```
dq = − v_d · C · dx = − v_d · q / (U · H(x)) · dx
⇒ q(x) = q(0) · exp( −(v_d / U) · I(x) ),     I(x) = ∫₀ˣ dx' / H(x')
```

**Closed form of I(x).** With the linear-then-capped H(x) from §7, I(x) can be written exactly. Let k = √(π/2):

```
for x ≤ x_cap:   I(x) = ln(1 + b·x / σ_z0) / (k·b)
for x > x_cap:   I(x) = I(x_cap) + (x − x_cap) / H_mix
```

I(x) does not depend on wind speed or particle size, so one evaluation serves all bins.

**Per-bin depletion factor.** For each bin i, the model returns the bin's mass fraction times the fraction of that bin still airborne:

```
D_i(x) = φ_i · exp( −(v_d,i / U) · I(x) )        (φ_i = bin mass fraction from §5)
```

D_i already includes the bin split, so Σ_i D_i is the total PM10 fraction remaining. If settling is switched off (`settling=False`), D_i = φ_i.

**Half-life once well mixed.** Beyond x_cap, the loss is plain exponential decay with half-life ln2 · H_mix / v_d (7), or a half-distance of U times that. With the defaults at U = 11 m/s:

| bin | half-life | half-distance |
|---|---|---|
| PM1–2.5 | ≈ 2260 h | ≈ 89 000 km |
| PM2.5–5 | ≈ 500 h | ≈ 20 000 km |
| PM5–10 | ≈ 124 h | ≈ 4 900 km |

Most removal happens near the source, where the plume is thin. The fraction of each bin remaining is:

| x | PM1–2.5 | PM2.5–5 | PM5–10 |
|---|---|---|---|
| 100 m | 0.9998 | 0.9991 | 0.9965 |
| 1 km | 0.9996 | 0.9982 | 0.9928 |
| 10 km | 0.9994 | 0.9972 | 0.9889 |
| 50 km | 0.9991 | 0.9958 | 0.9833 |

So with settling as the only removal process, the size mix barely changes over tens of kilometres. Reported lifetimes range from minutes to hours for coarse PM (8) to weeks for particles under 20 µm (14). Long-range transport of coarse dust is observed to exceed settling-only predictions (9). A non-zero v_extra, ideally size-dependent (10), is the lever for faster removal.

---

## 9. Field (area) emitter: combining emission, dilution and depletion

A field is a circle with centre (x_f, y_f) and radius R. It is treated as a set of rays, one per sampled wind direction.

### 9.1 Ray–circle intersection

From the receptor P, cast a ray in direction θ with unit vector **d** = (cos θ, sin θ). Solve |P + t·**d** − centre|² = R² for t:

```
b' = 2 d·(P − centre),   c' = |P − centre|² − R²,   Δ = b'² − 4c'
if Δ < 0: no intersection
t1, t2 = (−b' ∓ √Δ) / 2
s_start = max(t1, 0),   s_end = max(s_start, max(t2, 0))
```

The interval [s_start, s_end] is the part of the upwind ray that lies over the field. Distances are measured from the receptor. If the receptor is inside the field, s_start = 0. If the field is entirely behind the receptor (downwind), the interval has zero length. Zero length means no contribution: every bin gets 0.

### 9.2 Integration along the ray

The fetch length L = s_end − s_start is cut into M equal slices (`integrationSteps`, default 32), with midpoints s_k and width Δs = L/M. Each slice emits F_PM10 · Δs per unit crosswind width per second. That mass is diluted into a box of height H(s_k) moving at U and depleted over the travel distance s_k:

```
C_i(θ) = Σ_k  F_PM10 · Δs / (U · H(s_k)) · D_i(s_k)          (one value per bin i)
```

This is the box model C = F·x / (U·H) generalised to a height and a depletion factor that both vary along the fetch. Rays have no crosswind dimension: within one direction, the source is treated as uniform and infinitely wide across the wind. Lateral spread comes only from averaging over wind directions.

### 9.3 Averaging over directions

The receptor samples K directions evenly, θ_j = j·360/K (`sampleDirections`; the demo uses 180). Directions with g(θ_j) = 0 are skipped, which saves time but does not change the result. For each bin, the area-source concentration is the occurrence-weighted mean:

```
C_i,area = Σ_j g(θ_j) · Σ_fields C_i(θ_j)  /  Σ_j g(θ_j)
```

With evenly spaced θ_j, this is a discrete version of ∫ p(θ) C_i(θ) dθ.

### 9.4 Check against the original box-model calculation

Take the 1 m × 1 m tailings plot from the project notes: U = 11 m/s, F = 0.04/60 · 11^2.1, f_PM10 = 0.25, giving F_PM10 = 0.0256 g m⁻² s⁻¹. The original constant-height box with H = 1 m gives 2330 µg/m³ at the downwind edge. The current model, with H growing from 1.25 m and integrated along the 1 m fetch, gives about 1800 µg/m³ (270 / 756 / 774 µg/m³ in the three bins). The notes report a measured value of roughly half the original estimate, so the current model is somewhat closer. With the new default f_PM10 = 0.1, the same plot gives about 720 µg/m³. That is below the measured value (roughly 1100 µg/m³) by about the same factor that 0.25 was above it, which suggests a value between the two for these tailings.

---

## 10. Point emitter

A point source at (x_s, y_s) emits Q [g/s] with PM10 fraction f. The receptor is at distance r = max(|P − S|, r_min), with r_min = 0.5 m to avoid a singularity, and in direction θ from the receptor towards the source.

Emitted mass is shared among directions according to the wind-direction density p(θ) from §3. The mass going into one radian of direction spreads over an arc of length r (per radian), a height H(r), and moves at U:

```
C_i,point = D_i(r) · Q · f · p(θ) / (U · r · H(r))
```

Because p(θ) already carries the direction weighting, point emitters are evaluated once per receptor, outside the direction loop. Lateral spread is again represented only by the wind-direction distribution. With a narrow or single-spike distribution, the plume becomes very narrow, and its width depends on the resolution of `windDist`.

---

## 11. Combining everything at one receptor

```
C_i(P) = C_i,area(P) + Σ_point C_i,point(P)      for each bin i
C_total(P) = Σ_i C_i(P)
```

All quantities are kept per bin until the end. If you sum the bins at any stage, you get exactly the result of a model run on total PM10 with a mass-weighted depletion factor. The mass distribution at a receptor is C_i / C_total.

---

## 12. Grid evaluation and adaptive refinement

### 12.1 Grid geometry

- The grid is W × H pixels (`width`, `height`), with resolution `pixelsPerMeter` (ppm).
- The grid centre is the arithmetic mean of all emitter positions.
- Pixel (i, j) has its centre at the following position, where (c_x, c_y) is that grid centre:

```
x = (i + 0.5 − W/2) / ppm + c_x
y = (j + 0.5 − H/2) / ppm + c_y
```

### 12.2 Adaptive sampling

Most of the map is smooth, so the receptor model is evaluated only where it is needed:

1. **Coarse pass.** Tile the grid with square blocks of side `startRoughness` pixels; blocks at the edges are clipped. Evaluate the receptor model at each block's centre pixel, ((i0+i1−1)//2, (j0+j1−1)//2). Fill the whole block with that value: the total goes into `AQarr`, and the per-bin vector goes into `binArr`.
2. **Test each block** larger than one pixel. Collect its comparison values:
   - **Neighbours:** the current `AQarr` values in the one-pixel strips just outside the block, on each side that exists.
   - **Corners:** fresh evaluations at the block's four corner pixels, which catch features that clip a corner but miss the centre.
3. **Relative difference.** Compute rel = |n − v| / max(|n|, |v|, 10⁻³⁰) for every comparison value n, where v is the block's own value. Relative differences keep the test meaningful across orders of magnitude.
4. **Split.** If max(rel) > `threshold`, split the block into sub-blocks of half the side, (s // 2, minimum 1).
5. **Repeat.** Repeat steps 1–4 on the new blocks until none are left to split. Each new level overwrites its region with its own centre values.
6. **Cache.** Each pixel's per-bin result is evaluated once per run and cached, so corners and centres are never recomputed. `samplesTaken` records the number of evaluations.

The refinement looks only at total PM10. Bin fractions vary smoothly and are copied from the same centre evaluation into `binArr`. Setting `optimize=False` evaluates every pixel, the same as a start block size of 1.

The demo settings are 100 × 100 pixels at 0.4 px/m (a 250 m square), `startRoughness` 32, `threshold` 0.1, and 180 directions.

### 12.3 Outputs

- `AQarr[i, j]`: total PM10 at each pixel, g/m³.
- `binArr[i, j, :]`: per-bin concentrations, g/m³.
- `getBinDistribution(i, j)`: per-bin mass fractions, which sum to 1.
- `visualize()`: plots `AQarr` × 10⁶ in µg/m³ with a logarithmic colour scale (minimum max(1, min value), "hot" colour map). It outlines fields as green circles, marks point sources with cyan triangles, and gives the roughness length and settling setting in the title.

---

## 13. Assumptions and limitations

1. **Steady state.** The model has no time dependence, emissions do not run out, and crusts do not form or break. In wind-tunnel tests, tailings emissions are strongly limited by supply and decline over time; dried slurry crusts emit very little (15).
2. **Wind speed and direction are independent.** One speed distribution applies to all directions. If strong winds mostly come from one direction, give each direction its own distribution; the same power-mean formula then applies per direction. The emission law has no threshold speed. If one is added, the power mean is no longer exact, but a weighted sum over the speed bins still is.
3. **Neutral stability,** with the linear (short-time) Taylor regime up to the mixing-height cap (§7).
4. **No explicit crosswind dispersion.** Lateral spreading comes only from the wind-direction distribution.
5. **Fixed size split and PM10 fraction** at all wind speeds. Both should be set per site. The default PM10 fraction (0.1) is for agricultural silt loam (20).
6. **Settling-only removal by default.** This is a lower bound on deposition.
7. **Flat terrain at ground level,** with all sources and receptors at z = 0, uniform roughness, and a single mixing height.
8. **No background concentration and no re-suspension** of deposited dust.
9. **Emission law range.** The emission law was measured at 4.5–10 m/s on sprayed copper tailings (11). Using it at other speeds or on other materials is an extrapolation.

---

## 14. Parameter summary

| parameter | symbol | default | where used |
|---|---|---|---|
| wind speed, or (speed, frequency) pairs | U | 11 m/s (demo) | emission, transport, depletion, via U_eff |
| wind measurement height | z_ref | 10 m | log law |
| roughness length | z0 | 0.005 m (assumed, bare tailings) | spread rate |
| von Kármán constant | κ | 0.4 | log law |
| σ_w / u* | — | 1.25 | spread rate |
| initial vertical spread | σ_z0 | 1 m | σ_z(x) |
| mixing height | H_mix | 1000 m, input (night < 200 m, afternoon ~2.5 km) | cap on H |
| emission coefficient | c | 0.04/60 g m⁻² s⁻¹ (m/s)^-n | F(U) |
| emission exponent | n | 2.1 | F(U) |
| PM10 fraction (fields) | f_PM10 | 0.1, input per field | F_PM10 |
| PM10 fraction (points) | f | 1.0 | point emitter |
| bin fractions | φ_i | 0.15 / 0.42 / 0.43 | split, depletion |
| bin diameters (aerodynamic) | d_i | 1.6 / 3.5 / 7.1 µm | settling |
| particle density | ρ_p | 1000 kg/m³ (aerodynamic) | settling |
| air viscosity | μ | 1.81×10⁻⁵ Pa·s, input | settling |
| mean free path | λ | 0.068 µm, input | slip correction |
| minimum (calm) wind speed | — | 1 m/s, input | U_eff |
| extra deposition velocity | v_extra | 0 m/s | depletion |
| slices along each ray | M | 32 | field integration |
| directions sampled | K | 180 (demo) | direction average |
| minimum point-source distance | r_min | 0.5 m | point emitter |
| refinement threshold | — | 0.01 relative (demo uses 0.1) | adaptive grid |
| starting block size | — | 32 px (demo) | adaptive grid |
