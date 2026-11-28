# Sources for aq_model.py

Numbers match the `##(n)` tags in the code comments. "Used for" says where each source appears in the code.

## Vertical mixing

**(1) U.S. EPA (1995). *User's Guide for the Industrial Source Complex (ISC3) Dispersion Models, Vol. II: Description of Model Algorithms*. EPA-454/B-95-003b.**
https://webarchive.library.unt.edu/eot2008/20081110141810/http:/www.epa.gov/scram001/userg/regmod/isc3v2.pdf
Used for:
- The ground-level Gaussian plume relation that turns sigma_z into a box height, H = sqrt(pi/2) · sigma_z (`effectiveHeight`).
- The initial vertical spread of a volume source, release height / 2.15 (`initialSigmaZ`).
- The "virtual source" treatment of that initial spread (`sigmaZ`).
- The source-depletion method for dry deposition, Section 1.3 (`invHIntegral`, `depletionFactor`).

**(2) Taylor, G.I. (1921). Diffusion by continuous movements. *Proceedings of the London Mathematical Society* s2-20(1), 196–212.**
Used for: the short-time limit of Taylor's dispersion theory. Spread grows linearly with travel time, sigma_z = sigma_w · t = (sigma_w / u) · x (`spreadRate`, `sigmaZ`). This limit holds for travel times shorter than the Lagrangian time scale. At longer times, real spread grows more slowly (about as the square root of time), so the model's plume deepens faster than it should. Past about 12 km, the mixing-height cap takes over in both cases.

**(3) Panofsky, H.A. & Dutton, J.A. (1984). *Atmospheric Turbulence: Models and Methods for Engineering Applications*. Wiley.**
Used for: the logarithmic wind profile, u* = k·u / ln(z/z0) with k = 0.4, and the neutral surface-layer relation sigma_w ≈ 1.25·u* (`VON_KARMAN`, `SIGMA_W_OVER_USTAR`, `spreadRate`).

**(4) Pasquill–Gifford stability classes: lecture notes, University of Leeds.**
https://homepages.see.leeds.ac.uk/~lecrrb/dispersion/index5.html
Used for: the justification for modelling neutral conditions only. Winds above about 6 m/s give neutral stability (class D) whatever the sun or cloud cover.

## Particle size bins and settling

**(5) U.S. EPA. AP-42, Section 13.2.4: *Aggregate Handling and Storage Piles* (draft).**
https://gaftp.epa.gov/ap42/ch13/s024/draft/d13s0204.pdf
Used for: the particle size multipliers k (<2.5 µm 0.053, <5 µm 0.20, <10 µm 0.35), which give the 42% / 43% split between the 2.5–5 and 5–10 µm bins (`DEFAULT_PM10_BINS`). This section covers aggregate handling, not wind erosion, so the PM2.5 share comes from (22) instead. Both give 15%. AP-42 sizes are aerodynamic diameters, which is why `particleDensity` defaults to 1000 kg/m³. The 1 µm lower edge of the first bin is an assumption made only to pick a representative diameter; it does not come from (5).

**(6) FLEXPART Lagrangian dispersion model, `partdep.f90` (particle dry deposition routine).**
https://www.flexpart.eu/browser/trunk/src/partdep.f90
Used for: Stokes settling, and deposition velocities weighted by mass fraction over the size bins (`settlingVelocity`, `depletionFactor`).

**(7) Seinfeld, J.H. & Pandis, S.N. (2016). *Atmospheric Chemistry and Physics: From Air Pollution to Climate Change*, 3rd ed., Wiley. Chapter 9.**
Used for: Stokes settling velocity with the Cunningham slip correction (`settlingVelocity`); aerodynamic diameter defined as a unit-density sphere (`particleDensity`); the settling half-life in a well-mixed layer, ln(2)·H / v_settling (the demo printout).

## Residence time caveats

**(8) Araújo, J.A. & Nel, A.E. (2009). Particulate matter and atherosclerosis: role of particle size, composition and oxidative stress. *Particle and Fibre Toxicology* 6:24. Table 1 (reproduces an EPA table).**
https://particleandfibretoxicology.biomedcentral.com/articles/10.1186/1743-8977-6-24/tables/1
Used for: the conventional residence time of coarse PM ("minutes to hours"). This is a comparison point, not a model input.

**(9) Méndez Harper, J. et al. (2022). *PNAS Nexus*. doi:10.1093/pnasnexus/pgac220**
https://doi.org/10.1093/pnasnexus/pgac220
Used for: the caveat that observed long-range transport of coarse dust exceeds what settling alone predicts. It is not a model input.

## Emission

**(11) Zhao, J.-K., Wang, W.-S., Long, K., Wei, Z.-A. & Zhang, R.-J. (2025). PAM and CaCl₂ in tailings dust suppression: Key properties evaluation and response surface optimization. *Results in Engineering* 28, 107075.**
https://doi.org/10.1016/j.rineng.2025.107075
Used for: the emission law for water-sprayed copper tailings at 5 L/m² (`emissionExponent`, `emmissionConst`). The paper reports losses of 0.90 g/(m²·min) at 4.5 m/s and 4.80 at 10 m/s. A power law through those two points gives F = 0.038·U^2.10, which matches the 0.04·U^2.1 used here.

**(12) Source of the 25% PM10 fraction for mine tailings (project notes).** *Not identified.* None of the three uploaded papers reports it, so it is no longer the default. (20) replaced it.

**(20) Sharratt, B.S. Fugitive dust from agricultural land affecting air quality within the Columbia Plateau, USA. *WIT Transactions on Ecology and the Environment* 116, 281–289.**
https://www.witpress.com/elibrary/wit-transactions-on-ecology-and-the-environment/116/19656
Used for: the default `pm10Fraction = 0.1`. In field measurements of high-wind events on silt loam, PM10 was 5–12% of soil loss. Fine tailings are likely higher (in (14), 48% of the bulk material was below 10 µm), so this is a site-specific input.

## Mixing height

**(21) Rao, S.T., Ku, J.Y., Berman, S., Zhang, K. & Mao, H. (2003). Summertime characteristics of the atmospheric boundary layer and relationships to ozone levels over the eastern United States. *Pure and Applied Geophysics* 160(1), 21–55.**
https://doi.org/10.1007/s00024-003-8764-9
Used for: typical values of `mixingHeight`. Over the eastern US in summer, mixing heights averaged under 200 m at night, rose to about 1 km by mid-morning and reached about 2.5 km in the afternoon. The 1000 m default is a daytime value. Use local data where possible.

**(22) U.S. EPA. AP-42, Section 13.2.5: *Industrial Wind Erosion* (11/06).**
https://gaftp.epa.gov/ap42/ch13/s025/draft/d13s0205.pdf
Used for: the PM2.5 share of PM10 from wind erosion. The aerodynamic size multipliers are 30 µm 1.0, <15 µm 0.6, <10 µm 0.5 and <2.5 µm 0.075, so PM2.5/PM10 = 0.15.

## Size distribution of emitted dust

**(13) Kok, J.F. (2011). A scaling theory for the size distribution of emitted dust aerosols suggests climate models underestimate the size of the global dust cycle. *PNAS* 108(3), 1016–1021. doi:10.1073/pnas.1014798108**
Used for: the finding that the size distribution of emitted dust is roughly independent of wind speed. That justifies one fixed bin split at all wind speeds.

**(14) Haynes, M. & Fanni, R. (2025). Development of a laboratory wind tunnel to test tailings erosion mechanisms. In *Mine Closure 2025* (S. Knutsson, A.B. Fourie & M. Tibbett, eds.), Australian Centre for Geomechanics, Perth. doi:10.36487/ACG_repo/2515_90**
Used for:
- **Log wind law:** they relate 10 m wind speed to u* with the log law (their Eq. 4). The model does the same to get `spreadRate`.
- **Size of suspended dust:** TSP and PM10 fluxes were similar, so little suspended dust was larger than 10 µm. The text says most of it was 2.5–10 µm. This supports modelling PM10 only and weighting the coarse bins heavily.
- **Uncertain bin split:** the PM2.5/PM10 ratio of their fitted flux curves varies by surface condition, from about 0.25 (dry degraded surface) to about 1 (continuous surfaces). This is read from their Figs. 5–8, so the AP-42 split is the most uncertain input.
- **Lifetime:** citing Kok et al. (2012), they state that particles smaller than 20 µm can stay suspended for weeks (`depletionFactor` caveat).

## Wind-speed distribution

**(18) Ridley, D.A., Heald, C.L., Pierce, J.R. & Evans, M.J. (2013). Toward resolution-independent dust emissions in global models: Impacts on the seasonal and spatial distribution of dust. *Geophysical Research Letters* 40.**
https://healdgroupmit.com/_files/ugd/4d8c64_edc28f213fc743b4b5a3f19d4c2751cc.pdf
Used for: the point that the mean of Uⁿ is not (mean U)ⁿ when dust emission is nonlinear in wind speed, so using the average wind speed biases emissions (`effectiveWindSpeed`).

**(19) Zhang, K. et al. (2016). Quantifying the impact of sub-grid surface wind variability on sea salt and dust emissions in CAM5. *Geoscientific Model Development* 9, 607–632.**
https://gmd.copernicus.org/articles/9/607/2016/
Used for: precedent for computing dust emission over a wind-speed probability distribution instead of from the mean wind (`effectiveWindSpeed`).

## Mentioned as a next step (not used yet)

**(10) Zhang, L., Gong, S., Padro, J. & Barrie, L. (2001). A size-segregated particle dry deposition scheme for an atmospheric aerosol module. *Atmospheric Environment* 35(3), 549–560.**
https://doi.org/10.1016/S1352-2310(00)00326-5
Possible use: a size-dependent `surfaceDepositionVelocity`.

## Read but not used in the code

**(15) McKenna Neuman, C., Boulton, J.W. & Sanderson, S. (2009). Wind tunnel simulation of environmental controls on fugitive dust emissions from mine tailings. *Atmospheric Environment* 43, 520–529. doi:10.1016/j.atmosenv.2008.10.011**
This paper measures PM10 emission from tailings against friction velocity. Dried slurry crusts emit very little, and PM10 emission is strongly limited by supply. It does not report a 25% respirable fraction. Its "25%" is the volume shrinkage of the tailings on drying.

**(16) Alfaro, S.C. & Gomes, L. (2001). Modeling mineral dust emissions from the Sahara desert using new surface properties and soil database. *Journal of Geophysical Research* 106(D16).** This paper argues that the emitted size distribution changes with wind speed. (13) contradicts that, so the code does not use it.

**(17) Sieger, J.L., Lottermoser, B.G. & Freer, J. (2023). Effectiveness of Protein and Polysaccharide Biopolymers as Dust Suppressants on Mine Soils: Results from Wind Tunnel and Penetrometer Testing. *Applied Sciences* 13(7), 4158. doi:10.3390/app13074158**
This paper is relevant to modelling dust suppressants later. It reports soil loss by weight only, with no PM10 fraction.

Removed in this version: the Briggs (1973) sigma_z curves, Hanna, Briggs & Hosker (1982), and Turner (1970). These were only needed for the stability-class tables.
