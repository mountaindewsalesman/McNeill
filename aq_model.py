import math

# Steady-state PM10 dispersion from wind-eroded fields and point sources, split into particle-size bins.
# Units: metres, seconds, grams. Concentrations are g/m^3. Numbers like ##(1) refer to SOURCES.md; MODEL.md describes the model.

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm


# Distances (start, end) along a ray where it passes through a circle; (0, 0) if it misses
def ray_circle_interval(origin, direction, center, radius):
    origin = np.array(origin, dtype=float)
    direction = np.array(direction, dtype=float)
    center = np.array(center, dtype=float)

    direction /= np.linalg.norm(direction)

    oc = origin - center

    # Solve |origin + t*direction - center|² = radius²
    b = 2 * np.dot(direction, oc)
    c = np.dot(oc, oc) - radius**2

    discriminant = b*b - 4*c

    if discriminant < 0:
        return 0.0, 0.0

    sqrt_disc = np.sqrt(discriminant)

    t1 = (-b - sqrt_disc) / 2
    t2 = (-b + sqrt_disc) / 2

    # Only the part of the ray with t >= 0
    start = max(t1, 0)
    end = max(t2, 0)

    return start, max(start, end)

def ray_circle_length(origin, direction, center, radius):
    start, end = ray_circle_interval(origin, direction, center, radius)
    return max(0, end - start)

# Wind-direction frequency at angle theta (degrees), linearly interpolated between evenly spaced entries of dist
def getWindOccurrence(theta, dist):
    theta %= 360

    count = len(dist)
    spacing = 360 / count

    index = int(theta // spacing) % count
    nextIndex = (index + 1) % count

    weight = (theta % spacing) / spacing

    return dist[index] * (1 - weight) + dist[nextIndex] * weight


# Vertical mixing, particle-size bins and settling. Every site-dependent value is a constructor input.
class Atmosphere:
    # Vertical spread, neutral conditions:
    ##(3)(14) log wind law: friction velocity u* = k * u / ln(z / z0), k = 0.4, u measured at height z
    ##(3) neutral surface layer: sigma_w = 1.25 * u*
    ##(2) Taylor short-time limit: sigma_z = (sigma_w / u) * x, so sigma_z grows at 1.25 * k / ln(z / z0) per metre downwind
    ##(4) neutral stability holds for winds above ~6 m/s; light night winds are less well represented
    VON_KARMAN = 0.4
    SIGMA_W_OVER_USTAR = 1.25

    # PM10 size bins: (aerodynamic diameter in m, mass fraction of PM10)
    ##(22) wind erosion: PM2.5 is 0.075 / 0.5 = 15% of PM10
    ##(5) the 2.5-5 / 5-10 um split from the <5um multiplier (0.20 - 0.053) / 0.35 = 42%, (0.35 - 0.20) / 0.35 = 43%
    #     diameters are geometric means of the bin edges; 1 um lower edge of the first bin is an assumption
    ##(13)(14) the split is held fixed at all wind speeds
    DEFAULT_PM10_BINS = [(1.6e-6, 0.15), (3.5e-6, 0.42), (7.1e-6, 0.43)]
    BIN_LABELS = ["PM1-2.5", "PM2.5-5", "PM5-10"]

    def __init__(self, roughnessLength=0.005, windHeight=10.0, mixingHeight=1000.0, initialSigmaZ=1.0, particleBins=None,
                 particleDensity=1000.0, surfaceDepositionVelocity=0.0, minWindSpeed=1.0,
                 airViscosity=1.81e-5, meanFreePath=0.068e-6, settling=True):
        self.roughnessLength = roughnessLength # z0 (m), assumed for bare flat tailings; enters through a log, so low sensitivity
        self.windHeight = windHeight # height (m) of the wind measurement
        self.mixingHeight = mixingHeight ##(21) boundary-layer depth (m): <200 m at night, ~1 km mid-morning, ~2.5 km summer afternoon
        self.initialSigmaZ = initialSigmaZ ##(1) initial vertical spread (m) = release height / 2.15; 1 m (~2 m dust layer) assumed
        self.particleBins = particleBins if particleBins is not None else self.DEFAULT_PM10_BINS
        self.particleDensity = particleDensity ##(5)(7) 1000 kg/m^3 because bin diameters are aerodynamic (unit-density sphere)
        self.surfaceDepositionVelocity = surfaceDepositionVelocity # extra deposition (m/s) added to settling; 0 = settling only ##(10)
        self.minWindSpeed = minWindSpeed # calm winds raised to this (m/s); the model breaks down as wind speed -> 0 (assumption)
        self.airViscosity = airViscosity ##(7) Pa*s, air near 20 C
        self.meanFreePath = meanFreePath ##(7) m, air near 20 C at sea level
        self.settling = settling # False switches particle removal off

        total = sum(f for _, f in self.particleBins)
        self.binFractions = [f / total for _, f in self.particleBins]
        self.depositionVelocities = [self.settlingVelocity(d, self.particleDensity, self.airViscosity, self.meanFreePath) + self.surfaceDepositionVelocity for d, _ in self.particleBins]
        self.spreadRate = self.SIGMA_W_OVER_USTAR * self.VON_KARMAN / math.log(windHeight / roughnessLength) ##(2)(3)
        self.capDistance = max(0.0, (mixingHeight / np.sqrt(np.pi / 2) - initialSigmaZ) / self.spreadRate) # where H reaches mixingHeight

    @staticmethod
    def settlingVelocity(diameter, density, airViscosity=1.81e-5, meanFreePath=0.068e-6, g=9.81):
        ##(6)(7) Stokes settling velocity with Cunningham slip correction (m/s)
        kn = 2 * meanFreePath / diameter
        slip = 1 + kn * (1.257 + 0.4 * math.exp(-1.1 / kn))
        return density * diameter**2 * g * slip / (18 * airViscosity)

    def sigmaZ(self, x):
        ##(1)(2) linear growth from the initial spread (ISC3 virtual source)
        x = np.maximum(x, 0)
        return self.initialSigmaZ + self.spreadRate * x

    def effectiveHeight(self, x):
        ##(1) box height equivalent to a ground-level Gaussian plume with ground reflection, sqrt(pi/2) * sigma_z,
        #     capped at the mixing height once the plume fills the boundary layer
        return np.minimum(np.sqrt(np.pi / 2) * self.sigmaZ(x), self.mixingHeight)

    def invHIntegral(self, x):
        ##(1) integral_0^x dx'/H(x') for the source-depletion method, closed form for linear growth then the cap
        k = np.sqrt(np.pi / 2)
        xNear = np.minimum(x, self.capDistance)
        return np.log(1 + self.spreadRate * xNear / self.initialSigmaZ) / (k * self.spreadRate) + np.maximum(x - self.capDistance, 0) / self.mixingHeight

    def depletionFactor(self, x, windSpeed):
        ##(1)(6) per bin: mass fraction of PM10 in that bin still airborne after x metres, fraction * exp(-(vd/u) * integral)
        #     shape (nBins, *x.shape); summing over bins gives the total PM10 fraction remaining
        ##(8)(9)(14) reported lifetimes range from minutes-hours for coarse PM to weeks below 20 um
        x = np.asarray(x, dtype=float)
        if not self.settling:
            return np.array([fraction * np.ones_like(x) for fraction in self.binFractions])
        integral = self.invHIntegral(x)
        return np.array([fraction * np.exp(-vd * integral / windSpeed) for fraction, vd in zip(self.binFractions, self.depositionVelocities)])

# Circular erodible field. Emission flux = emmissionConst * U^emissionExponent (g/m^2/s), a fraction pm10Fraction of which is PM10
class fieldAreaEmitter:
    def __init__(self, x, y, radius, emissionExponent, emmissionConst, pm10Fraction=0.1, integrationSteps=32):
        self.type = "fieldAreaEmitter"
        self.x = x
        self.y = y
        self.radius = radius
        self.emissionExponent = emissionExponent ##(11) 2.1 for water-sprayed copper tailings
        self.emmissionConst = emmissionConst ##(11) 0.04 g/m^2/min = 0.04/60 g/m^2/s for water-sprayed copper tailings
        self.pm10Fraction = pm10Fraction ##(20) PM10 was 5-12% of soil loss on silt loam fields; likely higher for fine tailings ##(14)
        self.integrationSteps = integrationSteps
    # Per-bin concentration at the receptor from wind blowing along the ray at rayAngle (degrees, wind-from direction)
    def getEmmissionAtPoint(self, rayX, rayY, rayAngle, avgWindSpeed, atmosphere):
        start, end = ray_circle_interval((rayX, rayY), (math.cos(math.radians(rayAngle)), math.sin(math.radians(rayAngle))), (self.x, self.y), self.radius)
        fieldDist = end - start
        if fieldDist <= 0:
            return np.zeros(len(atmosphere.binFractions))

        flux = self.emmissionConst * (avgWindSpeed) ** self.emissionExponent ##(11)
        pm10Flux = flux * self.pm10Fraction
        # Box model integrated along the ray: each slice emits pm10Flux * ds, diluted into height H(s) at the wind speed
        # and depleted by settling over its distance s to the receptor
        edges = np.linspace(start, end, self.integrationSteps + 1)
        s = 0.5 * (edges[1:] + edges[:-1])
        ds = fieldDist / self.integrationSteps
        concentration = np.sum(pm10Flux * ds / (avgWindSpeed * atmosphere.effectiveHeight(s)) * atmosphere.depletionFactor(s, avgWindSpeed), axis=1)
        return concentration

# Point source of emissionRate g/s, spread over directions by the wind-direction distribution
class pointEmitter:
    def __init__(self, x, y, emissionRate, pm10Fraction=1.0, minDist=0.5):
        self.type = "pointEmitter"
        self.x = x
        self.y = y
        self.emissionRate = emissionRate
        self.pm10Fraction = pm10Fraction
        self.minDist = minDist # avoids infinite concentration at the source
    # Per-bin concentration: mass flux per radian of wind direction, spread over an arc of length dist and height H(dist)
    def getConcentrationAtPoint(self, x, y, avgWindSpeed, windDist, atmosphere):
        dist = max(math.hypot(self.x - x, self.y - y), self.minDist)
        angle = math.degrees(math.atan2(self.y - y, self.x - x))
        fractionPerRadian = getWindOccurrence(angle, windDist) * len(windDist) / (2 * math.pi)
        vertMixingConst = float(atmosphere.effectiveHeight(dist)) ##(1)(2)
        depletion = atmosphere.depletionFactor(dist, avgWindSpeed) ##(1)
        return depletion * self.emissionRate * self.pm10Fraction * fractionPerRadian / (avgWindSpeed * dist * vertMixingConst)

# Single wind speed equivalent to a distribution of (speed, frequency) pairs for a concentration that scales as U^order
##(18)(19) the mean of U^n is not (mean U)^n, so the plain average speed is biased.
#     Fields: U^n emission / U dilution -> order n-1. Point sources: 1/U -> order -1. Order 0 is the geometric mean.
def effectiveWindSpeed(windSpeed, order, minWindSpeed=1.0):
    if np.isscalar(windSpeed):
        return windSpeed
    speeds = np.array([max(u, minWindSpeed) for u, _ in windSpeed], dtype=float)
    weights = np.array([w for _, w in windSpeed], dtype=float)
    weights = weights / weights.sum()
    if abs(order) < 1e-9:
        return float(np.exp(np.sum(weights * np.log(speeds))))
    return float(np.sum(weights * speeds**order) ** (1 / order))

# Per-bin concentration (g/m^3) at (x, y): area sources averaged over sampled wind directions, plus point sources
def getAQatPoint(sampleDirections, x, y, emitters, windSpeedAvg, windDist, atmosphere):
    totalConcentration = 0
    totalOccurrence = 0
    for i in range(sampleDirections):
        angle = i * (360/sampleDirections)
        windOccurrence = getWindOccurrence(angle, windDist)
        if windOccurrence == 0:
            continue
        concentration = 0
        for emitter in emitters:
            if emitter.type == "pointEmitter":
                continue
            concentration += emitter.getEmmissionAtPoint(x, y, angle, effectiveWindSpeed(windSpeedAvg, emitter.emissionExponent - 1, atmosphere.minWindSpeed), atmosphere)
        totalConcentration += concentration * windOccurrence
        totalOccurrence += windOccurrence
    result = totalConcentration / totalOccurrence
    for emitter in emitters:
        if emitter.type == "pointEmitter":
            result += emitter.getConcentrationAtPoint(x, y, effectiveWindSpeed(windSpeedAvg, -1, atmosphere.minWindSpeed), windDist, atmosphere)
    return result



# Grid of receptors centred on the emitters; AQarr holds total PM10, binArr the per-bin concentrations
class AQsimulator:
    def __init__(self, emitters, windSpeedAvg, windDist, width=10, height=10, pixelsPerMeter=1, atmosphere=None):
        self.emitters = emitters
        self.windSpeedAvg = windSpeedAvg # one speed (m/s) or a list of (speed, frequency) pairs
        self.windDist = windDist
        self.width = width
        self.height = height
        self.pixelsPerMeter = pixelsPerMeter
        self.atmosphere = atmosphere if atmosphere is not None else Atmosphere()
        self.center = (0, 0)
        self.AQarr = np.zeros((width, height))
        self.binArr = np.zeros((width, height, len(self.atmosphere.binFractions)))
        self.initCenter()
        self.normalizeWindDist()

    def initCenter(self):
        self.center = (0, 0)
        for emitter in self.emitters:
            self.center = (self.center[0] + emitter.x, self.center[1] + emitter.y)
        self.center = (self.center[0] / len(self.emitters), self.center[1] / len(self.emitters))
    def normalizeWindDist(self):
        total = sum(self.windDist)
        if total > 0:
            self.windDist = [x / total for x in self.windDist]
        else:
            self.windDist = [1/len(self.windDist)] * len(self.windDist)

    def getAQatPoint(self, sampleDirections, x, y):
        return getAQatPoint(sampleDirections, x/self.pixelsPerMeter, y/self.pixelsPerMeter, self.emitters, self.windSpeedAvg, self.windDist, self.atmosphere)

    # Mass fraction in each size bin at pixel (i, j), after simulate()
    def getBinDistribution(self, i, j):
        total = self.binArr[i, j].sum()
        return self.binArr[i, j] / total if total > 0 else self.binArr[i, j]

    # Adaptive sampling: fill coarse blocks from their centre pixel, split blocks that differ from their surroundings
    # by more than threshold (relative). optimize=False evaluates every pixel.
    def simulate(self, sampleDirections=8, startRoughness=8, threshold=0.01, optimize=True):
        if not optimize:
            startRoughness = 1
        self.initCenter()
        cache = {}
        def sample(i, j):
            if (i, j) not in cache:
                x = (i + 0.5 - self.width / 2) + self.center[0] * self.pixelsPerMeter
                y = (j + 0.5 - self.height / 2) + self.center[1] * self.pixelsPerMeter
                cache[(i, j)] = self.getAQatPoint(sampleDirections, x, y)
            return cache[(i, j)].sum()

        size = startRoughness
        blocks = [(i0, j0, size) for i0 in range(0, self.width, size) for j0 in range(0, self.height, size)]

        while blocks:
            # Fill each block with its centre pixel's value
            for i0, j0, s in blocks:
                i1, j1 = min(i0 + s, self.width), min(j0 + s, self.height)
                ci, cj = (i0 + i1 - 1) // 2, (j0 + j1 - 1) // 2
                self.AQarr[i0:i1, j0:j1] = sample(ci, cj)
                self.binArr[i0:i1, j0:j1] = cache[(ci, cj)]

            # Split blocks whose value differs too much from the bordering pixels or their own corners
            nextBlocks = []
            for i0, j0, s in blocks:
                if s == 1:
                    continue
                i1, j1 = min(i0 + s, self.width), min(j0 + s, self.height)
                v = self.AQarr[i0, j0]
                neighbours = []
                if i0 > 0: neighbours.append(self.AQarr[i0 - 1, j0:j1])
                if i1 < self.width: neighbours.append(self.AQarr[i1, j0:j1])
                if j0 > 0: neighbours.append(self.AQarr[i0:i1, j0 - 1])
                if j1 < self.height: neighbours.append(self.AQarr[i0:i1, j1])
                if not neighbours:
                    continue
                corners = [sample(i0, j0), sample(i1 - 1, j0), sample(i0, j1 - 1), sample(i1 - 1, j1 - 1)]
                n = np.concatenate(neighbours + [np.array(corners)])
                relDiff = np.abs(n - v) / np.maximum(np.maximum(np.abs(n), abs(v)), 1e-30)
                if relDiff.max() > threshold:
                    newSize = max(1, s // 2)
                    nextBlocks += [(a, b, newSize) for a in range(i0, i1, newSize) for b in range(j0, j1, newSize)]
            blocks = nextBlocks

        self.samplesTaken = len(cache)

    # Log-scale map of total PM10 in ug/m^3, with fields outlined and point sources marked
    def visualize(self):
        microGrams = self.AQarr * 1e6
        cmap = plt.get_cmap('hot').copy()
        cmap.set_bad('black')
        plt.imshow(microGrams.T, norm=LogNorm(vmin=max(1, microGrams.min()), vmax=microGrams.max()), extent=[self.center[0] - self.width/2/self.pixelsPerMeter, self.center[0] + self.width/2/self.pixelsPerMeter, self.center[1] - self.height/2/self.pixelsPerMeter, self.center[1] + self.height/2/self.pixelsPerMeter], origin='lower', cmap=cmap)
        plt.colorbar(label='Log Concentration (μg/m^3)')
        settlingLabel = "settling on" if self.atmosphere.settling else "settling off"
        plt.title(f'Air Quality Simulation (neutral, z0 = {self.atmosphere.roughnessLength} m, {settlingLabel})')
        plt.xlabel('X Position (m)')
        plt.ylabel('Y Position (m)')
        for emitter in self.emitters:
            if emitter.type == "pointEmitter":
                plt.plot(emitter.x, emitter.y, 'c^')
                continue
            plt.gca().add_patch(plt.Circle((emitter.x, emitter.y), emitter.radius, fill=False, edgecolor='green', linewidth=1.5))
        plt.show()


# Demo scenario
emitters = [fieldAreaEmitter(100, 100, 10, 2.1, 0.04/60, pm10Fraction=0.1)] ##(11)(20)
windSpeedAvg = 11 # or (speed m/s, frequency) pairs, e.g. [(2, 0.2), (5, 0.3), (8, 0.25), (11, 0.15), (15, 0.1)]
windDist = [3, 6] # wind-from frequencies, evenly spaced from 0 degrees (+x)

##(4)(21) strong wind -> neutral; daytime mixing height
atmosphere = Atmosphere(roughnessLength=0.005, windHeight=10.0, mixingHeight=1000.0, initialSigmaZ=1.0, settling=True)

if __name__ == "__main__":
    # Settling velocity and half-life per bin; ##(7) half-life in a well-mixed layer is ln(2) * H / v
    meanWind = effectiveWindSpeed(windSpeedAvg, 1, atmosphere.minWindSpeed)
    for label, d, f, vd in zip(atmosphere.BIN_LABELS, [b[0] for b in atmosphere.particleBins], atmosphere.binFractions, atmosphere.depositionVelocities):
        halfLife = math.log(2) * atmosphere.mixingHeight / vd
        print(f"bin {label} ({d*1e6:.1f} um): {f:.0%} of emitted PM10 mass, deposition velocity {vd*100:.3f} cm/s, half-life in {atmosphere.mixingHeight:.0f} m layer {halfLife / 3600:.0f} h ({halfLife * meanWind / 1000:.0f} km at mean wind {meanWind:.1f} m/s)")
    test_simulator = AQsimulator(emitters, windSpeedAvg, windDist, width=100, height=100, pixelsPerMeter=0.4, atmosphere=atmosphere)
    test_simulator.simulate(sampleDirections=180, startRoughness=32, threshold=0.1, optimize=True)
    i, j = 50, 50
    print(f"cell ({i}, {j}): total {test_simulator.AQarr[i, j]*1e6:.2f} ug/m^3, bins " + ", ".join(f"{label} {frac:.0%}" for label, frac in zip(atmosphere.BIN_LABELS, test_simulator.getBinDistribution(i, j))))
    test_simulator.visualize()

# Possible next steps: a release height per emitter, and a size-dependent surface deposition velocity ##(10)
