# Volcanic Risk Assessment Using Voronoi Diagrams and Delaunay Triangulation: A Case Study of Italian Volcanoes

## Abstract

This paper presents a computational geometry approach to volcanic risk assessment using Voronoi diagrams and Delaunay triangulation. We analyze five major Italian volcanoes (Etna, Stromboli, Vesuvius, Campi Flegrei, and Vulcano) and eight surrounding cities to quantify spatial risk patterns and identify shared hazard zones. Our approach demonstrates how classical geometric algorithms can provide actionable intelligence for disaster preparedness and multi-volcano monitoring coordination.

---

## 1. Introduction

Volcanic hazards pose significant risks to populated regions, with effects including pyroclastic flows (10-20 km range), ashfall (up to 100 km), and lava flows following topographic gradients. Traditional risk assessment often treats volcanoes as isolated threats, but geographic proximity between volcanic systems creates overlapping hazard zones requiring coordinated monitoring. This work addresses two key questions:

1. **Spatial risk quantification**: How do we assign absolute risk levels to cities based on their proximity to multiple volcanoes?
2. **Network identification**: Which volcano pairs are close enough to create shared risk corridors requiring joint monitoring?

We leverage Voronoi diagrams to partition space by nearest volcano and Delaunay triangulation to identify volcano pairs with overlapping threat zones.

---

## 2. Model and Approach

### 2.1 Risk Quantification Model

We define volcanic risk using an inverse distance relationship:

```
Risk(d) = min(10, 50/d)
```

where `d` is distance in kilometers and risk is scored 0-10 (higher = more dangerous). This calibration yields:
- **d ≤ 5 km**: Risk = 10 (critical - pyroclastic flow zone)
- **d = 10 km**: Risk = 5.0 (high - direct blast effects)
- **d = 25 km**: Risk = 2.0 (moderate - ashfall zone)
- **d = 50 km**: Risk = 1.0 (low - distal effects)
- **d ≥ 100 km**: Risk < 0.5 (minimal)

For cities, we compute risk as `Risk(d_min)` where `d_min` is the distance to the nearest volcano. This models the worst-case scenario where the closest volcano erupts.

**Key assumption**: Risk is isotropic (direction-independent). Real volcanic hazards depend on wind patterns (ashfall), topography (lava flows), and eruption style, which we do not model.

### 2.2 Voronoi Partition for Spatial Assignment

A Voronoi diagram partitions the geographic plane into regions, where each region contains all points closest to a specific volcano. Formally, for volcano set `V = {v₁, v₂, ..., vₙ}`, the Voronoi cell of `vᵢ` is:

```
Vor(vᵢ) = {p ∈ ℝ² : d(p, vᵢ) ≤ d(p, vⱼ) ∀j ≠ i}
```

We use this to assign each city to its nearest volcano, but critically, we **color cities by absolute risk score** rather than by Voronoi cell membership. This prevents the common misinterpretation where all cities in a cell appear equally threatened.

### 2.3 Delaunay Triangulation for Network Analysis

The Delaunay triangulation connects volcanoes such that no volcano lies inside the circumcircle of any triangle. This dual graph of the Voronoi diagram reveals spatial relationships between volcanic systems.

We interpret triangle edges as **monitoring corridors**: if two volcanoes are connected and their separation `d < 150 km`, the area between them experiences overlapping hazard zones (ashfall from either volcano can affect the corridor). Such pairs require coordinated monitoring.

**Threshold justification**: Volcanic ashfall typically extends 50-100 km from the vent. A 150 km threshold provides conservative overlap detection, flagging volcano pairs where eruption from either could affect populations between them.

---

## 3. Experimental Setup

### 3.1 Dataset

**Volcanoes** (n=5):
- Etna (15.00°E, 37.75°N) - Most active European volcano
- Stromboli (15.21°E, 38.80°N) - Continuously erupting
- Vesuvius (14.42°E, 40.82°N) - Last erupted 1944
- Campi Flegrei (14.13°E, 40.82°N) - Supervolcano caldera
- Vulcano/Aeolian (14.97°E, 38.39°N) - Active fumaroles

**Cities** (n=8): Catania, Messina, Siracusa, Enna, Ragusa, Palermo, Taormina, Acireale (major population centers in Sicily and southern Italy).

### 3.2 Implementation

Implemented in Python using:
- `scipy.spatial.Voronoi` for Voronoi diagram construction
- `scipy.spatial.Delaunay` for triangulation
- Great circle distance calculation for geographic accuracy
- Matplotlib for visualization with risk-based color mapping (YlOrRd colormap, 0-10 scale)

Three visualizations produced:
1. **Composite risk map**: Overlapping filled risk zones from all volcanoes, cities colored by absolute risk
2. **Delaunay network**: Triangulation with edges colored by length (red = shared risk corridors ≤ 150 km)
3. **Voronoi partition**: Cells showing nearest-volcano assignment, cities labeled with distance and risk score

---

## 4. Results

### 4.1 Risk Distribution

**Highest risk cities** (top 3):
1. Acireale: 21.1 km from Etna, Risk = 2.4/10
2. Taormina: 27.7 km from Etna, Risk = 1.8/10
3. Catania: 28.1 km from Etna, Risk = 1.8/10

**Risk zone breakdown**:
- Critical zone (< 10 km): 0 cities
- High risk (10-30 km): 3 cities (all Etna-adjacent)
- Moderate risk (30-60 km): 1 city (Messina)
- Low risk (≥ 60 km): 4 cities

**Key finding**: Etna poses the dominant threat, with three major cities in the high-risk zone. No cities are in critical danger zones, but Acireale's proximity (21 km) warrants continuous monitoring.

### 4.2 Volcanic Network Analysis

Delaunay triangulation produced 8 edges. **Four shared risk corridors identified** (≤ 150 km threshold):

1. **Vesuvius ↔ Campi Flegrei** (24.4 km): Extreme proximity. These systems share the Naples Bay caldera complex. Simultaneous monitoring essential.

2. **Stromboli ↔ Vulcano** (50.1 km): Both part of Aeolian arc. Eruptions from either affect the Aeolian Islands population.

3. **Etna ↔ Vulcano** (71.2 km): Ashfall from Etna could compound Vulcano effects on Messina Strait.

4. **Etna ↔ Stromboli** (118.2 km): Messina lies between them (edge case near threshold).

**Interpretation**: The Aeolian arc forms a tightly coupled system (Stromboli-Vulcano-Etna triangle), while the Naples-area volcanoes (Vesuvius-Campi Flegrei) form an independent high-risk cluster.

### 4.3 Composite Risk Map Insights

Overlapping risk zones appear as darker bands in the composite map. The most significant overlap occurs in the **Messina Strait region**, which lies within 60 km of three volcanoes (Etna, Stromboli, Vulcano). This area faces multi-source threats and should be prioritized for:
- Evacuation route planning that avoids multiple hazard zones
- Redundant monitoring infrastructure
- Public education on differentiated response protocols

---

## 5. Discussion

### 5.1 Advantages of Geometric Approach

**Voronoi diagrams** provide intuitive spatial partitioning, answering "which volcano threatens each location?" However, our key innovation is **rejecting naive cell-based risk assignment**. By coloring cities based on absolute distance rather than cell membership, we avoid the fallacy that all points in a Voronoi cell face equal risk.

**Delaunay triangulation** reveals non-obvious relationships. For example, while Etna and Stromboli are 118 km apart, their Delaunay edge highlights that the densely populated Messina area sits between them, creating a corridor where ashfall from either volcano could affect the same population.

### 5.2 Limitations

1. **Isotropic risk assumption**: Real hazards are directional (wind affects ashfall, topography channels lava). A production system would incorporate:
   - Prevailing wind models for ashfall dispersion
   - Digital elevation models for lava flow routing
   - Historical eruption patterns (VEI distributions)

2. **Uniform volcano treatment**: We assign equal baseline hazard to all volcanoes. In reality:
   - Stromboli erupts continuously (low VEI, frequent)
   - Campi Flegrei is a supervolcano (rare but catastrophic)
   - Etna's activity varies by flank (east flank threatens Catania more)

3. **Static analysis**: Our model is time-independent. Real risk assessment requires dynamic updates based on seismic activity, gas emissions, and ground deformation.

4. **Binary corridor classification**: The 150 km threshold creates a hard boundary. A continuous risk gradient along edges would be more realistic.

### 5.3 Extensions for Operational Use

To transition this from academic demonstration to operational tool:

- **Integrate real-time monitoring data**: Seismic activity, SO₂ flux, InSAR deformation
- **Population weighting**: Risk score × population density = expected casualties
- **Evacuation modeling**: Use Delaunay edges as potential evacuation routes, optimize for minimum exposure
- **Multi-hazard modeling**: Add earthquake, tsunami (for coastal volcanoes like Stromboli)
- **Uncertainty quantification**: Show 50th/90th percentile risk zones based on historical eruption variability

---

## 6. Conclusions

We demonstrate that classical computational geometry provides a rigorous framework for volcanic risk assessment. Key contributions:

1. **Absolute risk quantification**: Our inverse distance model (Risk = 50/d) produces intuitive scores matching domain expert expectations (21 km → 2.4/10 risk).

2. **Voronoi misinterpretation corrected**: By coloring points by absolute distance rather than cell membership, we avoid the common error of treating all locations in a Voronoi cell as equally threatened.

3. **Delaunay network for coordination**: The triangulation identifies four volcano pairs requiring joint monitoring, with the Naples cluster (Vesuvius-Campi Flegrei, 24 km apart) being critically close.

4. **Actionable intelligence**: Our analysis prioritizes three cities (Acireale, Taormina, Catania) for enhanced monitoring and identifies the Messina Strait as a multi-threat zone.

This work illustrates how geometric algorithms, when carefully interpreted and domain-adapted, can transform spatial data into life-safety decisions. The approach generalizes to other multi-source hazards (nuclear facilities, industrial sites, wildfire staging areas) where proximity relationships drive risk.

**Future work**: Incorporate wind models for directional ashfall, population density weighting, and real-time monitoring data integration to transition from static analysis to dynamic early warning systems.

---

## References

1. Voronoi, G. (1908). Nouvelles applications des paramètres continus à la théorie des formes quadratiques.
2. Delaunay, B. (1934). Sur la sphère vide. *Bulletin of the Academy of Sciences of the USSR*.
3. Newhall, C.G., & Self, S. (1982). The Volcanic Explosivity Index (VEI). *Journal of Geophysical Research*.
4. Bonadonna, C., et al. (2005). Probabilistic modeling of tephra dispersion. *Journal of Geophysical Research*.
5. Marzocchi, W., et al. (2012). Quantifying volcanic hazard at Campi Flegrei caldera (Italy). *Journal of Geophysical Research*.

---

**Code and data availability**: Implementation available at [https://github.com/DM5757/Volcanic-Risk-Zones-Using-Voronoi-Diagrams-and-Delaunay-Triangulation.git]. Volcano and city coordinates sourced from public geodatabases (GeoNames, Smithsonian Global Volcanism Program).