#!/usr/bin/env python3
"""
Volcanic Risk Visualization (Disaster-Preparedness Grade)
---------------------------------------------------------
Outputs (in --outdir):
- composite_risk_map.png
- voronoi_absolute_risk.png
- delaunay_shared_corridors.png
- risk_summary.txt

Run (PowerShell one-line):
python .\volcano_risk_network.py --volcano_csv .\volcanoes.csv --cities_csv .\cities.csv ^
  --focus_volcano "Etna" --bands "Etna:10,30,60;Vesuvius:8,25,50" --corridor_km 150 ^
  --outdir .\outputs_etna

Key fixes:
- Correct risk scale (risk = min(10, 50/d_km), d<1km -> 10).
- Cities colored by ABSOLUTE risk (YlOrRd) on ALL plots + clear markers.
- Delaunay = "Monitoring network"; edges ≤ threshold are shared-risk corridors.
- Filled composite risk bands for ALL volcanoes, geodesic circles.
- Global summary (top-3, zone counts, corridor pairs).
"""

import os
import math
import argparse
from typing import List, Dict, Tuple, Optional

from adjustText import adjust_text
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from scipy.spatial import Voronoi, voronoi_plot_2d, Delaunay

# For the small colorbar in the Delaunay plot
from mpl_toolkits.axes_grid1 import make_axes_locatable

# Optional label de-overlap (graceful fallback if not installed)
try:
    from adjustText import adjust_text
except Exception:
    adjust_text = None

# -------------------------------
# Geodesy helpers
# -------------------------------

EARTH_RADIUS_KM = 6371.0

def haversine_km(lon1, lat1, lon2, lat2) -> float:
    """Great-circle distance (km)."""
    phi1 = math.radians(lat1); phi2 = math.radians(lat2)
    dphi = math.radians(lat2 - lat1)
    dlmb = math.radians(lon2 - lon1)
    a = math.sin(dphi/2)**2 + math.cos(phi1)*math.cos(phi2)*math.sin(dlmb/2)**2
    return 2 * EARTH_RADIUS_KM * math.atan2(math.sqrt(a), math.sqrt(1 - a))

def dest_point(lon, lat, bearing_deg, distance_km) -> Tuple[float, float]:
    """
    Destination lon/lat from start following a great-circle bearing for distance_km.
    Used to draw geodesic risk circles with good geographic fidelity.
    """
    br = math.radians(bearing_deg)
    phi1 = math.radians(lat)
    lmb1 = math.radians(lon)
    d = distance_km / EARTH_RADIUS_KM

    phi2 = math.asin(math.sin(phi1)*math.cos(d) + math.cos(phi1)*math.sin(d)*math.cos(br))
    lmb2 = lmb1 + math.atan2(math.sin(br)*math.sin(d)*math.cos(phi1),
                              math.cos(d) - math.sin(phi1)*math.sin(phi2))
    return (math.degrees(lmb2), math.degrees(phi2))

def circle_polygon(lon, lat, radius_km, n=1080) -> Tuple[List[float], List[float]]:
    thetas = np.linspace(0, 360, n, endpoint=True)
    xs, ys = [], []
    for b in thetas:
        x, y = dest_point(lon, lat, b, radius_km)
        xs.append(x); ys.append(y)
    return xs, ys

# -------------------------------
# Data loading & validation
# -------------------------------

def load_csv(path: str) -> List[Dict[str, float]]:
    if not os.path.exists(path):
        raise FileNotFoundError(f"CSV not found: {path}")
    df = pd.read_csv(path)
    required = ["name", "longitude", "latitude"]
    if not all(col in df.columns for col in required):
        raise ValueError(f"CSV must contain: {required}")
    return [{"name": str(r["name"]), "lon": float(r["longitude"]), "lat": float(r["latitude"])}
            for _, r in df.iterrows()]

# -------------------------------
# Risk model (CRITICAL FIX 1)
# -------------------------------

def calculate_risk_score(distance_km: float) -> float:
    """
    New calibrated risk function (intuitive scale):
      - if d < 1 km → 10.0 (max)
      - else risk = min(10.0, 50.0 / d)
    Targets (approx):
      5 km → 10.0
      10 km → ~5.0
      25 km → ~2.0
      50 km → ~1.0
      100 km → ~0.5
    """
    if distance_km < 1.0:
        return 10.0
    return min(10.0, 50.0 / distance_km)

# -------------------------------
# Configuration helpers
# -------------------------------

def parse_bands_arg(bands_arg: Optional[str]) -> Dict[str, List[float]]:
    """
    Parse "Name:10,30,60;Other:8,25,50" → {"name":[10,30,60], "other":[8,25,50]}
    """
    mapping: Dict[str, List[float]] = {}
    if not bands_arg:
        return mapping
    for chunk in [c.strip() for c in bands_arg.split(";") if c.strip()]:
        try:
            name, radii = chunk.split(":")
            vals = sorted([float(x) for x in radii.split(",")])
            if len(vals) != 3:
                raise ValueError
            mapping[name.lower().strip()] = vals
        except Exception:
            raise ValueError(f"Invalid --bands segment: '{chunk}'. Expected 'Name:r1,r2,r3'.")
    return mapping

def bands_for(name: str, per_volcano_bands: Dict[str, List[float]], default=(10.0, 30.0, 60.0)) -> List[float]:
    return per_volcano_bands.get(name.lower().strip(), list(default))

# -------------------------------
# City metrics
# -------------------------------

def nearest_volcano_and_distance(city, volcanoes) -> Tuple[Dict[str, float], float]:
    best = None; best_d = float("inf")
    for v in volcanoes:
        d = haversine_km(city["lon"], city["lat"], v["lon"], v["lat"])
        if d < best_d:
            best_d = d; best = v
    return best, best_d

def compute_city_metrics(cities, volcanoes):
    """
    Returns list of dicts with: name, lon, lat, nearest_name, distance_km, risk
    """
    rows = []
    for c in cities:
        v, d = nearest_volcano_and_distance(c, volcanoes)
        rows.append({
            "name": c["name"],
            "lon": c["lon"],
            "lat": c["lat"],
            "nearest": v["name"],
            "distance_km": d,
            "risk": calculate_risk_score(d)
        })
    return rows

# -------------------------------
# Plot helpers (consistent style)
# -------------------------------

def volcano_scatter(ax, volcanoes):
    xs = [v["lon"] for v in volcanoes]
    ys = [v["lat"] for v in volcanoes]
    ax.scatter(xs, ys, marker="^", s=110, c="black", zorder=12, label="Volcano")

def label_volcanoes(ax, volcanoes):
    for v in volcanoes:
        ax.text(v["lon"] + 0.05, v["lat"] + 0.05, v["name"],
                fontsize=9, fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.2", facecolor="yellow", alpha=0.7),
                zorder=13)

def filled_risk_circles(ax, volcano, radii_km: List[float]):
    """
    Composite risk visualization (CRITICAL FIX 4):
    draw filled geodesic circles: yellow (outer), orange (mid), red (inner)
    """
    lon0, lat0 = volcano["lon"], volcano["lat"]
    xs, ys = circle_polygon(lon0, lat0, radii_km[2], n=1080)
    ax.fill(xs, ys, facecolor="yellow", alpha=0.10, edgecolor="none", zorder=1)
    xs, ys = circle_polygon(lon0, lat0, radii_km[1], n=1080)
    ax.fill(xs, ys, facecolor="orange", alpha=0.20, edgecolor="none", zorder=2)
    xs, ys = circle_polygon(lon0, lat0, radii_km[0], n=1080)
    ax.fill(xs, ys, facecolor="red",    alpha=0.30, edgecolor="none", zorder=3)

def draw_colorbar(fig, ax, sm, label="Risk score (0–10, higher=worse)"):
    cbar = fig.colorbar(sm, ax=ax, shrink=0.85)
    cbar.set_label(label)

# -------------------------------
# PLOT 1 — Composite Risk Map (ALL volcanoes)
# -------------------------------

def plot_composite_risk(volcanoes, cities, per_volcano_bands, outpath: str):
    fig = plt.figure(figsize=(9.0, 8.4))
    ax = fig.add_subplot(111)

    # 1) Risk zones for ALL volcanoes (filled, overlapping)
    for v in volcanoes:
        filled_risk_circles(ax, v, bands_for(v["name"], per_volcano_bands))

    # 2) Cities colored by ABSOLUTE risk (CRITICAL FIX 2A)
    city_rows = compute_city_metrics(cities, volcanoes)
    xs = [r["lon"] for r in city_rows]
    ys = [r["lat"] for r in city_rows]
    risks = [r["risk"] for r in city_rows]

    norm = Normalize(vmin=0.0, vmax=10.0)
    cmap = plt.get_cmap("YlOrRd")
    sm = ScalarMappable(norm=norm, cmap=cmap)

    sc = ax.scatter(xs, ys, c=risks, cmap=cmap, vmin=0, vmax=10,
                    s=120, edgecolors="black", linewidths=1.5,
                    alpha=0.9, zorder=10, label="City (risk-colored)")

    # Optional labels (readable, de-emphasized)
    texts = []
    for r in city_rows:
        txt = ax.text(r["lon"] + 0.06, r["lat"] + 0.06, r["name"],
                      fontsize=8,
                      bbox=dict(boxstyle="round,pad=0.2", facecolor="white", alpha=0.7),
                      zorder=11)
        texts.append(txt)
    if adjust_text is not None:
        try:
            adjust_text(texts, ax=ax,
                        arrowprops=dict(arrowstyle="->", color="gray", lw=0.5))
        except Exception:
            pass

    # 3) Volcano markers + labels
    volcano_scatter(ax, volcanoes)
    label_volcanoes(ax, volcanoes)

    # Style
    ax.set_title("Composite Volcanic Risk Map — All Volcanoes\nDarker bands = multiple threats; cities colored by absolute risk")
    ax.set_xlabel("Longitude (°E)", fontsize=10)
    ax.set_ylabel("Latitude (°N)", fontsize=10)
    ax.grid(True, alpha=0.3)
    draw_colorbar(fig, ax, sm)

    fig.tight_layout()
    fig.savefig(outpath, dpi=220)
    plt.close(fig)

# -------------------------------
# PLOT 2 — Voronoi with ABSOLUTE risk
# -------------------------------

def plot_voronoi_absolute_risk(volcanoes, cities, outpath: str):
    pts = np.array([[v["lon"], v["lat"]] for v in volcanoes])
    vor = Voronoi(pts)

    fig = plt.figure(figsize=(9.0, 8.4))
    ax = fig.add_subplot(111)

    # Voronoi skeleton (subtle)
    voronoi_plot_2d(vor, ax=ax, show_points=False, show_vertices=False, line_colors="gray")

    # Compute city metrics & plot as colored points (CRITICAL FIX 2C)
    city_rows = compute_city_metrics(cities, volcanoes)
    xs = [r["lon"] for r in city_rows]
    ys = [r["lat"] for r in city_rows]
    risks = [r["risk"] for r in city_rows]

    norm = Normalize(vmin=0.0, vmax=10.0)
    cmap = plt.get_cmap("YlOrRd")
    sm = ScalarMappable(norm=norm, cmap=cmap)

    ax.scatter(xs, ys, c=risks, cmap=cmap, vmin=0, vmax=10,
               s=100, edgecolors="black", linewidths=1, zorder=5)

    # Detailed labels: City → Nearest (D km, Risk r/10)
    texts = []
    for r in city_rows:
        label = f"{r['name']} → {r['nearest']} ({r['distance_km']:.1f} km, Risk: {r['risk']:.1f}/10)"
        t = ax.text(r["lon"] + 0.06, r["lat"] + 0.06, label,
                    fontsize=7,
                    bbox=dict(boxstyle="round,pad=0.2", facecolor="white", alpha=0.75),
                    zorder=6)
        texts.append(t)
    # Prevent heavy overlap if library available
    if adjust_text is not None:
        try:
            adjust_text(texts, ax=ax,
                        arrowprops=dict(arrowstyle="->", color="gray", lw=0.5))
        except Exception:
            pass

    # Volcanoes
    volcano_scatter(ax, volcanoes)
    label_volcanoes(ax, volcanoes)

    ax.set_title("Voronoi Partition by Volcano — Cities Colored by ABSOLUTE Risk")
    ax.set_xlabel("Longitude (°E)", fontsize=10)
    ax.set_ylabel("Latitude (°N)", fontsize=10)
    ax.grid(True, alpha=0.3)
    draw_colorbar(fig, ax, sm)

    fig.tight_layout()
    fig.savefig(outpath, dpi=220)
    plt.close(fig)

# -------------------------------
# PLOT 3 — Delaunay (Monitoring Network: Shared-Risk Corridors)
# -------------------------------

def plot_delaunay_shared_corridors(volcanoes, cities, corridor_km: float, outpath: str) -> Tuple[int, int, List[Tuple[str,str,float]]]:
    pts = np.array([[v["lon"], v["lat"]] for v in volcanoes])
    tri = Delaunay(pts)

    fig = plt.figure(figsize=(9.0, 8.4))
    ax = fig.add_subplot(111)

    # Edges with threshold coding
    seen = set()
    total_edges = 0
    corridor_edges = 0
    corridor_pairs: List[Tuple[str,str,float]] = []

    def edge_draw(i, j):
        nonlocal total_edges, corridor_edges
        v1 = volcanoes[i]; v2 = volcanoes[j]
        d = haversine_km(v1["lon"], v1["lat"], v2["lon"], v2["lat"])
        total_edges += 1
        if d <= corridor_km:
            corridor_edges += 1
            corridor_pairs.append((v1["name"], v2["name"], d))
            ax.plot([v1["lon"], v2["lon"]], [v1["lat"], v2["lat"]],
                    linewidth=2.8, color="red", alpha=0.85, zorder=3, label="_corridor")
        else:
            ax.plot([v1["lon"], v2["lon"]], [v1["lat"], v2["lat"]],
                    linewidth=1.1, color="gray", alpha=0.7, zorder=2, label="_normal")

    for simplex in tri.simplices:
        a, b, c = simplex
        for i, j in [(a,b), (b,c), (c,a)]:
            key = tuple(sorted((i, j)))
            if key in seen: 
                continue
            seen.add(key)
            edge_draw(*key)

    # Overlay cities colored by risk (CRITICAL FIX 2B)
    city_rows = compute_city_metrics(cities, volcanoes)
    xs = [r["lon"] for r in city_rows]
    ys = [r["lat"] for r in city_rows]
    risks = [r["risk"] for r in city_rows]

    norm = Normalize(vmin=0.0, vmax=10.0)
    cmap = plt.get_cmap("YlOrRd")
    sm = ScalarMappable(norm=norm, cmap=cmap)

    ax.scatter(xs, ys, c=risks, cmap=cmap, vmin=0, vmax=10,
               s=80, edgecolors="black", linewidths=1, alpha=0.8,
               zorder=4, label="City (risk-colored)")

    # Volcano markers on top
    volcano_scatter(ax, volcanoes)
    label_volcanoes(ax, volcanoes)

    # Legend for edges
    l1, = ax.plot([], [], color="red", linewidth=2.8, label=f"Shared Risk Corridor (≤ {int(corridor_km)} km)")
    l2, = ax.plot([], [], color="gray", linewidth=1.1, label="Proximity Link (> threshold)")
    ax.legend(handles=[l1, l2], loc="best")

    # Explanation textbox (MEDIUM FIX 4)
    explanation = (f"Threshold: {int(corridor_km)} km\n"
                   "Rationale: Volcanic ashfall often affects areas up to ~100 km.\n"
                   "Corridors ≤ threshold mark zones where eruptions from either\n"
                   "volcano may create overlapping hazards (monitor jointly).")
    ax.text(0.02, 0.98, explanation, transform=ax.transAxes, va="top", fontsize=8,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="wheat", alpha=0.8), zorder=15)

    # Small colorbar to the right (for city risk)
    divider = make_axes_locatable(ax)
    cax = divider.append_axes("right", size="3%", pad=0.1)
    cbar = fig.colorbar(sm, cax=cax)
    cbar.set_label("City risk (0–10)")

    ax.set_title("Volcanic Monitoring Network — Delaunay Triangulation\nShared-Risk Corridors highlight closely coupled volcano pairs")
    ax.set_xlabel("Longitude (°E)", fontsize=10)
    ax.set_ylabel("Latitude (°N)", fontsize=10)
    ax.grid(True, alpha=0.3)

    fig.tight_layout()
    fig.savefig(outpath, dpi=220)
    plt.close(fig)

    return total_edges, corridor_edges, corridor_pairs

# -------------------------------
# Summary (MEDIUM FIX 3)
# -------------------------------

def generate_risk_summary(cities, volcanoes, total_edges: int, corridor_edges: int,
                          corridor_pairs: List[Tuple[str,str,float]]) -> str:
    """
    Global, multi-volcano summary:
      - top 3 highest-risk cities
      - counts & lists by zones (critical <10, high 10–30, moderate 30–60, low ≥60)
      - network analysis (edges and corridor pairs)
    """
    city_rows = compute_city_metrics(cities, volcanoes)
    # Sort by risk (desc)
    city_rows.sort(key=lambda r: r["risk"], reverse=True)

    # Categorize by distance
    critical = [r for r in city_rows if r["distance_km"] < 10]
    high     = [r for r in city_rows if 10 <= r["distance_km"] < 30]
    moderate = [r for r in city_rows if 30 <= r["distance_km"] < 60]
    low      = [r for r in city_rows if r["distance_km"] >= 60]

    lines = []
    lines.append("="*34)
    lines.append(" RISK ASSESSMENT SUMMARY (Global) ")
    lines.append("="*34)
    lines.append("")
    lines.append("TOP 3 HIGHEST RISK CITIES:")
    for r in city_rows[:3]:
        lines.append(f"- {r['name']} → {r['nearest']} ({r['distance_km']:.1f} km, Risk: {r['risk']:.1f}/10)")
    if len(city_rows) == 0:
        lines.append("- (no cities)")

    def list_names(rows): 
        return ", ".join([r["name"] for r in rows]) if rows else "(none)"

    lines.append("")
    lines.append("CITIES BY RISK ZONE:")
    lines.append(f"- Critical (<10 km): {len(critical)}  | {list_names(critical)}")
    lines.append(f"- High (10–30 km):  {len(high)}   | {list_names(high)}")
    lines.append(f"- Moderate (30–60): {len(moderate)} | {list_names(moderate)}")
    lines.append(f"- Low (≥60 km):     {len(low)}    | {list_names(low)}")

    lines.append("")
    lines.append("VOLCANIC NETWORK ANALYSIS (Delaunay):")
    lines.append(f"- Total edges: {total_edges}")
    lines.append(f"- Shared risk corridors (≤ threshold): {corridor_edges}")
    if corridor_pairs:
        lines.append("- Corridor pairs:")
        for (a, b, d) in sorted(corridor_pairs, key=lambda x: x[2]):
            lines.append(f"    • {a} ↔ {b} ({d:.1f} km)")
    else:
        lines.append("- Corridor pairs: (none)")

    return "\n".join(lines)

# -------------------------------
# Main
# -------------------------------

def main():
    parser = argparse.ArgumentParser(description="Volcanic Risk with Voronoi & Delaunay (shared-risk corridors).")
    parser.add_argument("--volcano_csv", type=str, default="volcanoes.csv", help="Volcano CSV (name,longitude,latitude)")
    parser.add_argument("--cities_csv", type=str, default="cities.csv", help="Cities CSV (name,longitude,latitude)")
    parser.add_argument("--focus_volcano", type=str, default="Etna", help="Which volcano to focus bands on (labels show all).")
    parser.add_argument("--bands", type=str, default=None,
                        help='Per-volcano band config, e.g. "Etna:10,30,60;Vesuvius:8,25,50"')
    parser.add_argument("--corridor_km", type=float, default=150.0, help="Shared-risk corridor threshold (km).")
    parser.add_argument("--outdir", type=str, default="outputs", help="Output directory.")
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    # Load
    volcanoes = load_csv(args.volcano_csv)
    cities = load_csv(args.cities_csv)

    # Validate focus exists (for band lookup; plots show all volcanoes regardless)
    focus = None
    for v in volcanoes:
        if v["name"].lower().strip() == args.focus_volcano.lower().strip():
            focus = v; break
    if focus is None:
        raise ValueError(f"Focus volcano '{args.focus_volcano}' not found in {args.volcano_csv}")

    per_volcano_bands = parse_bands_arg(args.bands)

    # ---- PLOT 1
    composite_path = os.path.join(args.outdir, "composite_risk_map.png")
    plot_composite_risk(volcanoes, cities, per_volcano_bands, composite_path)

    # ---- PLOT 2
    voronoi_path = os.path.join(args.outdir, "voronoi_absolute_risk.png")
    plot_voronoi_absolute_risk(volcanoes, cities, voronoi_path)

    # ---- PLOT 3
    delaunay_path = os.path.join(args.outdir, "delaunay_shared_corridors.png")
    total_edges, corridor_edges, corridor_pairs = plot_delaunay_shared_corridors(
        volcanoes, cities, args.corridor_km, delaunay_path
    )

    # ---- SUMMARY
    summary = generate_risk_summary(cities, volcanoes, total_edges, corridor_edges, corridor_pairs)
    print("\n" + summary + "\n")
    with open(os.path.join(args.outdir, "risk_summary.txt"), "w", encoding="utf-8") as f:
        f.write(summary + "\n")

if __name__ == "__main__":
    main()
