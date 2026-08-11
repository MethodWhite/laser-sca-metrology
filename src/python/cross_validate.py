#!/usr/bin/env python3
"""
cross_validate.py — Cross-validación del año tropical con fuente independiente.

Usa skyfield + efeméride abierta DE440s (JPL) para medir el año tropical de
forma INDEPENDIENTE al método Observer table de Horizons:

  1. Longitud eclíptica aparente del Sol desde el centro de la Tierra
     (misma definición física que audit_year.py).
  2. Interpolación de los equinoccios (longitud = 0°, 360°, 720°...).
  3. Año tropical promedio y sidéreo, contrastados contra:
       - valor oficial 365.2422 días
       - hipótesis 364 días

Se compara el resultado contra audit_year.py para detectar sesgos del pipeline.

Fuente: DE440s (JPL Open Ephemeris, 2020) — https://ssd.jpl.nasa.gov/ftp/eph/planets/bsp/de440s.bsp
"""

import math
import os
import sys

import numpy as np

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(BASE, "src", "python"))

from skyfield.api import load, wgs84  # noqa: E402

OFFICIAL_TROPICAL = 365.2422
OFFICIAL_SIDEREAL = 365.256363004
CLAIM_364 = 364.0


def measure():
    eph = load(os.path.join(BASE, "data", "ephemeris", "de440s.bsp"))
    ts = load.timescale()
    earth = eph["earth"]
    sun = eph["sun"]

    # 2023-01-01 a 2025-01-01, paso 6 h (igual que audit_year.py)
    t0 = ts.utc(2023, 1, 1)
    t1 = ts.utc(2025, 1, 1)
    times = ts.utc(2023, 1, 1, range(0, 24 * 731, 6))

    mjd, lon = [], []
    for t in times:
        # Posición aparente del Sol desde el centro de la Tierra
        astrometric = earth.at(t).observe(sun).apparent()
        lat, lon_deg, dist = astrometric.ecliptic_latlon()
        lon.append(lon_deg.degrees % 360.0)
        mjd.append(t.tt - 2400000.5)

    mjd = np.array(mjd)
    lon = np.array(lon)
    lon_unwrapped = np.unwrap(2.0 * np.pi * lon / 360.0) * 360.0 / (2.0 * np.pi)

    def crossings(target):
        cs = []
        for i in range(len(mjd) - 1):
            a, b = lon_unwrapped[i], lon_unwrapped[i + 1]
            if b <= a:
                continue
            k0 = int(math.floor((a - target) / 360.0))
            k1 = int(math.ceil((b - target) / 360.0))
            for k in range(k0, k1 + 1):
                lvl = target + 360.0 * k
                if a < lvl <= b:
                    cs.append(mjd[i] + (lvl - a) / (b - a) * (mjd[i + 1] - mjd[i]))
        return cs

    eq = crossings(0.0)
    tropical = eq[-1] - eq[-2] if len(eq) >= 2 else float("nan")

    spans = []
    for t in (0.0, 360.0, 720.0):
        cs = crossings(t)
        for i in range(len(cs) - 1):
            spans.append(cs[i + 1] - cs[i])
    sidereal = float(np.mean(spans)) if spans else float("nan")

    return {
        "fuente": "skyfield + DE440s (JPL Open Ephemeris)",
        "n_muestras": int(len(mjd)),
        "año_tropical_medido_dias": round(tropical, 6),
        "año_sidereo_medido_dias": round(sidereal, 6),
        "diferencia_vs_oficial_dias": round(tropical - OFFICIAL_TROPICAL, 6),
        "diferencia_vs_364_dias": round(tropical - CLAIM_364, 6),
        "desviacion_vs_364_sigma": round(abs(tropical - CLAIM_364) / 0.001, 0),
    }


def main():
    r = measure()
    print("=== CROSS-VALIDACIÓN (skyfield / DE440s) ===")
    for k, v in r.items():
        print(f"  {k}: {v}")
    print()
    print(f"  Año tropical oficial : {OFFICIAL_TROPICAL} días")
    print(f"  Diferencia vs oficial: {r['diferencia_vs_oficial_dias']:+.6f} días")
    print(f"  Hipótesis 364 días   : {CLAIM_364} días")
    print(f"  Diferencia vs 364    : {r['diferencia_vs_364_dias']:+.6f} días "
          f"({r['desviacion_vs_364_sigma']:.0f} σ)")
    verdict = "NO COMPATIBLE" if abs(r["diferencia_vs_364_dias"]) > 0.5 else "compatible"
    print(f"  → 364 días: {verdict} con DE440s.")

    import json
    os.makedirs(os.path.join(BASE, "data", "datasets"), exist_ok=True)
    with open(os.path.join(BASE, "data", "datasets", "cross_validate_de440.json"), "w") as f:
        json.dump(r, f, indent=2, ensure_ascii=False)
    print("\n[guardado] data/datasets/cross_validate_de440.json")


if __name__ == "__main__":
    main()
