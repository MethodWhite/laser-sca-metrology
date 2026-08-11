#!/usr/bin/env python3
"""
build_dataset.py — Consolida toda la data generada en datasets estructurados.

Genera:
  data/datasets/
    jpl_solar_longitude.csv    Efemérides JPL Horizons (MJD, longitud eclíptica)
    jpl_year_audit.csv         Medición del año tropical/sidéreo vs hipótesis
    smi_simulation.csv         Resultados del núcleo C (coherencia, feedback, link budget, SNR)
    audit_verdict.json         Veredicto estructurado de la auditoría
    MANIFEST.md                Manifiesto de fuentes y reproducibilidad

Requisitos: pandas, numpy. Los .npy y el cache JSON deben existir (ejecutar
audit_year.py y smi_core primero).
"""

import json
import math
import os
import subprocess
import sys

import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DATA = os.path.join(BASE, "data")
OUT = os.path.join(DATA, "datasets")


def build_jpl_csv():
    """Convierte el cache JSON de Horizons a CSV limpio (MJD, ObsEcLon)."""
    months = {"Jan": 1, "Feb": 2, "Mar": 3, "Apr": 4, "May": 5, "Jun": 6,
              "Jul": 7, "Aug": 8, "Sep": 9, "Oct": 10, "Nov": 11, "Dec": 12}
    cache = os.path.join(DATA, "jpl_solar_longitude.json")
    if not os.path.exists(cache):
        print("[skip] jpl_solar_longitude.json no existe — corre audit_year.py")
        return None
    with open(cache) as f:
        rows = json.load(f)
    recs = []
    for row in rows:
        parts = [p.strip() for p in row.split(",")]
        try:
            lon = float(parts[3])
        except (ValueError, IndexError):
            continue
        dt = parts[0]
        date_part, time_part = dt.split(" ")
        y, m_s, d = date_part.split("-")
        m = months.get(m_s) if not m_s.isdigit() else int(m_s)
        hh, mm = (int(x) for x in time_part.split(":"))
        mjd = int(365.25 * (int(y) + 4716)) + int(30.6001 * (int(m) + 1)) + int(d) \
              - 2 + (int(y) - int(y) // 100 * 100) // 4 - (int(y) // 100) // 4 \
              + hh / 24.0 + mm / 1440.0 - 2400000.5
        recs.append({"mjd_dias": mjd, "sol_ecliptic_lon_deg": lon % 360.0,
                     "year": int(y), "month": int(m), "day": int(d),
                     "hour_ut": hh, "minute_ut": mm})
    df = pd.DataFrame(recs).sort_values("mjd_dias").reset_index(drop=True)
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, "jpl_solar_longitude.csv")
    df.to_csv(path, index=False)
    print(f"[ok] jpl_solar_longitude.csv: {len(df)} filas")
    return df


def run_smi_sim(args):
    """Ejecuta el binario C smi_core y parsea las líneas clave."""
    bin_path = os.path.join(BASE, "build", "smi_core")
    if not os.path.exists(bin_path):
        print("[skip] smi_core no compilado — corre make")
        return None
    out = subprocess.run([bin_path] + args, capture_output=True, text=True).stdout
    vals = {}
    for line in out.splitlines():
        if "=" in line:
            key, _, val = line.partition("=")
            key = key.strip()
            val = val.strip().replace("W", "").replace("m", "").strip()
            try:
                vals[key] = float(val)
            except ValueError:
                pass
    return vals


def build_smi_csv():
    """Barrido de distancias con el núcleo C para el dataset de simulación."""
    scenarios = [
        ("lab_0.5m", ["--distance", "0.5"]),
        ("lab_10m", ["--distance", "10"]),
        ("mid_1km", ["--distance", "1000", "--coherence", "1e3"]),
        ("ground_10km", ["--distance", "10000", "--coherence", "1e3"]),
        ("orbit_400km", ["--distance", "400000", "--coherence", "1e4"]),
        ("moon_384Mm", ["--distance", "384400000", "--coherence", "1e5",
                        "--linewidth", "1e3", "--power", "1e-3"]),
    ]
    recs = []
    for name, args in scenarios:
        v = run_smi_sim(args)
        if v is None:
            return None
        recs.append({
            "scenario": name,
            "distance_m": float(args[1]),
            "linewidth_hz": v.get("Delta_nu=1.000e+06 Hz") or 1e6,
            "feedback_param_C": v.get("Parametro de feedback C") or float("nan"),
            "fringe_contrast_V": v.get("Contraste de franjas V") or float("nan"),
            "P_return_diffuse_W": v.get("P_retorno (difuso)") or float("nan"),
            "P_return_retro_W": v.get("P_retorno (retroreflector)") or float("nan"),
            "SNR_diffuse": v.get("SNR fotones/s (difuso)") or float("nan"),
            "SNR_retro": v.get("SNR fotones/s (retro)") or float("nan"),
        })
    df = pd.DataFrame(recs)
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, "smi_simulation.csv")
    df.to_csv(path, index=False)
    print(f"[ok] smi_simulation.csv: {len(df)} escenarios")
    return df


def build_audit_csv(df_jpl):
    """Re-usa los .npy guardados por audit_year.py para el veredicto."""
    mjd_path = os.path.join(DATA, "solar_mjd.npy")
    lon_path = os.path.join(DATA, "solar_lon.npy")
    if not (os.path.exists(mjd_path) and os.path.exists(lon_path)):
        print("[skip] .npy no existen — corre audit_year.py")
        return None
    mjd = np.load(mjd_path)
    lon = np.load(lon_path)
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

    official_tropical = 365.2422
    official_sidereal = 365.256363004
    claim_364 = 364.0
    unc = 0.001  # incertidumbre de muestreo (paso 6h)

    verdict = {
        "año_tropical_medido_dias": round(tropical, 6),
        "año_tropical_oficial_dias": official_tropical,
        "diferencia_vs_oficial_dias": round(tropical - official_tropical, 6),
        "desviacion_vs_oficial_sigma": round(abs(tropical - official_tropical) / unc, 1),
        "año_sidereo_medido_dias": round(sidereal, 6),
        "año_sidereo_oficial_dias": official_sidereal,
        "diferencia_vs_sidereo_dias": round(sidereal - official_sidereal, 6),
        "hipotesis_364_dias": claim_364,
        "diferencia_vs_364_dias": round(tropical - claim_364, 6),
        "desviacion_vs_364_sigma": round(abs(tropical - claim_364) / unc, 0),
        "veredicto_364": "NO COMPATIBLE" if abs(tropical - claim_364) > 0.5 else "compatible",
        "veredicto_oficial": "COMPATIBLE" if abs(tropical - official_tropical) < 0.05 else "incompatible",
        "incertidumbre_muestreo_dias": unc,
        "fuente": "JPL Horizons DE441 (Observer, ObsEcLon del Sol, centro Tierra)",
        "n_muestras": int(len(mjd)),
    }
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, "jpl_year_audit.csv")
    pd.DataFrame([{k: v for k, v in verdict.items() if k != "fuente"}]).to_csv(path, index=False)
    with open(os.path.join(OUT, "audit_verdict.json"), "w") as f:
        json.dump(verdict, f, indent=2, ensure_ascii=False)
    print(f"[ok] jpl_year_audit.csv + audit_verdict.json")
    return verdict


def write_manifest():
    man = """# Manifiesto del Dataset — laser-sca-metrology

## Fuentes
- **JPL Horizons API** (NASA/JPL, DE441): longitud eclíptica aparente del Sol
  (ObsEcLon) vista desde el centro de la Tierra.
  - COMMAND='10' (Sol), CENTER='500@399' (Tierra geocéntrico)
  - Periodo: 2023-01-01 a 2025-01-01, paso 6 h, TIME_TYPE=TT
  - Consulta: 2026-08-11. URL: https://ssd.jpl.nasa.gov/api/horizons.api
- **Núcleo C de simulación SMI** (`src/c/smi_core.c`): modelo Lang-Kobayashi,
  coherencia, link budget difuso/retroreflector, SNR fotónico.

## Reproducibilidad
- Compilador: gcc 16.1.1, `-O2 -Wall -Wextra -std=c11`
- Python: 3.14.6, numpy 2.4.6, pandas 2.3.3, scipy 1.17.1
- Comandos:
  ```
  make test
  python3 src/python/audit_year.py
  python3 src/python/build_dataset.py
  ```
- Semillas RNG: no usadas (determinista).

## Archivos
| Archivo | Contenido |
|---|---|
| jpl_solar_longitude.csv | MJD + longitud eclíptica del Sol (2 años, paso 6h) |
| jpl_year_audit.csv | Año tropical/sidéreo medidos vs hipótesis |
| audit_verdict.json | Veredicto estructurado |
| smi_simulation.csv | Resultados del modelo SMI por escenario |
"""
    path = os.path.join(OUT, "MANIFEST.md")
    with open(path, "w") as f:
        f.write(man)
    print("[ok] MANIFEST.md")


def main():
    df_jpl = build_jpl_csv()
    df_smi = build_smi_csv()
    verdict = build_audit_csv(df_jpl)
    write_manifest()
    if verdict:
        print("\n=== VEREDICTO ===")
        print(json.dumps(verdict, indent=2, ensure_ascii=False))
    else:
        print("\n[advertencia] faltan datos — corre make + audit_year.py primero")


if __name__ == "__main__":
    main()
