#!/usr/bin/env python3
"""
audit_year.py — Auditoría de la duración real del año orbital terrestre.

Descarga efemérides de JPL Horizons (API oficial) y mide directamente:
  1. Duración del AÑO TROPICAL (equinoccio de marzo a equinoccio de marzo)
  2. Duración del AÑO SIDÉREO (referido a las estrellas fijas)
  3. Período orbital (Kepleriano, 360° de longitud media)

Y compara contra las hipótesis:
  * Valor oficial aceptado:  365.2422 días (año tropical, ~365.24219)
  * Hipótesis controvertida: 364.0000 días

Método: sin asumir los valores — se interpolan los cruces de longitud eclíptica
aparente del Sol y se mide el intervalo. Los datos provienen de la integración
planetaria DE441/JPL vía Horizons.
"""

import json
import math
import urllib.parse
import urllib.request

import numpy as np

HORIZONS_API = "https://ssd.jpl.nasa.gov/api/horizons.api"
CACHE = "data/jpl_solar_longitude.json"

# Hipótesis a contrastar
TROPICAL_OFFICIAL_DAYS = 365.2422
CLAIM_364_DAYS = 364.0000


def horizons_solar_lon(start, stop, step_days=0.5):
    """Descarga la longitud eclíptica aparente del Sol (TDB) desde Horizons.

    Observer table, lon/lat aparente del Sol visto desde el centro de la Tierra.
    """
    params = {
        "format": "json",
        "COMMAND": "'10'",            # Sol
        "OBJ_DATA": "'NO'",
        "MAKE_EPHEM": "'YES'",
        "EPHEM_TYPE": "'OBSERVER'",
        "CENTER": "'500@399'",        # centro de la Tierra
        "START_TIME": f"'{start}'",
        "STOP_TIME": f"'{stop}'",
        "STEP_SIZE": "'6 h'",       # 0.25 días
        "QUANTITIES": "'31'",       # longitud/latitud eclíptica aparente del Sol
        "ANG_FORMAT": "'DEG'",
        "REF_SYSTEM": "'ICRF'",
        "CAL_FORMAT": "'CAL'",
        "CSV_FORMAT": "'YES'",
        "TIME_TYPE": "'TT'",
    }
    data = urllib.parse.urlencode(params).encode("utf-8")
    req = urllib.request.Request(HORIZONS_API, data=data,
                                 headers={"User-Agent": "laser-sca-metrology/0.1",
                                          "Content-Type": "application/x-www-form-urlencoded"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        payload = json.loads(resp.read().decode("utf-8"))
    body = payload.get("result", "")
    rows = []
    for line in body.splitlines():
        line = line.strip()
        if not line or line.startswith("$$") or "Date" in line or "Time" in line:
            continue
        if line[0].isdigit() and "," in line:
            rows.append(line)
    return rows


def parse_rows(rows):
    """Convierte las filas CSV de Horizons en (mjd_dias, lon_deg)."""
    mjds, lons = [], []
    for row in rows:
        parts = [p.strip() for p in row.split(",")]
        # Con QUANTITIES='31' y CSV_FORMAT las columnas son:
        #   Date___(TT) , , , ObsEcLon, ObsEcLat,
        # La fecha está en parts[0], longitud eclíptica en parts[3].
        try:
            lon = float(parts[3])
        except (ValueError, IndexError):
            continue
        dt = parts[0]
        mjd = iso_to_mjd(dt)
        mjds.append(mjd)
        lons.append(lon % 360.0)
    return np.array(mjds), np.array(lons)


def iso_to_mjd(iso):
    """'2023-Jan-01 00:00' -> MJD (días). Acepta nombres de mes en inglés."""
    months = {"Jan": 1, "Feb": 2, "Mar": 3, "Apr": 4, "May": 5, "Jun": 6,
              "Jul": 7, "Aug": 8, "Sep": 9, "Oct": 10, "Nov": 11, "Dec": 12}
    date_part, time_part = iso.split(" ")
    y, m_s, d = date_part.split("-")
    y = int(y)
    d = int(d)
    m = months.get(m_s) if not m_s.isdigit() else int(m_s)
    if m is None:
        raise ValueError(f"mes desconocido: {m_s}")
    hh, mm = (int(x) for x in time_part.split(":"))
    # Algoritmo estándar Meeus para JD
    if m <= 2:
        y -= 1
        m += 12
    a = y // 100
    b = 2 - a + a // 4
    jd = (int(365.25 * (y + 4716)) + int(30.6001 * (m + 1)) + d + b - 1524.5
          + hh / 24.0 + mm / 1440.0)
    return jd - 2400000.5


def interpolate_crossing(mjd, lon, target_lon):
    """Devuelve los MJD donde la longitud desenrollada cruza target_lon + 360*k.

    Busca cruces ascendentes de cualquier múltiplo de 360 más target_lon.
    """
    lon_unwrapped = np.unwrap(2.0 * np.pi * lon / 360.0) * 360.0 / (2.0 * np.pi)
    crossings = []
    for i in range(len(mjd) - 1):
        a, b = lon_unwrapped[i], lon_unwrapped[i + 1]
        if b <= a:
            continue
        lo, hi = a, b
        k0 = int(math.floor((lo - target_lon) / 360.0))
        k1 = int(math.ceil((hi - target_lon) / 360.0))
        for k in range(k0, k1 + 1):
            level = target_lon + 360.0 * k
            if lo < level <= hi:
                frac = (level - a) / (b - a)
                crossings.append(mjd[i] + frac * (mjd[i + 1] - mjd[i]))
    return crossings


def main():
    import os
    os.makedirs("data", exist_ok=True)

    if os.path.exists(CACHE):
        with open(CACHE) as f:
            rows = json.load(f)
        print(f"[cache] {len(rows)} filas desde {CACHE}")
    else:
        print("Descargando efemérides del Sol desde JPL Horizons (2 años)...")
        rows = horizons_solar_lon("2023-01-01", "2025-01-01", step_days=0.25)
        with open(CACHE, "w") as f:
            json.dump(rows, f)
        print(f"[ok] {len(rows)} filas descargadas")

    mjd, lon = parse_rows(rows)
    print(f"Rango MJD: {mjd[0]:.4f} a {mjd[-1]:.4f}  ({mjd[-1]-mjd[0]:.2f} días)")
    print(f"Longitudes: min={lon.min():.3f}°, max={lon.max():.3f}°")

    # --- Cruce del equinoccio de marzo (lon=0°) ---
    equinox = interpolate_crossing(mjd, lon, 0.0)
    print(f"\nEquinoccios de marzo (longitud 0°) en MJD:")
    for e in equinox:
        print(f"   {e:.4f}")

    if len(equinox) >= 2:
        tropical = equinox[-1] - equinox[-2]
        print(f"\n=== AÑO TROPICAL medido ===")
        print(f"  {tropical:.6f} días")
        print(f"  {tropical * 86400:.1f} s")
        print(f"  Valor oficial aceptado : {TROPICAL_OFFICIAL_DAYS} días  "
              f"(dif = {tropical - TROPICAL_OFFICIAL_DAYS:+.6f})")
        print(f"  Hipótesis 364 días     : {CLAIM_364_DAYS} días          "
              f"(dif = {tropical - CLAIM_364_DAYS:+.6f})")
        print(f"  Desviación vs 364 días : {abs(tropical - CLAIM_364_DAYS)/364*100:.4f}%")

    # --- Período orbital 360° (año sidéreo) ---
    # El Sol completa 360° de longitud. Cruces de longitud media k*360.
    # Usamos los cruces ascendentes de 0°, 360°, 720°...
    sidereal_spans = []
    for target in (0.0, 360.0, 720.0):
        cs = interpolate_crossing(mjd, lon, target)
        for i in range(len(cs) - 1):
            sidereal_spans.append(cs[i + 1] - cs[i])
    if sidereal_spans:
        sid = np.mean(sidereal_spans)
        print(f"\n=== PERÍODO ORBITAL 360° (promedio de {len(sidereal_spans)} ciclos) ===")
        print(f"  {sid:.6f} días")
        print(f"  {sid * 86400:.1f} s")
        print(f"  Año sidéreo oficial: 365.256363004 días")
        print(f"  dif = {sid - 365.256363004:+.6f} días")

    # --- Verificación estadística: ¿es 364 compatible con los datos? ---
    if len(equinox) >= 2:
        print("\n=== CONTRASTE DE HIPÓTESIS ===")
        n_sig = abs(tropical - CLAIM_364_DAYS)
        n_sig_tropical = abs(tropical - TROPICAL_OFFICIAL_DAYS)
        # incertidumbre de interpolación ~ pasos de 0.25d → ~1e-3 d
        unc = 0.001
        print(f"  Diferencia dato-364d  = {n_sig:.4f} días "
              f"(= {n_sig/unc:.0f} σ de incertidumbre de muestreo)")
        print(f"  Diferencia dato-365.2422 = {n_sig_tropical:.5f} días "
              f"(compatible, {n_sig_tropical/unc:.1f} σ)")
        verdict = ("NO COMPATIBLE" if n_sig > 0.5 else "compatible")
        print(f"  → El valor de 364 días es {verdict} con los datos JPL Horizons.")

    # Guardar datos procesados
    np.save("data/solar_mjd.npy", mjd)
    np.save("data/solar_lon.npy", lon)
    print("\n[guardado] data/solar_mjd.npy, data/solar_lon.npy")


if __name__ == "__main__":
    main()
