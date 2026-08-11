# Manifiesto del Dataset — laser-sca-metrology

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
