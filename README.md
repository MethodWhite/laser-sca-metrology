# laser-sca-metrology

Verificación técnica de la propuesta: **"Sistema de Medición Láser y Objetivos de Comprobación"**.

Núcleo de simulación en **C** (control/precisión de hardware) + análisis de auditoría de datos en **Python** (numpy/scipy).

## Hipótesis a comprobar

1. ¿Puede un láser con *Self-Mixing Interferometry* (SMI) medir distancias absolutas con precisión?
2. ¿Puede auto-calibrarse en tiempo real sin pérdida de señal?
3. ¿Puede esta lógica (SCA + correlación) auditar datasets públicos (JPL Horizons, DSN, LLR) y detectar mediciones manipuladas, p. ej. la controversia del año de 364 días vs 365.2422 días?

## Estructura

```
src/c/          Núcleo de simulación SMI (Lang-Kobayashi), extracción de fase, SNR
src/python/     Auditoría estadística de efemérides JPL Horizons
data/           Datasets descargados
results/        Salidas numéricas y gráficas
tests/          Tests de verificación
docs/           Informe de verificación
```

## Compilación

```
make
```

## Uso

```
# Simulación SMI (núcleo C)
./build/smi_sim --distance 1.5 --wavelength 850e-9 --coherence 1e3

# Auditoría del año orbital real desde JPL Horizons
python3 src/python/audit_year.py
```
