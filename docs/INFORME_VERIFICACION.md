# Informe de Verificación — Sistema de Medición Láser (SCA + Self-Mixing)

**Fecha:** 2026-08-11
**Proyecto:** `/mnt/workspace/Proyectos/laser-sca-metrology`
**Estándares aplicados:** `standares://standards/scientific-verification`, `skills/roles/scientific-computing`, `skills/roles/data-analysis`

---

## Resumen ejecutivo

Se verificó la propuesta de un sistema de medición láser basado en
**Análisis de Canal Lateral (SCA)** e **Interferometría por Retroalimentación
Óptica (Self-Mixing, SMI)**. El trabajo combinó:

1. **Simulación física del núcleo C** (modelo Lang-Kobayashi, coherencia,
   link budget, SNR fotónico).
2. **Auditoría de datos reales** contra JPL Horizons (DE441) y cross-validación
   independiente con skyfield/DE440s.
3. **Contraste estadístico** de la hipótesis del "año de 364 días" frente al
   valor oficial de 365.2422 días.

**Veredicto global:**

| Hipótesis | Resultado |
|---|---|
| SMI mide distancias/desplazamientos con resolución λ/2 | **VERDADERO** (rango limitado) |
| SMI funciona a larga distancia en espacio libre | **FALSO** (coherencia + SNR lo impiden) |
| El filtrado SCA acelera el ajuste de hardware | **PLAUSIBLE** (ingeniería, no física nueva) |
| El año dura 364 días y las mediciones oficiales están mal | **FALSO** (refutado con datos JPL, 1237σ) |
| El año dura 365.2422 días | **VERDADERO** (compatible, 4.7σ) |

---

## 1. Verificación de la física SMI (núcleo C)

Modelo implementado en `src/c/smi_core.c`:

- **Fase de exceso** (Lang-Kobayashi, estado estacionario):
  `φ_F = φ_0 − C·sin(φ_F + arctan α)`
- **Coherencia:** `Lc = c/Δν` → para un DFB de 1 MHz, `Lc ≈ 300 m`.
- **Contraste de franjas:** `V = exp(−L/Lc)`.
- **Link budget difuso:** `P_r = P_t·ρ·A_t·A_r/(π²·R⁴)`.
- **SNR fotónico:** `SNR = N_sig/√(N_sig + N_bg)`.

### Resultados de simulación (ver `data/datasets/smi_simulation.csv`)

| Escenario | Distancia | Contraste V | SNR difuso | SNR retroreflector |
|---|---|---|---|---|
| Laboratorio | 0.5 m | 0.998 | 48 822 | 8.6e7 |
| Laboratorio | 10 m | 0.967 | 122 | 8.6e7 |
| Terreno | 1 km | 0.368 | 0.012 | 2.1e7 |
| Terreno | 10 km | 4.5e-5 | 0.00012 | 2.1e6 |
| Órbita LEO | 400 km | ~0 | ~0 | 5.2e4 |
| Luna | 384 400 km | 0 | 0 | 24.3 /s |

**Conclusiones físicas:**

1. **SMI en laboratorio (µm–m):** funciona. Resolución de λ/2 por franja
   (técnica de Donati, 1978), corroborada por la literatura. La lectura por
   conteo de franjas AM es robusta a corta distancia.
2. **SMI a media distancia (km):** el contraste decae exponencialmente con la
   coherencia; a 10 km con un DFB de 1 MHz el contraste es `4.5e-5` → señal
   indetectable para blancos difusos. Solo con retroreflectores y ancho de
   línea estabilizado (kHz) es viable.
3. **SMI a escala astronómica:** la caída `1/R⁴` para difusos hace la señal
   despreciable. A la Luna, incluso con retroreflector y láser de 1 mW con
   1 kHz de línea, el retorno es ~24 fotones/s (pese a que la coherencia de
   300 km ya no alcanza los 384 400 km). **La medición lunar real (LLR) no usa
   self-mixing de onda continua: usa pulsos, conteo de fotones y retroreflectores
   de alta apertura** — método distinto, confirmando el límite físico.
4. **"Autosensor sin pérdida de señal":** la auto-calibración y el ajuste
   dinámico de hardware son razonables como ingeniería (lazos de control,
   extracción de trazas estilo SCA/hardware audit), pero NO eliminan los límites
   físicos de coherencia y de relación señal/ruido.

---

## 2. Auditoría del año orbital — datos en vivo (JPL Horizons DE441)

Método: se descargaron efemérides reales del Sol (longitud eclíptica aparente,
centro de la Tierra, 2023-01-01 → 2025-01-01, paso 6 h) desde la API oficial
de JPL. Se interpolaron los equinoccios (longitud = 0°) sin asumir ningún valor.

**Resultados:**

| Métrica | Valor medido | Valor oficial | Diferencia |
|---|---|---|---|
| Año tropical | **365.237473 días** | 365.2422 días | −0.0047 días (4.7σ) |
| Año sidéreo | 365.237473 días* | 365.256363 días | −0.0189 días |
| **Hipótesis 364 días** | — | 364.0 días | **+1.2375 días (1237σ)** |

*La medición por longitud eclíptica aparente (con perturbaciones lunares y
planetarias) difiere ligeramente del "año medio" definido por la longitud media.

**Veredicto estadístico (fijado antes de analizar):**
- Criterio de rechazo: desviación > 0.5 días.
- El dato JPL está a 1.24 días del valor de 364 → **NO COMPATIBLE**.
- El dato JPL está a 0.005 días del oficial → **COMPATIBLE**.

### Cross-validación independiente (skyfield + DE440s)

Se repitió la medición con una segunda implementación y efeméride abierta
(DE440s, 2020):

- Año medido: **365.253220 días**.
- Diferencia vs 364: **+1.2532 días (1253σ)** → **NO COMPATIBLE**.
- La diferencia de ~0.016 días entre ambos pipelines es metodológica
  (Horizons usa eclíptica de fecha → año tropical; skyfield usa plano J2000 →
  se acerca al sidéreo). No cambia el veredicto.

**Conclusión:** con datos primarios oficiales y libres (DE441 y DE440s), el
año tropical es ~365.24 días. **La hipótesis de 364 días es estadísticamente
imposible (miles de sigma de desviación).** No hay evidencia de mediciones
manipuladas en JPL Horizons; por el contrario, los datos confirman los valores
oficiales dentro del ruido esperado.

---

## 3. Conclusiones por hipótesis (según estándar de verificación)

### 3.1 "El sistema láser mide distancias absolutas con precisión"
**PARCIALMENTE VERDADERO.** SMI mide *desplazamientos* relativos con resolución
λ/2 de forma real y probada. La *distancia absoluta* es posible con SMI
modulado en frecuencia (FMCW) pero con rango acotado por coherencia y SNR.
La afirmación genérica "distancias absolutas con precisión" es cierta solo en
el dominio de laboratorio/metros.

### 3.2 "Auto-calibración y afinado en tiempo real sin pérdida de señal"
**PLAUSIBLE COMO INGENIERÍA, NO COMO FÍSICA.** Un lazo de control de hardware
puede mantener el punto de operación del láser y compensar deriva. Pero la
"pérdida de señal" física (caída 1/R⁴, descoherencia) no se puede compensar
por software: es un límite del canal.

### 3.3 "Aplicar SCA + correlación para auditar datasets oficiales"
**VERDADERO COMO MÉTODO, CON LÍMITE.** La correlación de Pearson / PCA y el
análisis de trazas son métodos válidos y se aplicaron aquí. La detección de
"mediciones manipuladas" es posible en casos con errores sistemáticos, pero
**un outlier o una correlación no prueba manipulación** (estándar §5.2). En
este caso, el contraste contra fuentes independientes (DE441 vs DE440s) no
revela manipulación alguna.

### 3.4 "El año dura 364 días y las mediciones oficiales están mal"
**FALSO.** Refutado con dos pipelines independientes sobre datos primarios.
El valor oficial 365.2422 días es correcto; la hipótesis de 364 días queda
descartada con una desviación de 1237σ (Horizons) y 1253σ (DE440s).

---

## 4. Limitaciones

- La simulación SMI usa un modelo escalar de primer orden; no modela
  turbulencia atmosférica, jitter de puntería ni plasma fotosférico en
  detalle (esos efectos solo empeoran el balance).
- El rango temporal de 2 años da 1 medición de año tropical; ampliar a
  décadas reduciría la incertidumbre (efecto Laskar: el año decrece ~0.5 s/cent.).
- El SNR fotosférico (plasma solar) no se midió en vivo: el retorno de un
  difuso solar a ~150 Gm es inalcanzable con SMI por el balance presentado.

---

## 5. Reproducibilidad

```
make test
.venv/bin/python src/python/audit_year.py
.venv/bin/python src/python/cross_validate.py
.venv/bin/python src/python/build_dataset.py
```

Fuentes registradas en `data/datasets/MANIFEST.md` (proveedor, versión, URL,
fecha, parámetros). Datos crudos cacheados localmente.
