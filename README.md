# Proyecto APAIT · Grupo N: Llenado del Lago Eyre Norte (2019)

Análisis de la evolución mensual de la superficie inundada del Lago Eyre Norte (Australia) entre marzo y agosto de 2019: extensión máxima, mapa de frecuencia de agua y validación frente a JRC Global Surface Water.

## Estructura del repositorio

| Archivo      | Descripción                                                                                           |
| :----------- | :---------------------------------------------------------------------------------------------------- |
| `script1.js` | Preprocesado, comprobación de colecciones, comparativa Landsat 8 vs. MODIS y serie mensual 2019.      |
| `script2.js` | Comparativa de índices (NDWI vs. MNDWI), umbrales (`0.0` vs. Otsu), histogramas y mapa de frecuencia. |
| `script3.js` | Validación mes a mes de Landsat 8 frente a `JRC/GSW1_4/MonthlyHistory` (2019).                        |

## Datos y parámetros comunes

- **AOI:** `ee.Geometry.Rectangle([136.60, -29.20, 137.95, -27.75])` (Lago Eyre Norte, Australia).
- **Periodo:** `2019-03-01` a `2019-09-01` (marzo–agosto de 2019 completos).
- **Colecciones:**
  - `LANDSAT/LC08/C02/T1_L2` (30 m): `CLOUD_COVER < 30%`, máscara `QA_PIXEL` (bits 1, 3 y 4), escalado `× 0.0000275 - 0.2` y `clamp(0, 1)`.
  - `MODIS/061/MOD09A1` (500 m, `script1.js`): máscara `StateQA` (bits 0, 1 y 2), escalado `× 0.0001` y `clamp(0, 1)`.
  - `JRC/GSW1_4/MonthlyHistory` (30 m, 2019, `script3.js`): referencia de validación mensual.
- **Detección de agua:** `MNDWI > 0.0` (Xu, 2006) + filtro anti-sal `SWIR1 < 0.20`

## Orden de ejecución y trazabilidad (figuras y cifras)

1. **`script1.js`** — *Preprocesado, Landsat 8 vs. MODIS y serie 2019*
   - **Consola:** comprobación de colecciones (`51` escenas filtradas, **Diap. 2**), serie mensual L8 y MODIS en km² (**Diap. 4** y pico de julio `4386 km²` en **Diap. 6**), y gráfico *Evolución de la superficie inundada · Landsat 8* (**Diap. 4**).
   - **Capas / Drive (`APAIT`, 100 m):** `L8_Julio_2019_RGB_Sucia` (**Diap. 1**) y `L8_Julio_2019_RGB_QAPIXEL` (**Diap. 2**), además de capas SWIR, RGB mensuales y comparación L8 vs. MODIS.

2. **`script2.js`** — *NDWI vs. MNDWI, umbralización (`0.0` vs. Otsu) y frecuencia*
   - **Consola:** comparación NDWI vs. MNDWI + anti-sal, histogramas de MNDWI y umbrales `0.0` vs. Otsu (marzo y julio), y gráfico *Comparativa mensual: NDWI vs. MNDWI (0.0) vs. MNDWI (Otsu)* (**Diap. 3**).
   - **Capas / Drive (`APAIT`, 100 m):** `Umbrales_Julio` (**Diap. 3**) y `Frecuencias` (**Diap. 4**, frecuencia de agua marzo–agosto 2019).

3. **`script3.js`** — *Validación: contraste mes a mes con JRC*
   - **Consola:** tabla mensual en la zona común con dato válido de JRC (`% dato`, L8, JRC, acuerdo, comisión, omisión e `IoU` en decimal `0–1`, mostrado en `%` en **Diap. 5**). No genera capas ni exportaciones.