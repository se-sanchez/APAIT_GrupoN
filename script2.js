/*******************************************************************************
- 
-  APAIT · Proyecto GEE · Grupo N · Script 2
-  NDWI vs. MNDWI, UMBRALIZACIÓN (0.0 vs. OTSU) Y MAPA DE FRECUENCIA
-  Zona: Lago Eyre Norte, Australia · Marzo–Agosto de 2019 (Landsat 8 · 30 m).
- 
 ******************************************************************************/

// ===== 0. ZONA DE ESTUDIO Y PARÁMETROS ======================================
var aoi = ee.Geometry.Rectangle([136.60, -29.20, 137.95, -27.75]);

var INICIO       = '2019-03-01';
var FIN          = '2019-09-01';

var MAX_NUBES    = 30;              // Nubosidad <30% (igual que en Script 1)
var ESCALA_L8    = 30;              // 30m (resolucion Landsat 8)

// Criterios detección de agua
var UMBRAL_MNDWI = 0.0;             // 0,0 porque es donde Verde > SWIR1, Xu (2006)
var MAX_SWIR1    = 0.20;            // Filtro anti-sal: pasados 20% es dificil que sea agua
var USAR_OTSU    = false;           // Cambiar a true si tras ver el mapa preferimos Otsu

Map.centerObject(aoi, 8);
Map.addLayer(ee.Image().paint(aoi, 0, 2), {palette: ['yellow']}, '0. AOI Lago Eyre Norte');

var KM2 = ee.Image.pixelArea().divide(1e6); // Area de cada pixel pasado de m2 a km2

// Funcion auxiliar para sacar km2 de cualquier mascara 0/1
function km2(mascara) {
  return ee.Number(mascara.unmask(0).multiply(KM2).rename('km2').reduceRegion({
    reducer:   ee.Reducer.sum(),
    geometry:  aoi,
    scale:     ESCALA_L8,
    maxPixels: 1e10,
    tileScale: 4
  }).get('km2')).round();
}

// ===== 1. DATOS Y PREPROCESADO: LANDSAT 8 C2 L2 (30 m) ======================
var l8 = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .filterBounds(aoi)
  .filterDate(INICIO, FIN)
  .filter(ee.Filter.lt('CLOUD_COVER', MAX_NUBES));

// Landsat 8: QA_PIXEL (quitamos nubes) + escalado + clamp
var l8Limpia = l8.map(function(img) {
  var qa = img.select('QA_PIXEL');
  var limpio = qa.bitwiseAnd(1 << 1).eq(0)    // Sin nube dilatada
    .and(qa.bitwiseAnd(1 << 3).eq(0))         // Sin nube
    .and(qa.bitwiseAnd(1 << 4).eq(0));        // Sin sombra de nube

  return img.select('SR_B.')
    .multiply(0.0000275).add(-0.2)            // Devolvemos los valores entre (0, 1)
    .clamp(0, 1)                              // Evitamos reflectancias negativas
    .updateMask(limpio)
    .set('system:time_start', img.get('system:time_start'));
});

// Mosaicos limpios de Marzo (minimo) y Julio (pico maximo del Script 1)
var l8Mar = l8Limpia.filterDate('2019-03-01', '2019-04-01').median().clip(aoi);
var l8Jul = l8Limpia.filterDate('2019-07-01', '2019-08-01').median().clip(aoi);

// ===== 2. NDWI vs. MNDWI ====================================================
print('=== 2. NDWI vs. MNDWI ===');

// MARZO (mínimo)
print('MARZO (mínimo)');
var ndwiMar  = l8Mar.normalizedDifference(['SR_B3', 'SR_B5']).rename('NDWI');
var mndwiMar = l8Mar.normalizedDifference(['SR_B3', 'SR_B6']).rename('MNDWI');

var aguaNdwiMar    = ndwiMar.gt(UMBRAL_MNDWI);
var aguaMndwiMar   = mndwiMar.gt(UMBRAL_MNDWI);
var aguaAntiSalMar = aguaMndwiMar.and(l8Mar.select('SR_B6').lt(MAX_SWIR1));

print(ee.String('- NDWI > 0.0 -> ').cat(km2(aguaNdwiMar).format('%d')).cat(' km2'));
print(ee.String('- MNDWI > 0.0 -> ').cat(km2(aguaMndwiMar).format('%d')).cat(' km2'));
print(ee.String('- MNDWI > 0.0 + SWIR1 < 0.20 -> ').cat(km2(aguaAntiSalMar).format('%d')).cat(' km2'));

// JULIO (maximo)
print('JULIO (maximo)');
var ndwiJul  = l8Jul.normalizedDifference(['SR_B3', 'SR_B5']).rename('NDWI');
var mndwiJul = l8Jul.normalizedDifference(['SR_B3', 'SR_B6']).rename('MNDWI');

var aguaNdwiJul    = ndwiJul.gt(UMBRAL_MNDWI);
var aguaMndwiJul   = mndwiJul.gt(UMBRAL_MNDWI);
var aguaAntiSalJul = aguaMndwiJul.and(l8Jul.select('SR_B6').lt(MAX_SWIR1));

print(ee.String('- NDWI > 0.0 -> ').cat(km2(aguaNdwiJul).format('%d')).cat(' km2'));
print(ee.String('- MNDWI > 0.0 -> ').cat(km2(aguaMndwiJul).format('%d')).cat(' km2'));
print(ee.String('- MNDWI > 0.0 + SWIR1 < 0.20 -> ').cat(km2(aguaAntiSalJul).format('%d')).cat(' km2'));

// ===== 3. HISTOGRAMAS Y UMBRAL DE OTSU (MARZO Y JULIO) ======================
print('=== 3. MNDWI vs OTSU ===');

// Calcula el umbral de otsu 
function otsu(mndwi) {
  var histograma = ee.Dictionary(mndwi.reduceRegion({
    reducer:    ee.Reducer.histogram(255, 0.01),
    geometry:   aoi,
    scale:      ESCALA_L8,
    maxPixels:  1e10,
    tileScale:  4,
    bestEffort: true
  }).get('MNDWI'));

  var cuentas = ee.Array(histograma.get('histogram'));
  var medias  = ee.Array(histograma.get('bucketMeans'));
  var n       = medias.length().get([0]);
  var total   = cuentas.reduce(ee.Reducer.sum(), [0]).get([0]);
  var suma    = medias.multiply(cuentas).reduce(ee.Reducer.sum(), [0]).get([0]);
  var media   = suma.divide(total);

  var varEntre = ee.List.sequence(1, n.subtract(1)).map(function(i) {
    var cA = cuentas.slice(0, 0, i);
    var nA = cA.reduce(ee.Reducer.sum(), [0]).get([0]);
    var mA = medias.slice(0, 0, i).multiply(cA)
      .reduce(ee.Reducer.sum(), [0]).get([0]).divide(nA);
    var nB = total.subtract(nA);
    var mB = suma.subtract(nA.multiply(mA)).divide(nB);
    return nA.multiply(mA.subtract(media).pow(2))
      .add(nB.multiply(mB.subtract(media).pow(2)));
  });

  return ee.Number(medias.slice(0, 0, n.subtract(1)).sort(varEntre).get([-1]));
}

// MARZO
print('MARZO (mínimo)');
print(
  ui.Chart.image.histogram({
    image:      mndwiMar,
    region:     aoi,
    scale:      ESCALA_L8,
    maxBuckets: 150,
    maxPixels:  1e9
  }).setOptions({
    title:  'Histograma de MNDWI · Marzo 2019 (negativo = tierra/sal · positivo = agua)',
    hAxis:  {title: 'MNDWI'},
    vAxis:  {title: 'nº de píxeles'},
    legend: {position: 'none'},
    colors: ['ff7f00']
  })
);

var umbralOtsuMar   = otsu(mndwiMar);
var aguaOtsuMar     = mndwiMar.gt(umbralOtsuMar).and(l8Mar.select('SR_B6').lt(MAX_SWIR1));
var compUmbralesMar = aguaAntiSalMar.unmask(0).add(aguaOtsuMar.unmask(0).multiply(2)); // 1=0.0 | 2=Otsu | 3=ambos

print(ee.String('- Umbral biblio: 0.0 | Umbral Otsu: ').cat(umbralOtsuMar.format('%.4f')));
print(ee.String('- Agua MNDWI > 0.0 + SWIR1 < 0.20 -> ').cat(km2(aguaAntiSalMar).format('%d')).cat(' km2'));
print(ee.String('- Agua MNDWI Otsu + SWIR1 < 0.20 -> ').cat(km2(aguaOtsuMar).format('%d')).cat(' km2'));

// JULIO
print('JULIO (maximo)');
print(
  ui.Chart.image.histogram({
    image:      mndwiJul,
    region:     aoi,
    scale:      ESCALA_L8,
    maxBuckets: 150,
    maxPixels:  1e9
  }).setOptions({
    title:  'Histograma de MNDWI · Julio 2019 (negativo = tierra/sal · positivo = agua)',
    hAxis:  {title: 'MNDWI'},
    vAxis:  {title: 'nº de píxeles'},
    legend: {position: 'none'},
    colors: ['1f78b4']
  })
);

var umbralOtsuJul   = otsu(mndwiJul);
var umbralFinal     = USAR_OTSU ? umbralOtsuJul : ee.Number(UMBRAL_MNDWI);
var aguaOtsuJul     = mndwiJul.gt(umbralOtsuJul).and(l8Jul.select('SR_B6').lt(MAX_SWIR1));
var compUmbralesJul = aguaAntiSalJul.unmask(0).add(aguaOtsuJul.unmask(0).multiply(2)); // 1=0.0 | 2=Otsu | 3=ambos

print(ee.String('- Umbral biblio: 0.0 | Umbral Otsu: ').cat(umbralOtsuJul.format('%.4f')));
print(ee.String('- Agua MNDWI > 0.0 + SWIR1 < 0.20 -> ').cat(km2(aguaAntiSalJul).format('%d')).cat(' km2'));
print(ee.String('- Agua MNDWI Otsu + SWIR1 < 0.20 -> ').cat(km2(aguaOtsuJul).format('%d')).cat(' km2'));

// ===== 4. COMPARACION MENSUAL: NDWI vs. MNDWI vs. OTSU ======================

// Funcion para sacar los km2 de los 3 metodos en cada mes
function compararMes(mes, inicio, fin) {
  var comp       = l8Limpia.filterDate(inicio, fin).median().clip(aoi);
  var ndwi       = comp.normalizedDifference(['SR_B3', 'SR_B5']);
  var mndwi      = comp.normalizedDifference(['SR_B3', 'SR_B6']).rename('MNDWI');
  var umbralOtsu = otsu(mndwi);

  var aguaNdwi  = ndwi.gt(UMBRAL_MNDWI);
  var aguaMndwi = mndwi.gt(UMBRAL_MNDWI).and(comp.select('SR_B6').lt(MAX_SWIR1));
  var aguaOtsu  = mndwi.gt(umbralOtsu).and(comp.select('SR_B6').lt(MAX_SWIR1));

  return ee.Feature(null, {
    mes: mes,
    'NDWI': km2(aguaNdwi),
    'MNDWI + SWIR': km2(aguaMndwi),
    'MNDWI Otsu + SWIR': km2(aguaOtsu)
  });
}

print('=== 4. COMPARATIVA MENSUAL DE MÉTODOS (km2) ===');
var serieComparativa = ee.FeatureCollection([
  compararMes('Marzo',  '2019-03-01', '2019-04-01'),
  compararMes('Abril',  '2019-04-01', '2019-05-01'),
  compararMes('Mayo',   '2019-05-01', '2019-06-01'),
  compararMes('Junio',  '2019-06-01', '2019-07-01'),
  compararMes('Julio',  '2019-07-01', '2019-08-01'),
  compararMes('Agosto', '2019-08-01', '2019-09-01')
]);

// Grafico con los 3 metodos por mes
print(
  ui.Chart.feature.byFeature({
    features:    serieComparativa,
    xProperty:   'mes',
    yProperties: ['NDWI', 'MNDWI + SWIR', 'MNDWI Otsu + SWIR']
  })
  .setChartType('ColumnChart')
  .setOptions({
    title:  'Comparativa mensual: NDWI vs. MNDWI (0.0) vs. MNDWI (Otsu)',
    hAxis:  {title: 'Marzo - Agosto (2019)'},
    vAxis:  {title: 'km² de agua', minValue: 0},
    legend: {position: 'top'},
    colors: ['984ea3', '1f78b4', 'ff7f00']
  })
);

// ===== 5. MAPA DE FRECUENCIA DE AGUA (MARZO–AGOSTO 2019) ====================
// En cada pixel calcular porcentaje de aparicion de agua
function aguaBinariaMes(inicio, fin) {
  var comp   = l8Limpia.filterDate(inicio, fin).median().clip(aoi);
  var valido = comp.select('SR_B3').mask().gt(0);
  return comp.normalizedDifference(['SR_B3', 'SR_B6']).gt(umbralFinal)
    .and(comp.select('SR_B6').lt(MAX_SWIR1))
    .updateMask(valido)
    .toFloat();
}

var colFrecuencia = ee.ImageCollection([
  aguaBinariaMes('2019-03-01', '2019-04-01'),
  aguaBinariaMes('2019-04-01', '2019-05-01'),
  aguaBinariaMes('2019-05-01', '2019-06-01'),
  aguaBinariaMes('2019-06-01', '2019-07-01'),
  aguaBinariaMes('2019-07-01', '2019-08-01'),
  aguaBinariaMes('2019-08-01', '2019-09-01')
]);

var frecuencia = colFrecuencia.mean().multiply(100).clip(aoi);

// ===== 6. CAPAS EN EL MAPA ==================================================
var visSWIR_L8 = {bands: ['SR_B6', 'SR_B5', 'SR_B4'], min: 0, max: 0.4};
var visMNDWI   = {min: -0.6, max: 0.6, palette: ['ffffff', '00ffff', '0000ff']};
var visComp    = {min: 1, max: 3, palette: ['ffd700', '00bfff', '08306b']};

Map.addLayer(l8Mar, visSWIR_L8, '6a. SWIR Landsat 8 · Marzo (mínimo)', false);
Map.addLayer(l8Jul, visSWIR_L8, '6b. SWIR Landsat 8 · Julio (maximo)', false);
Map.addLayer(mndwiMar, visMNDWI, '6c. MNDWI · Marzo', false);
Map.addLayer(mndwiJul, visMNDWI, '6d. MNDWI · Julio', false);
Map.addLayer(aguaNdwiJul.selfMask(), {palette: ['ff00ff']}, '6e. Agua NDWI > 0.0 · Julio', false);
Map.addLayer(compUmbralesMar.selfMask(), visComp, '6f. Umbrales Marzo (amarillo: solo 0.0 · azul claro: solo Otsu · azul oscuro: ambos)', false);
Map.addLayer(compUmbralesJul.selfMask(), visComp, '6g. Umbrales Julio (amarillo: solo 0.0 · azul claro: solo Otsu · azul oscuro: ambos)', false);
Map.addLayer(frecuencia.updateMask(frecuencia.gt(0)), {min: 15, max: 100, palette: ['ffffcc', 'a1dab4', '41b6c4', '2c7fb8', '08306b']}, '6h. Frecuencia de agua Mar-Ago 2019 (%)', false);

Export.image.toDrive({ 
  image: compUmbralesJul.selfMask().visualize(visComp),
  description: 'Umbrales_Julio',
  folder: 'APAIT',
  region: aoi,
  scale: 100,
  maxPixels: 1e10
});
Export.image.toDrive({ 
  image: frecuencia.updateMask(frecuencia.gt(0)).visualize({min: 15, max: 100, palette: ['ffffcc', 'a1dab4', '41b6c4', '2c7fb8', '08306b']}),
  description: 'Frecuencias',
  folder: 'APAIT',
  region: aoi,
  scale: 100,
  maxPixels: 1e10
});