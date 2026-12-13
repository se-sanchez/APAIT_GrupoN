/**** Start of imports. If edited, may not auto-convert in the playground. ****/
var geometry = /* color: #ff0404 */ee.Geometry.MultiPoint();
/***** End of imports. If edited, may not auto-convert in the playground. *****/
/*******************************************************************************
 * 
 *  APAIT · Proyecto GEE · Grupo N · Script 1
 *  PREPROCESADO, LANDSAT 8 vs. MODIS Y SERIE 2019
 *  Zona: Lago Eyre Norte, Australia · Marzo–Agosto de 2019.
 * 
 ******************************************************************************/
 
// ===== 0. ZONA DE ESTUDIO Y PARÁMETROS ======================================
var aoi = ee.Geometry.Rectangle([136.60, -29.20, 137.95, -27.75]);

var INICIO       = '2019-03-01';
var FIN          = '2019-09-01';

var MAX_NUBES    = 30;              // Nubosidad <30% (Nos limita el mes de Agosto que con menos porcentaje da problemas)
var ESCALA_L8    = 30;              // 30m (resolucion Landsat 8)
var ESCALA_MODIS = 500;             // 500m (resolucion MODIS)

// Criterios detección de agua
var UMBRAL_MNDWI = 0.0;            // 0,0 porque es donde Verde > SWIR1, Xu (2006)
var MAX_SWIR1    = 0.20;           // Establecemos un maximo de SWIR1 ya que es una zona salina y pasados ese
                                   // 20 % es dificil que sea agua

Map.centerObject(aoi, 8);
Map.addLayer(ee.Image().paint(aoi, 0, 2), {palette: ['yellow']}, '0. AOI Lago Eyre Norte');

var areaAOI = aoi.area(1).divide(1e6); // m2 -> km2

print('=== 0. ZONA DE ESTUDIO ===');
print('Área de estudio (km2):', areaAOI.round());

// ===== 1. DATOS: LANDSAT 8 C2 L2 (30 m) ======================
print('=== 1. AUDITORÍA DE COLECCIONES (' + INICIO + ' a ' + FIN + ') ===');

var l8Bruta = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2')
  .filterBounds(aoi)
  .filterDate(INICIO, FIN);

// Filtramos las que tengan menos de MAX_NUBES (30% en este caso)
var l8 = l8Bruta.filter(ee.Filter.lt('CLOUD_COVER', MAX_NUBES));

print(
  ee.String('Landsat 8 C2 L2 (30 m) · Total: ')
    .cat(l8Bruta.size().format('%d'))
    .cat(' | Filtradas: ')
    .cat(l8.size().format('%d'))
    .cat(' | Nubes media: ')
    .cat(ee.Number(l8.aggregate_mean('CLOUD_COVER')).format('%.2f'))
    .cat('%')
);

// ===== 2. DATOS: MODIS MOD09A1 (500 m) ==========
var modisCol = ee.ImageCollection('MODIS/061/MOD09A1')
  .filterBounds(aoi)
  .filterDate(INICIO, FIN);
  
print(
  ee.String('MODIS MOD09A1 (500 m) · Total compuestos: ')
    .cat(modisCol.size().format('%d'))
);
  

// ===== 3. PREPROCESADO (MÁSCARA DE NUBES Y ESCALADO) ========================

// Landsat 8: QA_PIXEL (quitamos nubes) + escalado + clamp
var l8Limpia = l8.map(function(img) {
  var qa = img.select('QA_PIXEL');
  var limpio = qa.bitwiseAnd(1 << 1).eq(0)    // Sin nube dilatada
    .and(qa.bitwiseAnd(1 << 3).eq(0))         // Sin nube
    .and(qa.bitwiseAnd(1 << 4).eq(0));        // Sin sombra de nube

  return img.select('SR_B.')
    .multiply(0.0000275).add(-0.2)            // Devolvemos los valores entre (0, 1)
    .clamp(0, 1)                              // En algunos casos hay reflectancia negativa, lo evitamos asi
    .updateMask(limpio)
    .set('system:time_start', img.get('system:time_start'));
});

// MODIS: StateQA (quitamos nubes) + escalado + clamp
var modisLimpia = modisCol.map(function(img) {
  var qa = img.select('StateQA');
  var limpio = qa.bitwiseAnd(1 << 0).eq(0)    // Sin nube (junto al siguiente bit)
    .and(qa.bitwiseAnd(1 << 1).eq(0))         // Sin nube
    .and(qa.bitwiseAnd(1 << 2).eq(0));        // Sin sombra de nube

  return img.select('sur_refl_b0.')
    .multiply(0.0001)                         // Devolvemos los valores entre (0, 1)
    .clamp(0, 1)                              // Limpiamos reflectancias negativas
    .updateMask(limpio)
    .set('system:time_start', img.get('system:time_start'));
});


// ===== 4. SERIE MENSUAL DE AGUA (LANDSAT 8 vs. MODIS · MARZO–AGOSTO 2019) ===
var KM2 = ee.Image.pixelArea().divide(1e6); // Area de cada pixel pasado de m a km
var visRGB_L8 = {bands: ['SR_B4', 'SR_B3', 'SR_B2'], min: 0, max: 0.3};

// Funcion para calcular MNDWI, y filtrar con MNDWI > 0.0 y SWIR < 0.2 para obtener km de agua
// de ambos sensores
function aguaMes(mes, inicio, fin) {
  // Obtenemos las capas Landsat 8
  var compL8  = l8Limpia.filterDate(inicio, fin).median().clip(aoi);
  Map.addLayer(compL8, visRGB_L8, 'RGB L8 · ' + mes, false); // Layer RGB L8
  
  var mndwiL8 = compL8.normalizedDifference(['SR_B3', 'SR_B6']);
  var aguaL8  = mndwiL8.gt(UMBRAL_MNDWI).and(compL8.select('SR_B6').lt(MAX_SWIR1));

  var km2L8 = ee.Number(aguaL8.multiply(KM2).rename('km2').reduceRegion({
    reducer:   ee.Reducer.sum(),
    geometry:  aoi,
    scale:     ESCALA_L8,
    maxPixels: 1e10,
    tileScale: 4
  }).get('km2')).round();

  // Obtenemos las capas MODIS
  var compModis  = modisLimpia.filterDate(inicio, fin).median().clip(aoi);
  var mndwiModis = compModis.normalizedDifference(['sur_refl_b04', 'sur_refl_b06']);
  var aguaModis  = mndwiModis.gt(UMBRAL_MNDWI).and(compModis.select('sur_refl_b06').lt(MAX_SWIR1));

  var km2Modis = ee.Number(aguaModis.multiply(KM2).rename('km2').reduceRegion({
    reducer:   ee.Reducer.sum(),
    geometry:  aoi,
    scale:     ESCALA_MODIS,
    maxPixels: 1e10
  }).get('km2')).round();

  print(
    ee.String('- ').cat(mes + ' -> L8: ').cat(km2L8.format('%d')).cat(' km2')
      .cat(' | MODIS: ').cat(km2Modis.format('%d')).cat(' km2')
  );
  return ee.Feature(null, {mes: mes, Landsat8: km2L8, MODIS: km2Modis});
}

print('=== 4. SERIE MENSUAL LANDSAT 8 vs. MODIS (km2) ===');
var serieMensual = ee.FeatureCollection([
  aguaMes('Marzo', '2019-03-01', '2019-04-01'),
  aguaMes('Abril', '2019-04-01', '2019-05-01'),
  aguaMes('Mayo', '2019-05-01', '2019-06-01'),
  aguaMes('Junio', '2019-06-01', '2019-07-01'),
  aguaMes('Julio', '2019-07-01', '2019-08-01'),
  aguaMes('Agosto', '2019-08-01', '2019-09-01')
]);

// Grafico con la evolucion mensual de agua en el lago
print(
  ui.Chart.feature.byFeature({
    features:    serieMensual,
    xProperty:   'mes',
    yProperties: ['Landsat8', 'MODIS']
  })
  .setChartType('ColumnChart')
  .setOptions({
    title:  'Evolución de la superficie inundada',
    hAxis:  {title: 'Marzo - Agosto (2019)'},
    vAxis:  {title: 'km² de agua', minValue: 0},
    legend: {position: 'top'},
    colors: ['1f78b4', 'ff7f00']
  })
);

// Grafico solo con Landsat
print(
  ui.Chart.feature.byFeature({
    features:    serieMensual,
    xProperty:   'mes',
    yProperties: ['Landsat8']
  })
  .setChartType('ColumnChart')
  .setOptions({
    title:  'Evolución de la superficie inundada · Landsat 8',
    hAxis:  {title: 'Marzo - Agosto (2019)'},
    vAxis:  {title: 'km² de agua', minValue: 0},
    legend: {position: 'none'},
    colors: ['1f78b4']
  })
);

// ===== 5. CAPAS: SWIR (MARZO Y JULIO) Y COMPARACIÓN L8 vs. MODIS (JULIO) ====
var visSWIR_L8   = {bands: ['SR_B6', 'SR_B5', 'SR_B4'], min: 0, max: 0.4};
var visRGB_Modis = {bands: ['sur_refl_b01', 'sur_refl_b04', 'sur_refl_b03'], min: 0, max: 0.3};

// Limpios, filtrados con QA_PIXEL (landsat) y StateQA (modis)
var l8Mar    = l8Limpia.filterDate('2019-03-01', '2019-04-01').median().clip(aoi);
var l8Jul    = l8Limpia.filterDate('2019-07-01', '2019-08-01').median().clip(aoi);
var l8JulSucia = l8.filterDate('2019-07-01', '2019-08-01').median()
  .select('SR_B.').multiply(0.0000275).add(-0.2).clamp(0, 1)
  .clip(aoi);
  
var modisJul = modisLimpia.filterDate('2019-07-01', '2019-08-01').median().clip(aoi);

var aguaL8Jul = l8Jul.normalizedDifference(['SR_B3', 'SR_B6']).gt(UMBRAL_MNDWI)
  .and(l8Jul.select('SR_B6').lt(MAX_SWIR1)).unmask(0);
var aguaModisJul = modisJul.normalizedDifference(['sur_refl_b04', 'sur_refl_b06']).gt(UMBRAL_MNDWI)
  .and(modisJul.select('sur_refl_b06').lt(MAX_SWIR1)).unmask(0);

// 1 = MODIS | 2 = Landsat 8 | 3 = ambos
var acuerdoJul = aguaModisJul.add(aguaL8Jul.multiply(2));

// Capas en el mapa (Ya previamente en funcion aguaMes se pone RGB mensual)
Map.addLayer(l8Mar, visSWIR_L8, '5a. SWIR Landsat 8 · Marzo', false);
Map.addLayer(l8Jul, visSWIR_L8, '5b. SWIR Landsat 8 · Julio (pico)', false);
Map.addLayer(l8Jul, visRGB_L8, '5c. RGB Landsat 8 · Julio (QA_PIXEL)');
Map.addLayer(l8JulSucia, visRGB_L8, '5c. RGB Landsat 8 · Julio (SUCIA)');
Map.addLayer(modisJul, visRGB_Modis, '5d. RGB MODIS · Julio (StateQA · 500 m)', false);
Map.addLayer(acuerdoJul.selfMask(), {min: 1, max: 3, palette: ['ff7f00', 'e31a1c', '1f78b4']}, '5e. Comparacion Julio (naranja: MODIS · rojo: L8 · azul: ambos)', false);

Export.image.toDrive({ 
  image: l8JulSucia.visualize(visRGB_L8),
  description: 'L8_Julio_2019_RGB_Sucia',
  folder: 'APAIT',
  region: aoi,
  scale: 100,
  maxPixels: 1e10
});

Export.image.toDrive({ 
  image: l8Jul.visualize(visRGB_L8),
  description: 'L8_Julio_2019_RGB_QAPIXEL',
  folder: 'APAIT',
  region: aoi,
  scale: 100,
  maxPixels: 1e10
});


