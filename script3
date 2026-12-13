/*******************************************************************************
- 
-  APAIT · Proyecto GEE · Grupo N · Script 3
-  VALIDACIÓN: CONTRASTE CON JRC (MES A MES)
-  Zona: Lago Eyre Norte, Australia · Marzo–Agosto de 2019 (Landsat 8 · 30 m).
- 
 ******************************************************************************/

// ===== 0. ZONA DE ESTUDIO Y PARÁMETROS ======================================
var aoi = ee.Geometry.Rectangle([136.60, -29.20, 137.95, -27.75]);

var INICIO       = '2019-03-01';
var FIN          = '2019-09-01';

var MAX_NUBES    = 30;              // Nubosidad <30% (igual que en Scripts 1 y 2)
var ESCALA_L8    = 30;              // 30m (resolucion Landsat 8)

// Criterios detección de agua
var UMBRAL_MNDWI = 0.0;             // 0,0 porque es donde Verde > SWIR1, Xu (2006)
var MAX_SWIR1    = 0.20;            // Filtro anti-sal: pasados 20% es dificil que sea agua

Map.centerObject(aoi, 8);

var areaAOI = aoi.area(1).divide(1e6);      // Area total del AOI (km2)
var KM2     = ee.Image.pixelArea().divide(1e6); // Area de cada pixel pasado de m2 a km2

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

// ===== 2. CONTRASTE MES A MES CON JRC MONTHLY HISTORY =======================
var jrcCol = ee.ImageCollection('JRC/GSW1_4/MonthlyHistory').filter(ee.Filter.eq('year', 2019));

// Funcion para comparar nuestro mapa L8 vs. JRC en un mes concreto
function compararJRCMes(mes, numMes, inicio, fin) {
  var compL8 = l8Limpia.filterDate(inicio, fin).median().clip(aoi);
  var predL8 = compL8.normalizedDifference(['SR_B3', 'SR_B6']).gt(UMBRAL_MNDWI)
    .and(compL8.select('SR_B6').lt(MAX_SWIR1)).unmask(0);

  var jrc       = jrcCol.filter(ee.Filter.eq('month', numMes)).first().clip(aoi);
  var jrcValido = jrc.select('water').gt(0);
  var jrcAgua   = jrc.select('water').eq(2).unmask(0);

  // Restringimos ambos mapas a la zona donde JRC tiene dato valido
  var predVal = predL8.updateMask(jrcValido).unmask(0);
  var jrcVal  = jrcAgua.updateMask(jrcValido).unmask(0);

  var acuerdo  = predVal.eq(1).and(jrcVal.eq(1));
  var comision = predVal.eq(1).and(jrcVal.eq(0)); // Solo L8
  var omision  = predVal.eq(0).and(jrcVal.eq(1)); // Solo JRC

  var pctJRC      = km2(jrcValido).divide(areaAOI).multiply(100);
  var km2Acuerdo  = km2(acuerdo);
  var km2Comision = km2(comision);
  var km2Omision  = km2(omision);
  var km2L8       = km2Acuerdo.add(km2Comision);
  var km2JRC      = km2Acuerdo.add(km2Omision);
  var union       = km2Acuerdo.add(km2Comision).add(km2Omision);
  var iou         = ee.Number(ee.Algorithms.If(union.gt(0), km2Acuerdo.divide(union), 0));

  print(
    ee.String('- ').cat(mes)
      .cat(' (JRC ').cat(pctJRC.format('%.0f')).cat('% dato)')
      .cat(' -> L8: ').cat(km2L8.format('%d'))
      .cat(' | JRC: ').cat(km2JRC.format('%d'))
      .cat(' | Acuerdo: ').cat(km2Acuerdo.format('%d'))
      .cat(' | Com: ').cat(km2Comision.format('%d'))
      .cat(' | Omi: ').cat(km2Omision.format('%d'))
      .cat(' | IoU: ').cat(iou.format('%.4f'))
  );
}

print('=== 2. CONTRASTE MES A MES: LANDSAT 8 vs. JRC (km2 en zona comun) ===');
compararJRCMes('Marzo',  3, '2019-03-01', '2019-04-01');
compararJRCMes('Abril',  4, '2019-04-01', '2019-05-01');
compararJRCMes('Mayo',   5, '2019-05-01', '2019-06-01');
compararJRCMes('Junio',  6, '2019-06-01', '2019-07-01');
compararJRCMes('Julio',  7, '2019-07-01', '2019-08-01');
compararJRCMes('Agosto', 8, '2019-08-01', '2019-09-01');