/*
 * 05 - CỒN 3 VÀ 4: MẤT HAY DỊCH CHỖ?
 * So đường viền bãi lộ vào những ngày nước thấp, trước và sau khi cồn 3 hết lộ trong ranh giới đã vẽ.
 * Chạy độc lập, không cần sửa gì.
 *
 * CÁCH CHẠY: Run -> bật/tắt các lớp để xem -> Tasks -> RUN.
 */
var CRS = 'EPSG:32648';
var NGAY = [['S2', '2020-12-16'], ['L', '2024-02-10'], ['S2', '2024-02-11'], ['S2', '2024-11-17'],
            ['L', '2025-02-28'], ['L', '2025-12-21'], ['L', '2026-03-03'], ['S2', '2026-12-25']];

var CON = ee.FeatureCollection([
  ee.Feature(ee.Geometry.Polygon([[[106.535577,10.014739],[106.541908,10.013166],[106.54476,10.011425],[106.539228,10.013279],[106.535577,10.014739]]]), {id: 'C3'}),
  ee.Feature(ee.Geometry.Polygon([[[106.532497,10.014121],[106.535634,10.013335],[106.536091,10.011313],[106.533809,10.01092],[106.532383,10.013391],[106.532497,10.014121]]]), {id: 'C4'})
]);
var VUNG = CON.geometry().buffer(2000, 10).bounds(10);
var TEN = ['blue', 'green', 'red', 'nir', 'swir'];

function anhNgay(loai, ngay) {
  var tu = ee.Date(ngay), den = tu.advance(1, 'day');
  if (loai === 'S2') {
    return ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED').filterBounds(VUNG).filterDate(tu, den)
      .map(function (i) {
        var s = i.select('SCL');
        var sach = s.neq(3).and(s.neq(8)).and(s.neq(9)).and(s.neq(10));
        return i.select(['B2', 'B3', 'B4', 'B8', 'B11'], TEN).divide(10000).max(0.001)
          .addBands(sach.rename('sach')).toFloat();
      }).mosaic();
  }
  return ee.ImageCollection('LANDSAT/LC08/C02/T1_L2').merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2'))
    .filterBounds(VUNG).filterDate(tu, den)
    .map(function (i) {
      return i.select(['SR_B2', 'SR_B3', 'SR_B4', 'SR_B5', 'SR_B6'], TEN).multiply(0.0000275).add(-0.2).max(0.001)
        .addBands(i.select('QA_PIXEL').bitwiseAnd(31).eq(0).rename('sach')).toFloat();
    }).mosaic();
}

Map.setOptions('SATELLITE');
Map.centerObject(CON, 15);
var tatCa = ee.FeatureCollection([]);
NGAY.forEach(function (n) {
  var i = anhNgay(n[0], n[1]);
  var mndwi = i.normalizedDifference(['green', 'swir']), ndvi = i.normalizedDifference(['nir', 'red']);
  var evi = i.expression('2.5 * (n - r) / (n + 6 * r - 7.5 * b + 1)',
    {n: i.select('nir'), r: i.select('red'), b: i.select('blue')});
  var lo = mndwi.gt(ndvi).or(mndwi.gt(evi)).and(evi.lt(0.1)).not().updateMask(i.select('sach'));
  var vien = lo.selfMask().toByte().rename('k').reduceToVectors({
    reducer: ee.Reducer.countEvery(), geometry: VUNG, scale: n[0] === 'S2' ? 10 : 30, crs: CRS,
    geometryType: 'polygon', eightConnected: true, labelProperty: 'k', maxPixels: 1e9
  }).map(function (f) {
    return f.set({ngay: n[1], ve_tinh: n[0], ha: f.geometry().area(10).divide(1e4)});
  });
  tatCa = tatCa.merge(vien);
  Map.addLayer(i.clip(VUNG), {bands: ['swir', 'nir', 'red'], min: 0, max: 0.35}, 'Ảnh ' + n[1] + ' ' + n[0], false);
  Map.addLayer(vien.style({color: 'ffcc00', fillColor: '00000000', width: 1}), {}, 'Viền bãi lộ ' + n[1],
    n[1] === '2024-02-10' || n[1] === '2026-03-03');
});
Map.addLayer(CON.style({color: 'ff00ff', fillColor: '00000000', width: 2}), {}, 'Ranh giới cồn 3, 4');

Export.table.toDrive({collection: tatCa, description: 'vmd_05_vien_bai_con_3_4', folder: 'VMD_Islet',
  fileFormat: 'GeoJSON'});
