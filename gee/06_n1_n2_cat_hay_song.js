/*
 * 06 - N1, N2: CÁT NỔI HAY BỌT SÓNG?
 * Sóng vỡ trên bãi ngầm tạo bọt trắng, có thể bị phân loại nhầm là "lộ".
 * Cát nổi phản xạ mạnh ở hồng ngoại sóng ngắn (SWIR) và liền mảng; bọt sóng lẫn nước thì SWIR thấp, vụn.
 * Cồn 1 được đo cùng cách để làm đối chứng, vì ở đó chắc chắn có cát nổi.
 *
 * CÁCH CHẠY: Run -> xem bảng trong Console và các lớp ảnh -> Tasks -> RUN. Không cần sửa gì.
 */
var CRS = 'EPSG:32648';
var SWIR_CAT = 0.10;    // ngưỡng SWIR tạm dùng cho cát; sẽ hiệu chỉnh theo cồn 1
var VUNG = ee.FeatureCollection([
  ee.Feature(ee.Geometry.Point([106.8089, 10.0777]).buffer(800), {id: 'N1'}),
  ee.Feature(ee.Geometry.Point([106.7269, 9.8785]).buffer(800), {id: 'N2'}),
  ee.Feature(ee.Geometry.Point([106.6065, 9.7052]).buffer(800), {id: 'C1_doi_chung'})
]);
var TEN = ['blue', 'green', 'red', 'nir', 'swir'];

function landsat(id) {
  return ee.ImageCollection('LANDSAT/' + id + '/C02/T1_L2').filterBounds(VUNG.geometry())
    .filterDate('2013-03-01', '2027-01-01').map(function (i) {
      return i.select(['SR_B2', 'SR_B3', 'SR_B4', 'SR_B5', 'SR_B6'], TEN).multiply(0.0000275).add(-0.2).max(0.001)
        .addBands(i.select('QA_PIXEL').bitwiseAnd(31).eq(0).rename('sach')).toFloat()
        .set({ve_tinh: id, 'system:time_start': i.get('system:time_start')});
    });
}
var s2 = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED').filterBounds(VUNG.geometry())
  .filterDate('2019-01-01', '2027-01-01').filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 70))
  .map(function (i) {
    var s = i.select('SCL');
    var sach = s.neq(0).and(s.neq(1)).and(s.neq(3)).and(s.neq(8)).and(s.neq(9)).and(s.neq(10));
    return i.select(['B2', 'B3', 'B4', 'B8', 'B11'], TEN).divide(10000).max(0.001).addBands(sach.rename('sach'))
      .toFloat().set({ve_tinh: 'S2', 'system:time_start': i.get('system:time_start')});
  });

function lop(i) {
  var mndwi = i.normalizedDifference(['green', 'swir']), ndvi = i.normalizedDifference(['nir', 'red']);
  var evi = i.expression('2.5 * (n - r) / (n + 6 * r - 7.5 * b + 1)',
    {n: i.select('nir'), r: i.select('red'), b: i.select('blue')});
  var lo = mndwi.gt(ndvi).or(mndwi.gt(evi)).and(evi.lt(0.1)).not().unmask(0);
  var ro = i.select('sach').unmask(0), sw = i.select('swir').unmask(0);
  var ha = ee.Image.pixelArea().divide(1e4);
  var cat = lo.and(sw.gt(SWIR_CAT));
  // mảng liền: điểm cát có đủ 8 điểm xung quanh cũng là cát
  var lien = cat.focalMin(1, 'square', 'pixels');
  return ee.Image.cat([ha.rename('ha_vung'), ha.multiply(ro).rename('ha_quang'),
    ha.multiply(lo).multiply(ro).rename('ha_lo'), ha.multiply(cat).multiply(ro).rename('ha_cat'),
    ha.multiply(lien).multiply(ro).rename('ha_cat_lien_mang'),
    ha.multiply(lo).multiply(ro).multiply(sw).rename('ha_lo_x_swir')]);
}

function bang(col, scale) {
  return ee.FeatureCollection(col.map(function (x) {
    var i = ee.Image(x);
    return lop(i).reduceRegions({collection: VUNG, reducer: ee.Reducer.sum(), scale: scale, crs: CRS})
      .filter(ee.Filter.gt('ha_quang', 150))
      .map(function (f) {
        return ee.Feature(null, f.toDictionary(['id', 'ha_vung', 'ha_quang', 'ha_lo', 'ha_cat',
          'ha_cat_lien_mang', 'ha_lo_x_swir'])).set({ve_tinh: i.get('ve_tinh'),
          thoi_gian_utc: ee.Date(i.get('system:time_start')).format('YYYY-MM-dd HH:mm')});
      });
  }).flatten());
}
var tatCa = bang(landsat('LC08').merge(landsat('LC09')), 30).merge(bang(s2, 20));

// Xem thử các ngày N1, N2 lộ nhiều nhất. Cát nổi: mảng sáng liền; bọt sóng: đốm trắng rời rạc
['N1', 'N2'].forEach(function (k) {
  var t = tatCa.filter(ee.Filter.eq('id', k)).sort('ha_cat_lien_mang', false).limit(10);
  print(k + ': 10 ảnh có cát liền mảng nhiều nhất', t);
});
Map.setOptions('SATELLITE');
Map.centerObject(VUNG.filter(ee.Filter.eq('id', 'N1')), 14);
Map.addLayer(VUNG.style({color: 'ff00ff', fillColor: '00000000', width: 2}), {}, 'Vùng đo');

Export.table.toDrive({collection: tatCa, description: 'vmd_06_n1_n2_cat_hay_song', folder: 'VMD_Islet',
  fileFormat: 'CSV', selectors: ['id', 've_tinh', 'thoi_gian_utc', 'ha_vung', 'ha_quang', 'ha_lo', 'ha_cat',
    'ha_cat_lien_mang', 'ha_lo_x_swir']});
