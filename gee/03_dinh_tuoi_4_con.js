/*
 * 03 - ĐỊNH TUỔI 4 CỒN: diện tích lộ trên TỪNG ẢNH (Landsat 30 m và Sentinel-2)
 * Chạy độc lập, không cần Asset. Giữ giờ chụp của từng ảnh để sau này hiệu chỉnh theo mực triều.
 *
 * CÁCH CHẠY: Run -> Tasks -> RUN cả 2 tác vụ.
 */

var CRS = 'EPSG:32648';

var CON = ee.FeatureCollection([
  ee.Feature(ee.Geometry.Polygon([[[106.601455,9.720992],[106.595409,9.722004],[106.595067,9.719193],[106.599287,9.715483],[106.600542,9.710086],[106.60328,9.706375],[106.605903,9.703227],[106.607386,9.69738],[106.608983,9.691757],[106.608983,9.684898],[106.605105,9.676689],[106.605561,9.673991],[106.609896,9.6804],[106.615942,9.689059],[106.617653,9.695693],[106.608071,9.712109],[106.601455,9.720992]]]), {id: 'C1'}),
  ee.Feature(ee.Geometry.Polygon([[[106.466135,9.877156],[106.466991,9.874964],[106.467618,9.873953],[106.472067,9.870019],[106.476573,9.866985],[106.478284,9.866255],[106.472181,9.872717],[106.470185,9.875189],[106.468588,9.876425],[106.465907,9.877605],[106.466135,9.877156]]]), {id: 'C2'}),
  ee.Feature(ee.Geometry.Polygon([[[106.535577,10.014739],[106.541908,10.013166],[106.54476,10.011425],[106.539228,10.013279],[106.535577,10.014739]]]), {id: 'C3'}),
  ee.Feature(ee.Geometry.Polygon([[[106.532497,10.014121],[106.535634,10.013335],[106.536091,10.011313],[106.533809,10.01092],[106.532383,10.013391],[106.532497,10.014121]]]), {id: 'C4'})
]);

// Hai vùng đo cho mỗi cồn: đúng ranh giới bạn vẽ, và nới 500 m để bắt trường hợp cồn dịch chuyển
var VUNG_DO = CON.map(function (f) { return f.set('vung', 'ranh_gioi'); })
  .merge(CON.map(function (f) { return f.buffer(500, 10).set('vung', 'noi_500m'); }));

var TEN = ['blue', 'green', 'red', 'nir', 'swir'];

function phanLoai(sr, sach, img, veTinh, ma) {
  var mndwi = sr.normalizedDifference(['green', 'swir']);
  var ndvi = sr.normalizedDifference(['nir', 'red']);
  var evi = sr.expression('2.5 * (n - r) / (n + 6 * r - 7.5 * b + 1)',
    {n: sr.select('nir'), r: sr.select('red'), b: sr.select('blue')});
  var nuoc = mndwi.gt(ndvi).or(mndwi.gt(evi)).and(evi.lt(0.1));
  var lo = nuoc.not();
  var cay = lo.and(ndvi.gt(0.3));
  // 1 ở điểm ảnh sạch và đủ kênh phổ (loại cả sọc đen Landsat 7), 0 ở chỗ còn lại
  var ro = sach.updateMask(lo.mask()).unmask(0);
  var ha = ee.Image.pixelArea().divide(1e4);
  return ee.Image(ee.Image.cat([
    ha.multiply(ro).rename('ha_quang'),
    ha.multiply(lo.unmask(0)).multiply(ro).rename('ha_lo'),
    ha.multiply(cay.unmask(0)).multiply(ro).rename('ha_cay'),
    ha.rename('ha_vung')
  ]).set({ve_tinh: veTinh, ma_anh: ma, 'system:time_start': img.get('system:time_start')}));
}

function landsat(id, band, tu, den) {
  return ee.ImageCollection('LANDSAT/' + id + '/C02/T1_L2')
    .filterBounds(CON.geometry()).filterDate(tu, den)
    .map(function (img) {
      var sach = img.select('QA_PIXEL').bitwiseAnd(31).eq(0);
      var sr = img.select(band, TEN).multiply(0.0000275).add(-0.2).max(0.001);
      return phanLoai(sr, sach, img, id, img.get('LANDSAT_PRODUCT_ID'));
    });
}

var TM = ['SR_B1', 'SR_B2', 'SR_B3', 'SR_B4', 'SR_B5'];
var OLI = ['SR_B2', 'SR_B3', 'SR_B4', 'SR_B5', 'SR_B6'];
var anhL = landsat('LT04', TM, '1987-01-01', '1994-01-01')
  .merge(landsat('LT05', TM, '1987-01-01', '2012-06-01'))
  .merge(landsat('LE07', TM, '1999-01-01', '2022-01-01'))
  .merge(landsat('LC08', OLI, '2013-03-01', '2027-01-01'))
  .merge(landsat('LC09', OLI, '2021-10-01', '2027-01-01'));

var anhS = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED')
  .filterBounds(CON.geometry()).filterDate('2017-01-01', '2027-01-01')
  .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 70))
  .map(function (img) {
    var scl = img.select('SCL');
    // Bỏ: 0 thiếu, 1 lỗi, 3 bóng mây, 8-9 mây, 10 mây ti
    var sach = scl.neq(0).and(scl.neq(1)).and(scl.neq(3)).and(scl.neq(8)).and(scl.neq(9)).and(scl.neq(10));
    var sr = img.select(['B2', 'B3', 'B4', 'B8', 'B11'], TEN).divide(10000).max(0.001);
    return phanLoai(sr, sach, img, 'S2', img.get('system:index'));
  });

function bang(col, scale) {
  return ee.FeatureCollection(col.map(function (img) {
    return img.reduceRegions({collection: VUNG_DO, reducer: ee.Reducer.sum(), scale: scale, crs: CRS})
      .filter(ee.Filter.gt('ha_quang', 0))
      .map(function (f) {
        return ee.Feature(null, f.toDictionary(['id', 'vung', 'ha_quang', 'ha_lo', 'ha_cay', 'ha_vung']))
          .set({ve_tinh: img.get('ve_tinh'), ma_anh: img.get('ma_anh'),
                thoi_gian_utc: ee.Date(img.get('system:time_start')).format('YYYY-MM-dd HH:mm')});
      });
  }).flatten());
}

print('Số cảnh Landsat:', anhL.size());
print('Số cảnh Sentinel-2:', anhS.size());
Map.setOptions('SATELLITE');
Map.centerObject(CON, 11);
Map.addLayer(CON.style({color: 'ff00ff', fillColor: '00000000', width: 2}), {}, '4 cồn ban đầu');

var COT = ['id', 'vung', 've_tinh', 'thoi_gian_utc', 'ha_vung', 'ha_quang', 'ha_lo', 'ha_cay', 'ma_anh'];
Export.table.toDrive({collection: bang(anhL, 30), description: 'vmd_03_tung_anh_landsat',
  folder: 'VMD_Islet', fileFormat: 'CSV', selectors: COT});
Export.table.toDrive({collection: bang(anhS, 20), description: 'vmd_03_tung_anh_sentinel2',
  folder: 'VMD_Islet', fileFormat: 'CSV', selectors: COT});
