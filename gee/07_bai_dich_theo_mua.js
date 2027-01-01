/*
 * 07 - BÃI DỊCH VÀO MÙA NÀO?
 * Đo vị trí bãi trên TỪNG ẢNH có bãi lộ, kèm gió theo tháng, để kiểm tra giả thuyết:
 * nếu sóng gió đông bắc đẩy cát vào bờ thì bãi phải dịch chủ yếu trong tháng 11-3.
 *
 * So tâm bãi đầu mùa gió (tháng 9-11) với cuối mùa gió (tháng 2-4), rồi từ cuối mùa này sang đầu mùa sau.
 * Bước so sánh làm ở ngoài GEE, vì còn phải chọn các ảnh có mức nước gần nhau.
 *
 * CÁCH CHẠY: Run -> Tasks -> RUN cả 3 tác vụ. Không cần sửa gì.
 */
var CRS = 'EPSG:32648';
var QUANG_MIN = 0.8;    // phần cửa sổ phải quang mây
var TEN = ['blue', 'green', 'red', 'nir', 'swir'];

// Cửa sổ bao bãi, tránh đất liền. ha: diện tích lộ tối thiểu để ghi nhận một ảnh
var NOI = [
  {id: 'C1',    o: [106.585, 9.660, 106.650, 9.738],   ha: 5},
  {id: 'M3',    o: [106.782, 10.185, 106.830, 10.245], ha: 5},
  {id: 'N1',    o: [106.785, 10.055, 106.835, 10.100], ha: 3},
  {id: 'N2',    o: [106.705, 9.858, 106.755, 9.900],   ha: 3},
  {id: 'C3_C4', o: [106.526, 10.006, 106.551, 10.018], ha: 2}
];

function landsat(id, band, tu, den) {
  return ee.ImageCollection('LANDSAT/' + id + '/C02/T1_L2').filterDate(tu, den)
    .filter(ee.Filter.lt('CLOUD_COVER', 80))
    .map(function (i) {
      var sr = i.select(band, TEN).multiply(0.0000275).add(-0.2).max(0.001);
      return sr.addBands(i.select('QA_PIXEL').bitwiseAnd(31).eq(0).rename('sach')).toFloat()
        .set({ve_tinh: id, ma_anh: i.get('LANDSAT_PRODUCT_ID'), 'system:time_start': i.get('system:time_start')});
    });
}
var TM = ['SR_B1', 'SR_B2', 'SR_B3', 'SR_B4', 'SR_B5'], OLI = ['SR_B2', 'SR_B3', 'SR_B4', 'SR_B5', 'SR_B6'];
var s2 = ee.ImageCollection('COPERNICUS/S2_SR_HARMONIZED').filterDate('2017-01-01', '2027-01-01')
  .filter(ee.Filter.lt('CLOUDY_PIXEL_PERCENTAGE', 80))
  .map(function (i) {
    var s = i.select('SCL');
    var sach = s.neq(0).and(s.neq(1)).and(s.neq(3)).and(s.neq(8)).and(s.neq(9)).and(s.neq(10));
    return i.select(['B2', 'B3', 'B4', 'B8', 'B11'], TEN).divide(10000).max(0.001).addBands(sach.rename('sach'))
      .toFloat().set({ve_tinh: 'S2', ma_anh: i.get('system:index'), 'system:time_start': i.get('system:time_start')});
  });

// Thêm kênh lo (1 = không phải nước) và các số đo trong cửa sổ g
function doLo(col, g, scale) {
  return col.filterBounds(g).map(function (i) {
    var mndwi = i.normalizedDifference(['green', 'swir']), ndvi = i.normalizedDifference(['nir', 'red']);
    var evi = i.expression('2.5 * (n - r) / (n + 6 * r - 7.5 * b + 1)',
      {n: i.select('nir'), r: i.select('red'), b: i.select('blue')});
    // unmask(0, false): chỗ ngoài mép cảnh cũng tính là không quan sát được, để quang không bị cao giả
    var ro = i.select('sach').updateMask(mndwi.mask()).unmask(0, false);
    var lo = mndwi.gt(ndvi).or(mndwi.gt(evi)).and(evi.lt(0.1)).not().unmask(0, false).multiply(ro).rename('lo');
    var t = ee.Image.cat([ro.rename('quang'), ee.Image.pixelArea().divide(1e4).multiply(lo).rename('ha_lo')]);
    var q = t.select('quang').reduceRegion({reducer: ee.Reducer.mean(), geometry: g, scale: scale, crs: CRS, maxPixels: 1e9});
    var h = t.select('ha_lo').reduceRegion({reducer: ee.Reducer.sum(), geometry: g, scale: scale, crs: CRS, maxPixels: 1e9});
    return i.select('swir').addBands(lo).set({quang: q.get('quang'), ha_lo: h.get('ha_lo')});
  }).filter(ee.Filter.gte('quang', QUANG_MIN));
}

var thongKe = ee.Reducer.mean().combine({reducer2: ee.Reducer.percentile([5, 50, 95]), sharedInputs: true});
var toaDo = ee.Image.pixelCoordinates(ee.Projection(CRS));   // mét, x = đông, y = bắc

function bangViTri(col, n, g, scale) {
  return ee.FeatureCollection(col.map(function (x) {
    var i = ee.Image(x);
    var s = toaDo.addBands(i.select('swir')).updateMask(i.select('lo'))
      .reduceRegion({reducer: thongKe, geometry: g, scale: scale, crs: CRS, maxPixels: 1e9});
    return ee.Feature(null, s).set({id: n.id, ve_tinh: i.get('ve_tinh'), ma_anh: i.get('ma_anh'),
      quang: i.get('quang'), ha_lo: i.get('ha_lo'),
      thoi_gian_utc: ee.Date(i.get('system:time_start')).format('YYYY-MM-dd HH:mm')});
  }));
}

function bangVien(col, n, g, scale) {
  return ee.FeatureCollection(col.map(function (x) {
    var i = ee.Image(x), ngay = ee.Date(i.get('system:time_start')).format('YYYY-MM-dd HH:mm');
    return i.select('lo').selfMask().toByte().addBands(i.select('swir')).reduceToVectors({
      reducer: ee.Reducer.mean(), geometry: g, scale: scale, crs: CRS, geometryType: 'polygon',
      eightConnected: true, labelProperty: 'k', maxPixels: 1e9
    }).map(function (f) {
      return ee.Feature(f.geometry(), {id: n.id, ve_tinh: i.get('ve_tinh'), thoi_gian_utc: ngay,
        swir: f.get('mean'), ha: f.geometry().area(10).divide(1e4)});
    }).filter(ee.Filter.gte('ha', 1));
  }).flatten());
}

var viTri = ee.FeatureCollection([]), vien = ee.FeatureCollection([]);
NOI.forEach(function (n) {
  var g = ee.Geometry.Rectangle(n.o, null, false);
  var lo = ee.Filter.gte('ha_lo', n.ha);
  var L = doLo(landsat('LT05', TM, '1988-01-01', '2012-06-01')
    .merge(landsat('LE07', TM, '1999-01-01', '2022-01-01'))
    .merge(landsat('LC08', OLI, '2013-03-01', '2027-01-01'))
    .merge(landsat('LC09', OLI, '2021-10-01', '2027-01-01')), g, 30).filter(lo);
  var S = doLo(s2, g, 20).filter(lo);
  viTri = viTri.merge(bangViTri(L, n, g, 30)).merge(bangViTri(S, n, g, 20));
  // viền chỉ lấy từ 2013 để file gọn
  vien = vien.merge(bangVien(L.filterDate('2013-01-01', '2027-01-01'), n, g, 30)).merge(bangVien(S, n, g, 20));
  Map.addLayer(ee.FeatureCollection([ee.Feature(g)]).style({color: 'ffcc00', fillColor: '00000000'}), {}, n.id);
});
Map.setOptions('SATELLITE');
Map.setCenter(106.68, 9.95, 10);

// Gió 10 m theo tháng ngoài khơi cửa Cung Hầu (MERRA-2, theo giờ). u < 0: gió thổi về phía tây
var DIEM = ee.Geometry.Point([106.95, 9.70]);
var gio = ee.ImageCollection('NASA/GSFC/MERRA/slv/2').select(['U10M', 'V10M']);
var thang = ee.List.sequence(0, 39 * 12 - 2);                 // 1988-01 đến 2026-11
var bangGio = ee.FeatureCollection(thang.map(function (k) {
  var t0 = ee.Date('1988-01-01').advance(ee.Number(k), 'month');
  var tb = gio.filterDate(t0, t0.advance(1, 'month')).map(function (i) {
    var u = i.select('U10M'), v = i.select('V10M'), s = u.hypot(v);
    // tốc độ x thành phần: đại diện cho lực gió (và sóng) đẩy về tây, về nam
    return ee.Image.cat([u.rename('u'), v.rename('v'), s.rename('toc_do'),
      s.multiply(u.multiply(-1).max(0)).rename('day_ve_tay'),
      s.multiply(v.multiply(-1).max(0)).rename('day_ve_nam')]).toFloat();
  }).mean();
  return ee.Feature(null, tb.reduceRegion({reducer: ee.Reducer.first(), geometry: DIEM, scale: 50000}))
    .set('thang', t0.format('YYYY-MM'));
}));

Export.table.toDrive({collection: viTri, description: 'vmd_07_vi_tri_bai', folder: 'VMD_Islet', fileFormat: 'CSV',
  selectors: ['id', 've_tinh', 'thoi_gian_utc', 'quang', 'ha_lo', 'x_mean', 'x_p5', 'x_p50', 'x_p95',
    'y_mean', 'y_p5', 'y_p50', 'y_p95', 'swir_mean', 'ma_anh']});
Export.table.toDrive({collection: vien, description: 'vmd_07_vien_bai', folder: 'VMD_Islet', fileFormat: 'GeoJSON'});
Export.table.toDrive({collection: bangGio, description: 'vmd_07_gio_theo_thang', folder: 'VMD_Islet', fileFormat: 'CSV',
  selectors: ['thang', 'u', 'v', 'toc_do', 'day_ve_tay', 'day_ve_nam']});
