/*
 * 01 - TẦN SUẤT LỘ THEO GIAI ĐOẠN (Landsat 4-9, 1988-2026)
 * Chạy đầu tiên. Kết quả là một ảnh lưu trong Asset; mã 02 và 04 đọc lại ảnh này.
 *
 * Ý tưởng: triều cửa sông cao khoảng 3 m nên một ảnh lẻ không cho biết cồn có thật sự nổi.
 * Mã đếm trong mỗi giai đoạn: điểm ảnh này là "không phải nước" ở bao nhiêu % số ảnh quang mây.
 *
 * CÁCH CHẠY: sửa ASSET ở dưới -> Run -> tab Tasks -> bấm RUN cho cả 2 tác vụ.
 */

// ====== SỬA DÒNG NÀY: thay ten-project bằng Cloud project GEE của bạn ======
var ASSET = 'projects/ten-project/assets/vmd_tan_suat_lo';
// ===========================================================================

var DUNG_TIER2 = false;   // true: thêm ảnh Tier 2 nếu giai đoạn đầu quá ít ảnh (định vị kém hơn)
var MAY_TOI_DA = 70;      // bỏ cảnh có mây (%) từ mức này trở lên
var GIAI_DOAN = [[1988, 1992], [1993, 1997], [1998, 2002], [2003, 2007],
                 [2008, 2012], [2013, 2017], [2018, 2022], [2023, 2026]];
var CRS = 'EPSG:32648';

// Vùng rà soát: từ khoảng Mỹ Tho - Trà Vinh - Đại Ngãi ra các cửa Tiểu ... Trần Đề
var VUNG = ee.Geometry.Polygon([[
  [105.85, 9.85], [106.00, 9.45], [106.10, 9.20], [106.45, 9.28], [106.72, 9.50],
  [106.85, 9.80], [106.95, 10.05], [106.95, 10.33], [106.70, 10.42], [106.25, 10.42],
  [106.10, 10.15], [105.85, 9.85]]], null, false);

var CON = ee.FeatureCollection([
  ee.Feature(ee.Geometry.Polygon([[[106.601455,9.720992],[106.595409,9.722004],[106.595067,9.719193],[106.599287,9.715483],[106.600542,9.710086],[106.60328,9.706375],[106.605903,9.703227],[106.607386,9.69738],[106.608983,9.691757],[106.608983,9.684898],[106.605105,9.676689],[106.605561,9.673991],[106.609896,9.6804],[106.615942,9.689059],[106.617653,9.695693],[106.608071,9.712109],[106.601455,9.720992]]]), {id: 'C1'}),
  ee.Feature(ee.Geometry.Polygon([[[106.466135,9.877156],[106.466991,9.874964],[106.467618,9.873953],[106.472067,9.870019],[106.476573,9.866985],[106.478284,9.866255],[106.472181,9.872717],[106.470185,9.875189],[106.468588,9.876425],[106.465907,9.877605],[106.466135,9.877156]]]), {id: 'C2'}),
  ee.Feature(ee.Geometry.Polygon([[[106.535577,10.014739],[106.541908,10.013166],[106.54476,10.011425],[106.539228,10.013279],[106.535577,10.014739]]]), {id: 'C3'}),
  ee.Feature(ee.Geometry.Polygon([[[106.532497,10.014121],[106.535634,10.013335],[106.536091,10.011313],[106.533809,10.01092],[106.532383,10.013391],[106.532497,10.014121]]]), {id: 'C4'})
]);

// ---------- Tiền xử lý Landsat Collection 2 Level 2 ----------
var TEN = ['blue', 'green', 'red', 'nir', 'swir'];
var BAND_TM = ['SR_B1', 'SR_B2', 'SR_B3', 'SR_B4', 'SR_B5'];
var BAND_OLI = ['SR_B2', 'SR_B3', 'SR_B4', 'SR_B5', 'SR_B6'];

function tienXuLy(band) {
  return function (img) {
    // Bit 0-4 của QA_PIXEL: thiếu dữ liệu, rìa mây, mây ti, mây, bóng mây
    var sach = img.select('QA_PIXEL').bitwiseAnd(31).eq(0);
    // Mặt nước có thể có phản xạ <= 0; normalizedDifference sẽ che mất các điểm đó,
    // làm tần suất lộ bị đẩy cao giả tạo. Vì vậy chặn dưới ở 0,001.
    var sr = img.select(band, TEN).multiply(0.0000275).add(-0.2).max(0.001);
    var mndwi = sr.normalizedDifference(['green', 'swir']);
    var ndvi = sr.normalizedDifference(['nir', 'red']);
    var evi = sr.expression('2.5 * (n - r) / (n + 6 * r - 7.5 * b + 1)',
      {n: sr.select('nir'), r: sr.select('red'), b: sr.select('blue')});
    // Nước: (MNDWI > NDVI hoặc MNDWI > EVI) và EVI < 0,1
    var nuoc = mndwi.gt(ndvi).or(mndwi.gt(evi)).and(evi.lt(0.1));
    var lo = nuoc.not().rename('lo');
    var cay = lo.and(ndvi.gt(0.3)).rename('cay');
    return lo.addBands(cay).updateMask(sach)
      .copyProperties(img, ['system:time_start', 'LANDSAT_PRODUCT_ID', 'SPACECRAFT_ID',
                            'CLOUD_COVER', 'WRS_PATH', 'WRS_ROW']);
  };
}

function lay(id, band, tu, den) {
  function mot(tier) {
    return ee.ImageCollection('LANDSAT/' + id + '/C02/' + tier + '_L2')
      .filterBounds(VUNG).filterDate(tu, den)
      .filter(ee.Filter.lt('CLOUD_COVER', MAY_TOI_DA))
      .map(tienXuLy(band));
  }
  var c = mot('T1');
  return DUNG_TIER2 ? c.merge(mot('T2')) : c;
}

var anh = lay('LT04', BAND_TM, '1988-01-01', '1994-01-01')
  .merge(lay('LT05', BAND_TM, '1988-01-01', '2012-06-01'))
  .merge(lay('LE07', BAND_TM, '1999-01-01', '2022-01-01'))   // sau 2021 quỹ đạo Landsat 7 đã hạ
  .merge(lay('LC08', BAND_OLI, '2013-03-01', '2027-01-01'))
  .merge(lay('LC09', BAND_OLI, '2021-10-01', '2027-01-01'));

// ---------- Gộp theo giai đoạn: 3 kênh / giai đoạn ----------
// lo_YYYY : % số lần lộ;  cay_YYYY : % số lần có thực vật;  n_YYYY : số lần quan sát sạch
// 255 ở lo_ và cay_ nghĩa là không có quan sát nào
// Ảnh rỗng (che hết) để giai đoạn không có cảnh nào vẫn đủ kênh, không báo lỗi
var RONG = ee.ImageCollection([ee.Image([0, 0]).rename(['lo', 'cay']).updateMask(0)]);

var kq = ee.Image.cat(GIAI_DOAN.map(function (g) {
  var c = anh.filterDate(g[0] + '-01-01', (g[1] + 1) + '-01-01');
  print(g[0] + '-' + g[1] + ', số cảnh:', c.size());
  c = c.select(['lo', 'cay']).merge(RONG);
  var tb = c.mean().multiply(100).round();
  return ee.Image.cat([
    tb.select('lo').unmask(255).rename('lo_' + g[0]),
    tb.select('cay').unmask(255).rename('cay_' + g[0]),
    c.select('lo').count().unmask(0).min(254).rename('n_' + g[0])
  ]).toByte();
})).clip(VUNG);

// ---------- Xem nhanh ----------
Map.setOptions('SATELLITE');
Map.centerObject(CON, 11);
var mau = {min: 0, max: 100, palette: ['08306b', '6baed6', 'ffffbf', 'fdae61', 'a50026']};
GIAI_DOAN.forEach(function (g) {
  var b = kq.select('lo_' + g[0]);
  Map.addLayer(b.updateMask(b.neq(255)), mau, 'Tần suất lộ ' + g[0] + '-' + g[1], g[0] === 2023);
});
Map.addLayer(CON.style({color: 'ff00ff', fillColor: '00000000', width: 2}), {}, '4 cồn ban đầu');

// ---------- Xuất ----------
Export.image.toAsset({
  image: kq, description: 'vmd_01_tan_suat_lo_ASSET', assetId: ASSET,
  region: VUNG, scale: 30, crs: CRS, maxPixels: 1e10
});

var danhSach = ee.FeatureCollection(anh.map(function (i) {
  return ee.Feature(null, {
    ma_anh: i.get('LANDSAT_PRODUCT_ID'), ve_tinh: i.get('SPACECRAFT_ID'),
    thoi_gian_utc: ee.Date(i.get('system:time_start')).format('YYYY-MM-dd HH:mm'),
    may: i.get('CLOUD_COVER'), path: i.get('WRS_PATH'), row: i.get('WRS_ROW')
  });
}));
Export.table.toDrive({
  collection: danhSach, description: 'vmd_01_danh_sach_anh', folder: 'VMD_Islet', fileFormat: 'CSV',
  selectors: ['ma_anh', 've_tinh', 'thoi_gian_utc', 'may', 'path', 'row']
});
