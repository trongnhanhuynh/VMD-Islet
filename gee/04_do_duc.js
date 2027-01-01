/*
 * 04 - ĐỘ ĐỤC NƯỚC MẶT QUANH 4 CỒN (đại diện cho phù sa lơ lửng)
 * Chạy sau khi tác vụ Asset của mã 01 đã xong.
 *
 * Phản xạ kênh đỏ và cận hồng ngoại của nước tăng khi nước nhiều phù sa. Đây là chỉ số tương đối,
 * CHƯA PHẢI nồng độ mg/L vì chưa có mẫu thực địa để hiệu chuẩn. Chỉ nói về lớp nước mặt.
 * Chỉ đo ở điểm ảnh là nước trong ít nhất 90% số ảnh của mọi giai đoạn, để không lẫn với bãi bồi.
 *
 * CÁCH CHẠY: sửa ASSET giống mã 01 -> Run -> Tasks -> RUN.
 */

// ====== SỬA DÒNG NÀY cho giống mã 01 ======
var ASSET = 'projects/ten-project/assets/vmd_tan_suat_lo';
// ==========================================

var BAN_KINH = 5000;   // mét, tính từ tâm cồn
var MOC = [1988, 1993, 1998, 2003, 2008, 2013, 2018, 2023];
var CRS = 'EPSG:32648';

var TAM = ee.FeatureCollection([
  ee.Feature(ee.Geometry.Point([106.60802, 9.70117]).buffer(BAN_KINH), {id: 'C1'}),
  ee.Feature(ee.Geometry.Point([106.47116, 9.87239]).buffer(BAN_KINH), {id: 'C2'}),
  // C3 và C4 cách nhau dưới 1 km nên dùng chung một vùng đo
  ee.Feature(ee.Geometry.Point([106.53743, 10.01281]).buffer(BAN_KINH), {id: 'C3_C4'})
]);

var a = ee.Image(ASSET);
var luonNuoc = ee.ImageCollection(MOC.map(function (y) {
  var l = a.select('lo_' + y);
  return l.lte(10).or(l.eq(255)).rename('x');      // 255 = giai đoạn không có ảnh, bỏ qua
})).min().and(a.select('lo_2023').lte(10))
  .focalMin(2, 'square', 'pixels');               // lùi 60 m khỏi bờ

function landsat(id, band, tu, den) {
  return ee.ImageCollection('LANDSAT/' + id + '/C02/T1_L2')
    .filterBounds(TAM.geometry()).filterDate(tu, den)
    .filter(ee.Filter.lt('CLOUD_COVER', 70))
    .map(function (img) {
      var sach = img.select('QA_PIXEL').bitwiseAnd(31).eq(0);
      var sr = img.select(band, ['do', 'nir', 'swir']).multiply(0.0000275).add(-0.2);
      // SWIR cao trên mặt nước thường là lóa nắng, mây mỏng hoặc tàu: bỏ
      return sr.select(['do', 'nir']).updateMask(sach).updateMask(luonNuoc)
        .updateMask(sr.select('swir').lt(0.05))
        .set({ve_tinh: id, ma_anh: img.get('LANDSAT_PRODUCT_ID'),
              'system:time_start': img.get('system:time_start')});
    });
}

var TM = ['SR_B3', 'SR_B4', 'SR_B5'], OLI = ['SR_B4', 'SR_B5', 'SR_B6'];
var anh = landsat('LT04', TM, '1987-01-01', '1994-01-01')
  .merge(landsat('LT05', TM, '1987-01-01', '2012-06-01'))
  .merge(landsat('LE07', TM, '1999-01-01', '2022-01-01'))
  .merge(landsat('LC08', OLI, '2013-03-01', '2027-01-01'))
  .merge(landsat('LC09', OLI, '2021-10-01', '2027-01-01'));

var thongKe = ee.Reducer.median().combine({reducer2: ee.Reducer.count(), sharedInputs: true});
var bang = ee.FeatureCollection(anh.map(function (i) {
  var img = ee.Image(i);
  return img.reduceRegions({collection: TAM, reducer: thongKe, scale: 30, crs: CRS, tileScale: 4})
    .filter(ee.Filter.gt('do_count', 500))
    .map(function (f) {
      return ee.Feature(null, f.toDictionary(['id', 'do_median', 'do_count', 'nir_median']))
        .set({ve_tinh: img.get('ve_tinh'), ma_anh: img.get('ma_anh'),
              thoi_gian_utc: ee.Date(img.get('system:time_start')).format('YYYY-MM-dd HH:mm')});
    });
}).flatten());

Map.setOptions('SATELLITE');
Map.centerObject(TAM, 10);
Map.addLayer(luonNuoc.selfMask().clip(TAM), {palette: ['00bfff']}, 'Nơi đo độ đục');
Map.addLayer(TAM.style({color: 'ffffff', fillColor: '00000000', width: 1}), {}, 'Vùng đo 5 km');

Export.table.toDrive({collection: bang, description: 'vmd_04_do_duc_tung_anh', folder: 'VMD_Islet',
  fileFormat: 'CSV', selectors: ['id', 've_tinh', 'thoi_gian_utc', 'do_median', 'nir_median', 'do_count', 'ma_anh']});
