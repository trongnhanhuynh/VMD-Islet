/*
 * 02 - RÀ SOÁT CỒN MỚI Ở CÁC NHÁNH SÔNG
 * Chạy sau khi tác vụ Asset của mã 01 đã xong (Tasks báo dấu tích xanh).
 *
 * Tìm vùng trước đây thuộc lòng sông hoặc biển, nay lộ thường xuyên.
 * Đây là danh sách ỨNG VIÊN: còn cần soi lại để loại ao nuôi, công trình lấn sông, bờ bồi.
 *
 * CÁCH CHẠY: sửa ASSET giống mã 01 -> Run -> Tasks -> RUN cả 3 tác vụ.
 */

// ====== SỬA DÒNG NÀY cho giống mã 01 ======
var ASSET = 'projects/ten-project/assets/vmd_tan_suat_lo';
// ==========================================

var N_MIN = 5;      // số quan sát sạch tối thiểu trong một giai đoạn để tin được
var HA_MIN = 2;     // diện tích tối thiểu (ha)
var MOC = [1988, 1993, 1998, 2003, 2008, 2013, 2018, 2023];
var CRS = 'EPSG:32648';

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

var a = ee.Image(ASSET);
function lo(y) { return a.select('lo_' + y).updateMask(a.select('n_' + y).gte(N_MIN)); }

// Hiện trạng đầu chuỗi: ưu tiên 1988-1992, chỗ thiếu ảnh thì lấy 1993-1997
var dau = lo(1988).unmask(lo(1993)).rename('lo_dau');
var nay = lo(2023).rename('lo_nay');

// Lòng sông và biển đầu chuỗi: bỏ ao, kênh nhỏ bằng phép mở 3x3 rồi bỏ cụm dưới 1024 điểm ảnh (~92 ha)
var nuocDau = dau.lt(50).unmask(0);
var mo = nuocDau.focalMin(1, 'square', 'pixels').focalMax(1, 'square', 'pixels');
var longSong = mo.selfMask().connectedPixelCount(1024, true).gte(1024).unmask(0);

// Đất có sẵn đầu chuỗi, nới ra 2 điểm ảnh (60 m) để biết ứng viên có dính vào đất cũ hay không
var datCu = dau.gte(50).unmask(0);
var ganDatCu = datCu.focalMax(2, 'square', 'pixels').rename('gan_dat_cu');

// Lớp A: nay lộ ở ít nhất 50% số ảnh, trước thì chưa
// Lớp B: nay lộ 20-50% số ảnh (bãi triều), trước dưới 20%
var lopA = longSong.and(nay.gte(50)).and(dau.lt(50));
var lopB = longSong.and(nay.gte(20)).and(nay.lt(50)).and(dau.lt(20));

// Thuộc tính theo từng giai đoạn (giá trị 0-1 là phần diện tích đạt mức lộ)
//   f20_ : lộ khi triều thấp;  f50_ : lộ quá nửa số ảnh;
//   f80_ : nổi ổn định (lộ từ 80%) hoặc có cây ở ít nhất 50% số ảnh
//   ok_  : phần diện tích đủ số quan sát. Chỗ thiếu được tính là 0 để không cột nào bị trống,
//          nên giá trị đúng = giá trị xuất ra / ok_ (bước phân tích sau sẽ chia)
var thuocTinh = ee.Image.cat(MOC.map(function (y) {
  var l = lo(y);
  var c = a.select('cay_' + y).updateMask(a.select('n_' + y).gte(N_MIN));
  return ee.Image.cat([
    l.rename('lo_' + y), c.rename('cay_' + y),
    l.gte(20).rename('f20_' + y), l.gte(50).rename('f50_' + y),
    l.gte(80).or(c.gte(50)).rename('f80_' + y),
    a.select('n_' + y).gte(N_MIN).rename('ok_' + y),
    a.select('n_' + y).rename('n_' + y)
  ]).unmask(0).toFloat();
})).addBands(ganDatCu.toFloat());

function themThuocTinh(fc) {
  return thuocTinh.reduceRegions({collection: fc, reducer: ee.Reducer.mean(), scale: 30, crs: CRS, tileScale: 4});
}

function thanhVung(mask, ten) {
  var v = mask.selfMask().toByte().rename('k').reduceToVectors({
    reducer: ee.Reducer.countEvery(), geometry: VUNG, scale: 30, crs: CRS,
    geometryType: 'polygon', eightConnected: true, labelProperty: 'k', maxPixels: 1e10, tileScale: 4
  }).map(function (f) {
    var g = f.geometry(), t = g.centroid(10).coordinates();
    return ee.Feature(g, {loai: ten, ha: g.area(10).divide(1e4), lon: t.get(0), lat: t.get(1)});
  }).filter(ee.Filter.gte('ha', HA_MIN));
  return themThuocTinh(v);
}

// ---------- Xem nhanh (chưa lọc ao và cụm nhỏ; kết quả đúng nằm trong file xuất) ----------
Map.setOptions('SATELLITE');
Map.centerObject(CON, 11);
Map.addLayer(nay.gte(50).and(dau.lt(50)).selfMask(), {palette: ['ff3b30']}, 'Nay lộ từ 50%, trước chưa');
Map.addLayer(nay.gte(20).and(nay.lt(50)).and(dau.lt(20)).selfMask(), {palette: ['ffd60a']}, 'Bãi triều mới 20-50%');
Map.addLayer(CON.style({color: '00ffff', fillColor: '00000000', width: 2}), {}, '4 cồn ban đầu');

// ---------- Xuất ----------
Export.table.toDrive({collection: thanhVung(lopA, 'lo_tren_50'), description: 'vmd_02_con_moi_A',
  folder: 'VMD_Islet', fileFormat: 'GeoJSON'});
Export.table.toDrive({collection: thanhVung(lopB, 'bai_trieu_20_50'), description: 'vmd_02_bai_trieu_moi_B',
  folder: 'VMD_Islet', fileFormat: 'GeoJSON'});
Export.table.toDrive({collection: themThuocTinh(CON), description: 'vmd_02_bon_con_theo_giai_doan',
  folder: 'VMD_Islet', fileFormat: 'GeoJSON'});
