# VMD-Islet: cồn mới nổi ở hạ lưu sông Mekong

Các cồn mới ở hạ lưu sông Mekong (Việt Nam) xuất hiện từ khi nào, có liên quan gì đến phù sa, và những nhánh sông khác có hiện tượng này không?

**Trạng thái (02/01/2027):** đã có kết quả sơ bộ.

- [Bốn cồn ban đầu](results/ket_qua_4_con.md): có từ khi nào, hiện trạng
- [Các nhánh sông khác](results/ra_soat_cac_nhanh.md): danh sách cồn mới, bản đồ, độ đục
- [Cơ chế hình thành và dịch chuyển](results/co_che.md): mùa gió, xói bồi, độ đục theo mùa
- [Tài liệu về phù sa và công trình](results/tai_lieu_phu_sa.md)

![Vị trí các cồn mới](results/figures/ban_do_con_moi.png)

## Bốn cồn ban đầu

| Mã | Diện tích (ha) | Tâm (WGS84) |
|---|---|---|
| C1 | 374,8 | 9,7012°N 106,6080°E |
| C2 | 32,6 | 9,8724°N 106,4712°E |
| C3 | 4,8 | 10,0131°N 106,5406°E |
| C4 | 9,2 | 10,0125°N 106,5343°E |

Ranh giới do chủ repo số hóa trên nền ảnh Google Satellite và ESRI Satellite. Bản gốc dùng hệ VN-2000 / TM-3 105-30 (EPSG:9209); bản WGS84 được chuyển bằng pyproj.

## Cách chạy trên GEE

Mở [code.earthengine.google.com](https://code.earthengine.google.com), tạo script mới, dán từng file trong thư mục `gee/`, bấm **Run**, rồi vào tab **Tasks** bấm **RUN** cho từng tác vụ.

| Thứ tự | File | Việc | Cần sửa gì |
|---|---|---|---|
| 1 | `01_tan_suat_lo.js` | Tần suất lộ theo 8 giai đoạn, 1988–2026 | Dòng `ASSET`: thay `ten-project` |
| 1 | `03_dinh_tuoi_4_con.js` | Diện tích lộ của 4 cồn trên từng ảnh | Không |
| 1 | `05_con_3_4_dich_cho.js` | So vị trí cồn 3, 4 qua các ngày nước thấp | Không |
| 1 | `06_n1_n2_cat_hay_song.js` | N1, N2 là cát nổi hay bọt sóng | Không |
| 1 | `07_bai_dich_theo_mua.js` | Vị trí bãi trên từng ảnh và gió theo tháng | Không |
| 2 | `02_phat_hien_con_moi.js` | Rà soát cồn mới ở các nhánh | Dòng `ASSET`, giống file 01 |
| 2 | `04_do_duc.js` | Độ đục nước mặt quanh 4 cồn | Dòng `ASSET`, giống file 01 |

Hai file thứ tự 2 chỉ chạy được sau khi tác vụ `vmd_01_tan_suat_lo_ASSET` xong.

Kết quả nằm trong thư mục `VMD_Islet` trên Google Drive. Đưa các file đó vào `data/gee/` của repo này.

## Phương pháp

- **Ảnh:** Landsat 4–9 Collection 2 Level 2, Tier 1 (30 m); Sentinel-2 SR cho 4 cồn.
- **Nước:** điểm ảnh là nước khi (MNDWI > NDVI hoặc MNDWI > EVI) và EVI < 0,1. Còn lại là "lộ".
- **Tần suất lộ:** tỷ lệ ảnh quang mây mà điểm ảnh không phải nước, tính trong từng giai đoạn. Cách này giảm ảnh hưởng của mực triều lúc chụp.
- **Hai mốc tuổi:** bắt đầu lộ khi triều thấp (lộ từ 20% số ảnh) và nổi ổn định (lộ từ 80% số ảnh, hoặc có thực vật ở ít nhất 50% số ảnh).
- **Ứng viên cồn mới:** vùng từng thuộc lòng sông hoặc biển ở đầu chuỗi ảnh, nay lộ từ 50% số ảnh, rộng từ 2 ha. Bãi triều mới (20–50%) được xuất riêng.

Các ngưỡng trên do nhóm phân tích chọn và cần thử độ nhạy trước khi kết luận.

## Dữ liệu trong `data/gee/`

- `tan_suat_lo/`: ảnh tần suất lộ, mỗi giai đoạn một file GeoTIFF với ba kênh: % số ảnh lộ, % số ảnh có cây, số ảnh quang mây (255 là không có dữ liệu)
- `vmd_07_vien_bai.zip`: viền bãi trên từng ảnh. QGIS mở trực tiếp được file nén này
- Các file còn lại mang số của mã GEE đã tạo ra chúng

## Giới hạn

- Landsat và Sentinel-2 luôn bay qua vào buổi sáng, nên không lấy mẫu đều mọi mức triều.
- Tán cây nhô khỏi mặt nước cũng bị tính là "lộ", kể cả khi nền bên dưới đang ngập (xem cồn 2).
- Bùn ướt dễ bị nhận nhầm là nước, nên năm bắt đầu lộ có thể bị ước muộn.
- C3 chỉ rộng trung bình khoảng 44 m (1–2 điểm ảnh Landsat); mốc tuổi của nó kém chắc nhất.
- Độ đục từ ảnh là chỉ số tương đối của lớp nước mặt, không phải nồng độ phù sa (mg/L).
- Dữ liệu này cho thấy tương quan theo thời gian, không tự chứng minh phù sa là nguyên nhân. Đập thượng nguồn, khai thác cát, sóng, triều và công trình cũng cần được xét.

## Cấu trúc

```
gee/          mã Google Earth Engine
data/input/   ranh giới 4 cồn ban đầu
data/gee/     kết quả xuất từ GEE
analysis/     mã phân tích Python
results/      bảng, bản đồ, báo cáo
```
