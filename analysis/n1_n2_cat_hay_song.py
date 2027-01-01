"""N1, N2 là cát nổi hay bọt sóng? Dùng bảng của gee/06, lấy cồn 2 làm thước đo mức nước.

Chạy:  python analysis/n1_n2_cat_hay_song.py
Cần:   numpy, pandas, scipy
Ghi:   results/tables/n1_n2_theo_muc_nuoc.csv, results/tables/n1_n2_ngay_nuoc_thap.csv
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

GOC = Path(__file__).resolve().parents[1]
VAO, RA = GOC / "data/gee", GOC / "results/tables"
QUANG = .8

d = pd.read_csv(VAO / "vmd_06_n1_n2_cat_hay_song.csv")
d["ngay"], d["sen"] = d.thoi_gian_utc.str[:10], np.where(d.ve_tinh == "S2", "Sentinel-2", "Landsat")
d["nam"], d["quang"] = d.ngay.str[:4].astype(int), d.ha_quang / d.ha_vung
d = d[d.quang >= QUANG].sort_values(["quang", "ha_lo"])
d = d.drop_duplicates(["id", "sen", "ngay"], keep="last")

# mức nước cùng ngày: phần không có cây của cồn 2 (nằm trong sông) lộ bao nhiêu
c = pd.concat([pd.read_csv(VAO / "vmd_03_tung_anh_landsat.csv").assign(sen="Landsat"),
               pd.read_csv(VAO / "vmd_03_tung_anh_sentinel2.csv").assign(sen="Sentinel-2")])
c = c[(c.id == "C2") & (c.vung == "ranh_gioi") & (c.ha_quang / c.ha_vung >= QUANG)].copy()
c["ngay"], c["con_2"] = c.thoi_gian_utc.str[:10], (c.ha_lo - c.ha_cay) / (c.ha_vung - c.ha_cay)
x = d[d.nam >= 2019].merge(c.groupby(["ngay", "sen"]).con_2.mean().reset_index(), on=["ngay", "sen"])
x["muc_nuoc"] = pd.cut(x.con_2, [-.01, .02, .5, 1.01], labels=["cao (cồn 2 ngập)", "giữa", "thấp (cồn 2 lộ trên 50%)"])
x["giai_doan"] = pd.cut(x.nam, [2018, 2020, 2022, 2024, 2026], labels=["2019-2020", "2021-2022", "2023-2024", "2025-2026"])

a = x.groupby(["id", "muc_nuoc"], observed=True).agg(
    so_anh=("ha_cat", "size"), ha_cat_trung_vi=("ha_cat", "median"),
    ha_cat_lien_mang_trung_vi=("ha_cat_lien_mang", "median"),
    pct_anh_co_tu_1_ha_lien_mang=("ha_cat_lien_mang", lambda s: 100 * (s >= 1).mean())).round(1).reset_index()
thap = x[x.con_2 > .5]
b = thap.groupby(["id", "giai_doan", "sen"], observed=True).agg(
    so_anh=("ha_cat", "size"), ha_cat_trung_vi=("ha_cat", "median"),
    ha_cat_lien_mang_trung_vi=("ha_cat_lien_mang", "median")).round(1).reset_index()
a.to_csv(RA / "n1_n2_theo_muc_nuoc.csv", index=False, encoding="utf-8-sig")
b.to_csv(RA / "n1_n2_ngay_nuoc_thap.csv", index=False, encoding="utf-8-sig")
print(a.to_string(index=False), "\n\n", b.to_string(index=False), sep="")
for k, y in x.groupby("id"):
    r, p = stats.spearmanr(y.ha_cat_lien_mang, y.con_2)
    z = d[(d.id == k) & (d.ha_lo >= 5)]
    print(f"{k}: tương quan hạng với mức nước {r:.2f} (n={len(y)}, p={p:.1e}); "
          f"SWIR trung bình phần lộ, trung vị {(z.ha_lo_x_swir / z.ha_lo).median():.3f}")
