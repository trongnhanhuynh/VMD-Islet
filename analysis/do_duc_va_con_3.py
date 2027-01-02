"""Xu hướng độ đục quanh các cồn (gee/04) và dịch chuyển của cồn 3 (gee/05).

Chạy:  python analysis/do_duc_va_con_3.py
Cần:   numpy, pandas, statsmodels, shapely, pyproj
Ghi:   results/tables/xu_huong_do_duc.csv, results/tables/do_duc_theo_mua.csv, results/tables/con_3_dich_cho.csv
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pyproj
import statsmodels.formula.api as smf
from shapely import transform
from shapely.geometry import shape

GOC = Path(__file__).resolve().parents[1]
VAO, RA = GOC / "data/gee", GOC / "results/tables"
# chu kỳ/ngày của các sóng triều chính và chu kỳ năm, nửa năm
SONG = {"M2": 1.9322736, "O1": .9295357, "K1": 1.0027379, "K2": 2.0054758}


def doc_do_duc():
    t = pd.read_csv(VAO / "vmd_04_do_duc_tung_anh.csv")
    t["t"] = pd.to_datetime(t.thoi_gian_utc)
    t["ngay"] = t.t.dt.date.astype(str)
    t = t[t.do_count >= .5 * t.groupby("id").do_count.transform("max")]
    t = t.sort_values(["do_count", "ma_anh"]).drop_duplicates(["id", "ve_tinh", "ngay"], keep="last")
    t = t[t.do_median > 0].copy()
    d = (t.t - pd.Timestamp("2000-01-01")).dt.total_seconds() / 86400
    t["nam"] = 2000 + d / 365.25
    for n, f in SONG.items():
        t["c" + n], t["s" + n] = np.cos(2 * np.pi * f * d), np.sin(2 * np.pi * f * d)
    t["lg"] = np.log(t.do_median)
    return t


def do_duc():
    t = doc_do_duc()
    trieu = "+".join(["c" + n + "+s" + n for n in SONG])
    r = []
    for i, x in t.groupby("id"):
        m = smf.ols("lg~nam+C(ve_tinh)+" + trieu, x).fit(cov_type="cluster", cov_kwds={"groups": x.t.dt.year})
        a, b = m.conf_int().loc["nam"]
        p = [round(100 * (np.exp(10 * v) - 1), 1) for v in (m.params.nam, a, b)]
        r.append(dict(vung=i, so_anh=len(x), thay_doi_pct_moi_thap_ky=p[0], ci95_duoi=p[1], ci95_tren=p[2]))
    return pd.DataFrame(r)


def do_duc_mua():
    """Mùa gió đông bắc (tháng 12-3) so với mùa lũ (tháng 8-10), mỗi vệ tinh so với trung vị của chính nó."""
    t = doc_do_duc()
    t["r"] = t.lg - t.groupby(["id", "ve_tinh"]).lg.transform("median")
    t["gio"] = t.t.dt.month.isin([12, 1, 2, 3]).astype(int)
    t = t[(t.gio == 1) | t.t.dt.month.isin([8, 9, 10])]
    r = []
    for i, x in t.groupby("id"):
        m = smf.ols("r~gio+cM2+sM2+cO1+sO1", x).fit(cov_type="cluster", cov_kwds={"groups": x.t.dt.year})
        a, b = m.conf_int().loc["gio"]
        p = [round(100 * (np.exp(v) - 1)) for v in (m.params.gio, a, b)]
        r.append(dict(vung=i, anh_mua_gio=int(x.gio.sum()), anh_mua_lu=int((1 - x.gio).sum()),
                      mua_gio_so_voi_mua_lu_pct=p[0], ci95_duoi=p[1], ci95_tren=p[2]))
    return pd.DataFrame(r)


def con_3():
    tr = pyproj.Transformer.from_crs(4326, 32648, always_xy=True)
    m = lambda g: transform(g, lambda a: np.column_stack(tr.transform(a[:, 0], a[:, 1])))
    con = {f["properties"]["id"]: m(shape(f["geometry"]))
           for f in json.load(open(GOC / "data/input/Con_moi_VL_WGS84.geojson", encoding="utf-8"))["features"]}
    c3, c4, tam = con["C3"], con["C4"], con["C3"].centroid
    r = []
    bai = [(f["properties"], m(shape(f["geometry"])).buffer(0))
           for f in json.load(open(VAO / "vmd_05_vien_bai_con_3_4.geojson", encoding="utf-8"))["features"]]
    for ngay in sorted({p["ngay"] for p, _ in bai}):
        # bãi của cồn 3: mảnh 4-20 ha có tâm gần tâm ranh giới cồn 3 nhất, cách không quá 400 m
        u = [(g.centroid.distance(tam), g) for p, g in bai if p["ngay"] == ngay and 4e4 <= g.area <= 2e5]
        u = min(u, key=lambda q: q[0], default=(9e9, None))
        g = u[1] if u[0] <= 400 else None
        trong = [sum(q.intersection(c).area for p, q in bai if p["ngay"] == ngay) / 1e4 for c in (c3, c4)]
        r.append(dict(ngay=ngay, ha_lo_trong_ranh_con_3=round(trong[0], 1), ha_lo_trong_ranh_con_4=round(trong[1], 1),
                      ha_ca_bai=round(g.area / 1e4, 1) if g else None,
                      tam_lech_dong_m=round(g.centroid.x - tam.x) if g else None,
                      tam_lech_bac_m=round(g.centroid.y - tam.y) if g else None))
    return pd.DataFrame(r)


if __name__ == "__main__":
    for ten, b in [("xu_huong_do_duc", do_duc()), ("do_duc_theo_mua", do_duc_mua()), ("con_3_dich_cho", con_3())]:
        b.to_csv(RA / f"{ten}.csv", index=False, encoding="utf-8-sig")
        print(b.to_string(index=False), "\n")
