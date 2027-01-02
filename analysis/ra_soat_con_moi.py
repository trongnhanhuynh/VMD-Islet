"""Đo lịch sử các cồn mới ở hạ lưu sông Mekong từ ảnh tần suất lộ (gee/01_tan_suat_lo.js).

Chạy:  python analysis/ra_soat_con_moi.py data/gee/tan_suat_lo <thư mục ghi>
       (nhận thư mục ảnh đã chia theo giai đoạn, hoặc một file vmd_tan_suat_lo.tif)
Cần:   numpy, pandas, scipy, rasterio, pyproj, shapely, matplotlib
Ghi:   con_moi_theo_giai_doan.csv, con_moi_tom_tat.csv, con_moi.geojson,
       ban_do_con_moi.png, qua_trinh_hinh_thanh.png

Danh sách vị trí là kết quả hai lượt rà soát độc lập trên cùng ảnh, đã bỏ ao nuôi, bờ bồi và đê cảng.
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyproj
import rasterio
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from rasterio.features import shapes
from rasterio.windows import Window
from scipy import ndimage as ni
from shapely import transform
from shapely.geometry import mapping, shape
from shapely.ops import unary_union

MOC = [1988, 1993, 1998, 2003, 2008, 2013, 2018, 2023]
TEN_GD = {m: f"{m}–{m + 4 if m < 2023 else 2026}" for m in MOC}
HA = 0.09
# mã: (tên, nhánh, lon, lat, nửa cạnh cửa sổ km, nhóm)
CON = {
    "M1": ("Cồn ở bờ hữu cửa Cung Hầu", "Cung Hầu", 106.535, 9.795, 2.6, "on_dinh"),
    "M2": ("Cồn giữa cửa Đại", "Cửa Đại", 106.674, 10.231, 2.6, "on_dinh"),
    "M3": ("Bãi ngoài mũi Tân Phú Đông", "Cửa Tiểu – cửa Đại", 106.790, 10.214, 3.2, "nhap_bo"),
    "M4": ("Cồn giữa Cổ Chiên và Cung Hầu", "Cổ Chiên – Cung Hầu", 106.385, 9.960, 1.6, "on_dinh"),
    "M5": ("Cặp cồn sông Hậu", "Sông Hậu", 106.077, 9.742, 1.0, "on_dinh"),
    "M6": ("Cồn sông Hậu phía trên", "Sông Hậu", 105.989, 9.856, 0.8, "on_dinh"),
    "C1": ("Cồn 1", "Ngoài cửa Cung Hầu", 106.612, 9.705, 3.9, "bai"),
    "C2": ("Cồn 2", "Cung Hầu", 106.471, 9.8725, 1.0, "bai"),
    "N1": ("Bãi ngoài khơi Ba Lai – Bình Đại", "Ngoài cửa Ba Lai", 106.807, 10.078, 1.9, "dang_nhu"),
    "N2": ("Bãi ngoài khơi Thạnh Phú", "Ngoài cửa Hàm Luông – Cổ Chiên", 106.727, 9.879, 1.9, "dang_nhu"),
}
# địa phương theo đơn vị hành chính sau sáp nhập 2025, do người khảo sát cung cấp
DIA_PHUONG = {"M1": "xã Mỹ Long, tỉnh Vĩnh Long", "M2": "xã Thạnh Trị và xã Bình Đại, tỉnh Vĩnh Long",
              "M3": "tỉnh Đồng Tháp", "M4": "phường Long Đức, tỉnh Vĩnh Long",
              "M5": "sông Hậu, TP. Cần Thơ", "M6": "sông Hậu, TP. Cần Thơ"}
NHOM = {"on_dinh": ("Cồn mới, đã ổn định", "#1b7837"), "nhap_bo": ("Cồn mới, đã nhập bờ", "#7b3294"),
        "bai": ("Bãi đang lên", "#d95f02"), "dang_nhu": ("Bãi mới ngoài khơi, chỉ lộ khi nước rất thấp", "#c51b7d")}
VAO = pyproj.Transformer.from_crs(4326, 32648, always_xy=True)
RA = pyproj.Transformer.from_crs(32648, 4326, always_xy=True)


class Anh:
    def __init__(self, tif):
        f = sorted(Path(tif).glob("tan_suat_lo_*.tif")) if Path(tif).is_dir() else [tif]
        mo = [rasterio.open(q) for q in f]
        self.r = mo[0]                       # mọi file cùng lưới, dùng chung tọa độ
        self.b = {n: (r, i + 1) for r in mo for i, n in enumerate(r.descriptions)}

    def cua_so(self, lon, lat, km):
        x, y = VAO.transform(lon, lat)
        c, h = int((x - self.r.transform.c) / 30), int((self.r.transform.f - y) / 30)
        n = int(km * 1000 / 30)
        return Window(c - n, h - n, 2 * n, 2 * n)

    def doc(self, kenh, w):
        r, i = self.b[kenh]
        a = r.read(i, window=w, boundless=True, fill_value=255).astype("f4")
        a[a == 255] = np.nan
        return a


def muc_lo(a, w, moc):
    """Tần suất lộ đã trừ nhiễu nền của mặt nước lân cận (Landsat 8-9 báo lộ giả vài %)."""
    lo = a.doc(f"lo_{moc}", w)
    nuoc = lo[np.isfinite(lo) & (lo < 25)]
    nen = float(np.median(nuoc)) if nuoc.size else 0.0
    return np.clip((lo - nen) / (1 - nen / 100), 0, 100), a.doc(f"cay_{moc}", w)


def tach_roi(e):
    """Phần lộ từ 15% không dính đất liền (cụm lộ từ 50% chạm mép cửa sổ), từ 2 ha trở lên."""
    def mep(l):
        return np.setdiff1d(np.unique(np.r_[l[0], l[-1], l[:, 0], l[:, -1]]), [0])
    l, _ = ni.label(e >= 50)
    bo = ni.binary_dilation(np.isin(l, mep(l)), iterations=4)
    l, _ = ni.label(ni.binary_opening((e >= 15) & ~bo))
    lon = np.where(np.bincount(l.ravel()) * HA >= 2)[0]
    return np.isin(l, np.setdiff1d(lon, np.r_[0, mep(l)]))


def do(a, ma):
    ten, nhanh, lon, lat, km, nhom = CON[ma]
    w = a.cua_so(lon, lat, km)
    du = {m: muc_lo(a, w, m) for m in MOC}
    e0, c0 = du[1988]
    dat_cu = (e0 >= 80) | (c0 >= 50)                       # đất đã ổn định từ 1988-1992
    roi = {m: tach_roi(du[m][0]) & ~dat_cu for m in MOC}
    # dấu chân = mọi nơi cồn từng nằm tách rời; giữ cụm gần tâm nhất
    chan = np.logical_or.reduce(list(roi.values()))
    l, n = ni.label(ni.binary_dilation(chan, iterations=3))
    if n:
        g = ni.distance_transform_edt(~ni.binary_dilation(chan, iterations=3), return_distances=False, return_indices=True)
        k = l.shape[0] // 2
        giu = l[g[0][k, k], g[1][k, k]]
        chan &= l == giu
    hang = []
    for m in MOC:
        e, c = du[m]
        z = chan & (e >= 20)
        o = dict(ma=ma, giai_doan=TEN_GD[m], ha_lo_tu_20=round(z.sum() * HA, 1),
                 ha_lo_tu_50=round((chan & (e >= 50)).sum() * HA, 1),
                 ha_on_dinh_hoac_co_cay=round((chan & ((e >= 80) | (c >= 50))).sum() * HA, 1),
                 ha_tach_roi_lo_tu_50=round((chan & roi[m] & (e >= 50)).sum() * HA, 1), lon=None, lat=None)
        if z.sum() * HA >= 2:
            yy, xx = np.where(z)
            q = e[z]
            o["lon"], o["lat"] = (round(v, 4) for v in RA.transform(*rasterio.transform.xy(
                a.r.window_transform(w), (yy * q).sum() / q.sum(), (xx * q).sum() / q.sum())))
        hang.append(o)
    return hang, du, chan, w


def vien(a, mask, w):
    t = a.r.window_transform(w)
    p = unary_union([shape(g) for g, v in shapes(mask.astype("uint8"), mask=mask, transform=t) if v])
    return transform(p, lambda q: np.column_stack(RA.transform(q[:, 0], q[:, 1])).round(6))


def lop(e, c):
    k = np.zeros(e.shape, int)
    k[e >= 20], k[e >= 50], k[(e >= 50) & (c >= 50)] = 1, 2, 3
    return np.where(np.isfinite(e), k, 0)


MAU = ["#d6e6f2", "#f4c95d", "#b5651d", "#3a7d44"]
CHU = ["Nước", "Lộ khi triều thấp (20–50% số ảnh)", "Lộ từ 50% số ảnh", "Lộ và có cây"]


def ve_qua_trinh(a, ra, goc):
    hang = [("M1", "M1: cửa Cung Hầu"), ("M2", "M2: cửa Đại"), ("M3", "M3: mũi Tân Phú Đông"), ("C1", "Cồn 1"),
            ("N2", "N2: ngoài khơi Thạnh Phú")]
    cot = [1988, 1998, 2008, 2018, 2023]
    fig, ax = plt.subplots(len(hang), len(cot), figsize=(8.2, 9.0), layout="constrained")
    for i, (ma, ten) in enumerate(hang):
        w = a.cua_so(*CON[ma][2:5])
        t = a.r.window_transform(w)
        for j, m in enumerate(cot):
            x = ax[i, j]
            x.imshow(lop(*muc_lo(a, w, m)), cmap=ListedColormap(MAU), vmin=-.5, vmax=3.5, interpolation="nearest")
            n = int(w.width)
            if ma == "C1":
                for f in goc:
                    if f["properties"]["id"] == "C1":
                        u, v = VAO.transform(*np.array(f["geometry"]["coordinates"][0]).T)
                        x.plot((u - t.c) / 30, (t.f - v) / 30, color="k", lw=.9)
            x.plot([n * .06, n * .06 + 1000 / 30], [n * .94] * 2, color="k", lw=2, solid_capstyle="butt")
            x.set(xticks=[], yticks=[], xlim=(0, n), ylim=(n, 0))
            if i == 0:
                x.set_title(TEN_GD[m], loc="center", fontsize=10)
            if j == 0:
                x.set_ylabel(ten, fontsize=10)
    h = [Patch(color=c, label=s) for c, s in zip(MAU, CHU)] + [
        plt.Line2D([], [], color="k", lw=2, label="1 km"),
        plt.Line2D([], [], color="k", lw=.9, label="Ranh giới cồn 1 đã vẽ")]
    fig.legend(handles=h, loc="outside lower center", ncols=3, frameon=False, fontsize=9)
    return fig


def ve_ban_do(a):
    w = Window(0, 0, a.r.width, a.r.height)
    lo, n = a.doc("lo_2023", w), a.b["n_2023"][0].read(a.b["n_2023"][1])
    k = np.where(n < 5, np.nan, np.where(lo >= 50, 1, 0))[::3, ::3]
    fig, x = plt.subplots(figsize=(7.4, 7.6), layout="constrained")
    t = a.r.transform
    x.imshow(k, cmap=ListedColormap(["#d6e6f2", "#dedbd2"]), interpolation="nearest",
             extent=(t.c, t.c + 30 * a.r.width, t.f - 30 * a.r.height, t.f))
    lech = {"M1": (-34, -4), "M5": (-32, -12), "M6": (-32, -12), "C2": (-24, -16), "M4": (-32, -12)}
    for ma, (_, _, lon, lat, _, nhom) in CON.items():
        u, v = VAO.transform(lon, lat)
        x.scatter(u, v, s=46, color=NHOM[nhom][1], edgecolor="w", lw=.9, zorder=3)
        x.annotate(ma, (u, v), xytext=lech.get(ma, (7, 5)), textcoords="offset points", fontsize=11, weight="bold",
                   bbox=dict(boxstyle="round,pad=.12", fc="w", ec="none", alpha=.8), zorder=4)
    for s, lon, lat in [("Cửa Tiểu", 106.83, 10.275), ("Cửa Đại", 106.84, 10.175), ("Ba Lai", 106.735, 10.02),
                        ("Hàm Luông", 106.70, 9.945), ("Cổ Chiên", 106.665, 9.795), ("Cung Hầu", 106.615, 9.755),
                        ("Định An", 106.33, 9.50), ("Trần Đề", 106.225, 9.455)]:
        x.text(*VAO.transform(lon, lat), s, fontsize=9, style="italic", color="#2b5c8a")
    u0, v0 = VAO.transform(105.90, 9.25)
    x.plot([u0, u0 + 20000], [v0, v0], color="k", lw=2.5, solid_capstyle="butt")
    x.text(u0, v0 + 900, "20 km", fontsize=9)
    gx, gy = [105.9, 106.1, 106.3, 106.5, 106.7, 106.9], [9.2, 9.4, 9.6, 9.8, 10.0, 10.2, 10.4]
    x.set_xticks([VAO.transform(q, 9.8)[0] for q in gx], [f"{q:.1f}°Đ".replace(".", ",") for q in gx])
    x.set_yticks([VAO.transform(106.4, q)[1] for q in gy], [f"{q:.1f}°B".replace(".", ",") for q in gy])
    x.tick_params(labelsize=9)
    fig.legend(handles=[plt.Line2D([], [], marker="o", ls="", color=c, ms=7, label=s) for s, c in NHOM.values()],
               loc="outside lower center", ncols=2, frameon=False, fontsize=10)
    return fig


def chay(tif, ra, goc_geojson=None):
    ra = Path(ra)
    ra.mkdir(parents=True, exist_ok=True)
    a = Anh(tif)
    bang, tom, fe = [], [], []
    for ma, (ten, nhanh, lon, lat, km, nhom) in CON.items():
        hang, du, chan, w = do(a, ma)
        bang += hang
        h = pd.DataFrame(hang)

        def dau(cot):
            z = h[h[cot] >= 2]
            return z.giai_doan.iloc[0] if len(z) else "chưa"
        cuoi = h.iloc[-1]
        tom.append(dict(ma=ma, ten=ten, nhanh=nhanh, dia_phuong=DIA_PHUONG.get(ma, ""), nhom=NHOM[nhom][0], lon=lon, lat=lat,
                        bat_dau_lo=dau("ha_lo_tu_20"), on_dinh_hoac_co_cay=dau("ha_on_dinh_hoac_co_cay"),
                        ha_lo_tu_20_hien_nay=cuoi.ha_lo_tu_20, ha_lo_tu_50_hien_nay=cuoi.ha_lo_tu_50,
                        ha_lo_tu_50_lon_nhat=h.ha_lo_tu_50.max(),
                        con_tach_roi="có" if cuoi.ha_tach_roi_lo_tu_50 >= .5 * max(cuoi.ha_lo_tu_50, .1) else "không"))
        e = du[2023][0]
        for muc in (20, 50):
            m = chan & (e >= muc)
            if m.sum() * HA >= 1:
                fe.append(dict(type="Feature", geometry=mapping(vien(a, m, w)),
                               properties=dict(ma=ma, ten=ten, dia_phuong=DIA_PHUONG.get(ma, ""), nhom=NHOM[nhom][0], lo_tu_pct=muc,
                                               ha=round(float(m.sum() * HA), 1), giai_doan=TEN_GD[2023])))
    pd.DataFrame(bang).to_csv(ra / "con_moi_theo_giai_doan.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(tom).to_csv(ra / "con_moi_tom_tat.csv", index=False, encoding="utf-8-sig")
    (ra / "con_moi.geojson").write_text(json.dumps(
        dict(type="FeatureCollection", name="con_moi", features=fe), ensure_ascii=False), encoding="utf-8")
    goc = json.load(open(goc_geojson, encoding="utf-8"))["features"] if goc_geojson else []
    return a, pd.DataFrame(bang), pd.DataFrame(tom), goc


if __name__ == "__main__":
    goc_repo = Path(__file__).resolve().parents[1] / "data/input/Con_moi_VL_WGS84.geojson"
    a, bang, tom, goc = chay(sys.argv[1], sys.argv[2], goc_repo if goc_repo.exists() else None)
    print(tom.to_string(index=False))
    ve_ban_do(a).savefig(Path(sys.argv[2]) / "ban_do_con_moi.png", dpi=250)
    ve_qua_trinh(a, sys.argv[2], goc).savefig(Path(sys.argv[2]) / "qua_trinh_hinh_thanh.png", dpi=250)
