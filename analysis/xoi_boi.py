"""Cân đối xói và bồi theo đoạn bờ, và hình xói bồi ở bốn nơi.

Chạy:  python analysis/xoi_boi.py
Cần:   numpy, pandas, scipy, rasterio, pyproj, matplotlib
Đọc:   data/gee/tan_suat_lo/tan_suat_lo_YYYY.tif (ảnh của gee/01, chia theo giai đoạn; kênh lo, cay, n)
Ghi:   results/tables/xoi_boi_theo_doan.csv, results/figures/xoi_boi_2008_2023.png

Đất: lộ từ 50% số ảnh. Nước: dưới 50% và thuộc khối nước lớn nối với sông, biển (bỏ ao và kênh nhỏ).
Ao nuôi mở ra sông và đất san lấp chưa được lọc hết.
"""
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
from rasterio.windows import Window
from scipy import ndimage as ni

GOC = Path(__file__).resolve().parents[1]
TIF = GOC / "data/gee/tan_suat_lo"
VAO = pyproj.Transformer.from_crs(4326, 32648, always_xy=True)
HA, S8 = .09, np.ones((3, 3))
KY = [(1988, 1998), (1998, 2008), (2008, 2018), (2018, 2023), (1988, 2023)]
DOAN = {"Cồn 1 (ngoài khơi)": (106.575, 106.68, 9.655, 9.745), "Cửa Tiểu - cửa Đại (M3)": (106.715, 106.95, 10.175, 10.33),
        "Bờ Bình Đại": (106.72, 106.95, 10.045, 10.175), "Ba Lai - Ba Tri": (106.62, 106.95, 9.935, 10.045),
        "Bờ Thạnh Phú": (106.60, 106.95, 9.785, 9.935), "Cửa Cung Hầu (M1)": (106.485, 106.60, 9.745, 9.87),
        "Bờ Trà Vinh": (106.345, 106.575, 9.49, 9.745), "Cù Lao Dung, Định An": (106.17, 106.345, 9.44, 9.62),
        "Bờ Sóc Trăng": (105.95, 106.25, 9.25, 9.44)}


def mo(m):
    return rasterio.open(TIF / f"tan_suat_lo_{m}.tif")


def loc(m, k=6):
    l, _ = ni.label(m)
    g = np.bincount(l.ravel()) >= k
    g[0] = False
    return g[l]


def bang():
    dat, nuoc = {}, {}
    for m in sorted({q for k in KY for q in k}):
        with mo(m) as r:
            lo, n = r.read(1), r.read(3)
            T, (H, W) = r.transform, r.shape
        w = (lo < 50) & (n >= 5)
        l, _ = ni.label(ni.binary_opening(w, S8))
        b = np.where(np.bincount(l.ravel()) >= 5000)[0]
        nuoc[m] = ni.binary_dilation(np.isin(l, b[b > 0]), S8) & w
        dat[m] = (lo >= 50) & (n >= 5)
    xs, ys = T.c + 30 * (np.arange(W) + .5), T.f - 30 * (np.arange(H) + .5)
    dung, vung = np.zeros((H, W), bool), {}
    for k, (a, b, c, d) in DOAN.items():
        (x0, y0), (x1, y1) = VAO.transform(a, c), VAO.transform(b, d)
        z = np.zeros((H, W), bool)
        z[np.ix_((ys >= y0) & (ys < y1), (xs >= x0) & (xs < x1))] = True
        vung[k] = z & ~dung
        dung |= z
    vung["Trong sông"] = ~dung
    r = []
    for a, b in KY:
        g, e = loc(nuoc[a] & dat[b]), loc(dat[a] & nuoc[b])
        for k, z in vung.items():
            r.append(dict(doan=k, tu=a, den=b, boi_ha=round((g & z).sum() * HA), xoi_ha=round((e & z).sum() * HA)))
        r.append(dict(doan="TỔNG", tu=a, den=b, boi_ha=round(g.sum() * HA), xoi_ha=round(e.sum() * HA)))
    r = pd.DataFrame(r)
    r["rong_ha"] = r.boi_ha - r.xoi_ha
    return r


def ve():
    P = [("Cồn 1: dời chỗ", 106.607, 9.705, 3.0, 15), ("M1: lớn lên tại chỗ", 106.535, 9.795, 3.0, 50),
         ("M3: lùi vào bờ", 106.785, 10.214, 3.4, 50), ("Bờ Thạnh Phú và N2", 106.70, 9.868, 5.2, 20)]
    cm = ListedColormap(["#dce9f3", "#b9b4a6", "#2166ac", "#c0392b"])
    plt.rcParams.update({"font.size": 10, "axes.titlelocation": "left"})
    fig, ax = plt.subplots(2, 2, figsize=(7.6, 8.3), layout="constrained")
    for a, (t, lo, la, km, ng) in zip(ax.flat, P):
        E = []
        for m in (2008, 2023):
            with mo(m) as r:
                x, y = VAO.transform(lo, la)
                n = int(km * 1000 / 30)
                w = Window(int((x - r.transform.c) / 30) - n, int((r.transform.f - y) / 30) - n, 2 * n, 2 * n)
                z = r.read(1, window=w, boundless=True, fill_value=255).astype("f4")
            z[z == 255] = np.nan
            nen = np.median(z[np.isfinite(z) & (z < 25)])
            E.append(np.clip((z - nen) / (1 - nen / 100), 0, 100) >= ng)
        A, B = E
        g, e = loc(B & ~A, 8), loc(A & ~B, 8)
        k = np.where(g, 2, np.where(e, 3, np.where(A, 1, 0)))
        a.imshow(k, cmap=cm, vmin=-.5, vmax=3.5, interpolation="nearest")
        a.set(xticks=[], yticks=[], title=t)
        N = 2 * n
        a.plot([N * .05, N * .05 + 1000 / 30], [N * .95] * 2, color="k", lw=2.5, solid_capstyle="butt")
        a.text(N * .05, N * .935, "1 km", fontsize=9, va="bottom")
        print(f"{t}: bồi {g.sum() * HA:.0f} ha, xói {e.sum() * HA:.0f} ha")
    fig.legend(handles=[Patch(color=c, label=s) for c, s in zip(
        ["#2166ac", "#c0392b", "#b9b4a6", "#dce9f3"], ["Bồi thêm", "Xói mất", "Giữ nguyên", "Nước"])],
        loc="outside lower center", ncols=4, frameon=False)
    return fig


if __name__ == "__main__":
    b = bang()
    b.to_csv(GOC / "results/tables/xoi_boi_theo_doan.csv", index=False, encoding="utf-8-sig")
    print(b.pivot(index="doan", columns=["tu", "den"], values="rong_ha").to_string())
    ve().savefig(GOC / "results/figures/xoi_boi_2008_2023.png", dpi=250)
