"""Bãi dịch vào mùa nào? Dùng viền bãi trên từng ảnh và gió theo tháng (gee/07).

Chạy:  python analysis/dich_theo_mua.py
Cần:   numpy, pandas, shapely, pyproj, matplotlib
Ghi:   results/tables/dich_theo_mua.csv, results/tables/dich_con_1_tung_mua.csv, results/figures/dich_theo_mua.png

Ý tưởng: mép tây của bãi được đo trên các mặt cắt đông - tây cố định. Vị trí mép = mốc riêng của mặt cắt
+ tốc độ mùa gió x thời gian trong mùa gió + tốc độ mùa kia x thời gian ngoài mùa gió
+ ảnh hưởng mực nước (qua log diện tích lộ) + khác biệt vệ tinh.
Khoảng tin cậy lấy bằng cách bốc lại nguyên từng năm.
"""
import json
import zipfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyproj
import shapely

GOC = Path(__file__).resolve().parents[1]
VAO, BANG, HINH = GOC / "data/gee", GOC / "results/tables", GOC / "results/figures"
GIO = [11, 12, 1, 2, 3, 4]
# giới hạn diện tích lộ hợp lý (ha): ngoài khoảng này thường là mây mỏng hoặc gần như ngập hết
HA = {"C1": (8, 420), "N1": (5, 120), "N2": (5, 150)}
MC = {"C1": np.arange(1072000, 1075601, 150), "N1": np.arange(1113400, 1115601, 100), "N2": np.arange(1091400, 1093601, 100)}
TU = {"C1": "2013", "N1": "2019", "N2": "2019"}
TEN = {"C1": "Cồn 1", "N1": "N1", "N2": "N2"}
NGAY = pd.date_range("2012-01-01", "2026-12-31")
TM = pd.Series(NGAY.month.isin(GIO).astype(float), index=NGAY).cumsum() / 365.25
TO = pd.Series((~NGAY.month.isin(GIO)).astype(float), index=NGAY).cumsum() / 365.25


def doc_mep():
    with zipfile.ZipFile(VAO / "vmd_07_vien_bai.zip") as z:
        f = json.loads(z.read("vmd_07_vien_bai.geojson"))["features"]
    f = [q for q in f if q["properties"]["id"] in HA]
    p = pd.DataFrame([q["properties"] for q in f])
    g = shapely.from_geojson([json.dumps(q["geometry"]) for q in f])
    c = shapely.get_coordinates(g)
    tr = pyproj.Transformer.from_crs(4326, 32648, always_xy=True)
    p["g"] = shapely.make_valid(shapely.set_coordinates(g, np.column_stack(tr.transform(c[:, 0], c[:, 1]))))
    k = ["id", "ve_tinh", "thoi_gian_utc"]
    v = pd.read_csv(VAO / "vmd_07_vi_tri_bai.csv").drop_duplicates(k)
    p = p.merge(v[k + ["ha_lo", "swir_mean"]], on=k)
    r = []
    for (i, ve, t), q in p.groupby(k):
        h = q.ha_lo.iloc[0]
        if not HA[i][0] <= h <= HA[i][1] or not .05 <= q.swir_mean.iloc[0] <= .2:
            continue
        duong = shapely.linestrings([[[600000, y], [720000, y]] for y in MC[i]])
        for y, s in zip(MC[i], shapely.intersection(shapely.union_all(q.g.values), duong)):
            b = [m.bounds for m in shapely.get_parts(s) if m.geom_type == "LineString" and m.length >= 60]
            if b:
                m = max(b, key=lambda u: u[2] - u[0])
                r.append((i, ve, t, h, y, m[0], m[2]))
    e = pd.DataFrame(r, columns=["id", "ve", "t", "ha", "y", "tay", "dong"])
    e["t"] = pd.to_datetime(e.t)
    return e


def khop(A, y, gid, ng, lap=10):
    """Bình phương tối thiểu bền (Huber), mỗi mặt cắt một mốc riêng."""
    w = np.ones(len(y))
    for _ in range(lap):
        gw = np.maximum(np.bincount(gid, w, ng), 1e-9)

        def tru(s):
            return s - (np.bincount(gid, s * w, ng) / gw)[gid]
        X, z, s = np.column_stack([tru(a) for a in A.T]), tru(y), np.sqrt(w)
        b = np.linalg.lstsq(X * s[:, None], z * s, rcond=None)[0]
        r = z - X @ b
        sd = 1.4826 * np.median(abs(r)) + 1e-9
        w = np.minimum(1, 1.5 * sd / np.maximum(abs(r), 1e-9))
    moc = np.bincount(gid, (y - A @ b) * w, ng) / np.maximum(np.bincount(gid, w, ng), 1e-9)
    return b, moc


def chuan(e, i):
    x = e[(e.id == i) & (e.t >= TU[i])]
    x = x[x.groupby("y").t.transform("nunique") >= 15].reset_index(drop=True)
    d = x.t.dt.normalize()
    l = np.log(x.ha.values) - np.log(x.ha.values).mean()
    nam = np.asarray((d - pd.Timestamp("2019-01-01")).dt.days / 365.25)
    A = np.column_stack([TM.loc[d], TO.loc[d], l, l ** 2, l * nam, (x.ve == "S2") * 1.0])
    gid, _ = pd.factorize(x.y)
    return x, A, gid, gid.max() + 1, l


def bang_mua(e, B=500):
    rng, r = np.random.default_rng(0), []
    for i in HA:
        x, A, gid, ng, l = chuan(e, i)
        nm = (x.t + pd.DateOffset(months=5)).dt.year.values
        ix = {k: np.where(nm == k)[0] for k in np.unique(nm)}
        ys = np.array(list(ix))
        for cot, ten in (("tay", "mép tây"), ("dong", "mép đông")):
            y = x[cot].values
            b = khop(A, y, gid, ng)[0]
            bb = np.array([khop(A[j], y[j], gid[j], ng)[0][:2] for j in (
                np.concatenate([ix[k] for k in rng.choice(ys, len(ys))]) for _ in range(B))]) / 2
            q = [np.percentile(v, [2.5, 97.5]).round() for v in (bb[:, 0], bb[:, 1], bb[:, 0] - bb[:, 1])]
            # sai lệch tối đa do mực nước: độ nhạy x chênh log diện tích giữa cuối và đầu mùa gió
            th = x.t.dt.month
            chenh = np.median(l[th.isin([3, 4, 5])]) - np.median(l[th.isin([9, 10, 11])])
            r.append(dict(bai=i, mep=ten, so_anh=x.t.nunique(), so_mat_cat=ng,
                          m_moi_mua_gio=round(b[0] / 2), gio_ci_duoi=q[0][0], gio_ci_tren=q[0][1],
                          m_moi_mua_kia=round(b[1] / 2), kia_ci_duoi=q[1][0], kia_ci_tren=q[1][1],
                          chenh=round((b[0] - b[1]) / 2), chenh_ci_duoi=q[2][0], chenh_ci_tren=q[2][1],
                          nhay_muc_nuoc_m_moi_don_vi_log=round(b[2]), chenh_log_dien_tich=round(chenh, 2),
                          anh_huong_muc_nuoc_m=round(b[2] * chenh)))
    return pd.DataFrame(r)


def bang_nam(e):
    x, A, gid, ng, _ = chuan(e, "C1")
    b = khop(A, x.tay.values, gid, ng)[0]
    x["v"] = x.tay - A[:, 2:] @ b[2:]
    g = pd.read_csv(VAO / "vmd_07_gio_theo_thang.csv")
    g["t"] = pd.to_datetime(g.thang + "-15")

    def tv(n, th):
        return x[(x.t.dt.year == n) & x.t.dt.month.isin(th)].groupby("y").v.median()

    def dich(p, q):
        k = p.index.intersection(q.index)
        return round((q[k] - p[k]).median()) if len(k) >= 4 else None
    r = []
    for n in range(2013, 2026):
        truoc, sau, toi = tv(n, [9, 10, 11]), tv(n + 1, [3, 4, 5]), tv(n + 1, [9, 10, 11])
        m = g[(g.t >= f"{n}-11-01") & (g.t < f"{n + 1}-05-01")].day_ve_tay.mean()
        r.append(dict(mua_gio=f"{n}-{n + 1}", dich_mua_gio_m=dich(truoc, sau), dich_mua_sau_m=dich(sau, toi), luc_gio_day_ve_tay=round(m, 1)))
    return pd.DataFrame(r)


def ve(e):
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left"})
    fig, ax = plt.subplots(4, 1, figsize=(7.6, 8.8), sharex=True, layout="constrained", height_ratios=[1.25, 1, 1, .7])
    for a, i in zip(ax, HA):
        x, A, gid, ng, _ = chuan(e, i)
        b, moc = khop(A, x.tay.values, gid, ng)
        x["v"] = -(x.tay - moc[gid] - A[:, 2:] @ b[2:])
        p = x.groupby(["ve", "t"]).v.median().reset_index()
        d = pd.date_range("2018-09-01", "2026-12-31")
        duong = -(TM.loc[d] * b[0] + TO.loc[d] * b[1])
        p = p[p.t >= d[0]]
        goc = duong.iloc[0]
        a.scatter(p.t, p.v - goc, s=14, facecolor="none", edgecolor="#7a8ea3", lw=.8, label="Một ảnh")
        a.plot(d, duong - goc, color="#1f4e79", lw=2.2, label="Mô hình hai mùa")
        a.set(title=f"{TEN[i]}: mép tây", ylabel="Dịch về tây (m)", ylim=(-250, (duong - goc).max() + 250))
        a.grid(axis="y", color="#e6e6e6", lw=.6)
    g = pd.read_csv(VAO / "vmd_07_gio_theo_thang.csv")
    g["t"] = pd.to_datetime(g.thang + "-15")
    g = g[g.t >= "2018-09-01"]
    ax[3].bar(g.t, g.day_ve_tay, width=26, color="#b5651d")
    ax[3].set(title="Lực gió đẩy về phía tây, theo tháng", ylabel="m²/s²", xlabel="Năm", xlim=(pd.Timestamp("2018-09-01"), pd.Timestamp("2027-01-10")))
    for a in ax:
        a.set_axisbelow(True)
        for n in range(2018, 2027):
            a.axvspan(pd.Timestamp(f"{n}-11-01"), pd.Timestamp(f"{n + 1}-04-30"), color="#f3e3cf", lw=0, zorder=0,
                      label="Mùa gió đông bắc (tháng 11–4)" if n == 2018 else None)
    h, l = ax[0].get_legend_handles_labels()
    fig.legend(h, l, loc="outside lower center", ncols=3, frameon=False)
    return fig


if __name__ == "__main__":
    e = doc_mep()
    a, b = bang_mua(e), bang_nam(e)
    a.to_csv(BANG / "dich_theo_mua.csv", index=False, encoding="utf-8-sig")
    b.to_csv(BANG / "dich_con_1_tung_mua.csv", index=False, encoding="utf-8-sig")
    print(a.T.to_string(), "\n\n", b.to_string(index=False), sep="")
    ve(e).savefig(HINH / "dich_theo_mua.png", dpi=250)
