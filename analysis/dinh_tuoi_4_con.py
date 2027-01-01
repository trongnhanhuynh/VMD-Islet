"""Định tuổi 4 cồn từ hai bảng CSV của gee/03_dinh_tuoi_4_con.js.

Chạy:  python analysis/dinh_tuoi_4_con.py
Cần:   numpy, pandas, matplotlib
Ghi:   results/tables/*.csv, results/figures/lich_su_lo_4_con.png
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

GOC = Path(__file__).resolve().parents[1]
VAO, BANG, HINH = GOC / "data/gee", GOC / "results/tables", GOC / "results/figures"
QUANG_MIN = 0.9      # phần ranh giới phải quang mây
LO_MIN = 0.1         # cồn được tính là lộ khi lộ từ 10% diện tích ranh giới
VANH_LECH = 0.4      # vành 500 m lộ cao hơn trung vị của nó quá mức này: nghi sót mây
MOC = [1987, 1993, 1998, 2003, 2008, 2013, 2017, 2019, 2021, 2023, 2025, 2027]
NHAN = [f"{a}–{b - 1}" for a, b in zip(MOC[:-1], MOC[1:])]
TEN = {"C1": "Cồn 1 (375 ha, ngoài cửa Cung Hầu)", "C2": "Cồn 2 (33 ha, nhánh Cung Hầu)",
       "C3": "Cồn 3 (4,8 ha, sông Hàm Luông)", "C4": "Cồn 4 (9,2 ha, sông Hàm Luông)"}
HA = {"C1": 374.8, "C2": 32.6, "C3": 4.8, "C4": 9.2}


def doc():
    a = pd.concat([
        pd.read_csv(VAO / "vmd_03_tung_anh_landsat.csv").assign(src="Landsat"),
        pd.read_csv(VAO / "vmd_03_tung_anh_sentinel2.csv").assign(src="Sentinel-2")], ignore_index=True)
    p = a.pivot_table(index=["id", "src", "ma_anh", "thoi_gian_utc"], columns="vung",
                      values=["ha_lo", "ha_quang", "ha_vung", "ha_cay"])
    v = pd.DataFrame({
        "vanh": (p.ha_lo.noi_500m - p.ha_lo.ranh_gioi) / (p.ha_quang.noi_500m - p.ha_quang.ranh_gioi),
        "ha_lo": p.ha_lo.ranh_gioi, "ha_cay": p.ha_cay.ranh_gioi, "ha_vung": p.ha_vung.ranh_gioi,
        "ha_quang": p.ha_quang.ranh_gioi}).reset_index()
    v["lo"], v["cay"] = v.ha_lo / v.ha_quang, v.ha_cay / v.ha_quang
    v["quang"] = v.ha_quang / v.ha_vung
    v = v[v.quang >= QUANG_MIN].copy()
    v["t"] = pd.to_datetime(v.thoi_gian_utc)
    v["ngay"] = v.t.dt.normalize()
    v = v[~(v.vanh > v.groupby("id").vanh.transform("median") + VANH_LECH)]
    # các cảnh kề nhau chụp cùng lúc: mỗi ngày và loại vệ tinh giữ ảnh quang nhất,
    # bằng nhau thì theo mã ảnh để lần chạy nào cũng ra cùng số
    v = v.sort_values(["quang", "ma_anh"]).drop_duplicates(["id", "src", "ngay"], keep="last").sort_values(["id", "t"])
    v["giai_doan"] = pd.cut(v.t.dt.year, MOC, right=False, labels=NHAN)
    return v


def wilson(k, n, z=1.96):
    q = k / n
    c = (q + z * z / 2 / n) / (1 + z * z / n)
    h = z * np.sqrt(q * (1 - q) / n + z * z / 4 / n / n) / (1 + z * z / n)
    return max(c - h, 0), c + h


def bang_giai_doan(v):
    r = []
    for (con, gd), x in v.groupby(["id", "giai_doan"], observed=True):
        n, k = len(x), int((x.lo >= LO_MIN).sum())
        a, b = wilson(k, n)
        r.append(dict(con=con, giai_doan=gd, so_anh=n, so_anh_lo=k, ty_le_lo_pct=round(100 * k / n, 1),
                      ci95_duoi=round(100 * a, 1), ci95_tren=round(100 * b, 1),
                      ha_lo_trung_vi=round(x.lo.median() * HA[con], 1),
                      ha_lo_p90=round(x.lo.quantile(.9) * HA[con], 1),
                      ha_cay_trung_vi=round(x.cay.median() * HA[con], 1)))
    return pd.DataFrame(r)


def bang_con2(v):
    """Cồn 2 có trồng cây: tán cây nhô khỏi nước cũng bị tính là 'lộ', nên tách riêng phần không cây."""
    c = v[(v.id == "C2") & (v.t.dt.year >= 2019)].copy()
    c["ha_trong"] = c.ha_lo - c.ha_cay
    c["ty_le_trong"] = c.ha_trong / (c.ha_vung - c.ha_cay)
    return c.groupby("giai_doan", observed=True).agg(
        so_anh=("lo", "size"), ha_cay_trung_vi=("ha_cay", "median"),
        pct_anh_phan_khong_cay_lo=("ty_le_trong", lambda s: 100 * (s >= LO_MIN).mean())).round(1).reset_index()


def ve(v, r):
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "legend.frameon": False, "axes.titlelocation": "left"})
    fig, ax = plt.subplots(4, 1, figsize=(7.6, 9.2), sharex=True, layout="constrained")
    for a, con in zip(ax, TEN):
        for s, m, mau in [("Landsat", "o", "#7a8ea3"), ("Sentinel-2", "^", "#b08968")]:
            y = v[(v.id == con) & (v.src == s)]
            a.scatter(y.t, 100 * y.lo, s=13, marker=m, facecolor="none", edgecolor=mau, lw=.8,
                      label=f"Một ảnh {s}", zorder=2)
        for q in r[r.con == con].itertuples():
            j = NHAN.index(q.giai_doan)
            x = [pd.Timestamp(f"{MOC[j]}-01-01"), pd.Timestamp(f"{MOC[j + 1]}-01-01")]
            a.fill_between(x, q.ci95_duoi, q.ci95_tren, color="#1f4e79", alpha=.16, lw=0,
                           label="Khoảng tin cậy 95%" if j == 0 else None)
            a.plot(x, [q.ty_le_lo_pct] * 2, color="#1f4e79", lw=2.4, zorder=3,
                   label="Tỷ lệ số ảnh có cồn lộ (từ 10% diện tích)" if j == 0 else None)
        if con == "C2":
            y = v[(v.id == con) & (v.cay >= .05)]
            a.scatter(y.t, 100 * y.cay, s=16, marker="s", color="#2a7f3f", zorder=4, label="Phần có cây")
        a.set(title=TEN[con], ylim=(-5, 105), yticks=[0, 25, 50, 75, 100], ylabel="%")
        a.grid(axis="y", color="#e6e6e6", lw=.6)
        a.set_axisbelow(True)
    ax[-1].set(xlim=(pd.Timestamp("1986-06-01"), pd.Timestamp("2027-09-01")), xlabel="Năm")
    khoa = {}
    for a in ax:
        for h, l in zip(*a.get_legend_handles_labels()):
            khoa.setdefault(l, h)
    fig.legend(khoa.values(), khoa.keys(), loc="outside lower center", ncols=2)
    fig.supylabel("Phần diện tích lộ trong mỗi ảnh, và tỷ lệ số ảnh có cồn lộ")
    fig.savefig(HINH / "lich_su_lo_4_con.png", dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    BANG.mkdir(parents=True, exist_ok=True)
    HINH.mkdir(parents=True, exist_ok=True)
    v = doc()
    r, c2 = bang_giai_doan(v), bang_con2(v)
    r.to_csv(BANG / "tuoi_4_con_theo_giai_doan.csv", index=False, encoding="utf-8-sig")
    c2.to_csv(BANG / "con_2_cay_va_dat_trong.csv", index=False, encoding="utf-8-sig")
    print(r.to_string(index=False), "\n")
    print(c2.to_string(index=False))
    ve(v, r)
