"""
CasNexus – Alfa Karşılaştırması: α=0.50 vs α=0.15

Senaryo A: α = 0.50  →  0.50 × OnTarget + 0.50 × Güvenlik  (mevcut)
Senaryo B: α = 0.15  →  0.15 × OnTarget + 0.85 × Güvenlik  (optimum)

Her iki senaryo için:
  1. Yeni birleşik skor hesaplanır
  2. Her gen için en iyi aday seçilir
  3. Ground truth'a göre iki eksende skorlanır (on-target aktivite + off-target yük)
  4. Spearman korelasyonu hesaplanır
  5. Wilcoxon paired testi uygulanır

Çıktılar:
  alfa_karsilastirma_secimler.csv   → her gen × senaryo için seçilen gRNA
  alfa_karsilastirma_metrikler.csv  → her senaryo için özet istatistik
  alfa_karsilastirma_grafik.png     → görsel karşılaştırma
  alfa_karsilastirma_sonuc.json     → tüm sayısal sonuçlar

Kullanım:
  python alfa_karsilastirma.py ^
      --siralama CasNexus_Yeni_Siralama.csv ^
      --yuk      cikti\\casnexus_grna_yuku.csv ^
      --outdir   alfa_karsilastirma_cikti
"""
import argparse
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore", category=RuntimeWarning)

SENARYOLAR = {
    "A_mevcut_50_50": 0.50,
    "B_optimal_15_85": 0.15,
}


# ------------------------------------------------------------------
# Yardımcılar
# ------------------------------------------------------------------
def normalize_01_gen(df: pd.DataFrame, col: str, gen_col: str) -> pd.Series:
    return df.groupby(gen_col)[col].transform(
        lambda x: (x - x.min()) / (x.max() - x.min())
        if x.max() != x.min() else pd.Series(0.5, index=x.index)
    )


def bootstrap_ci(dizi: np.ndarray, n_boot: int = 2000,
                 ci: float = 95.0, seed: int = 42) -> tuple:
    rng = np.random.default_rng(seed)
    dizi = dizi[~np.isnan(dizi)]
    if len(dizi) < 2:
        return (float("nan"), float("nan"))
    ornekler = [np.mean(rng.choice(dizi, size=len(dizi), replace=True))
                for _ in range(n_boot)]
    alt = (100 - ci) / 2
    return (round(float(np.percentile(ornekler, alt)), 4),
            round(float(np.percentile(ornekler, 100 - alt)), 4))


def spearman_hesapla(x: pd.Series, y: pd.Series) -> dict:
    maske = x.notna() & y.notna()
    xm, ym = x[maske], y[maske]
    if len(xm) < 3:
        return {"n": len(xm), "rho": None, "p": None}
    rho, p = stats.spearmanr(xm, ym)
    return {"n": len(xm), "rho": round(float(rho), 4), "p": round(float(p), 6)}


# ------------------------------------------------------------------
# Ana analiz
# ------------------------------------------------------------------
def analiz_et(args: argparse.Namespace) -> None:
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # --- Veri yükle ---
    sira = pd.read_csv(args.siralama, sep=None, engine="python")
    yuk  = pd.read_csv(args.yuk,      sep=None, engine="python")
    sira.columns = sira.columns.str.strip()
    yuk.columns  = yuk.columns.str.strip()

    # Sütun kontrol
    for c in ["OnTarget_Skoru_100", "Guvenlik_Skoru_100",
               args.col_name, args.col_gen, args.col_reads]:
        if c not in sira.columns:
            raise ValueError(f"'{c}' sütunu bulunamadı. Mevcut: {list(sira.columns)}")
    for c in [args.col_yuk_name, args.col_yuk]:
        if c not in yuk.columns:
            raise ValueError(f"'{c}' sütunu bulunamadı. Mevcut: {list(yuk.columns)}")

    # Birleştir
    yuk_sub = yuk[[args.col_yuk_name, args.col_yuk]].copy()
    if args.col_yuk_name == args.col_name:
        yuk_sub = yuk_sub.rename(columns={args.col_yuk_name: "__yn__"})
        merge_key = "__yn__"
    else:
        merge_key = args.col_yuk_name

    df = sira.merge(yuk_sub, left_on=args.col_name,
                    right_on=merge_key, how="left").drop(columns=[merge_key], errors="ignore")

    for c in ["OnTarget_Skoru_100", "Guvenlik_Skoru_100",
               args.col_reads, args.col_yuk]:
        df[c] = pd.to_numeric(df[c], errors="coerce")

    # Ground truth normalize (gen içinde)
    df["GT_OnTarget_Norm"]  = normalize_01_gen(df, args.col_reads, args.col_gen)
    df["GT_OffTarget_Norm"] = 1.0 - normalize_01_gen(df, args.col_yuk, args.col_gen)

    genler = sorted(df[args.col_gen].dropna().unique())
    print(f"Toplam gRNA: {len(df)}  |  Gen sayısı: {len(genler)}\n")

    # ------------------------------------------------------------------
    # Her senaryo için skor hesapla ve analiz et
    # ------------------------------------------------------------------
    tum_secimler   = []
    ozet_kayitlar  = []
    spearman_sonuc = {}

    for senaryo_adi, alfa in SENARYOLAR.items():
        print(f"{'='*55}")
        print(f"  Senaryo: {senaryo_adi}  (α = {alfa})")
        print(f"{'='*55}")

        # Yeni birleşik skor
        skor_col = f"CasNexus_{senaryo_adi}"
        df[skor_col] = alfa * df["OnTarget_Skoru_100"] + (1 - alfa) * df["Guvenlik_Skoru_100"]

        # Spearman: birleşik skor vs gerçek off-target yükü
        sp = spearman_hesapla(df[skor_col], df[args.col_yuk])
        ci_alt, ci_ust = bootstrap_ci(
            df[[skor_col, args.col_yuk]].dropna()[skor_col].values
        )
        print(f"  Spearman (birleşik skor vs yük): "
              f"rho={sp['rho']}  p={sp['p']}  n={sp['n']}")

        # Spearman: güvenlik bileşeni tek başına vs yük (kontrol)
        sp_guv = spearman_hesapla(df["Guvenlik_Skoru_100"], df[args.col_yuk])
        print(f"  Spearman (güvenlik tek başına vs yük): "
              f"rho={sp_guv['rho']}  p={sp_guv['p']}")

        spearman_sonuc[senaryo_adi] = {
            "alfa": alfa,
            "spearman_birlesik": sp,
            "spearman_guvenlik": sp_guv,
            "bootstrap_CI_95": [ci_alt, ci_ust],
        }

        # Gen başına en iyi aday seç
        on_listesi, off_listesi = [], []
        for gen in genler:
            grp = df[df[args.col_gen] == gen].dropna(subset=[skor_col])
            if grp.empty:
                continue
            en_iyi = grp.loc[grp[skor_col].idxmax()]
            on_val  = float(en_iyi["GT_OnTarget_Norm"])
            off_val = float(en_iyi["GT_OffTarget_Norm"])
            on_listesi.append(on_val)
            off_listesi.append(off_val)
            tum_secimler.append({
                "Senaryo": senaryo_adi,
                "Alfa": alfa,
                "Gen": gen,
                "Secilen_gRNA": en_iyi[args.col_name],
                "Birlesik_Skor": round(float(en_iyi[skor_col]), 4),
                "GT_OnTarget_Norm": round(on_val, 4),
                "GT_OffTarget_Norm": round(off_val, 4),
                "Birlesik_GT": round((on_val + off_val) / 2, 4),
            })

        on_arr  = np.array(on_listesi)
        off_arr = np.array(off_listesi)
        birlesik = (on_arr + off_arr) / 2

        ci_on  = bootstrap_ci(on_arr)
        ci_off = bootstrap_ci(off_arr)
        ci_bir = bootstrap_ci(birlesik)

        print(f"  On-target  : mean={np.mean(on_arr):.4f} ± {np.std(on_arr, ddof=1):.4f}  "
              f"CI={list(ci_on)}")
        print(f"  Off-target : mean={np.mean(off_arr):.4f} ± {np.std(off_arr, ddof=1):.4f}  "
              f"CI={list(ci_off)}")
        print(f"  Birleşik GT: mean={np.mean(birlesik):.4f} ± {np.std(birlesik, ddof=1):.4f}  "
              f"CI={list(ci_bir)}\n")

        ozet_kayitlar.append({
            "Senaryo": senaryo_adi,
            "Alfa": alfa,
            "OnTarget_Mean": round(float(np.mean(on_arr)), 4),
            "OnTarget_SD":   round(float(np.std(on_arr, ddof=1)), 4),
            "OnTarget_CI_alt": ci_on[0], "OnTarget_CI_ust": ci_on[1],
            "OffTarget_Mean": round(float(np.mean(off_arr)), 4),
            "OffTarget_SD":   round(float(np.std(off_arr, ddof=1)), 4),
            "OffTarget_CI_alt": ci_off[0], "OffTarget_CI_ust": ci_off[1],
            "Birlesik_Mean": round(float(np.mean(birlesik)), 4),
            "Birlesik_SD":   round(float(np.std(birlesik, ddof=1)), 4),
            "Birlesik_CI_alt": ci_bir[0], "Birlesik_CI_ust": ci_bir[1],
        })

    # ------------------------------------------------------------------
    # Wilcoxon paired testi: A vs B
    # ------------------------------------------------------------------
    print(f"{'='*55}")
    print("  Wilcoxon Paired Testi: Senaryo A vs B")
    print(f"{'='*55}")
    secim_df = pd.DataFrame(tum_secimler)
    pivot_on  = secim_df.pivot(index="Gen", columns="Senaryo", values="GT_OnTarget_Norm").dropna()
    pivot_off = secim_df.pivot(index="Gen", columns="Senaryo", values="GT_OffTarget_Norm").dropna()
    pivot_bir = secim_df.pivot(index="Gen", columns="Senaryo", values="Birlesik_GT").dropna()

    wilcoxon_sonuc = {}
    sen_a = list(SENARYOLAR.keys())[0]
    sen_b = list(SENARYOLAR.keys())[1]

    for eksen, pivot in [("OnTarget", pivot_on),
                          ("OffTarget", pivot_off),
                          ("Birlesik", pivot_bir)]:
        if sen_a not in pivot.columns or sen_b not in pivot.columns:
            continue
        try:
            stat, p = stats.wilcoxon(pivot[sen_b].values, pivot[sen_a].values,
                                     alternative="greater")
            isaret = "✓ anlamlı" if p < 0.05 else "✗ anlamsız"
            print(f"  {eksen:12s}: B > A  stat={stat:.2f}  p={p:.4f}  {isaret} (p<0.05)")
            wilcoxon_sonuc[eksen] = {"stat": round(float(stat), 4),
                                     "p": round(float(p), 6),
                                     "anlamli": bool(p < 0.05)}
        except Exception as e:
            print(f"  {eksen}: Wilcoxon çalışmadı → {e}")

    # ------------------------------------------------------------------
    # Seçim karşılaştırma tablosu
    # ------------------------------------------------------------------
    print(f"\n{'='*55}")
    print("  Gen Başına Seçim Karşılaştırması")
    print(f"{'='*55}")
    pivot_grna = secim_df.pivot(index="Gen", columns="Senaryo", values="Secilen_gRNA")
    for gen in genler:
        if gen not in pivot_grna.index:
            continue
        a = pivot_grna.loc[gen, sen_a] if sen_a in pivot_grna.columns else "—"
        b = pivot_grna.loc[gen, sen_b] if sen_b in pivot_grna.columns else "—"
        ayni = "✓ aynı" if a == b else "✗ farklı"
        print(f"  {gen:8s}: A={a:20s}  B={b:20s}  {ayni}")

    # ------------------------------------------------------------------
    # CSV çıktıları
    # ------------------------------------------------------------------
    secim_df.to_csv(outdir / "alfa_karsilastirma_secimler.csv", index=False)
    pd.DataFrame(ozet_kayitlar).to_csv(
        outdir / "alfa_karsilastirma_metrikler.csv", index=False)

    # ------------------------------------------------------------------
    # JSON çıktı
    # ------------------------------------------------------------------
    sonuc = {
        "senaryolar": {k: {"alfa": v} for k, v in SENARYOLAR.items()},
        "spearman": spearman_sonuc,
        "ozet_metrikler": ozet_kayitlar,
        "wilcoxon_B_vs_A": wilcoxon_sonuc,
    }
    (outdir / "alfa_karsilastirma_sonuc.json").write_text(
        json.dumps(sonuc, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    # ------------------------------------------------------------------
    # Grafik
    # ------------------------------------------------------------------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(1, 3, figsize=(16, 6))
        renkler = {sen_a: "#4393c3", sen_b: "#d6604d"}
        etiketler = {sen_a: "α=0.50 (mevcut)", sen_b: "α=0.15 (optimum)"}
        x = np.arange(len(genler))
        genislik = 0.35

        for eksen_i, (eksen, norm_col) in enumerate([
            ("On-target Aktivite", "GT_OnTarget_Norm"),
            ("Off-target Güvenlik", "GT_OffTarget_Norm"),
            ("Birleşik GT Skoru", "Birlesik_GT"),
        ]):
            ax = axes[eksen_i]
            pivot = secim_df.pivot(
                index="Gen", columns="Senaryo", values=norm_col
            ).reindex(genler)

            for j, (sen, renk) in enumerate(renkler.items()):
                if sen not in pivot.columns:
                    continue
                vals = pivot[sen].values.astype(float)
                ax.bar(x + (j - 0.5) * genislik, vals, genislik,
                       label=etiketler[sen], color=renk, alpha=0.85,
                       edgecolor="white", linewidth=0.5)

            ax.set_xticks(x)
            ax.set_xticklabels(genler, rotation=45, ha="right", fontsize=8)
            ax.set_ylabel("Normalize GT Skoru (0=kötü, 1=iyi)", fontsize=9)
            ax.set_title(eksen, fontsize=11)
            ax.legend(fontsize=8)
            ax.set_ylim(0, 1.15)
            ax.grid(axis="y", linestyle="--", alpha=0.4)
            ax.axhline(0.5, color="gray", linestyle=":", linewidth=0.8)

            # Ortalama çizgisi
            for j, (sen, renk) in enumerate(renkler.items()):
                if sen not in pivot.columns:
                    continue
                ort = pivot[sen].mean()
                ax.axhline(ort, color=renk, linewidth=1.5,
                           linestyle="--", alpha=0.7)
                ax.text(len(genler) - 0.3, ort + 0.02,
                        f"ort={ort:.2f}", color=renk, fontsize=7.5)

        plt.suptitle(
            "CasNexus – Alfa Karşılaştırması\n"
            "α=0.50 (mevcut 50/50)  vs  α=0.15 (optimum 15/85)",
            fontsize=12, y=1.01
        )
        plt.tight_layout()
        plt.savefig(outdir / "alfa_karsilastirma_grafik.png",
                    dpi=150, bbox_inches="tight")
        plt.close()
        print(f"\nGrafik kaydedildi: {outdir / 'alfa_karsilastirma_grafik.png'}")
    except Exception as e:
        print(f"\nGrafik oluşturulamadı: {e}")

    # ------------------------------------------------------------------
    # Özet karşılaştırma
    # ------------------------------------------------------------------
    print(f"\n{'='*55}")
    print("  ÖZET KARŞILAŞTIRMA")
    print(f"{'='*55}")
    for r in ozet_kayitlar:
        print(f"  {r['Senaryo']:25s}  "
              f"On={r['OnTarget_Mean']:.4f}  "
              f"Off={r['OffTarget_Mean']:.4f}  "
              f"Birleşik={r['Birlesik_Mean']:.4f}")

    print(f"\nİŞLEM TAMAMLANDI → {outdir.resolve()}")


# ------------------------------------------------------------------
# CLI
# ------------------------------------------------------------------
def main() -> None:
    p = argparse.ArgumentParser(
        description="CasNexus – α=0.50 vs α=0.15 Karşılaştırması")
    p.add_argument("--siralama",     required=True,
                   help="CasNexus_Yeni_Siralama.csv")
    p.add_argument("--yuk",          required=True,
                   help="casnexus_grna_yuku.csv")
    p.add_argument("--outdir",       default="alfa_karsilastirma_cikti")
    p.add_argument("--col-name",     default="name")
    p.add_argument("--col-gen",      default="Gen_Hedefi")
    p.add_argument("--col-reads",    default="Gercek_CHANGEseq_Reads")
    p.add_argument("--col-yuk-name", default="name")
    p.add_argument("--col-yuk",      default="Off_Yuk_Log10")
    args = p.parse_args()

    try:
        analiz_et(args)
    except (FileNotFoundError, ValueError) as e:
        print(f"Hata: {e}")


if __name__ == "__main__":
    main()