"""
CasNexus – 4. Adım: Alfa Tarama

Hocanın isteği:
  "Sweep alpha from 0 to 1, plot the evaluation metric from point 4
   against alpha, and show where the optimum sits. If the optimum is
   near 0.5, that is a real result. If it sits at 0.9, 50/50 was wrong."

Birleşik skor formülü:
  CasNexus(alpha) = alpha * OnTarget_Skoru_100 + (1 - alpha) * Guvenlik_Skoru_100

Değerlendirme metriği (her alfa için):
  Her gen için en yüksek CasNexus(alpha) skorlu gRNA seçilir.
  Seçilen adayın ground truth skoru iki eksende ölçülür:
    - On-target : GT_OnTarget_Norm  (yüksek = iyi)
    - Off-target: GT_OffTarget_Norm (yüksek = iyi)
  Birleşik metrik = ortalama(GT_OnTarget_Norm + GT_OffTarget_Norm) / 2
  Bu metrik tüm genler üzerinden ortalaması alınır.

Veri ayrımı:
  Genler rastgele ikiye bölünür: fit seti (alfa optimizasyonu) ve
  test seti (raporlanan sonuç). Böylece alfa, test verisiyle
  "görülmemiş" veri üzerinde değerlendirilir.

Çıktılar:
  alfa_tarama_sonuclar.csv   → her alfa için metrik değerleri
  alfa_tarama_grafik.png     → alfa vs metrik eğrisi
  alfa_optimal.json          → optimum alfa ve test seti sonuçları

Kullanım:
  python alfa_tarama.py ^
      --siralama CasNexus_Yeni_Siralama.csv ^
      --yuk      cikti\\casnexus_grna_yuku.csv ^
      --outdir   alfa_cikti
"""
import argparse
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore", category=RuntimeWarning)


# ------------------------------------------------------------------
# Yardımcılar
# ------------------------------------------------------------------
def normalize_01_global(seri: pd.Series) -> pd.Series:
    """Tüm veri üzerinde 0-1 normalize."""
    mn, mx = seri.min(), seri.max()
    if mx == mn:
        return pd.Series(0.5, index=seri.index)
    return (seri - mn) / (mx - mn)


def normalize_01_gen(df: pd.DataFrame, col: str, gen_col: str) -> pd.Series:
    """Gen içinde 0-1 normalize."""
    return df.groupby(gen_col)[col].transform(
        lambda x: (x - x.min()) / (x.max() - x.min()) if x.max() != x.min() else 0.5
    )


def metrik_hesapla(df: pd.DataFrame, alfa: float,
                   gen_col: str, name_col: str,
                   on_col: str, off_col: str,
                   genler: list) -> dict:
    """
    Verilen alfa için:
    1. CasNexus skoru yeniden hesapla
    2. Her gen için en iyi adayı seç
    3. Ground truth metriğini döndür
    """
    df = df[df[gen_col].isin(genler)].copy()
    df["CasNexus_Alfa"] = (
        alfa * df["OnTarget_Skoru_100"] +
        (1 - alfa) * df["Guvenlik_Skoru_100"]
    )

    on_listesi, off_listesi = [], []
    for gen, grp in df.groupby(gen_col):
        if grp["CasNexus_Alfa"].isna().all():
            continue
        en_iyi_idx = grp["CasNexus_Alfa"].idxmax()
        on_listesi.append(grp.loc[en_iyi_idx, on_col])
        off_listesi.append(grp.loc[en_iyi_idx, off_col])

    if not on_listesi:
        return {"metrik": np.nan, "on_ort": np.nan, "off_ort": np.nan}

    on_ort  = float(np.nanmean(on_listesi))
    off_ort = float(np.nanmean(off_listesi))
    metrik  = (on_ort + off_ort) / 2.0
    return {"metrik": metrik, "on_ort": on_ort, "off_ort": off_ort}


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

    # Zorunlu sütunlar
    gerekli = ["OnTarget_Skoru_100", "Guvenlik_Skoru_100",
               args.col_name, args.col_gen, args.col_reads]
    for c in gerekli:
        if c not in sira.columns:
            raise ValueError(f"'{args.siralama}' dosyasında '{c}' yok. "
                             f"Mevcut: {list(sira.columns)}")

    # Birleştir
    yuk_sub = yuk[[args.col_yuk_name, args.col_yuk]].copy()
    if args.col_yuk_name == args.col_name:
        yuk_sub = yuk_sub.rename(columns={args.col_yuk_name: "__yn__"})
        merge_key = "__yn__"
    else:
        merge_key = args.col_yuk_name

    df = sira.merge(yuk_sub, left_on=args.col_name,
                    right_on=merge_key, how="left").drop(columns=[merge_key], errors="ignore")

    df[args.col_reads]    = pd.to_numeric(df[args.col_reads],    errors="coerce")
    df[args.col_yuk]      = pd.to_numeric(df[args.col_yuk],      errors="coerce")
    df["OnTarget_Skoru_100"]  = pd.to_numeric(df["OnTarget_Skoru_100"],  errors="coerce")
    df["Guvenlik_Skoru_100"]  = pd.to_numeric(df["Guvenlik_Skoru_100"],  errors="coerce")

    # Ground truth normalize (gen içinde)
    df["GT_OnTarget_Norm"]  = normalize_01_gen(df, args.col_reads, args.col_gen)
    df["GT_OffTarget_Norm"] = 1.0 - normalize_01_gen(df, args.col_yuk, args.col_gen)

    # --- Veri ayrımı ---
    genler = sorted(df[args.col_gen].dropna().unique())
    n_gen  = len(genler)
    rng    = np.random.default_rng(args.seed)
    karisik = rng.permutation(genler)
    fit_genler  = list(karisik[:n_gen // 2])
    test_genler = list(karisik[n_gen // 2:])
    print(f"Toplam gen: {n_gen}")
    print(f"Fit  seti ({len(fit_genler)} gen) : {fit_genler}")
    print(f"Test seti ({len(test_genler)} gen): {test_genler}")

    # --- Alfa tarama ---
    alfalar = np.round(np.arange(0.0, 1.01, args.adim), 10)
    kayitlar = []
    for alfa in alfalar:
        fit_s  = metrik_hesapla(df, alfa, args.col_gen, args.col_name,
                                "GT_OnTarget_Norm", "GT_OffTarget_Norm", fit_genler)
        test_s = metrik_hesapla(df, alfa, args.col_gen, args.col_name,
                                "GT_OnTarget_Norm", "GT_OffTarget_Norm", test_genler)
        kayitlar.append({
            "alfa":           round(float(alfa), 4),
            "fit_metrik":     round(fit_s["metrik"], 6),
            "fit_on_ort":     round(fit_s["on_ort"], 6),
            "fit_off_ort":    round(fit_s["off_ort"], 6),
            "test_metrik":    round(test_s["metrik"], 6),
            "test_on_ort":    round(test_s["on_ort"], 6),
            "test_off_ort":   round(test_s["off_ort"], 6),
        })

    sonuc_df = pd.DataFrame(kayitlar)
    sonuc_df.to_csv(outdir / "alfa_tarama_sonuclar.csv", index=False)

    # --- Optimum ---
    opt_idx      = sonuc_df["fit_metrik"].idxmax()
    opt_alfa     = sonuc_df.loc[opt_idx, "alfa"]
    opt_fit_m    = sonuc_df.loc[opt_idx, "fit_metrik"]
    opt_test_m   = sonuc_df.loc[opt_idx, "test_metrik"]
    alfa_050_m   = sonuc_df.loc[(sonuc_df["alfa"] - 0.5).abs().idxmin(), "fit_metrik"]

    print(f"\n── ALFA TARAMA SONUCU ──────────────────────")
    print(f"  Optimum alfa (fit seti) : {opt_alfa}")
    print(f"  Fit  seti metriği       : {opt_fit_m:.4f}")
    print(f"  Test seti metriği       : {opt_test_m:.4f}")
    print(f"  alfa=0.50 metriği       : {alfa_050_m:.4f}")

    if abs(opt_alfa - 0.5) <= args.adim * 2:
        yorum = ("Optimum alfa 0.5 civarında → 50/50 ağırlık destekleniyor. "
                 "Mevcut tasarım gerekçelidir.")
    elif opt_alfa > 0.5:
        yorum = (f"Optimum alfa {opt_alfa} → on-target ağırlığı daha fazla olmalı. "
                 "50/50 ağırlık on-target tarafını hafife alıyor.")
    else:
        yorum = (f"Optimum alfa {opt_alfa} → off-target ağırlığı daha fazla olmalı. "
                 "50/50 ağırlık güvenliği hafife alıyor.")
    print(f"  Yorum: {yorum}")

    # --- JSON çıktı ---
    ozet = {
        "optimum_alfa": float(opt_alfa),
        "fit_metrik_optimumda": float(opt_fit_m),
        "test_metrik_optimumda": float(opt_test_m),
        "alfa_050_fit_metrik": float(alfa_050_m),
        "fit_genler": fit_genler,
        "test_genler": test_genler,
        "yorum": yorum,
        "parametreler": {
            "adim": args.adim,
            "seed": args.seed,
            "col_reads": args.col_reads,
            "col_yuk": args.col_yuk,
        },
    }
    (outdir / "alfa_optimal.json").write_text(
        json.dumps(ozet, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    # --- Grafik ---
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(1, 2, figsize=(14, 5))

        # Sol: Fit ve Test metriği
        ax = axes[0]
        ax.plot(sonuc_df["alfa"], sonuc_df["fit_metrik"],
                color="#2166ac", linewidth=2, label="Fit seti metriği")
        ax.plot(sonuc_df["alfa"], sonuc_df["test_metrik"],
                color="#d6604d", linewidth=2, linestyle="--", label="Test seti metriği")
        ax.axvline(x=opt_alfa, color="#4dac26", linewidth=1.5,
                   linestyle=":", label=f"Optimum α={opt_alfa}")
        ax.axvline(x=0.5, color="gray", linewidth=1.0,
                   linestyle="--", alpha=0.6, label="α=0.5 (mevcut)")
        ax.scatter([opt_alfa], [opt_fit_m], color="#4dac26", zorder=5, s=80)
        ax.set_xlabel("Alpha (on-target ağırlığı)", fontsize=11)
        ax.set_ylabel("Birleşik Değerlendirme Metriği", fontsize=11)
        ax.set_title("Alfa Tarama – Fit ve Test Seti", fontsize=12)
        ax.legend(fontsize=9)
        ax.grid(True, linestyle="--", alpha=0.4)
        ax.set_xlim(0, 1)

        # Sağ: On-target ve Off-target ayrı ayrı (fit seti)
        ax2 = axes[1]
        ax2.plot(sonuc_df["alfa"], sonuc_df["fit_on_ort"],
                 color="#4393c3", linewidth=2, label="On-target (fit)")
        ax2.plot(sonuc_df["alfa"], sonuc_df["fit_off_ort"],
                 color="#74c476", linewidth=2, label="Off-target güvenlik (fit)")
        ax2.axvline(x=opt_alfa, color="#4dac26", linewidth=1.5,
                    linestyle=":", label=f"Optimum α={opt_alfa}")
        ax2.axvline(x=0.5, color="gray", linewidth=1.0,
                    linestyle="--", alpha=0.6, label="α=0.5")
        ax2.set_xlabel("Alpha (on-target ağırlığı)", fontsize=11)
        ax2.set_ylabel("Ortalama Normalize GT Skoru", fontsize=11)
        ax2.set_title("Alfa Tarama – İki Eksen Ayrımı (Fit Seti)", fontsize=12)
        ax2.legend(fontsize=9)
        ax2.grid(True, linestyle="--", alpha=0.4)
        ax2.set_xlim(0, 1)

        plt.suptitle(
            f"CasNexus – Alfa Tarama (4. Adım)\n"
            f"Optimum α={opt_alfa}  |  Fit metrik={opt_fit_m:.4f}  |  Test metrik={opt_test_m:.4f}",
            fontsize=11, y=1.01
        )
        plt.tight_layout()
        plt.savefig(outdir / "alfa_tarama_grafik.png", dpi=150, bbox_inches="tight")
        plt.close()
        print(f"Grafik kaydedildi: {outdir / 'alfa_tarama_grafik.png'}")
    except Exception as e:
        print(f"Grafik oluşturulamadı: {e}")

    print(f"\nİŞLEM TAMAMLANDI → {outdir.resolve()}")


# ------------------------------------------------------------------
# CLI
# ------------------------------------------------------------------
def main() -> None:
    p = argparse.ArgumentParser(description="CasNexus – Alfa Tarama (4. Adım)")
    p.add_argument("--siralama",     required=True,
                   help="CasNexus_Yeni_Siralama.csv")
    p.add_argument("--yuk",          required=True,
                   help="casnexus_grna_yuku.csv (data_cleaner.py çıktısı)")
    p.add_argument("--outdir",       default="alfa_cikti")
    p.add_argument("--adim",         type=float, default=0.05,
                   help="Alfa tarama adım büyüklüğü (varsayılan: 0.05)")
    p.add_argument("--seed",         type=int, default=42,
                   help="Rastgele tohum (gen ayrımı için)")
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