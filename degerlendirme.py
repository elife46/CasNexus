"""
CasNexus – 3. Adım: Değerlendirme Çatısı

Hocanın isteği:
  "For each of the ~13 genes, have each method pick its top candidate:
   DeepHF only, off-target only, CasNexus.
   Score each pick against ground truth on two axes:
   on-target activity and normalized off-target burden.
   Report mean and spread across genes, with a paired test
   and a bootstrap confidence interval."

Yöntemler:
  - DeepHF    : OnTarget_Skoru_100       (en yüksek = en iyi seçim)
  - OffTarget : Guvenlik_Skoru_100       (en yüksek = en iyi seçim)
  - CasNexus  : CasNexus_Birlesik_Skor_100 (en yüksek = en iyi seçim)

Ground truth eksenleri:
  - On-target aktivite  : Gercek_CHANGEseq_Reads (yüksek = iyi)
  - Off-target yük      : Off_Yuk_Log10 (düşük = iyi → skora çevirirken ters alınır)

Çıktılar:
  en_iyi_secimler.csv        → her gen × yöntem için seçilen gRNA ve ground truth değerleri
  gen_bazli_karsilastirma.csv → her gen × yöntem için iki eksen skoru
  ozet_istatistik.csv        → mean ± SD, paired test, bootstrap CI
  degerlendirme_grafik.png   → bar grafik karşılaştırma

Kullanım:
  python degerlendirme.py ^
      --siralama CasNexus_Yeni_Siralama.csv ^
      --yuk      cikti\\casnexus_grna_yuku.csv ^
      --outdir   degerlendirme_cikti
"""
import argparse
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

warnings.filterwarnings("ignore", category=RuntimeWarning)

YONTEMLER = {
    "DeepHF":    "OnTarget_Skoru_100",
    "OffTarget": "Guvenlik_Skoru_100",
    "CasNexus":  "CasNexus_Birlesik_Skor_100",
}

# ------------------------------------------------------------------
# Yardımcılar
# ------------------------------------------------------------------
def bootstrap_ci(dizi: np.ndarray, n_boot: int = 2000,
                 ci: float = 95.0, seed: int = 42) -> tuple[float, float]:
    rng = np.random.default_rng(seed)
    dizi = dizi[~np.isnan(dizi)]
    if len(dizi) < 2:
        return (float("nan"), float("nan"))
    ornekler = [np.mean(rng.choice(dizi, size=len(dizi), replace=True))
                for _ in range(n_boot)]
    alt = (100 - ci) / 2
    return (round(float(np.percentile(ornekler, alt)), 4),
            round(float(np.percentile(ornekler, 100 - alt)), 4))


def normalize_01(seri: pd.Series) -> pd.Series:
    """Genler arası karşılaştırma için 0-1 ölçekleme."""
    mn, mx = seri.min(), seri.max()
    if mx == mn:
        return pd.Series(0.5, index=seri.index)
    return (seri - mn) / (mx - mn)


# ------------------------------------------------------------------
# En iyi aday seçimi
# ------------------------------------------------------------------
def en_iyi_sec(df: pd.DataFrame, gen_col: str, skor_col: str,
               name_col: str) -> pd.DataFrame:
    """Her gen için skor_col'u en yüksek olan gRNA'yı seç."""
    df2 = df[[name_col, gen_col, skor_col]].dropna(subset=[skor_col]).copy()
    idx = df2.groupby(gen_col)[skor_col].idxmax()
    secilen = df2.loc[idx].copy()
    secilen = secilen.rename(columns={skor_col: "Secim_Skoru",
                                      name_col: "Secilen_gRNA"})
    return secilen.reset_index(drop=True)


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

    # Sütun kontrolleri
    for col in [args.col_name, args.col_gen, args.col_reads,
                *YONTEMLER.values()]:
        if col not in sira.columns:
            raise ValueError(f"'{args.siralama}' dosyasında '{col}' sütunu yok. "
                             f"Mevcut: {list(sira.columns)}")
    for col in [args.col_yuk_name, args.col_yuk]:
        if col not in yuk.columns:
            raise ValueError(f"'{args.yuk}' dosyasında '{col}' sütunu yok. "
                             f"Mevcut: {list(yuk.columns)}")

    # Birleştir (her iki dosyada da "name" sütunu varsa çakışmayı önle)
    yuk_sub = yuk[[args.col_yuk_name, args.col_yuk]].copy()
    if args.col_yuk_name == args.col_name:
        yuk_sub = yuk_sub.rename(columns={args.col_yuk_name: "__yuk_name__"})
        merge_on_right = "__yuk_name__"
    else:
        merge_on_right = args.col_yuk_name

    df = sira.merge(
        yuk_sub,
        left_on=args.col_name, right_on=merge_on_right, how="left"
    ).drop(columns=[merge_on_right], errors="ignore")

    df[args.col_reads] = pd.to_numeric(df[args.col_reads], errors="coerce")
    df[args.col_yuk]   = pd.to_numeric(df[args.col_yuk],   errors="coerce")

    # On-target ve off-target ground truth normalize et (gen içinde)
    # On-target: yüksek reads = iyi → 0-1 (yüksek = iyi)
    # Off-target: yüksek log yük = kötü → 1 - normalize (yüksek = kötü → ters al)
    df["GT_OnTarget_Norm"] = df.groupby(args.col_gen)[args.col_reads].transform(normalize_01)
    df["GT_OffTarget_Norm"] = 1.0 - df.groupby(args.col_gen)[args.col_yuk].transform(normalize_01)

    genler = sorted(df[args.col_gen].dropna().unique())
    print(f"Gen sayısı: {len(genler)} → {genler}\n")

    # ------------------------------------------------------------------
    # Her yöntem için en iyi aday seç ve ground truth'a bak
    # ------------------------------------------------------------------
    kayitlar = []
    for yontem, skor_col in YONTEMLER.items():
        df[skor_col] = pd.to_numeric(df[skor_col], errors="coerce")
        secimler = en_iyi_sec(df, args.col_gen, skor_col, args.col_name)

        for _, satir in secimler.iterrows():
            gen  = satir[args.col_gen]
            grna = satir["Secilen_gRNA"]
            esle = df[(df[args.col_gen] == gen) & (df[args.col_name] == grna)]
            if esle.empty:
                continue
            r = esle.iloc[0]
            kayitlar.append({
                "Yontem":           yontem,
                "Gen":              gen,
                "Secilen_gRNA":     grna,
                "Secim_Skoru":      round(float(satir["Secim_Skoru"]), 4),
                "GT_OnTarget_Raw":  r[args.col_reads],
                "GT_OffTarget_Log": r[args.col_yuk],
                "GT_OnTarget_Norm": round(float(r["GT_OnTarget_Norm"]), 4),
                "GT_OffTarget_Norm":round(float(r["GT_OffTarget_Norm"]), 4),
            })

    kayit_df = pd.DataFrame(kayitlar)
    kayit_df.to_csv(outdir / "en_iyi_secimler.csv", index=False)
    print("── SEÇİLEN ADAYLAR ──────────────────────────")
    print(kayit_df[["Yontem","Gen","Secilen_gRNA",
                    "GT_OnTarget_Norm","GT_OffTarget_Norm"]].to_string(index=False))

    # ------------------------------------------------------------------
    # Gen bazlı karşılaştırma tablosu (pivot)
    # ------------------------------------------------------------------
    pivot_on  = kayit_df.pivot(index="Gen", columns="Yontem",
                               values="GT_OnTarget_Norm").round(4)
    pivot_off = kayit_df.pivot(index="Gen", columns="Yontem",
                               values="GT_OffTarget_Norm").round(4)
    pivot_on.columns  = [f"{c}_OnTarget"  for c in pivot_on.columns]
    pivot_off.columns = [f"{c}_OffTarget" for c in pivot_off.columns]
    gen_tablo = pd.concat([pivot_on, pivot_off], axis=1).reset_index()
    gen_tablo.to_csv(outdir / "gen_bazli_karsilastirma.csv", index=False)

    # ------------------------------------------------------------------
    # Özet istatistik + paired test + bootstrap CI
    # ------------------------------------------------------------------
    print("\n── ÖZET İSTATİSTİK ──────────────────────────")
    ozet_kayitlar = []
    for eksen, norm_col in [("OnTarget", "GT_OnTarget_Norm"),
                             ("OffTarget", "GT_OffTarget_Norm")]:
        print(f"\n  Eksen: {eksen}")
        pivot = kayit_df.pivot(index="Gen", columns="Yontem",
                               values=norm_col).dropna()
        yontem_listesi = list(YONTEMLER.keys())

        for y in yontem_listesi:
            if y not in pivot.columns:
                continue
            dizi = pivot[y].values
            ci_alt, ci_ust = bootstrap_ci(dizi)
            satir = {
                "Eksen": eksen,
                "Yontem": y,
                "N_gen": len(dizi),
                "Mean": round(float(np.mean(dizi)), 4),
                "SD":   round(float(np.std(dizi, ddof=1)), 4),
                "Median": round(float(np.median(dizi)), 4),
                "Bootstrap_CI_95_alt": ci_alt,
                "Bootstrap_CI_95_ust": ci_ust,
            }
            print(f"  {y:12s}: mean={satir['Mean']:.3f} ± {satir['SD']:.3f}  "
                  f"CI=[{ci_alt}, {ci_ust}]")
            ozet_kayitlar.append(satir)

        # Paired Wilcoxon testi: CasNexus vs diğerleri
        if "CasNexus" in pivot.columns:
            for rakip in ["DeepHF", "OffTarget"]:
                if rakip not in pivot.columns:
                    continue
                try:
                    stat, p = stats.wilcoxon(pivot["CasNexus"].values,
                                             pivot[rakip].values,
                                             alternative="greater")
                    print(f"  Wilcoxon CasNexus > {rakip:12s}: "
                          f"stat={stat:.2f}  p={p:.4f}  "
                          f"{'✓ anlamlı' if p < 0.05 else '✗ anlamsız'} (p<0.05)")
                    ozet_kayitlar.append({
                        "Eksen": eksen,
                        "Yontem": f"Wilcoxon_CasNexus_vs_{rakip}",
                        "p_wilcoxon": round(float(p), 6),
                    })
                except Exception as e:
                    print(f"  Wilcoxon ({rakip}): {e}")

    ozet_df = pd.DataFrame(ozet_kayitlar)
    ozet_df.to_csv(outdir / "ozet_istatistik.csv", index=False)

    # ------------------------------------------------------------------
    # Grafik
    # ------------------------------------------------------------------
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(1, 2, figsize=(14, 6))
        renkler = {"DeepHF": "#4393c3", "OffTarget": "#74c476", "CasNexus": "#d6604d"}
        x = np.arange(len(genler))
        genislik = 0.25

        for eksen_i, (eksen, norm_col) in enumerate([
            ("On-target Aktivite", "GT_OnTarget_Norm"),
            ("Off-target Güvenlik", "GT_OffTarget_Norm")
        ]):
            ax = axes[eksen_i]
            pivot = kayit_df.pivot(index="Gen", columns="Yontem",
                                   values=norm_col).reindex(genler)
            for j, (yontem, renk) in enumerate(renkler.items()):
                if yontem not in pivot.columns:
                    continue
                degerler = pivot[yontem].values.astype(float)
                bars = ax.bar(x + (j - 1) * genislik, degerler,
                              genislik, label=yontem, color=renk,
                              alpha=0.85, edgecolor="white", linewidth=0.5)
            ax.set_xticks(x)
            ax.set_xticklabels(genler, rotation=45, ha="right", fontsize=8)
            ax.set_ylabel("Normalize Skor (0=kötü, 1=iyi)", fontsize=10)
            ax.set_title(eksen, fontsize=11)
            ax.legend(fontsize=9)
            ax.set_ylim(0, 1.15)
            ax.grid(axis="y", linestyle="--", alpha=0.4)
            ax.axhline(0.5, color="gray", linestyle=":", linewidth=0.8)

        plt.suptitle("CasNexus – Yöntem Karşılaştırması\n"
                     "Her gen için en iyi aday ground truth'a göre skorlandı",
                     fontsize=12, y=1.01)
        plt.tight_layout()
        plt.savefig(outdir / "degerlendirme_grafik.png", dpi=150,
                    bbox_inches="tight")
        plt.close()
        print(f"\nGrafik kaydedildi: {outdir / 'degerlendirme_grafik.png'}")
    except Exception as e:
        print(f"\nGrafik oluşturulamadı: {e}")

    print(f"\nİŞLEM TAMAMLANDI → {outdir.resolve()}")


# ------------------------------------------------------------------
# CLI
# ------------------------------------------------------------------
def main() -> None:
    p = argparse.ArgumentParser(
        description="CasNexus – Değerlendirme Çatısı (3. Adım)")
    p.add_argument("--siralama",     required=True,
                   help="CasNexus_Yeni_Siralama.csv")
    p.add_argument("--yuk",          required=True,
                   help="casnexus_grna_yuku.csv (data_cleaner.py çıktısı)")
    p.add_argument("--outdir",       default="degerlendirme_cikti")
    p.add_argument("--col-name",     default="name")
    p.add_argument("--col-gen",      default="Gen_Hedefi")
    p.add_argument("--col-reads",    default="Gercek_CHANGEseq_Reads",
                   help="On-target ground truth (ham okuma)")
    p.add_argument("--col-yuk-name", default="name")
    p.add_argument("--col-yuk",      default="Off_Yuk_Log10",
                   help="Off-target yük sütunu (casnexus_grna_yuku.csv)")
    args = p.parse_args()

    try:
        analiz_et(args)
    except (FileNotFoundError, ValueError) as e:
        print(f"Hata: {e}")


if __name__ == "__main__":
    main()