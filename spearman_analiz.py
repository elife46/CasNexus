"""
CasNexus - 2. Adım: Spearman Korelasyon Analizi

Hocanın isteği:
  "109 gRNA üzerinde tahmini güvenlik skoru ile gerçek off-target yükü
   arasındaki Spearman korelasyonunu hesaplayın. Önce tüm veri için,
   sonra en güvenli çeyrek için."

Karar noktası:
  - En güvenli çeyrekte korelasyon düşükse → güvenlik ekseni bilgi taşımıyor
  - O durumda ağırlıklı risk skoruna veya CFD'ye geçilmeli

Çıktılar:
  spearman_sonuclar.json   → tüm metrikler (raporlanabilir)
  spearman_scatter.png     → iki scatter grafik (tüm veri + en güvenli çeyrek)
  spearman_gen_bazli.csv   → gen bazlı korelasyonlar

Kullanım:
  python spearman_analiz.py \\
      --siralama CasNexus_Yeni_Siralama.csv \\
      --yuk      casnexus_grna_yuku.csv \\
      --outdir   spearman_cikti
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
def spearman_guvenli(x: pd.Series, y: pd.Series, etiket: str) -> dict:
    """n < 3 ise NaN döndür, değilse Spearman rho ve p değeri."""
    maske = x.notna() & y.notna()
    xm, ym = x[maske], y[maske]
    n = len(xm)
    if n < 3:
        print(f"  UYARI [{etiket}]: yeterli veri yok (n={n}), atlandı.")
        return {"n": n, "rho": None, "p": None, "yorum": "yetersiz_veri"}
    rho, p = stats.spearmanr(xm, ym)
    yorum = yorumla(rho, p, n)
    print(f"  [{etiket}] n={n:3d}  rho={rho:+.3f}  p={p:.4f}  → {yorum}")
    return {"n": n, "rho": round(float(rho), 4), "p": round(float(p), 6), "yorum": yorum}


def yorumla(rho: float, p: float, n: int) -> str:
    """Hoca için sade karar metni."""
    esik = 0.05
    if p >= esik:
        return "anlamsiz (p>=0.05)"
    if abs(rho) < 0.20:
        return "cok_zayif_iliskili"
    if abs(rho) < 0.40:
        return "zayif_iliskili"
    if abs(rho) < 0.60:
        return "orta_iliskili"
    return "guclu_iliskili"


def bootstrap_ci(x: pd.Series, y: pd.Series, n_boot: int = 2000, ci: float = 95.0,
                 seed: int = 42) -> tuple[float, float]:
    """Bootstrap %95 güven aralığı (BCa yaklaşımı yerine yüzdelik)."""
    rng = np.random.default_rng(seed)
    maske = x.notna() & y.notna()
    xa, ya = x[maske].values, y[maske].values
    if len(xa) < 3:
        return (float("nan"), float("nan"))
    rholar = []
    for _ in range(n_boot):
        idx = rng.integers(0, len(xa), size=len(xa))
        r, _ = stats.spearmanr(xa[idx], ya[idx])
        rholar.append(r)
    alt = (100 - ci) / 2
    return (
        round(float(np.percentile(rholar, alt)), 4),
        round(float(np.percentile(rholar, 100 - alt)), 4),
    )


# ------------------------------------------------------------------
# Ana analiz
# ------------------------------------------------------------------
def analiz_et(args: argparse.Namespace) -> None:
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # --- Veri yükle ---
    sira = pd.read_csv(args.siralama, sep=None, engine="python")
    yuk  = pd.read_csv(args.yuk,      sep=None, engine="python")

    # Sütun adlarını normalize et (büyük/küçük harf)
    sira.columns = sira.columns.str.strip()
    yuk.columns  = yuk.columns.str.strip()

    # Zorunlu sütunlar
    sira_gerekli = [args.col_name, args.col_skor, args.col_gen]
    yuk_gerekli  = [args.col_yuk_name, args.col_yuk]
    for c in sira_gerekli:
        if c not in sira.columns:
            raise ValueError(f"'{args.siralama}' dosyasında '{c}' sütunu yok. "
                             f"Mevcut: {list(sira.columns)}")
    for c in yuk_gerekli:
        if c not in yuk.columns:
            raise ValueError(f"'{args.yuk}' dosyasında '{c}' sütunu yok. "
                             f"Mevcut: {list(yuk.columns)}")

    # Birleştir
    df = sira[[args.col_name, args.col_gen, args.col_skor]].merge(
        yuk[[args.col_yuk_name, args.col_yuk]],
        left_on=args.col_name, right_on=args.col_yuk_name, how="inner"
    ).drop(columns=[args.col_yuk_name], errors="ignore")

    df[args.col_skor] = pd.to_numeric(df[args.col_skor], errors="coerce")
    df[args.col_yuk]  = pd.to_numeric(df[args.col_yuk],  errors="coerce")
    df = df.dropna(subset=[args.col_skor, args.col_yuk]).copy()

    n_eslesme = len(df)
    print(f"\nEşleşen gRNA sayısı: {n_eslesme}")
    if n_eslesme == 0:
        raise ValueError("Hiç eşleşen gRNA bulunamadı! "
                         "--col-name ve --col-yuk-name sütun adlarını kontrol edin.")

    # Yük ekseni: yüksek yük = tehlikeli → skora göre ters yönde olmalı
    # Rho NEGATIF çıkmalı (skor arttıkça yük düşmeli = iyi)
    x = df[args.col_skor]   # tahmin (güvenlik skoru: yüksek = güvenli)
    y = df[args.col_yuk]    # gerçek yük (yüksek = tehlikeli)

    # --- 1) Tüm veri ---
    print("\n── TÜM VERİ ──────────────────────────────")
    tum = spearman_guvenli(x, y, "Tüm veri")
    ci_alt, ci_ust = bootstrap_ci(x, y)
    tum["bootstrap_CI_95"] = [ci_alt, ci_ust]
    print(f"  Bootstrap %95 CI: [{ci_alt}, {ci_ust}]")

    # --- 2) En güvenli çeyrek ---
    q75 = x.quantile(0.75)
    df_q = df[x >= q75].copy()
    xq, yq = df_q[args.col_skor], df_q[args.col_yuk]
    print(f"\n── EN GÜVENLİ ÇEYREK (skor ≥ {q75:.1f}) ──")
    q_sonu = spearman_guvenli(xq, yq, "En güvenli çeyrek")
    ci_alt_q, ci_ust_q = bootstrap_ci(xq, yq)
    q_sonu["bootstrap_CI_95"] = [ci_alt_q, ci_ust_q]
    q_sonu["q75_esigi"] = round(float(q75), 4)
    print(f"  Bootstrap %95 CI: [{ci_alt_q}, {ci_ust_q}]")

    # --- KARAR NOKTASI ---
    print("\n── KARAR NOKTASI ──────────────────────────")
    rho_q = q_sonu["rho"]
    p_q   = q_sonu["p"]
    if rho_q is None or p_q is None:
        karar = "yetersiz_veri_karar_verilemiyor"
    elif p_q >= 0.05 or abs(rho_q) < 0.20:
        karar = ("UYARI: En güvenli çeyrekte korelasyon anlamsız/çok zayıf. "
                 "Mevcut güvenlik ekseni bilgi taşımıyor olabilir. "
                 "Ağırlıklı risk skoruna veya CFD'ye geçmeyi değerlendirin.")
    else:
        karar = "OK: En güvenli çeyrekte anlamlı korelasyon var. Güvenlik ekseni bilgi taşıyor."
    print(f"  → {karar}")

    # --- 3) Gen bazlı korelasyonlar ---
    print("\n── GEN BAZLI SPEARMAN ─────────────────────")
    gen_sonuclar = []
    for gen, grp in df.groupby(args.col_gen):
        s = spearman_guvenli(grp[args.col_skor], grp[args.col_yuk], gen)
        s["gen"] = gen
        gen_sonuclar.append(s)
    gen_df = pd.DataFrame(gen_sonuclar)[["gen", "n", "rho", "p", "yorum"]]
    gen_df.to_csv(outdir / "spearman_gen_bazli.csv", index=False)

    # --- 4) JSON çıktı ---
    sonuclar = {
        "tum_veri": tum,
        "en_guvenli_ceyrek": q_sonu,
        "karar": karar,
        "gen_bazli": gen_sonuclar,
        "parametreler": {
            "siralama_dosyasi": args.siralama,
            "yuk_dosyasi": args.yuk,
            "skor_sutunu": args.col_skor,
            "yuk_sutunu": args.col_yuk,
            "n_bootstrap": 2000,
        },
    }
    json_yolu = outdir / "spearman_sonuclar.json"
    json_yolu.write_text(json.dumps(sonuclar, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\nJSON sonuçlar kaydedildi: {json_yolu}")

    # --- 5) Scatter grafikleri ---
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(1, 2, figsize=(12, 5))

        def scatter_ciz(ax, xd, yd, baslik, rho, p, n):
            ax.scatter(xd, yd, alpha=0.6, edgecolors="none", s=40, color="#2166ac")
            # regresyon çizgisi
            m, b = np.polyfit(xd.dropna(), yd.dropna(), 1)
            xl = np.linspace(xd.min(), xd.max(), 100)
            ax.plot(xl, m * xl + b, color="#d6604d", linewidth=1.5, linestyle="--")
            yorum_p = f"p={p:.4f}" if p is not None else "p=N/A"
            yorum_r = f"ρ={rho:+.3f}" if rho is not None else "ρ=N/A"
            ax.set_title(f"{baslik}\n{yorum_r}  {yorum_p}  n={n}", fontsize=11)
            ax.set_xlabel("Güvenlik Skoru (tahmin)", fontsize=10)
            ax.set_ylabel("Off-target Yük - log10 (gerçek)", fontsize=10)
            ax.grid(True, linestyle="--", alpha=0.4)

        scatter_ciz(axes[0], x, y, "Tüm veri",
                    tum["rho"], tum["p"], tum["n"])
        scatter_ciz(axes[1], xq, yq,
                    f"En güvenli çeyrek (skor ≥ {q75:.1f})",
                    q_sonu["rho"], q_sonu["p"], q_sonu["n"])

        plt.suptitle("CasNexus – Güvenlik Skoru vs Gerçek Off-target Yükü\n"
                     "Spearman Korelasyon Analizi (2. Adım)", fontsize=12, y=1.02)
        plt.tight_layout()
        plt.savefig(outdir / "spearman_scatter.png", dpi=150, bbox_inches="tight")
        plt.close()
        print(f"Grafik kaydedildi: {outdir / 'spearman_scatter.png'}")
    except Exception as e:
        print(f"Grafik oluşturulamadı (matplotlib eksik olabilir): {e}")

    print(f"\n── ÖZET ────────────────────────────────────")
    print(f"  Tüm veri      : rho={tum['rho']}  p={tum['p']}  CI=[{ci_alt}, {ci_ust}]")
    print(f"  Güvenli çeyrek: rho={q_sonu['rho']}  p={q_sonu['p']}  CI=[{ci_alt_q}, {ci_ust_q}]")
    print(f"  Karar         : {karar}")


# ------------------------------------------------------------------
# CLI
# ------------------------------------------------------------------
def main() -> None:
    p = argparse.ArgumentParser(description="CasNexus – Spearman Korelasyon Analizi (2. Adım)")
    p.add_argument("--siralama",      required=True,
                   help="CasNexus_Yeni_Siralama.csv (veya benzeri)")
    p.add_argument("--yuk",           required=True,
                   help="casnexus_grna_yuku.csv (data_cleaner.py çıktısı)")
    p.add_argument("--outdir",        default="spearman_cikti")
    p.add_argument("--col-name",      default="name",
                   help="Siralama dosyasındaki gRNA adı sütunu")
    p.add_argument("--col-gen",       default="Gen_Hedefi",
                   help="Siralama dosyasındaki gen adı sütunu")
    p.add_argument("--col-skor",      default="Guvenlik_Skoru_100",
                   help="Tahminî güvenlik skoru sütunu")
    p.add_argument("--col-yuk-name",  default="name",
                   help="Yük dosyasındaki gRNA adı sütunu")
    p.add_argument("--col-yuk",       default="Off_Yuk_Log10",
                   help="Gerçek off-target yükü sütunu")
    args = p.parse_args()

    try:
        analiz_et(args)
    except FileNotFoundError as e:
        print(f"Hata: Dosya bulunamadı → {e}")
    except ValueError as e:
        print(f"Hata: {e}")


if __name__ == "__main__":
    main()
