"""
CasNexus – 5. Adım: CFD Skoru Hesaplama ve Karşılaştırma

CFD (Cutting Frequency Determination) skoru:
  Doench et al. 2016, Nature Biotechnology
  Her off-target site için:
    CFD_site = PAM_skoru(NGG) × ∏ mismatch_skoru[pozisyon][RNA:DNA]
  gRNA başına toplam CFD yükü:
    CFD_toplam = Σ CFD_site (on-target hariç)
  Güvenlik skoru:
    CFD_Guvenlik = 1 / (1 + CFD_toplam)  → yüksek = güvenli

Girdi:
  Cas-OFFinder result.txt (sekme veya boşlukla ayrılmış)
  Sütunlar: #Bulge type | crRNA | DNA | Chromosome | Position | Direction | Mismatches | Bulge | Size

Çıktılar:
  cfd_grna_skorlari.csv       → gRNA başına CFD yükü ve güvenlik skoru
  cfd_karsilastirma.csv       → CasNexus vs CFD karşılaştırması
  cfd_spearman.json           → Spearman korelasyon sonuçları
  cfd_scatter.png             → scatter grafik

Kullanım:
  python cfd_karsilastirma.py ^
      --result   result.txt ^
      --siralama CasNexus_Yeni_Siralama.csv ^
      --yuk      cikti\\casnexus_grna_yuku.csv ^
      --outdir   cfd_cikti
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
# Doench 2016 CFD matrisleri (kamuya açık, makale ek materyali)
# RNA baz : DNA baz → skor (1.0 = tam eşleşme, 0.0 = tam uyumsuz)
# Pozisyon 1-20 (PAM'e uzak → yakın)
# ------------------------------------------------------------------
# mismatch skoru matrisi: anahtar = "rA:dC" formatı, pozisyon 1-20
# Kaynak: https://github.com/maximilianh/crisporPaper/blob/master/CFD_Scoring/
CFD_MISMATCH = {
    # rA mismatches
    "rA:dA": [0,0,0.057,0,0,0.049,0.038,0,0.059,0,0.067,0,0,0.028,0,0,0,0,0,0],
    "rA:dC": [0,0,0,0.054,0,0.019,0.015,0,0.026,0,0.030,0.025,0,0.029,0,0.011,0,0,0,0],
    "rA:dG": [0,0,0,0,0.023,0,0.004,0,0.049,0,0.048,0,0,0.028,0,0.014,0,0,0.058,0],
    # rC mismatches
    "rC:dA": [0,0,0,0,0,0.058,0,0,0,0,0.021,0,0,0,0,0,0,0,0,0],
    "rC:dC": [0,0,0,0,0.028,0,0,0,0.014,0,0,0.026,0.027,0,0,0,0.012,0,0,0],
    "rC:dT": [0,0,0,0,0,0.045,0,0,0.037,0,0,0,0,0,0,0,0,0,0,0],
    # rG mismatches
    "rG:dA": [0.059,0,0.028,0.038,0.039,0.039,0.036,0,0.019,0,0.044,0.022,0,0.048,0,0.023,0,0,0.029,0.021],
    "rG:dG": [0,0.027,0,0,0.029,0,0,0.022,0.016,0,0,0.014,0,0.034,0,0.027,0,0,0.023,0.021],
    "rG:dT": [0.011,0.021,0,0.027,0.013,0.019,0.014,0.013,0.028,0,0.018,0.022,0,0.014,0,0.026,0,0.036,0.026,0.011],
    # rT mismatches
    "rT:dA": [0,0,0.058,0,0,0,0,0,0,0,0,0,0,0,0,0,0.021,0,0.023,0],
    "rT:dC": [0,0,0,0,0,0,0,0.023,0,0,0,0,0,0.015,0,0,0,0,0,0],
    "rT:dG": [0,0.023,0.027,0.022,0.028,0.027,0.030,0.020,0.034,0,0.019,0.026,0.014,0.026,0,0.019,0,0.025,0.030,0.025],
}

# PAM skoru matrisi: NXX → NGG=1.0, diğerleri düşük
CFD_PAM = {
    "AA": 0.0, "AC": 0.0, "AG": 0.259259259, "AT": 0.0,
    "CA": 0.0, "CC": 0.0, "CG": 0.107142857, "CT": 0.0,
    "GA": 0.069444444, "GC": 0.022222222, "GG": 1.0, "GT": 0.016666667,
    "TA": 0.0, "TC": 0.0, "TG": 0.038961039, "TT": 0.0,
}


def pam_skoru(dna_23nt: str) -> float:
    """DNA dizisinin son 3 karakterinden PAM skorunu döndür."""
    if len(dna_23nt) < 3:
        return 0.0
    pam = dna_23nt[-2:].upper()  # NGG'nin son 2 nt'si
    return CFD_PAM.get(pam, 0.0)


def mismatch_skoru_hesapla(crrna_20: str, dna_20: str) -> float:
    """
    20nt crRNA ve DNA hizalamasından CFD mismatch skoru.
    Tam eşleşme pozisyonları 1.0 katkı yapar.
    Mismatch pozisyonları matris değeri kadar katkı yapar.
    """
    if len(crrna_20) != 20 or len(dna_20) != 20:
        return 0.0
    skor = 1.0
    for i, (r, d) in enumerate(zip(crrna_20.upper(), dna_20.upper())):
        if r == d:
            continue  # eşleşme: çarpan 1.0, değiştirme
        anahtar = f"r{r}:d{d}"
        matris = CFD_MISMATCH.get(anahtar)
        if matris is None:
            skor *= 0.0
            continue
        pozisyon_skoru = matris[i] if i < len(matris) else 0.0
        skor *= pozisyon_skoru
    return skor


def cfd_site_skoru(crrna_23: str, dna_23: str) -> float:
    """Tek bir off-target site için CFD skoru."""
    if len(crrna_23) < 20 or len(dna_23) < 20:
        return 0.0
    crrna_20 = crrna_23[:20].upper()
    dna_20   = dna_23[:20].upper()
    return pam_skoru(dna_23) * mismatch_skoru_hesapla(crrna_20, dna_20)


# ------------------------------------------------------------------
# result.txt okuyucu
# ------------------------------------------------------------------
def result_oku(dosya: Path) -> pd.DataFrame:
    """
    Cas-OFFinder result.txt formatı:
    #Bulge type | crRNA | DNA | Chromosome | Position | Direction | Mismatches | Bulge | Size
    Boşluk veya sekme ile ayrılmış.
    """
    satırlar = []
    with dosya.open("r", encoding="utf-8", errors="ignore") as f:
        for satir in f:
            satir = satir.strip()
            if not satir or satir.startswith("#"):
                continue
            parcalar = satir.split()
            # En az 7 sütun olması yeterli; bulge/size olmayabilir
            if len(parcalar) < 7:
                continue
            satırlar.append({
                "bulge_type": parcalar[0],
                "crRNA":      parcalar[1].upper(),
                "DNA":        parcalar[2].upper(),
                "chromosome": parcalar[3],
                "position":   parcalar[4],
                "direction":  parcalar[5],
                "mismatches": parcalar[6],
                "bulge":      parcalar[7] if len(parcalar) > 7 else "0",
                "size":       parcalar[8] if len(parcalar) > 8 else "0",
            })
    df = pd.DataFrame(satırlar)
    df["mismatches"] = pd.to_numeric(df["mismatches"], errors="coerce")
    df["size"]       = pd.to_numeric(df["size"],       errors="coerce")
    return df


# ------------------------------------------------------------------
# gRNA adını crRNA'dan eşleştir
# ------------------------------------------------------------------
def grna_adi_esle(result_df: pd.DataFrame,
                  siralama_df: pd.DataFrame,
                  seq_col: str = "gRNA_sequence") -> pd.DataFrame:
    """
    Siralama dosyasındaki gRNA_sequence ile crRNA'nın ilk 20 nt'sini eşleştir.
    crRNA 20nt veya 23nt (PAM dahil) olabilir.
    """
    sira = siralama_df[["name", "Gen_Hedefi", seq_col]].copy()
    sira["seq_20"] = sira[seq_col].astype(str).str.upper().str[:20]
    result_df["crRNA_20"] = result_df["crRNA"].str[:20]

    esle = result_df.merge(
        sira[["name", "Gen_Hedefi", "seq_20"]],
        left_on="crRNA_20", right_on="seq_20", how="left"
    ).drop(columns=["seq_20"], errors="ignore")
    return esle


# ------------------------------------------------------------------
# CFD yükü hesapla
# ------------------------------------------------------------------
def cfd_yuku_hesapla(df: pd.DataFrame) -> pd.DataFrame:
    """
    Her satır için CFD site skoru hesapla.
    gRNA başına:
      - on-target (mismatches==0): CFD=1.0 (referans, yüke dahil değil)
      - off-target (mismatches>0): CFD skorlarını topla
    CFD_Guvenlik = 1 / (1 + CFD_toplam)
    """
    df = df.copy()
    df["CFD_site"] = df.apply(
        lambda r: cfd_site_skoru(r["crRNA"], r["DNA"]), axis=1
    )

    # on-target satırları (mismatch==0) yük hesabından hariç
    off = df[df["mismatches"] > 0]
    yuk = (
        off.groupby("name")
        .agg(
            CFD_Toplam=("CFD_site", "sum"),
            CFD_Site_Sayisi=("CFD_site", "size"),
            CFD_Max_Site=("CFD_site", "max"),
        )
        .reset_index()
    )

    # on-target dışı hiç sitesi olmayan gRNA'lar
    tum = df[["name", "Gen_Hedefi"]].drop_duplicates("name")
    yuk = tum.merge(yuk, on="name", how="left")
    yuk["CFD_Toplam"]     = yuk["CFD_Toplam"].fillna(0.0)
    yuk["CFD_Site_Sayisi"]= yuk["CFD_Site_Sayisi"].fillna(0).astype(int)
    yuk["CFD_Max_Site"]   = yuk["CFD_Max_Site"].fillna(0.0)

    # Güvenlik skoru: düşük CFD = güvenli
    yuk["CFD_Guvenlik"]   = 1.0 / (1.0 + yuk["CFD_Toplam"])
    yuk["CFD_Guvenlik_100"] = yuk["CFD_Guvenlik"] * 100.0
    return yuk


# ------------------------------------------------------------------
# Spearman karşılaştırması
# ------------------------------------------------------------------
def spearman_yazdir(x: pd.Series, y: pd.Series, etiket: str) -> dict:
    maske = x.notna() & y.notna()
    xm, ym = x[maske], y[maske]
    if len(xm) < 3:
        print(f"  [{etiket}] yetersiz veri (n={len(xm)})")
        return {"n": len(xm), "rho": None, "p": None}
    rho, p = stats.spearmanr(xm, ym)
    print(f"  [{etiket}] n={len(xm):3d}  rho={rho:+.3f}  p={p:.4f}")
    return {"n": len(xm), "rho": round(float(rho), 4), "p": round(float(p), 6)}


# ------------------------------------------------------------------
# Ana akış
# ------------------------------------------------------------------
def analiz_et(args: argparse.Namespace) -> None:
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # --- Veri yükle ---
    print("1. Dosyalar yükleniyor...")
    result_df  = result_oku(Path(args.result))
    siralama   = pd.read_csv(args.siralama, sep=None, engine="python")
    yuk_df     = pd.read_csv(args.yuk,      sep=None, engine="python")
    siralama.columns = siralama.columns.str.strip()
    yuk_df.columns   = yuk_df.columns.str.strip()

    print(f"   result.txt: {len(result_df)} satır")
    print(f"   Bulge size==0 oranı: {(result_df['size']==0).mean()*100:.1f}%  "
          f"(hoca notu: bulge izin verilmedi)")

    # --- gRNA adlarını eşleştir ---
    print("\n2. gRNA adları eşleştiriliyor...")
    result_df = grna_adi_esle(result_df, siralama, seq_col=args.col_seq)
    n_eslesme = result_df["name"].notna().sum()
    n_toplam  = len(result_df)
    print(f"   Eşleşen satır: {n_eslesme} / {n_toplam}")
    if n_eslesme == 0:
        raise ValueError(
            "Hiç eşleşme bulunamadı! crRNA ile gRNA_sequence ilk 20 nt'si uyuşmuyor. "
            "--col-seq argümanını kontrol edin."
        )
    result_df = result_df.dropna(subset=["name"]).copy()

    # --- CFD skoru hesapla ---
    print("\n3. CFD skorları hesaplanıyor...")
    cfd_yuk = cfd_yuku_hesapla(result_df)
    cfd_yuk.to_csv(outdir / "cfd_grna_skorlari.csv", index=False)
    print(f"   gRNA sayısı: {len(cfd_yuk)}")
    print(f"   CFD_Toplam  min={cfd_yuk['CFD_Toplam'].min():.4f}  "
          f"max={cfd_yuk['CFD_Toplam'].max():.4f}  "
          f"ort={cfd_yuk['CFD_Toplam'].mean():.4f}")

    # --- CasNexus ile birleştir ---
    print("\n4. CasNexus skorlarıyla karşılaştırma...")
    kar = siralama[["name", "Gen_Hedefi", "OnTarget_Skoru_100",
                    "Guvenlik_Skoru_100", "CasNexus_Birlesik_Skor_100",
                    "Gercek_CHANGEseq_Reads"]].copy()
    kar = kar.merge(cfd_yuk[["name", "CFD_Toplam", "CFD_Guvenlik_100",
                              "CFD_Site_Sayisi", "CFD_Max_Site"]],
                    on="name", how="left")
    kar = kar.merge(yuk_df[["name", "Off_Yuk_Log10"]], on="name", how="left")
    kar["Gercek_CHANGEseq_Reads"] = pd.to_numeric(kar["Gercek_CHANGEseq_Reads"], errors="coerce")

    kar.to_csv(outdir / "cfd_karsilastirma.csv", index=False)

    # --- Spearman: CFD güvenlik vs gerçek yük ---
    print("\n── SPEARMAN: CFD Güvenlik Skoru vs Gerçek Off-target Yükü ──")
    sp_cfd   = spearman_yazdir(kar["CFD_Guvenlik_100"], kar["Off_Yuk_Log10"],
                                "CFD_Guvenlik vs Off_Yuk_Log10")
    sp_cas   = spearman_yazdir(kar["Guvenlik_Skoru_100"], kar["Off_Yuk_Log10"],
                                "CasNexus_Guvenlik vs Off_Yuk_Log10")

    # En güvenli çeyrek (CFD bazlı)
    q75 = kar["CFD_Guvenlik_100"].quantile(0.75)
    kar_q = kar[kar["CFD_Guvenlik_100"] >= q75]
    print(f"\n── EN GÜVENLİ ÇEYREK (CFD_Guvenlik ≥ {q75:.1f}) ──")
    sp_cfd_q = spearman_yazdir(kar_q["CFD_Guvenlik_100"], kar_q["Off_Yuk_Log10"],
                                "CFD çeyrek")
    sp_cas_q = spearman_yazdir(kar_q["Guvenlik_Skoru_100"], kar_q["Off_Yuk_Log10"],
                                "CasNexus çeyrek")

    # --- Her gen için en iyi aday: CFD vs CasNexus ---
    print("\n── GEN BAŞINA EN İYİ ADAY KARŞILAŞTIRMASI ──")
    gen_kayitlar = []
    for gen, grp in kar.groupby("Gen_Hedefi"):
        grp = grp.dropna(subset=["CFD_Guvenlik_100", "CasNexus_Birlesik_Skor_100"])
        if grp.empty:
            continue
        cfd_sec   = grp.loc[grp["CFD_Guvenlik_100"].idxmax(), "name"]
        cas_sec   = grp.loc[grp["CasNexus_Birlesik_Skor_100"].idxmax(), "name"]
        ayni      = cfd_sec == cas_sec
        gen_kayitlar.append({
            "Gen": gen,
            "CFD_Secim": cfd_sec,
            "CasNexus_Secim": cas_sec,
            "Ayni_Secim": ayni,
        })
        print(f"  {gen:8s}: CFD={cfd_sec:20s}  CasNexus={cas_sec:20s}  "
              f"{'✓ aynı' if ayni else '✗ farklı'}")

    gen_df = pd.DataFrame(gen_kayitlar)
    ayni_oran = gen_df["Ayni_Secim"].mean()
    print(f"\n  Aynı seçim oranı: {ayni_oran*100:.1f}% ({gen_df['Ayni_Secim'].sum()}/{len(gen_df)} gen)")

    # --- JSON çıktı ---
    sonuclar = {
        "spearman_cfd_tum":    sp_cfd,
        "spearman_cas_tum":    sp_cas,
        "spearman_cfd_ceyrek": sp_cfd_q,
        "spearman_cas_ceyrek": sp_cas_q,
        "gen_secim_uyumu": {
            "ayni_secim_orani": round(float(ayni_oran), 4),
            "toplam_gen": len(gen_df),
            "ayni_gen": int(gen_df["Ayni_Secim"].sum()),
        },
        "not_bulge": "Bulge size==0: Cas-OFFinder DNA/RNA bulge'a izin verilmedi.",
    }
    (outdir / "cfd_spearman.json").write_text(
        json.dumps(sonuclar, indent=2, ensure_ascii=False), encoding="utf-8"
    )

    # --- Grafik ---
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(1, 2, figsize=(14, 5))

        # Sol: CFD vs CasNexus güvenlik skoru scatter
        ax = axes[0]
        ax.scatter(kar["CFD_Guvenlik_100"], kar["Guvenlik_Skoru_100"],
                   alpha=0.6, s=40, color="#2166ac", edgecolors="none")
        rho_cc, p_cc = stats.spearmanr(
            kar["CFD_Guvenlik_100"].dropna(),
            kar["Guvenlik_Skoru_100"].dropna()
        )
        ax.set_xlabel("CFD Güvenlik Skoru", fontsize=11)
        ax.set_ylabel("CasNexus Güvenlik Skoru", fontsize=11)
        ax.set_title(f"CFD vs CasNexus Güvenlik\nρ={rho_cc:+.3f}  p={p_cc:.4f}", fontsize=11)
        ax.grid(True, linestyle="--", alpha=0.4)

        # Sağ: Her iki yöntemin gerçek yükle korelasyonu (bar)
        ax2 = axes[1]
        yontemler = ["CasNexus\nGüvenlik", "CFD\nGüvenlik"]
        rholar    = [sp_cas["rho"] or 0, sp_cfd["rho"] or 0]
        renkler   = ["#d6604d", "#4393c3"]
        bars = ax2.bar(yontemler, [abs(r) for r in rholar],
                       color=renkler, alpha=0.85, edgecolor="white")
        for bar, rho in zip(bars, rholar):
            ax2.text(bar.get_x() + bar.get_width()/2,
                     bar.get_height() + 0.01,
                     f"ρ={rho:+.3f}", ha="center", fontsize=10)
        ax2.set_ylabel("|Spearman ρ| ile Gerçek Off-target Yükü", fontsize=10)
        ax2.set_title("Yöntem Karşılaştırması\n(Gerçek off-target yük ayrım gücü)", fontsize=11)
        ax2.set_ylim(0, 0.8)
        ax2.grid(axis="y", linestyle="--", alpha=0.4)

        plt.suptitle("CasNexus – CFD Karşılaştırması (5. Adım)", fontsize=12, y=1.01)
        plt.tight_layout()
        plt.savefig(outdir / "cfd_scatter.png", dpi=150, bbox_inches="tight")
        plt.close()
        print(f"\nGrafik kaydedildi: {outdir / 'cfd_scatter.png'}")
    except Exception as e:
        print(f"Grafik oluşturulamadı: {e}")

    print(f"\nİŞLEM TAMAMLANDI → {outdir.resolve()}")


# ------------------------------------------------------------------
# CLI
# ------------------------------------------------------------------
def main() -> None:
    p = argparse.ArgumentParser(description="CasNexus – CFD Karşılaştırması (5. Adım)")
    p.add_argument("--result",       required=True,
                   help="Cas-OFFinder result.txt dosyası")
    p.add_argument("--siralama",     required=True,
                   help="CasNexus_Yeni_Siralama.csv")
    p.add_argument("--yuk",          required=True,
                   help="casnexus_grna_yuku.csv (data_cleaner.py çıktısı)")
    p.add_argument("--outdir",       default="cfd_cikti")
    p.add_argument("--col-seq",      default="gRNA_sequence",
                   help="Siralama dosyasındaki gRNA dizi sütunu")
    args = p.parse_args()

    try:
        analiz_et(args)
    except (FileNotFoundError, ValueError) as e:
        print(f"Hata: {e}")


if __name__ == "__main__":
    main()