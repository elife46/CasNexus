<<<<<<< HEAD
import argparse
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd


def dosya_sha256(dosya_yolu: Path) -> str:
    hasher = hashlib.sha256()
    with dosya_yolu.open("rb") as f:
        for parca in iter(lambda: f.read(8192), b""):
            hasher.update(parca)
    return hasher.hexdigest()


def normalize_et(
    df: pd.DataFrame,
    group_col: str = "name",
    signal_col: str = "CHANGEseq_reads",
    method: str = "library_sum",
    distance_col: str = "distance",
) -> pd.DataFrame:
    out = df.copy()
    out[signal_col] = pd.to_numeric(out[signal_col], errors="coerce")
    out = out.dropna(subset=[signal_col]).copy()

    if method == "library_sum":
        grup_toplam = out.groupby(group_col)[signal_col].transform("sum")
        out["gRNA_Toplam_Reads"] = grup_toplam
        out["CHANGEseq_Norm_Toplam"] = np.where(
            grup_toplam > 0, out[signal_col] / grup_toplam, np.nan
        )
        out["CHANGEseq_Norm_RPM"] = out["CHANGEseq_Norm_Toplam"] * 1_000_000.0
    elif method == "ontarget_ratio":
        if distance_col not in out.columns:
            raise ValueError(f"'{distance_col}' sütunu bulunamadı.")
        ontarget_map = (
            out[out[distance_col] == 0]
            .groupby(group_col)[signal_col]
            .first()
        )
        ref_val = out[group_col].map(ontarget_map)
        out["OnTarget_Ref_Reads"] = ref_val
        out["CHANGEseq_Norm_OnTarget"] = np.where(
            (ref_val.notna()) & (ref_val > 0), out[signal_col] / ref_val, np.nan
        )
    else:
        raise ValueError(f"Desteklenmeyen normalizasyon yöntemi: {method}")

    return out


def veri_setini_temizle(
    excel_dosya_yolu: str,
    norm_method: str = "library_sum",
    column_map: dict[str, str] | None = None,
) -> None:
    print("1. Veri temizleme ve normalizasyon işlemi başlatılıyor...")
    path_obj = Path(excel_dosya_yolu)
    dosya_hash = dosya_sha256(path_obj)

    default_map = {
        "guide_id": "name",
        "target": "target",
        "offtarget_seq": "offtarget_sequence",
        "distance": "distance",
        "raw_reads": "CHANGEseq_reads",
    }
    col_map = {**default_map, **(column_map or {})}

    # ---------------------------------------------------------
    # BÖLÜM 1: CHANGE-SEQ (IN VITRO) RİSK VERİSİNİN TEMİZLENMESİ
    # ---------------------------------------------------------
    print("Tablo 3 (CHANGE-seq) okunuyor...")
    df_change = pd.read_excel(path_obj, sheet_name="CHANGE-seq_Supp_Table_3")

    istenen_sutunlar = [
        col_map["guide_id"],
        col_map["target"],
        col_map["offtarget_seq"],
        col_map["distance"],
        col_map["raw_reads"],
    ]
    df_temiz = df_change[istenen_sutunlar].rename(
        columns={
            col_map["guide_id"]: "name",
            col_map["target"]: "target",
            col_map["offtarget_seq"]: "offtarget_sequence",
            col_map["distance"]: "distance",
            col_map["raw_reads"]: "CHANGEseq_reads",
        }
    ).copy()

    df_temiz = df_temiz.dropna(subset=["offtarget_sequence", "target"])
    df_temiz["offtarget_sequence"] = df_temiz["offtarget_sequence"].astype(str).str.upper().str.strip()
    df_temiz["target"] = df_temiz["target"].astype(str).str.upper().str.strip()
    df_temiz["distance"] = pd.to_numeric(df_temiz["distance"], errors="coerce")

    onceki_grna_sayisi = df_temiz["name"].nunique()

    # Gerçek PAM Dizisini Bulma (distance == 0 kuralı)
    gercek_pam_df = df_temiz[df_temiz["distance"] == 0][["name", "offtarget_sequence"]]
    pam_sozlugu = dict(zip(gercek_pam_df["name"], gercek_pam_df["offtarget_sequence"]))
    df_temiz["Gercek_23nt_Hedef"] = df_temiz["name"].map(pam_sozlugu)

    # distance == 0 kaydı olmayan gRNA'ları düşür ve kaybı raporla
    df_temiz = df_temiz.dropna(subset=["Gercek_23nt_Hedef"]).copy()
    sonraki_grna_sayisi = df_temiz["name"].nunique()
    print(
        f"-> distance==0 filtresi sonrası gRNA sayısı: {onceki_grna_sayisi} -> {sonraki_grna_sayisi} "
        f"(elenen: {onceki_grna_sayisi - sonraki_grna_sayisi})"
    )

    # NORMALİZASYON ENTEGRASYONU
    df_temiz = normalize_et(
        df_temiz,
        group_col="name",
        signal_col="CHANGEseq_reads",
        method=norm_method,
        distance_col="distance",
    )

    # Metadata sütunları (makale, tablo, yıl ve dosya hash)
    df_temiz["Kaynak_Makale"] = "Lazzarotto_2020"
    df_temiz["Kaynak_Tablo"] = "CHANGE-seq_Supp_Table_3"
    df_temiz["Yayin_Yili"] = 2020
    df_temiz["Dosya_SHA256"] = dosya_hash
    df_temiz["Normalizasyon_Yontemi"] = norm_method
    df_temiz["Deney_Turu"] = "in_vitro"
    df_temiz["Editor"] = "SpCas9"

    df_temiz.to_csv("casnexus_temiz_changeseq_egitim.csv", index=False)
    print("-> CHANGE-seq verisi temizlendi, normalize edildi ve CSV olarak kaydedildi.")

    # ---------------------------------------------------------
    # BÖLÜM 2: TARGETED SEQUENCING (RNP) DOĞRULAMA VERİSİNİN TEMİZLENMESİ
    # ---------------------------------------------------------
    print("\nTablo 7 (Off-target Doğrulama) okunuyor...")
    df_rnp = pd.read_excel(path_obj, sheet_name="CHANGE-seq_Supp_Table_7")

    rnp_sutunlar = [
        "Target Name",
        "Off-target Sequence",
        "Indel_RNP_1",
        "Total_RNP_1",
        "Indel_RNP_2",
        "Total_RNP_2",
        "Indel_RNP_3",
        "Total_RNP_3",
    ]
    df_rnp_temiz = df_rnp[rnp_sutunlar].dropna().copy()
    df_rnp_temiz["Off-target Sequence"] = (
        df_rnp_temiz["Off-target Sequence"].astype(str).str.upper().str.strip()
    )

    toplam_indel = (
        df_rnp_temiz["Indel_RNP_1"]
        + df_rnp_temiz["Indel_RNP_2"]
        + df_rnp_temiz["Indel_RNP_3"]
    )
    toplam_okuma = (
        df_rnp_temiz["Total_RNP_1"]
        + df_rnp_temiz["Total_RNP_2"]
        + df_rnp_temiz["Total_RNP_3"]
    )

    df_rnp_temiz["Gercek_Kesim_Yuzdesi"] = (toplam_indel / toplam_okuma) * 100
    df_rnp_temiz["Kaynak_Makale"] = "Lazzarotto_2020"
    df_rnp_temiz["Kaynak_Tablo"] = "CHANGE-seq_Supp_Table_7"
    df_rnp_temiz["Yayin_Yili"] = 2020
    df_rnp_temiz["Dosya_SHA256"] = dosya_hash

    nihai_test_sutunlari = [
        "Target Name",
        "Off-target Sequence",
        "Gercek_Kesim_Yuzdesi",
        "Kaynak_Makale",
        "Kaynak_Tablo",
        "Yayin_Yili",
        "Dosya_SHA256",
    ]
    df_rnp_temiz[nihai_test_sutunlari].to_csv(
        "casnexus_temiz_rnp_dogrulama.csv", index=False
    )
    print("-> RNP doğrulama verisi temizlendi ve CSV olarak kaydedildi.")
    print("\nİŞLEM BAŞARILI! Güncellenmiş 2 temiz CSV dosyası oluşturuldu.")


def main() -> None:
    varsayilan_yol = r"C:\Users\elife\OneDrive\Masaüstü\yeniden\CasNexus\41587_2020_555_MOESM3_ESM.xlsx"
    parser = argparse.ArgumentParser(description="CasNexus Veri Temizleme ve Normalizasyon")
    parser.add_argument("--input", default=varsayilan_yol, help="Girdi Excel dosya yolu")
    parser.add_argument(
        "--norm-method",
        default="library_sum",
        choices=["library_sum", "ontarget_ratio"],
        help="Normalizasyon yöntemi",
    )
    args = parser.parse_args()

    try:
        veri_setini_temizle(args.input, norm_method=args.norm_method)
    except FileNotFoundError:
        print(f"Hata: '{args.input}' dosyası bulunamadı. Lütfen --input yolunu kontrol edin.")

=======
"""
CasNexus - Veri temizleme ve normalizasyon (1. adım)

Yapılanlar:
  * Tablo 3 (CHANGE-seq, in vitro) temizlenir ve okumalar normalize edilir
    (library_sum veya ontarget_ratio).
  * gRNA başına off-target yükü hesaplanır (on-target satırı hariç).
  * Yük log10 ile dönüştürülür; min/max sabitleri BİR KEZ hesaplanıp JSON'a
    yazılır ve sonraki çalıştırmalarda aynen yüklenir (veri değişse de kaymaz).
  * distance==0 filtresiyle elenen gRNA'lar listelenir, gen bazında dropout
    yanlılığı raporlanır.
  * Tablo 7 (hücre içi doğrulama) için Gercek_Kesim_Yuzdesi hesaplanır,
    kaybolan/geçersiz satırlar raporlanır.
  * Metadata: makale, tablo, yıl, kaynak dosya adı, SHA256, deney türü.

Kullanım:
  python data_cleaner.py --input dosya.xlsx --outdir cikti
  python data_cleaner.py --input dosya.xlsx --norm-method ontarget_ratio \
      --gene-sep "_" --gene-index 0
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

KAYNAK_MAKALE = "Lazzarotto_2020"
KAYNAK_YIL = 2020
SHEET_T3 = "CHANGE-seq_Supp_Table_3"
SHEET_T7 = "CHANGE-seq_Supp_Table_7"
RPM_CARPANI = 1_000_000.0


# ----------------------------------------------------------------------
# Yardımcılar
# ----------------------------------------------------------------------
def dosya_sha256(dosya_yolu: Path) -> str:
    hasher = hashlib.sha256()
    with dosya_yolu.open("rb") as f:
        for parca in iter(lambda: f.read(8192), b""):
            hasher.update(parca)
    return hasher.hexdigest()


def gen_adi_cikar(isimler: pd.Series, sep: str, index: int) -> pd.Series:
    """gRNA isminden gen adını çıkarır. İsimlendirme formatınıza göre
    --gene-sep ve --gene-index argümanlarını ayarlayın."""
    return isimler.astype(str).str.split(sep).str[index]


# ----------------------------------------------------------------------
# 1) Normalizasyon
# ----------------------------------------------------------------------
def normalize_et(
    df: pd.DataFrame,
    group_col: str = "name",
    signal_col: str = "CHANGEseq_reads",
    method: str = "library_sum",
    distance_col: str = "distance",
) -> pd.DataFrame:
    out = df.copy()
    out[signal_col] = pd.to_numeric(out[signal_col], errors="coerce")
    out = out.dropna(subset=[signal_col]).copy()

    if method == "library_sum":
        grup_toplam = out.groupby(group_col)[signal_col].transform("sum")
        out["gRNA_Toplam_Reads"] = grup_toplam
        out["CHANGEseq_Norm_Toplam"] = np.where(
            grup_toplam > 0, out[signal_col] / grup_toplam, np.nan
        )
        out["CHANGEseq_Norm_RPM"] = out["CHANGEseq_Norm_Toplam"] * RPM_CARPANI

    elif method == "ontarget_ratio":
        if distance_col not in out.columns:
            raise ValueError(f"'{distance_col}' sütunu bulunamadı.")
        on = out[out[distance_col] == 0]
        n_on = on.groupby(group_col).size()
        if (n_on > 1).any():
            print(
                f"UYARI: {(n_on > 1).sum()} gRNA'da birden fazla distance==0 satırı var; "
                "referans olarak EN YÜKSEK okuma kullanılıyor."
            )
        ontarget_map = on.groupby(group_col)[signal_col].max()
        ref_val = out[group_col].map(ontarget_map)
        out["OnTarget_Ref_Reads"] = ref_val
        out["CHANGEseq_Norm_OnTarget"] = np.where(
            ref_val.notna() & (ref_val > 0), out[signal_col] / ref_val, np.nan
        )
    else:
        raise ValueError(f"Desteklenmeyen normalizasyon yöntemi: {method}")

    return out


def grna_yuku_hesapla(
    df: pd.DataFrame,
    method: str,
    group_col: str = "name",
    signal_col: str = "CHANGEseq_reads",
    distance_col: str = "distance",
) -> pd.DataFrame:
    """gRNA başına off-target yükü (on-target satırı HARİÇ).

    library_sum   : off-target okumalarının gRNA toplam okumasına oranı
    ontarget_ratio: off-target okumaları toplamı / on-target okuması

    NOT: library_sum'da tüm satırlar (on-target dahil) toplanırsa her gRNA için
    1 çıkar ve ayrım kalmaz; bu yüzden on-target hariç tutulur.
    """
    off = df[df[distance_col] > 0]
    norm_col = "CHANGEseq_Norm_Toplam" if method == "library_sum" else "CHANGEseq_Norm_OnTarget"
    yuk = (
        off.groupby(group_col)
        .agg(
            Off_Yuk=(norm_col, "sum"),
            Off_Reads_Toplam=(signal_col, "sum"),
            Off_Site_Sayisi=(signal_col, "size"),
        )
        .reset_index()
    )
    # on-target dışı hiç sitesi olmayan gRNA'lar yük = 0 alınır
    tum = df[[group_col]].drop_duplicates()
    yuk = tum.merge(yuk, on=group_col, how="left")
    yuk["Off_Yuk"] = yuk["Off_Yuk"].fillna(0.0)
    yuk["Off_Reads_Toplam"] = yuk["Off_Reads_Toplam"].fillna(0.0)
    yuk["Off_Site_Sayisi"] = yuk["Off_Site_Sayisi"].fillna(0).astype(int)
    # log10(1 + yük*1e6): sağa çarpık dağılımı açar, 0 yükü güvenle işler
    yuk["Off_Yuk_Log10"] = np.log10(1.0 + yuk["Off_Yuk"] * RPM_CARPANI)
    return yuk


# ----------------------------------------------------------------------
# 2) Sabitlenmiş normalizasyon sabitleri (min/max)
# ----------------------------------------------------------------------
def sabitleri_yukle_veya_olustur(
    yuk: pd.DataFrame, sabit_yolu: Path, method: str, dosya_hash: str
) -> dict:
    """Min/max bir kez belirlenir ve dosyada saklanır.

    Kapsam kararı: GLOBAL (tüm gRNA'lar). Gerekçe: skorlar genler arası
    karşılaştırılabilir kalmalı; Pareto cephesi gen bazında hesaplansa da
    ölçek sabiti ortaktır. Gen bazlı min/max, az gRNA'lı genlerde ölçeği
    keyfi daraltır.
    """
    if sabit_yolu.exists():
        sabitler = json.loads(sabit_yolu.read_text(encoding="utf-8"))
        if sabitler.get("norm_method") != method:
            raise ValueError(
                f"Kayıtlı sabitler '{sabitler.get('norm_method')}' yöntemiyle üretilmiş, "
                f"şimdiki yöntem '{method}'. Farklı --constants dosyası kullanın."
            )
        print(f"-> Sabitler mevcut dosyadan yüklendi (yeniden hesaplanmadı): {sabit_yolu}")
        return sabitler

    sabitler = {
        "norm_method": method,
        "kapsam": "global",
        "donusum": "log10(1 + yuk*1e6)",
        "min_log": float(yuk["Off_Yuk_Log10"].min()),
        "max_log": float(yuk["Off_Yuk_Log10"].max()),
        "olusturulan_dosya_sha256": dosya_hash,
        "n_grna": int(len(yuk)),
    }
    sabit_yolu.write_text(json.dumps(sabitler, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"-> Sabitler ilk kez hesaplandı ve kaydedildi: {sabit_yolu}")
    return sabitler


def guvenlik_skoru(yuk: pd.DataFrame, sabitler: dict) -> pd.Series:
    mn, mx = sabitler["min_log"], sabitler["max_log"]
    skor = (mx - yuk["Off_Yuk_Log10"]) / (mx - mn) * 100.0
    # yeni bir gRNA sabit aralığın dışına düşerse sabitleri değiştirmek yerine kırp
    return skor.clip(0.0, 100.0)


# ----------------------------------------------------------------------
# 3) Dropout raporu
# ----------------------------------------------------------------------
def dropout_raporu(
    onceki: set, sonraki: set, gen_sep: str, gen_index: int, outdir: Path
) -> None:
    elenen = sorted(onceki - sonraki)
    pd.Series(elenen, name="elenen_gRNA").to_csv(outdir / "elenen_grna.csv", index=False)

    tum = pd.DataFrame({"name": sorted(onceki)})
    tum["gen"] = gen_adi_cikar(tum["name"], gen_sep, gen_index)
    tum["elendi"] = tum["name"].isin(elenen)
    gen_tab = (
        tum.groupby("gen")["elendi"]
        .agg(toplam="size", elenen="sum")
        .assign(elenen_orani=lambda d: d["elenen"] / d["toplam"])
        .reset_index()
    )
    gen_tab.to_csv(outdir / "dropout_gen_dagilimi.csv", index=False)

    print(f"-> Elenen gRNA: {len(elenen)} / {len(onceki)}  (liste: elenen_grna.csv)")
    if len(elenen) == 0:
        print("   Dropout yok; yanlılık kontrolü gerekmiyor.")
        return
    try:
        from scipy.stats import chi2_contingency

        tablo = gen_tab[["elenen", "toplam"]].copy()
        tablo["kalan"] = tablo["toplam"] - tablo["elenen"]
        _, p, _, _ = chi2_contingency(tablo[["elenen", "kalan"]].values)
        print(f"   Gen bazlı dropout homojenlik testi (ki-kare) p = {p:.4f} "
              "(küçük p: dropout genlere eşit dağılmıyor)")
    except Exception:
        print("   scipy yok/ test çalışmadı; dropout_gen_dagilimi.csv dosyasını elle inceleyin.")


# ----------------------------------------------------------------------
# 4) Ana akış
# ----------------------------------------------------------------------
def veri_setini_temizle(args: argparse.Namespace) -> None:
    path_obj = Path(args.input)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    dosya_hash = dosya_sha256(path_obj)
    kaynak_dosya = path_obj.name

    print("1. Veri temizleme ve normalizasyon başlatılıyor...")
    print(f"   Kaynak: {kaynak_dosya}  SHA256: {dosya_hash[:16]}...")

    # ---------------- BÖLÜM 1: CHANGE-seq (in vitro) ----------------
    print(f"\n{args.sheet3} okunuyor...")
    df_change = pd.read_excel(path_obj, sheet_name=args.sheet3)

    kolonlar = {
        "name": args.col_guide,
        "target": args.col_target,
        "offtarget_sequence": args.col_offseq,
        "distance": args.col_distance,
        "CHANGEseq_reads": args.col_reads,
    }
    eksik = [v for v in kolonlar.values() if v not in df_change.columns]
    if eksik:
        raise ValueError(f"Tabloda bulunamayan sütunlar: {eksik}. Mevcut: {list(df_change.columns)}")

    df = df_change[list(kolonlar.values())].rename(columns={v: k for k, v in kolonlar.items()}).copy()
    n_ham = len(df)
    df = df.dropna(subset=["offtarget_sequence", "target"]).copy()
    print(f"-> Boş dizi nedeniyle atılan satır: {n_ham - len(df)}")

    df["offtarget_sequence"] = df["offtarget_sequence"].astype(str).str.upper().str.strip()
    df["target"] = df["target"].astype(str).str.upper().str.strip()
    df["distance"] = pd.to_numeric(df["distance"], errors="coerce")

    onceki = set(df["name"].unique())

    # Gerçek PAM'li hedef (distance == 0)
    d0 = df[df["distance"] == 0][["name", "offtarget_sequence"]].drop_duplicates("name")
    df["Gercek_23nt_Hedef"] = df["name"].map(dict(zip(d0["name"], d0["offtarget_sequence"])))
    df = df.dropna(subset=["Gercek_23nt_Hedef"]).copy()
    sonraki = set(df["name"].unique())

    dropout_raporu(onceki, sonraki, args.gene_sep, args.gene_index, outdir)

    # Normalizasyon
    df = normalize_et(df, method=args.norm_method)
    df["Gen"] = gen_adi_cikar(df["name"], args.gene_sep, args.gene_index)

    # gRNA bazlı yük ve skor
    yuk = grna_yuku_hesapla(df, method=args.norm_method)
    sabitler = sabitleri_yukle_veya_olustur(
        yuk, Path(args.constants) if args.constants else outdir / "normalizasyon_sabitleri.json",
        args.norm_method, dosya_hash,
    )
    yuk["Guvenlik_Skoru"] = guvenlik_skoru(yuk, sabitler)
    yuk["Gen"] = gen_adi_cikar(yuk["name"], args.gene_sep, args.gene_index)

    # Metadata
    def meta_ekle(d: pd.DataFrame, tablo: str, deney: str) -> pd.DataFrame:
        d["Kaynak_Makale"] = KAYNAK_MAKALE
        d["Kaynak_Tablo"] = tablo
        d["Yayin_Yili"] = KAYNAK_YIL
        d["Kaynak_Dosya"] = kaynak_dosya
        d["Dosya_SHA256"] = dosya_hash
        d["Deney_Turu"] = deney
        return d

    df = meta_ekle(df, args.sheet3, "in_vitro")
    df["Normalizasyon_Yontemi"] = args.norm_method
    df["Editor"] = "SpCas9"
    yuk = meta_ekle(yuk, args.sheet3, "in_vitro")
    yuk["Normalizasyon_Yontemi"] = args.norm_method

    df.to_csv(outdir / "casnexus_temiz_changeseq_invitro.csv", index=False)
    yuk.to_csv(outdir / "casnexus_grna_yuku.csv", index=False)
    print("-> CHANGE-seq satır düzeyi ve gRNA yükü CSV'leri kaydedildi.")

    # ---------------- BÖLÜM 2: Tablo 7 (hücre içi doğrulama) ----------------
    print(f"\n{args.sheet7} okunuyor...")
    df_rnp = pd.read_excel(path_obj, sheet_name=args.sheet7)

    sayac_kol = [f"{p}_RNP_{i}" for p in ("Indel", "Total") for i in (1, 2, 3)]
    kimlik_kol = ["Target Name", "Off-target Sequence"]
    eksik7 = [c for c in kimlik_kol + sayac_kol if c not in df_rnp.columns]
    if eksik7:
        raise ValueError(f"Tablo 7'de bulunamayan sütunlar: {eksik7}")

    r = df_rnp[kimlik_kol + sayac_kol].copy()
    n7_ham = len(r)
    for c in sayac_kol:
        r[c] = pd.to_numeric(r[c], errors="coerce")
    r = r.dropna(subset=kimlik_kol)
    n7_eksik_replikasyon = int(r[sayac_kol].isna().any(axis=1).sum())
    r = r.dropna(subset=sayac_kol).copy()

    r["Off-target Sequence"] = r["Off-target Sequence"].astype(str).str.upper().str.strip()
    toplam_indel = r[[f"Indel_RNP_{i}" for i in (1, 2, 3)]].sum(axis=1)
    toplam_okuma = r[[f"Total_RNP_{i}" for i in (1, 2, 3)]].sum(axis=1)
    n7_sifir = int((toplam_okuma <= 0).sum())
    r = r[toplam_okuma > 0].copy()
    r["Gercek_Kesim_Yuzdesi"] = (toplam_indel[r.index] / toplam_okuma[r.index]) * 100.0
    r["Gen"] = gen_adi_cikar(r["Target Name"], args.gene_sep, args.gene_index)

    print(f"-> Tablo 7: {n7_ham} satır; eksik replikasyon nedeniyle atılan: {n7_eksik_replikasyon}; "
          f"toplam okuma 0 olduğu için atılan: {n7_sifir}; kalan: {len(r)}")

    r = meta_ekle(r, args.sheet7, "in_cell")
    nihai = ["Target Name", "Gen", "Off-target Sequence", "Gercek_Kesim_Yuzdesi",
             "Kaynak_Makale", "Kaynak_Tablo", "Yayin_Yili", "Kaynak_Dosya",
             "Dosya_SHA256", "Deney_Turu"]
    r[nihai].to_csv(outdir / "casnexus_temiz_rnp_dogrulama.csv", index=False)

    # ---------------- Özet (tekrar üretilebilirlik) ----------------
    ozet = {
        "kaynak_dosya": kaynak_dosya,
        "dosya_sha256": dosya_hash,
        "kaynak_makale": KAYNAK_MAKALE,
        "yayin_yili": KAYNAK_YIL,
        "norm_method": args.norm_method,
        "tablo3_grna_once": len(onceki),
        "tablo3_grna_sonra": len(sonraki),
        "tablo3_elenen_grna": len(onceki - sonraki),
        "tablo7_ham_satir": n7_ham,
        "tablo7_eksik_replikasyon": n7_eksik_replikasyon,
        "tablo7_sifir_okuma": n7_sifir,
        "tablo7_kalan_satir": len(r),
        "sabitler": sabitler,
    }
    (outdir / "calisma_ozeti.json").write_text(
        json.dumps(ozet, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(f"\nİŞLEM BAŞARILI! Çıktılar: {outdir.resolve()}")


def main() -> None:
    p = argparse.ArgumentParser(description="CasNexus Veri Temizleme ve Normalizasyon")
    p.add_argument("--input", required=True, help="Girdi Excel dosya yolu")
    p.add_argument("--outdir", default="cikti", help="Çıktı klasörü")
    p.add_argument("--norm-method", default="library_sum",
                   choices=["library_sum", "ontarget_ratio"])
    p.add_argument("--constants", default=None,
                   help="Normalizasyon sabitleri JSON yolu (yoksa oluşturulur, varsa yüklenir)")
    p.add_argument("--sheet3", default=SHEET_T3)
    p.add_argument("--sheet7", default=SHEET_T7)
    p.add_argument("--col-guide", default="name")
    p.add_argument("--col-target", default="target")
    p.add_argument("--col-offseq", default="offtarget_sequence")
    p.add_argument("--col-distance", default="distance")
    p.add_argument("--col-reads", default="CHANGEseq_reads")
    p.add_argument("--gene-sep", default="_", help="gRNA isminden gen adını ayıran karakter")
    p.add_argument("--gene-index", type=int, default=0, help="Ayrılmış parçalardan gen adının indeksi")
    args = p.parse_args()

    try:
        veri_setini_temizle(args)
    except FileNotFoundError:
        print(f"Hata: '{args.input}' dosyası bulunamadı. --input yolunu kontrol edin.")

>>>>>>> 49b776352182f13f9db8d14a39d30fd4a0fb6416

if __name__ == "__main__":
    main()