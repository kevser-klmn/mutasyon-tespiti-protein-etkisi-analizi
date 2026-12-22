"""Hizalamadan mutasyonları çıkarır ve proteine etkisini sınıflandırır.

Varsayım: referans, ATG ile başlayan kodlayan dizidir (CDS veya başlangıç parçası).
Kodon numaralandırması HGVS'deki gibidir: başlangıç Met = 1.
"""
from Bio.Seq import Seq

from hizalama import hizala


def temizle(dizi: str) -> str:
    """FASTA başlığını ve boşlukları atar, karakterleri doğrular."""
    satirlar = [s for s in dizi.splitlines() if not s.startswith(">")]
    d = "".join("".join(satirlar).split()).upper()
    if not d:
        raise ValueError("Dizi boş.")
    hatali = sorted(set(d) - set("ACGT"))
    if hatali:
        raise ValueError(f"Geçersiz karakter(ler): {', '.join(hatali)}")
    return d


def cevir(dna: str) -> str:
    """İlk stop kodonuna kadar (stop '*' dahil) protein dizisi."""
    protein = str(Seq(dna[: len(dna) - len(dna) % 3]).translate())
    stop = protein.find("*")
    return protein if stop == -1 else protein[: stop + 1]


def _nokta_etkisi(no, eski, yeni):
    a, b = str(Seq(eski).translate()), str(Seq(yeni).translate())
    if no == 1 and eski == "ATG" and yeni != "ATG":
        return "başlangıç kodonu kaybı", a, b
    if a == b:
        return "sessiz", a, b
    if a == "*":
        return "stop kaybı", a, b
    if b == "*":
        return "anlamsız", a, b
    return "yanlış anlamlı", a, b


def analiz_et(referans: str, ornek: str) -> dict:
    ref, orn = temizle(referans), temizle(ornek)
    if len(ref) % 3:
        raise ValueError("Referans uzunluğu 3'ün katı olmalı.")
    if not ref.startswith("ATG"):
        raise ValueError("Referans ATG ile başlamalı.")
    if "*" in str(Seq(ref).translate())[:-1]:
        raise ValueError("Referansta okuma çerçevesi içinde stop kodonu var; "
                         "kodlayan dizi (CDS) girin.")
    a, b, skor = hizala(ref, orn)

    ref_protein, ornek_protein = cevir(ref), cevir(orn)
    ref_stoplu = ref_protein.endswith("*")
    # Örneğin kendi okuma çerçevesinde stop kodonunun bittiği konum:
    # bundan sonraki değişiklikler proteini etkilemez.
    stop_bitis = 3 * len(ornek_protein) if ornek_protein.endswith("*") else None

    def stop_sonrasi(sp):
        return stop_bitis is not None and sp >= stop_bitis

    def yeni_stop(ekleme, sp, uzunluk):
        """Çerçeve içi indel, örneğin stop kodonunu kendisi mi oluşturdu?"""
        if stop_bitis is None:
            return False
        bas = stop_bitis - 3
        if ekleme:   # stop kodonu eklenen parçayla çakışıyor
            return sp < stop_bitis and bas < sp + uzunluk
        return bas < sp < stop_bitis   # stop, birleşim yerini kapsıyor

    mutasyonlar, kodonlar = [], {}
    poz, sp, kayma, k = 0, 0, 0, 0   # poz: referans, sp: örnek konumu (tüketilen nt)
    while k < len(a):
        if a[k] == "-" or b[k] == "-":
            ekleme = a[k] == "-"
            bos = a if ekleme else b
            son = k
            while son < len(a) and bos[son] == "-":
                son += 1
            parca = (b if ekleme else a)[k:son]
            uzunluk = son - k
            tur = "ekleme" if ekleme else "silme"
            if stop_sonrasi(sp):
                etki = "stop sonrası (protein etkilenmez)"
            elif poz < 3 and (not ekleme or orn[:3] != "ATG"):
                etki = "başlangıç kodonu kaybı"
            elif (not ekleme and ref_stoplu
                  and poz + uzunluk > len(ref) - 3):
                etki = "stop kaybı"
            elif uzunluk % 3:
                etki = "çerçeve kayması"
            elif yeni_stop(ekleme, sp, uzunluk):
                etki = f"erken stop (çerçeve içi {tur})"
            else:
                etki = f"çerçeve içi {tur}"
            mutasyonlar.append({
                "tur": tur, "konum": poz if ekleme else poz + 1,
                "dizi": parca, "kodon": poz // 3 + 1, "etki": etki})
            kayma += uzunluk if ekleme else -uzunluk
            poz += 0 if ekleme else uzunluk
            sp += uzunluk if ekleme else 0
            k = son
            continue
        if a[k] != b[k]:
            no = poz // 3 + 1
            if stop_sonrasi(sp):
                mutasyonlar.append({
                    "tur": "nokta", "konum": poz + 1, "dizi": f"{a[k]}>{b[k]}",
                    "kodon": no, "etki": "stop sonrası (protein etkilenmez)"})
            elif kayma % 3:
                mutasyonlar.append({
                    "tur": "nokta", "konum": poz + 1, "dizi": f"{a[k]}>{b[k]}",
                    "kodon": no, "etki": "çerçeve kayması sonrası"})
            else:
                kodonlar.setdefault(no, []).append((poz, a[k], b[k]))
        poz += 1
        sp += 1
        k += 1

    # Aynı kodondaki değişiklikler birlikte değerlendirilir.
    for no, degisiklikler in kodonlar.items():
        bas = (no - 1) * 3
        eski = ref[bas:bas + 3]
        yeni = list(eski)
        for p, _, h in degisiklikler:
            yeni[p - bas] = h
        yeni = "".join(yeni)
        etki, aa1, aa2 = _nokta_etkisi(no, eski, yeni)
        for p, e, h in degisiklikler:
            mutasyonlar.append({
                "tur": "nokta", "konum": p + 1, "dizi": f"{e}>{h}",
                "kodon": no, "etki": etki,
                "kodon_degisimi": f"{eski}>{yeni}",
                "amino_asit": f"{aa1}{no}{aa2}"})

    mutasyonlar.sort(key=lambda x: x["konum"])
    eslesen = sum(x == y for x, y in zip(a, b))
    return {"hizali_ref": a, "hizali_ornek": b, "skor": skor,
            "mutasyonlar": mutasyonlar,
            "ref_protein": ref_protein, "ornek_protein": ornek_protein,
            "benzerlik": 100 * eslesen / len(a), "ref_uzunluk": len(ref),
            "protein_ozeti": _protein_ozeti(orn, mutasyonlar,
                                            ref_protein, ornek_protein)}


def _protein_ozeti(orn, mutasyonlar, ref_p, orn_p):
    """Bütün proteinleri karşılaştırarak tek cümlelik sonuç."""
    if orn[:3] != "ATG":
        return "Başlangıç kodonu kaybı: protein ürünü belirsiz."
    if ref_p == orn_p:
        return "Protein dizisi değişmedi."
    uzunluk = lambda p: len(p.rstrip("*"))
    if any(m["etki"] == "çerçeve kayması" for m in mutasyonlar):
        return (f"Çerçeve kayması: sonrasındaki protein değişir "
                f"({uzunluk(ref_p)} → {uzunluk(orn_p)} aa).")
    if orn_p.endswith("*") and len(orn_p) < len(ref_p):
        return f"Protein kısaldı: {uzunluk(ref_p)} → {uzunluk(orn_p)} aa."
    if not orn_p.endswith("*") and ref_p.endswith("*"):
        return "Stop kodonu kaybı: protein uzar (okuma devam eder)."
    fark = sum(x != y for x, y in zip(ref_p, orn_p))
    return (f"Protein: {uzunluk(ref_p)} → {uzunluk(orn_p)} aa, "
            f"{fark} konumda amino asit farkı.")
