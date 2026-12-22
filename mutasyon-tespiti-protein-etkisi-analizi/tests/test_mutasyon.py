import pytest
from Bio.Align import PairwiseAligner

from hizalama import hizala
from mutasyon import analiz_et

# HBB kodlayan dizisinin ilk 10 kodonu
HBB = "ATGGTGCATCTGACTCCTGAGGAGAAGTCT"


def degistir(konum, harf):
    return HBB[:konum - 1] + harf + HBB[konum:]


@pytest.mark.parametrize("ornek, etki", [
    (degistir(20, "T"), "yanlış anlamlı"),           # orak hücre
    (degistir(21, "A"), "sessiz"),
    (degistir(25, "T"), "anlamsız"),
    (degistir(2, "C"), "başlangıç kodonu kaybı"),
    (HBB[:10] + HBB[11:], "çerçeve kayması"),
    (HBB[:24] + HBB[27:], "çerçeve içi silme"),
    (HBB[:12] + "GGG" + HBB[12:], "çerçeve içi ekleme"),
])
def test_siniflandirma(ornek, etki):
    sonuc = analiz_et(HBB, ornek)
    assert [m["etki"] for m in sonuc["mutasyonlar"]] == [etki]


def test_orak_hucre_ayrintisi():
    m = analiz_et(HBB, degistir(20, "T"))["mutasyonlar"][0]
    assert (m["konum"], m["amino_asit"]) == (20, "E7V")


def test_stop_kaybi():
    m = analiz_et("ATGGCCTAA", "ATGGCCCAA")["mutasyonlar"][0]
    assert m["etki"] == "stop kaybı"


def test_ayni_dizi():
    assert analiz_et(HBB, HBB)["mutasyonlar"] == []


@pytest.mark.parametrize("ref, ornek", [
    (HBB, ""), (HBB, "ATGNNN"), (HBB[:-1], HBB), ("GGG", "GGG")])
def test_hatali_girdi(ref, ornek):
    with pytest.raises(ValueError):
        analiz_et(ref, ornek)


@pytest.mark.parametrize("ornek", [
    degistir(20, "T"), HBB[:10] + HBB[14:], "TTTT" + HBB, "ACGTACGT"])
def test_skor_biopython_ile_ayni(ornek):
    h = PairwiseAligner(mode="global", match_score=2, mismatch_score=-1,
                        open_gap_score=-5, extend_gap_score=-1)
    assert hizala(HBB, ornek)[2] == h.score(HBB, ornek)


# --- İndel, stop ve başlangıç kodonu senaryoları -------------------------
def etkiler(ref, ornek):
    return [m["etki"] for m in analiz_et(ref, ornek)["mutasyonlar"]]


@pytest.mark.parametrize("ref, ornek, beklenen", [
    # çerçeve içi ekleme stop kodonu oluşturuyor
    ("ATGGCCAAATGA", "ATGGCCTAAAAATGA", ["erken stop (çerçeve içi ekleme)"]),
    # ATG silindi
    (HBB, HBB[3:], ["başlangıç kodonu kaybı"]),
    # ATG'nin ortasına ekleme
    (HBB, HBB[:1] + "C" + HBB[1:], ["başlangıç kodonu kaybı"]),
    # stop kodonundan sonra ekleme proteini etkilemez
    ("ATGGCCTAA", "ATGGCCTAAGGGTGA", ["stop sonrası (protein etkilenmez)"]),
    # stop kodonu silindi (3 nt ve 1 nt)
    ("ATGGCCAAATAA", "ATGGCCAAA", ["stop kaybı"]),
    ("ATGGCCAAATAA", "ATGGCCAAATA", ["stop kaybı"]),
    # erken stop'tan sonraki ikinci değişiklik etkisiz
    (HBB, degistir(19, "T")[:26] + "C" + HBB[27:],
     ["anlamsız", "stop sonrası (protein etkilenmez)"]),
])
def test_indel_stop_baslangic(ref, ornek, beklenen):
    assert etkiler(ref, ornek) == beklenen


def test_ic_stop_iceren_referans_reddedilir():
    with pytest.raises(ValueError):
        analiz_et("ATGTAAGGGTGA", "ATGTAAGGATGA")


def test_protein_ozeti():
    assert "değişmedi" in analiz_et(HBB, HBB)["protein_ozeti"]
    assert "Başlangıç" in analiz_et(HBB, HBB[3:])["protein_ozeti"]
    assert "kısaldı" in analiz_et(HBB, degistir(25, "T"))["protein_ozeti"]
    assert "Çerçeve kayması" in analiz_et(HBB, HBB[:10] + HBB[11:])["protein_ozeti"]


# --- Hizalama: skor + geri izleme tutarlılığı, süre ----------------------
def _yeniden_skorla(a, b):
    from hizalama import BOSLUK_ACMA, BOSLUK_UZATMA, ESLESME, UYUMSUZLUK
    skor, onceki = 0, None
    for x, y in zip(a, b):
        if "-" in (x, y):
            tur = "x" if x == "-" else "y"
            skor += BOSLUK_UZATMA if onceki == tur else BOSLUK_ACMA
            onceki = tur
        else:
            skor += ESLESME if x == y else UYUMSUZLUK
            onceki = None
    return skor


def test_rastgele_hizalama_biopython_ve_geri_izleme():
    import random
    rng = random.Random(1)
    h = PairwiseAligner(mode="global", match_score=2, mismatch_score=-1,
                        open_gap_score=-5, extend_gap_score=-1)
    for _ in range(300):
        r = "".join(rng.choice("ACGT") for _ in range(rng.randint(1, 40)))
        o = "".join(c for c in r if rng.random() > .2) or "A"
        a, b, skor = hizala(r, o)
        assert skor == h.score(r, o)
        assert _yeniden_skorla(a, b) == skor
        assert a.replace("-", "") == r and b.replace("-", "") == o


def test_3000_nt_hizalama_hizli():
    import random, time
    rng = random.Random(2)
    r = "ATG" + "".join(rng.choice("ACGT") for _ in range(2997))
    t0 = time.time()
    hizala(r, r[:1500] + r[1503:])
    assert time.time() - t0 < 10


# --- Grafik ---------------------------------------------------------------
def test_grafik_uretiliyor():
    from grafik import mutasyon_grafigi
    ornek = degistir(20, "T")[:10] + degistir(20, "T")[11:]   # SNV + silme
    sonuc = analiz_et(HBB, ornek)
    fig = mutasyon_grafigi(sonuc)
    assert len(fig.data) == len(sonuc["mutasyonlar"])
    assert mutasyon_grafigi(analiz_et(HBB, HBB)).layout.annotations
