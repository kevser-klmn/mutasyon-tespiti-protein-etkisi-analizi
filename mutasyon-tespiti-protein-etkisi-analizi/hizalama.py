"""Needleman-Wunsch global hizalama (afin boşluk cezası, Gotoh yöntemi).

Üç matris tutulur (her biri için son adım):
  M: son sütun eşleşme/uyumsuzluk, X: referans harfi / örnekte boşluk,
  Y: referansta boşluk / örnek harfi.
Satır satır doldurulur; satır içindeki Y bağımlılığı (soldaki hücre) bir
"kümülatif maksimum" ile vektörleştirilir:
  Y[i,j] = AÇMA + (j-1)*UZATMA + max_{k<j}(max(M[i,k], X[i,k]) - k*UZATMA)
Geri izleme, saklanan skorlardan yeniden hesaplanır (işaretçi matrisi yok).
"""
import numpy as np

ESLESME, UYUMSUZLUK = 2, -1
BOSLUK_ACMA, BOSLUK_UZATMA = -5, -1   # k uzunluklu boşluk: ACMA + (k-1)*UZATMA
MAKS_UZUNLUK = 3000
YOK = -10**8   # ulaşılamaz durum (int32 taşmasın diye -inf yerine)

# Eşitlikte listede önce gelen seçilir (X, Y, M sırası):
# boşluk öncelikli olduğu için tekrarlı bölgelerde indel 3' uca yerleşir.
X, Y, M = 0, 1, 2   # X: referans harfi / boşluk, Y: boşluk / örnek harfi


def hizala(ref: str, ornek: str):
    """(hizalı_ref, hizalı_örnek, skor) döndürür."""
    n, m = len(ref), len(ornek)
    if not n or not m:
        raise ValueError("Boş dizi hizalanamaz.")
    if max(n, m) > MAKS_UZUNLUK:
        raise ValueError(f"Dizi en fazla {MAKS_UZUNLUK} nükleotid olabilir.")

    A, U = BOSLUK_ACMA, BOSLUK_UZATMA
    s = np.zeros((3, n + 1, m + 1), dtype=np.int32)
    s.fill(YOK)
    o = np.frombuffer(ornek.encode(), dtype=np.uint8)
    kayma = np.arange(m + 1, dtype=np.int32) * U

    s[M, 0, 0] = 0
    s[Y, 0, 1:] = A + np.arange(m, dtype=np.int32) * U       # 0. satır
    for i in range(1, n + 1):
        onceki = s[:, i - 1]
        # M: bir önceki satırın çaprazı + eşleşme/uyumsuzluk
        puan = np.where(o == ord(ref[i - 1]), ESLESME, UYUMSUZLUK)
        s[M, i, 1:] = onceki[:, :-1].max(axis=0) + puan
        # X: aynı sütunda bir önceki satırdan
        s[X, i] = np.maximum(onceki[X] + U,
                             np.maximum(onceki[Y], onceki[M]) + A)
        # Y: aynı satırda soldan (kümülatif maksimum ile)
        b = np.maximum(s[M, i], s[X, i]) - kayma
        s[Y, i, 1:] = A + (kayma[1:] - U) + np.maximum.accumulate(b)[:-1]

    def en_iyi(adaylar):
        k = adaylar.index(max(adaylar))
        return k

    son = [int(s[k, n, m]) for k in (X, Y, M)]
    durum = en_iyi(son)
    toplam = son[durum]
    a, b, i, j = [], [], n, m
    while i or j:
        if durum == M:
            hedef = (i - 1, j - 1)
            ceza = (0, 0, 0)
        elif durum == X:
            hedef = (i - 1, j)
            ceza = (U, A, A)
        else:
            hedef = (i, j - 1)
            ceza = (A, U, A)
        onceki = en_iyi([int(s[k, hedef[0], hedef[1]]) + ceza[k]
                         for k in (X, Y, M)])
        if durum == M:
            i, j = i - 1, j - 1
            a.append(ref[i]); b.append(ornek[j])
        elif durum == X:
            i -= 1
            a.append(ref[i]); b.append("-")
        else:
            j -= 1
            a.append("-"); b.append(ornek[j])
        durum = onceki
    return "".join(reversed(a)), "".join(reversed(b)), float(toplam)
