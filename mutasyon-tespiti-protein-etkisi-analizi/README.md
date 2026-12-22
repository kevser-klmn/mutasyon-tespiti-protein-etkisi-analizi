# Mutasyon Tespiti ve Protein Etkisi Analizi

Referans ve örnek **kodlayan DNA dizilerini** karşılaştıran, mutasyonları bulup sınıflandıran ve bunların **protein dizisi üzerindeki etkisini** gösteren etkileşimli bir biyoinformatik aracıdır. Biyoinformatiğe Giriş dersi dönem projesi (Kulvar A: Mühendislik ve Yazılım Geliştirme) kapsamında geliştirilmiştir.

> English version: `mutation-detection-protein-impact-analysis` deposu.

![Orak hücre örneği](docs/screenshots/01-sickle-cell.png)

## Özellikler

- Dizi girişi: elle yazma, FASTA dosyası yükleme veya NCBI'den erişim numarasıyla referans CDS alma
- **Needleman–Wunsch** global hizalama, **Gotoh** yöntemiyle afin boşluk cezalı, NumPy ile yazılmış özgün implementasyon
- Nokta mutasyonu, ekleme ve silmelerin konumunun belirlenmesi
- Protein etkisi sınıflandırması: sessiz, yanlış anlamlı, anlamsız, başlangıç kodonu kaybı, stop kaybı, çerçeve kayması, çerçeve içi ekleme/silme, erken stop, stop sonrası değişiklik
- Aynı kodondaki birden fazla değişikliğin birlikte değerlendirilmesi
- Renkli hizalama, renkli protein karşılaştırması, etkileşimli mutasyon konum grafiği (Plotly), sonuç tablosu ve CSV indirme
- Hatalı girdi (geçersiz karakter, boş dizi, 3'ün katı olmayan referans vb.) ve NCBI bağlantı hatası denetimi
- NCBI sitesine benzer, sade ve açık temalı arayüz

## Kurulum

Python 3.10 veya üstü gerekir (3.11 ve 3.13 ile denenmiştir).

```bash
git clone https://github.com/KULLANICI_ADI/mutasyon-tespiti-protein-etkisi-analizi.git
cd mutasyon-tespiti-protein-etkisi-analizi
pip install -r requirements.txt
```

## Kullanım

```bash
streamlit run app.py
```

Uygulama tarayıcıda `http://localhost:8501` adresinde açılır.

1. **Referans:** Kodlayan diziyi (ATG ile başlayan) kutuya yapıştırın veya sol menüden e-posta adresinizi ve erişim numarasını (ör. `NM_000518`, HBB) girip **Referansı getir**'e basın. NCBI e-posta adresi ister.
2. **Örnek:** Karşılaştırılacak diziyi yazın veya FASTA dosyası yükleyin.
3. **Analiz et**'e basın. Sol menüdeki **Orak hücre örneğini yükle** düğmesi HBB'deki c.20A>T (p.Glu7Val) örneğini hazır doldurur.

| Erken stop oluşturan ekleme | Hatalı girdi |
|---|---|
| ![Erken stop](docs/screenshots/02-premature-stop.png) | ![Hata](docs/screenshots/03-input-error.png) |

## Mutasyon sınıflandırma kuralları

Kodon numaralandırması HGVS'deki gibidir: başlangıç metiyonini 1 sayılır (orak hücre varyantı c.20A>T, **E7V**). Kurallar öncelik sırasıyla uygulanır:

| # | Durum | Etki |
|---|---|---|
| 1 | Değişiklik, örneğin kendi stop kodonundan sonra | stop sonrası (protein etkilenmez) |
| 2 | Başlangıç kodonunu (ATG) bozan değişiklik | başlangıç kodonu kaybı |
| 3 | Referansın stop kodonunu silen veya kaldıran değişiklik | stop kaybı |
| 4 | Uzunluğu 3'ün katı olmayan ekleme/silme | çerçeve kayması (sonraki nokta mutasyonları: çerçeve kayması sonrası) |
| 5 | Çerçeve içi ekleme/silme stop kodonu oluşturuyorsa | erken stop (çerçeve içi ekleme/silme) |
| 6 | Diğer çerçeve içi ekleme/silme | çerçeve içi ekleme / çerçeve içi silme |
| 7 | Nokta mutasyonu, kodon düzeyinde: aynı amino asit / farklı amino asit / stop oluştu | sessiz / yanlış anlamlı / anlamsız |

Hizalamadaki eşit skorlu yollar arasında boşluk öncelikli seçilir, bu yüzden tekrarlı bölgelerde ekleme/silme **3' uca** yerleşir (HGVS kuralıyla uyumlu).

## Algoritma

Üç matrisli Gotoh algoritması kullanılır (M: eşleşme/uyumsuzluk, X ve Y: iki yönde boşluk). Puanlar: eşleşme +2, uyumsuzluk −1, boşluk açma −5, boşluk uzatma −1. Matrisler satır satır, NumPy ile vektörleştirilerek doldurulur; geri izleme saklanan skorlardan yeniden hesaplanır. En uzun dizi 3000 nükleotit ile sınırlıdır. Geliştirme ortamında 3000 nt'lik bir hizalama bir saniyeden kısa sürer (yaklaşık 0,16 s); skor matrisleri yaklaşık 108 MB tutar.

## Proje yapısı

```
app.py            Streamlit arayüzü
hizalama.py       Needleman–Wunsch (Gotoh) hizalaması
mutasyon.py       Mutasyon çıkarma, sınıflandırma, protein çevirisi
grafik.py         Plotly mutasyon konum grafiği
ncbi.py           NCBI'den CDS çekme
tests/            pytest testleri
.streamlit/       Tema ve yazı tipi ayarları
docs/screenshots/ README görselleri
```

## Testler

```bash
python -m pytest
```

33 otomatik test vardır ve şunları kapsar:

- her mutasyon türü için kontrollü diziler (HBB orak hücre varyantı dahil)
- çerçeve içi ekleme ile erken stop, ATG silinmesi, stop sonrası ekleme, stop kaybı gibi sınır durumlar
- hatalı girdi ve iç stop kodonlu referans reddi
- hizalama skorunun Biopython `PairwiseAligner` ile karşılaştırılması: kısa örnekler ve 300 rastgele çift; ayrıca geri izlenen hizalamanın skorunun yeniden hesaplanması
- 3000 nt'lik hizalamanın süre sınırı
- NCBI başarı ve ağ hatası durumları (bağlantı taklit edilerek) ve arayüzün uçtan uca çalışması

## Sınırlılıklar

- Yalnızca **kodlayan dizi (CDS)** analiz edilir. UTR ve splice bölgeleri kapsam dışıdır.
- Referans ATG ile başlamalı, uzunluğu 3'ün katı olmalı ve okuma çerçevesi içinde stop kodonu bulundurmamalıdır.
- Standart kodon tablosu kullanılır (mitokondriyal kodlar için uygun değildir).
- Örnek dizi referansın bir parçası ise eksik uçlar silme olarak görünür.
- İki ekleme/silme birbirini çerçeve olarak telafi ediyorsa her biri ayrı "çerçeve kayması" olarak etiketlenir; aradaki bölgenin protein farkı protein özetinde görünür.
- 3B yapı tahmini, gen ifadesi analizi ve hastalık oluşturma potansiyeli tahmini kapsam dışıdır. Araç mutasyonun klinik anlamını yorumlamaz.

## Yapay zeka beyanı

Planlama, kod taslağı, testler, hata ayıklama ve belge hazırlama aşamalarında Claude (Anthropic) kullanılmıştır. Ayrıntılar teknik raporun "Yapay Zeka Beyanı" bölümündedir.

## Geliştiriciler

Gülbahar Korkmaz, Kevser Kalaman

## Kaynaklar

- Needleman, S. B. ve Wunsch, C. D. (1970). *J. Mol. Biol.* 48, 443–453.
- Gotoh, O. (1982). An improved algorithm for matching biological sequences. *J. Mol. Biol.* 162, 705–708.
- Cock, P. J. A. ve ark. (2009). Biopython. *Bioinformatics* 25, 1422–1423.
- den Dunnen, J. T. ve ark. (2016). HGVS recommendations for the description of sequence variants. *Hum. Mutat.* 37, 564–569.
