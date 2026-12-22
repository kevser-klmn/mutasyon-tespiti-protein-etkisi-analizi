"""Çalıştırma: streamlit run app.py"""
import csv
import io
import time

import streamlit as st

from grafik import mutasyon_grafigi
from mutasyon import analiz_et
from ncbi import cds_getir

HBB = "ATGGTGCATCTGACTCCTGAGGAGAAGTCT"
# Renkler sabit değil, yarı saydam: hem açık hem koyu temada okunur.
MONO = ("font-family:ui-monospace,Consolas,monospace;white-space:pre;"
        "overflow-x:auto;background:rgba(127,127,127,.10);color:inherit;"
        "border:1px solid rgba(127,127,127,.28);border-radius:4px;"
        "padding:12px 14px;font-size:.88rem;line-height:1.55")
FARK = ("background:rgba(214,150,30,.40);color:inherit;font-weight:700;"
        "border-radius:2px")
OZET = ("border-left:4px solid #20558a;background:rgba(32,85,138,.08);"
        "border-radius:0 4px 4px 0;padding:10px 14px;margin-bottom:.6rem")
CSS = """<style>
.block-container{max-width:1080px;padding-top:2.4rem}
h1{font-size:1.85rem!important;font-weight:650!important;letter-spacing:-.01em}
h2,h3{font-size:1.15rem!important;font-weight:600!important;
      padding-bottom:.35rem;border-bottom:1px solid rgba(127,127,127,.3)}
.stButton>button,.stDownloadButton>button{border-radius:4px;font-weight:500}
[data-testid="stAppDeployButton"],.stDeployButton{display:none}
</style>"""
SUTUNLAR = ["tur", "konum", "dizi", "kodon", "etki", "kodon_degisimi", "amino_asit"]


def ornek_yukle():
    st.session_state.ref = HBB
    st.session_state.ornek = HBB[:19] + "T" + HBB[20:]


def ncbi_yukle():
    try:
        st.session_state.ref = cds_getir(st.session_state.erisim,
                                         st.session_state.eposta)
        st.session_state.ncbi_hata = ""
    except ValueError as hata:
        st.session_state.ncbi_hata = str(hata)


def renkli_protein(ref, ornek):
    """Referanstan farklı amino asitleri vurgular (aynı konumdaki karşılaştırma)."""
    alt = "".join(
        h if i < len(ref) and ref[i] == h else
        f'<span style="{FARK}">{h}</span>'
        for i, h in enumerate(ornek))
    return f'<div style="{MONO}">Referans: {ref}\nÖrnek:    {alt}</div>'


def renkli_hizalama(a, b, genislik=60):
    bloklar = []
    for bas in range(0, len(a), genislik):
        x, y = a[bas:bas + genislik], b[bas:bas + genislik]
        alt = "".join(
            h if h == r else
            f'<span style="{FARK}">{h}</span>'
            for r, h in zip(x, y))
        bloklar.append(f"Referans: {x}\nÖrnek:    {alt}")
    # Boş satır markdown'ta HTML bloğunu bitirir; &nbsp; ile doldurulur.
    return f'<div style="{MONO}">' + "\n&nbsp;\n".join(bloklar) + "</div>"


st.set_page_config(page_title="Mutasyon Analizi")
st.markdown(CSS, unsafe_allow_html=True)
st.title("Mutasyon Tespiti ve Protein Etkisi Analizi")
st.caption("Referans ve örnek kodlayan DNA dizilerini Needleman–Wunsch (Gotoh) "
           "ile hizalar, mutasyonları sınıflandırır ve protein üzerindeki "
           "etkisini gösterir.")

with st.sidebar:
    st.header("NCBI'den referans al")
    st.text_input("E-posta (NCBI ister)", key="eposta")
    st.text_input("Erişim numarası", "NM_000518", key="erisim")
    st.button("Referansı getir", on_click=ncbi_yukle)
    if st.session_state.get("ncbi_hata"):
        st.error(st.session_state.ncbi_hata)
    st.button("Orak hücre örneğini yükle", on_click=ornek_yukle)

st.text_area("Referans kodlayan dizi (ATG ile başlamalı)", key="ref")
st.text_area("Örnek dizi", key="ornek")
dosya = st.file_uploader("veya örnek diziyi FASTA olarak yükleyin",
                         type=["fasta", "fa", "txt"])

if st.button("Analiz et", type="primary"):
    try:
        ornek = dosya.getvalue().decode("utf-8") if dosya else st.session_state.ornek
        if ornek.count(">") > 1:
            raise ValueError("FASTA dosyasında tek dizi olmalı.")
        with st.spinner("Hizalanıyor..."):
            t0 = time.perf_counter()
            s = analiz_et(st.session_state.ref, ornek)
            sure = time.perf_counter() - t0
    except ValueError as hata:
        st.error(str(hata))
    else:
        st.subheader("Mutasyonlar")
        if s["mutasyonlar"]:
            st.dataframe([{k: m.get(k, "") for k in SUTUNLAR} for m in s["mutasyonlar"]],
                         hide_index=True)
            cikti = io.StringIO()
            yazar = csv.DictWriter(cikti, SUTUNLAR, extrasaction="ignore")
            yazar.writeheader()
            yazar.writerows(s["mutasyonlar"])
            st.download_button("CSV indir", cikti.getvalue(),
                               "mutasyonlar.csv", "text/csv")
        else:
            st.success("Mutasyon bulunmadı.")
        st.plotly_chart(mutasyon_grafigi(s), use_container_width=True)
        st.subheader("Hizalama")
        st.caption(f"Skor: {s['skor']:g} · Benzerlik: %{s['benzerlik']:.1f} · "
                   f"Süre: {sure:.2f} s")
        st.markdown(renkli_hizalama(s["hizali_ref"], s["hizali_ornek"]),
                    unsafe_allow_html=True)
        st.subheader("Protein dizileri (* = stop)")
        st.markdown(f'<div style="{OZET}">{s["protein_ozeti"]}</div>',
                    unsafe_allow_html=True)
        st.markdown(renkli_protein(s["ref_protein"], s["ornek_protein"]),
                    unsafe_allow_html=True)
