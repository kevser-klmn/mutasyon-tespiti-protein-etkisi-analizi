"""Mutasyonların referans dizi üzerindeki konumunu gösteren etkileşimli grafik."""
import plotly.graph_objects as go

# Etki -> (renk, grup adı). Renk körlüğüne uygun, birbirinden ayrışan tonlar.
RENKLER = {
    "sessiz": "#2e8b5a",
    "yanlış anlamlı": "#d8941f",
    "anlamsız": "#c0392b",
    "erken stop": "#c0392b",
    "başlangıç kodonu kaybı": "#8e5ea2",
    "stop kaybı": "#8e5ea2",
    "çerçeve kayması": "#3b6ea5",
    "çerçeve içi": "#4a9d96",
    "stop sonrası": "#8a928d",
}
SEVIYE = {"nokta": 1, "silme": 2, "ekleme": 3}   # y ekseni: mutasyon türü
ETIKET = {1: "Nokta", 2: "Silme", 3: "Ekleme"}


def _grup(etki: str) -> str:
    """'çerçeve kayması sonrası' gibi ayrıntılı etiketleri renk grubuna indirger."""
    for anahtar in RENKLER:
        if etki.startswith(anahtar):
            return anahtar
    return "çerçeve kayması" if "kayma" in etki else "çerçeve içi"


def mutasyon_grafigi(sonuc: dict) -> go.Figure:
    """analiz_et() çıktısından lollipop tipi grafik üretir."""
    uzunluk = sonuc["ref_uzunluk"]
    fig = go.Figure()
    # Referans omurgası
    fig.add_shape(type="line", x0=1, x1=uzunluk, y0=0, y1=0,
                  line=dict(color="#7d8a82", width=6))
    gosterilen = set()
    for m in sonuc["mutasyonlar"]:
        seviye = SEVIYE[m["tur"]]
        grup = _grup(m["etki"])
        bas = m["konum"]
        bit = bas + len(m["dizi"]) - 1 if m["tur"] == "silme" else bas
        ayrinti = [f"<b>{m['tur'].capitalize()}</b> · c.{m['konum']}",
                   f"Dizi: {m['dizi']}", f"Kodon: {m['kodon']}",
                   f"Etki: {m['etki']}"]
        if "amino_asit" in m:
            ayrinti.append(f"Amino asit: {m['amino_asit']}")
        if "kodon_degisimi" in m:
            ayrinti.append(f"Kodon: {m['kodon_degisimi']}")
        renk = RENKLER[grup]
        fig.add_trace(go.Scatter(
            x=[bas, bit] if bit != bas else [bas, bas],
            y=[seviye, seviye] if bit != bas else [0, seviye],
            mode="lines+markers", name=grup, legendgroup=grup,
            showlegend=grup not in gosterilen,
            line=dict(color=renk, width=10 if bit != bas else 2),
            marker=dict(color=renk, size=[0, 14] if bit == bas else 6,
                        line=dict(color="white", width=1)),
            hovertext="<br>".join(ayrinti), hoverinfo="text"))
        gosterilen.add(grup)
    fig.update_layout(
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
        height=300, margin=dict(l=10, r=10, t=30, b=10),
        title="Mutasyonların referans dizi üzerindeki konumu",
        xaxis=dict(gridcolor="rgba(127,127,127,.2)", title="Referanstaki nükleotid konumu (c.)",
                   range=[0, uzunluk + 1], rangemode="tozero"),
        yaxis=dict(gridcolor="rgba(127,127,127,.2)", range=[-0.6, 3.6], tickvals=list(ETIKET),
                   ticktext=list(ETIKET.values()), zeroline=False),
        legend=dict(orientation="h", y=-0.35))
    if not sonuc["mutasyonlar"]:
        fig.add_annotation(text="Mutasyon bulunmadı", x=uzunluk / 2, y=1.5,
                           showarrow=False, font=dict(size=16, color="#2e8b5a"))
    return fig
