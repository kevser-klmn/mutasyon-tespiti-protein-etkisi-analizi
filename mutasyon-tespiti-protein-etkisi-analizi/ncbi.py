"""NCBI'den erişim numarasıyla kodlayan dizi (CDS) çeker."""
from Bio import Entrez, SeqIO


def cds_getir(erisim_no: str, eposta: str) -> str:
    erisim_no, eposta = erisim_no.strip(), eposta.strip()
    if not erisim_no or "@" not in eposta:
        raise ValueError("Erişim numarası ve geçerli bir e-posta girin.")
    Entrez.email = eposta
    try:
        with Entrez.efetch(db="nuccore", id=erisim_no,
                           rettype="fasta_cds_na", retmode="text") as yanit:
            kayitlar = list(SeqIO.parse(yanit, "fasta"))
    except (OSError, RuntimeError) as hata:   # ağ ve HTTP hataları
        raise ValueError(f"NCBI'den veri alınamadı: {hata}") from hata
    if not kayitlar:
        raise ValueError("Bu kayıtta kodlayan dizi bulunamadı.")
    if len(kayitlar) > 1:
        raise ValueError("Kayıtta birden fazla CDS var; tek genli bir mRNA kaydı girin.")
    return str(kayitlar[0].seq)
