import io

import pytest
from Bio import Entrez
from streamlit.testing.v1 import AppTest

from ncbi import cds_getir


def test_ncbi_basarili(monkeypatch):
    monkeypatch.setattr(Entrez, "efetch",
                        lambda **_: io.StringIO(">cds\nATGGCC\nTAA\n"))
    assert cds_getir("NM_X", "a@b.com") == "ATGGCCTAA"


def test_ncbi_ag_hatasi(monkeypatch):
    def hata(**_):
        raise OSError("bağlantı yok")
    monkeypatch.setattr(Entrez, "efetch", hata)
    with pytest.raises(ValueError):
        cds_getir("NM_X", "a@b.com")


def test_arayuz_orak_hucre():
    at = AppTest.from_file("../app.py").run()
    next(b for b in at.button if "Orak" in b.label).click().run()
    next(b for b in at.button if b.label == "Analiz et").click().run()
    assert not at.exception and not at.error
    assert "E7V" in at.dataframe[0].value["amino_asit"].tolist()
