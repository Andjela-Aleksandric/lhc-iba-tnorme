"""Preuzima cetiri veca javna skupa podataka u experiments/parovi/podaci/.

Diamonds (seaborn-data), California Housing (handson-ml2), Wine Quality (Cortez i saradnici, UCI)
i Loans (Lending Club, paket openintro iz zbirke Rdatasets).
Pokretanje iz korena repozitorijuma:  python -m experiments.parovi.preuzmi
"""
from pathlib import Path
from urllib.request import urlopen

G = "https://raw.githubusercontent.com/"
IZVORI = {
    "diamonds.csv": G + "mwaskom/seaborn-data/master/diamonds.csv",
    "housing.csv": G + "ageron/handson-ml2/master/datasets/housing/housing.csv",
    "winequality-red.csv": G + "zygmuntz/wine-quality/master/winequality/winequality-red.csv",
    "loans.csv": G + "vincentarelbundock/Rdatasets/master/csv/openintro/loans_full_schema.csv",
    "winequality-white.csv": G + "zygmuntz/wine-quality/master/winequality/winequality-white.csv",
}

if __name__ == "__main__":
    P = Path(__file__).resolve().parent / "podaci"
    P.mkdir(exist_ok=True)
    for ime, url in IZVORI.items():
        (P / ime).write_bytes(urlopen(url, timeout=60).read())
        print(ime, (P / ime).stat().st_size)
