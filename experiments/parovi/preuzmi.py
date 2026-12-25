"""Preuzima tri veca javna skupa podataka u experiments/parovi/podaci/.

Diamonds (seaborn-data), California Housing (handson-ml2) i Wine Quality (Cortez i saradnici, UCI).
Pokretanje iz korena repozitorijuma:  python -m experiments.parovi.preuzmi
"""
from pathlib import Path
from urllib.request import urlopen

G = "https://raw.githubusercontent.com/"
IZVORI = {
    "diamonds.csv": G + "mwaskom/seaborn-data/master/diamonds.csv",
    "housing.csv": G + "ageron/handson-ml2/master/datasets/housing/housing.csv",
    "winequality-red.csv": G + "zygmuntz/wine-quality/master/winequality/winequality-red.csv",
    "winequality-white.csv": G + "zygmuntz/wine-quality/master/winequality/winequality-white.csv",
}

if __name__ == "__main__":
    P = Path(__file__).resolve().parent / "podaci"
    P.mkdir(exist_ok=True)
    for ime, url in IZVORI.items():
        (P / ime).write_bytes(urlopen(url, timeout=60).read())
        print(ime, (P / ime).stat().st_size)
