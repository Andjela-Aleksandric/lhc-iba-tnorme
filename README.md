# T-norme i LHC kao generalizovani proizvod u IBA

Kod i rezultati za poređenje osam parametarskih familija t-normi sa niskom hiperkonjunkcijom (LHC) i za proveru nenegativnosti atoma za `n` atributa.

## Pokretanje

```
pip install -r requirements.txt
python -m pytest -q
```

Provereno na Python 3.13. Skripte upisuju rezultate pored sebe.

| Skripta | Šta računa | Rezultat |
|:--|:--|:--|
| `tnorme.py` | osam familija i osnovne t-norme (modul) | - |
| `granice.py` | tačne granice parametra za Franka, Hamahera i Švajcer-Sklara | `granice.csv` |
| `poredjenje.py` | odstupanje familija od osnove pri istoj konjunktivnosti | `rezultati_poredjenja.csv` |
| `n_arno.py` | atomi za `n` = 2 do 5, slučajne tačke | `rezultati_n_arno.csv` |
| `dijag.py` | prvi `n` sa negativnim atomom na dijagonali | `dijagonalni_test.csv` |
| `provera.py` | zatvoreni oblici, defekt asocijativnosti, kontraprimeri | `provera_ispis.txt` (ispis) |
| `grafici.py` | slike iz rezultata poređenja | `slika_*.png` |
| `luk_min/eksperiment1.py` | najmanji atom na intervalu od W do M | `rez_eksperiment1.csv` |
| `luk_min/eksperiment2.py` | zamena negativnih atoma nulom | `rez_eksperiment2.csv` |
| `luk_min/pragovi.py` | najveća dopustiva konjunktivnost | `rez_pragovi.csv` |
| `luk_min/prag_greska.py` | granica uz dozvoljenu grešku 0,05 | `rez_prag5_*.csv` |
| `luk_min/grafici_luk_min.py` | slike za interval od W do M | `slika_e*.png` |
| `python -m experiments.atomi.polozaj` | broj negativnih atoma po položaju | `polozaj.csv` |
| `python -m experiments.wine.run` | Wine, parovi, jedna podela (seme 2026) | `pairs.csv`, `events.csv`, `summary.csv` |
| `python -m experiments.wine.trojke` | Wine, trojke i cena dopustivosti | `trojke.csv`, `cena_dopustivosti.csv` |
| `python -m experiments.wine.podele 40` | Wine, parovi i trojke na 40 podela | `podele.csv` |
| `python experiments/hhc/check_power.py` | uslovi za HHC | ispis |

## Kako čitati rezultate

- Atom manji od `-1e-10` smatra se negativnim. Pretraga može da nađe kontraprimer, ali ne dokazuje da ga nema. Zato `rez_pragovi.csv` daje tačnu granicu (`alpha_prag`), a pretraga (`alpha_pretraga`) služi kao provera.
- Rezultat na skupu Wine za jednu podelu ne treba uopštavati. Zaključke izvoditi iz `podele.csv`.
