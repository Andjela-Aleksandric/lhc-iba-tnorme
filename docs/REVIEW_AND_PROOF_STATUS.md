# Status provere

Tvrdnje i dokazi su u [MATHEMATICAL_SCOPE.md](MATHEMATICAL_SCOPE.md). Ovde je samo protokol eksperimenata i način ponavljanja.

## Kako se računi ponavljaju

| Skripta | Šta računa | Rezultat |
|:--|:--|:--|
| `python -m granice` | tačne granice za Franka, Hamahera i Švajcer-Sklara | `granice.csv` |
| `python -m experiments.atomi.svedoci` | tačka sa negativnim atomom tik iza granice i provera na granici | `svedoci.csv` |
| `python poredjenje.py` | odstupanje familija od osnove, dva atributa | `rezultati_poredjenja.csv` |
| `python poredjenje_n.py` | odstupanje familija od direktnog LHC, $n=2$ do 6 | `rezultati_poredjenja_n.csv` |
| `python n_arno.py`, `python dijag.py` | atomi na slučajnim tačkama i na dijagonali | `rezultati_n_arno.csv`, `dijagonalni_test.csv` |
| `python -m experiments.atomi.polozaj` | broj negativnih atoma po broju potvrđenih atributa | `polozaj.csv` |
| `python luk_min/eksperiment1.py`, `eksperiment2.py`, `pragovi.py`, `prag_greska.py` | interval od $W$ do $M$, zamena nulom, granice | `luk_min/rez_*.csv` |
| `python -m experiments.wine.run` | Wine, parovi, jedna podela | `pairs.csv`, `events.csv`, `summary.csv` |
| `python -m experiments.wine.trojke` | Wine, trojke, jedna podela | `trojke.csv`, `cena_dopustivosti.csv` |
| `python -m experiments.wine.cena_podele 40` | greška kada parametar mora biti dopustiv za $n=2,3,6$ | `cena_podele.csv` |
| `python -m experiments.wine.podele 40` | Wine, parovi i trojke, 40 podela | `podele.csv` |
| `python -m experiments.skupovi.run 40` | četiri skupa podataka, 40 podela | `zbirno.csv`, `po_podeli.csv` |
| `python -m experiments.parovi.preuzmi`, zatim `python -m experiments.parovi.run` | jedna srednja ili zasebna korelacija za svaki par, 2 do 5 atributa, sedam skupova | `parovi/zbirno.csv`, `po_delu.csv` |
| `python -m experiments.atomi.sertifikat` | intervalna i celobrojna provera granica, nezavisna od formula iz dokaza | `sertifikat_svedoci.csv`, `sertifikat_koreni.csv` |
| `python -m experiments.odluka.preseci` | preseci 2 do 20 atributa na tri skupa | `odluka/preseci.csv`, `preseci_po_delu.csv` |
| `python -m experiments.odluka.odluka` | izbor i prihvatanje grupa prema izrazu sa 7 ili 10 atributa | `odluka/odluka.csv`, `odluka_po_podeli.csv` |
| `python -m experiments.odluka.matrica` | da li Gausova kopula tačno postiže zadate korelacije | `odluka/matrica.csv` |

Skripte iz `experiments/odluka` traže podatke koje preuzima `python -m experiments.parovi.preuzmi`.

Testovi: `python -m pytest -q`.

## Protokol na podacima

- Podela je 70/30, stratifikovana kada skup ima klase. Semena su od 0 do 39.
- Kvantili 25, 50 i 75 %, marginalne učestalosti, Spirmanov koeficijent i parametri računaju se samo na delu za obuku.
- Greška je MAE prema učestalosti preseka na delu za proveru, u procentnim poenima.
- Podele istog skupa se preklapaju. Srednje vrednosti i udeo podela u kojima je model bolji prikazuju se opisno, bez testa značajnosti.
- Tri veća skupa (Diamonds, Housing, WineQuality) podeljena su na 10 delova bez zajedničkih redova, posle uklanjanja istih redova.
- Preseci do 20 atributa: Loans i WineQuality 10 odvojenih delova, Breast Cancer 20 podela koje se preklapaju. Nivo kvantila (50, 75 ili 90 %) bira se slučajno za svaki atribut, da preseci ne bi bili prazni.
- Provera odluke: 20 podela 50/50 unutar grupa, koje se preklapaju, i 30 slučajnih izraza za svaki smer atributa. Izrazi su isti u svim podelama. Prihvata se grupa čija je ocena bar jednaka ukupnom udelu na delu za obuku.

## Otvoreno

- Granica uz dozvoljenu grešku 0,05 dobijena je lokalnom pretragom i predstavlja gornju ocenu.
- Granice za Franka i Hamahera za fiksno $n$ nisu nađene u pregledanoj literaturi (pretraga po naslovima i sažecima, decembar 2026). To nije potvrda prioriteta.
- Dokaze još nije pregledao drugi matematičar. `sertifikat.py` proverava račun, a ne zaključivanje u dokazima.
- Provera odluke koristi javne podatke i slučajno zadate izraze, a ne ocene stručnjaka.
