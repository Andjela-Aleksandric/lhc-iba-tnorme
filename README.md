# IBA: operatori gradirane logike i parametarske t-norme

Ovaj repozitorijum sadrzi implementacije operatora, proracune IBA atoma,
analiticke i numericke analize dopustivosti, kao i eksperimente na skupu Wine.

## Naučni status rezultata

Rezultate treba citati uz razliku izmedju:
1. **Analiticki izvedeno** — tvrdnja pracena potpunim dokazom u teorijskom rukopisu.
2. **Numericki verifikovano** — identitet ili formula provereni u konacnom broju tacaka.
3. **Eksplorativna procena** — uzorkovanje, mreza ili lokalna optimizacija; ne predstavlja dokaz globalnog svojstva.

Samo postojanje funkcije ili testa u ovom repozitorijumu nije zamena za matematički dokaz.
Za svaku teoremu u rukopisu potrebno je navesti pretpostavke, definicije parametara
i potpuni dokaz dovoljnosti i neophodnosti.

## Ključne definicije

Za dva atributa, uz `q = T(x,y)`, IBA atomi su

- `p11 = q`
- `p10 = x - q`
- `p01 = y - q`
- `p00 = 1 - x - y + q`

Njihova nenegativnost ekvivalentna je Frešeovim granicama

`max(0, x+y-1) <= T(x,y) <= min(x,y)`.

`ugcd.py` sadrzi ponovljive definicije svih 17 analiziranih UGCD operatora. Parametri
HC, TC i HHC koji se koriste u studiji fiksirani su u modulu i dokumentovani u njegovom
docstring-u.

Direktna n-arna LHC konstrukcija u `n_arno.py` je

`H_n(x) = (1-lambda) min_i x_i + lambda prod_i x_i`.

Ona je konveksna kombinacija n-dimenzionalne komonotone kopule i kopule nezavisnosti.
Zato je n-kopula za `lambda` u `[0,1]`, a njene pravougaone zapremine, odnosno IBA atomi,
nenegativne. Ovo nije iteracija binarne LHC operacije.

## Parametarske granice

`granice.py` implementira izracunavanje kandidovanih granica za Schweizer–Sklar,
Frank i Hamacher familije preko rekurzivnih polinoma i racionalnog polovljenja.
`granice.py` racuna koeficijente polinoma celobrojno, izoluje korene racionalnim
polovljenjem i koristi Sturmov niz sa `Fraction` koeficijentima da tacno prebroji
pozitivne korene do gornjeg kraja intervala. Time se racunarski sertifikuje da je
izolovani koren prvi pozitivan koren za dimenzije koje modul racuna. Decimalne
vrednosti u `R` su float aproksimacije; `python -m granice` regenerise CSV sa
racionalnim krajevima izolacionih intervala.

Za naucnu tvrdnju o tacnoj granici, dokaz iz rukopisa mora da opravda:
- vezu atoma sa pravougaonim zapreminama odgovarajuce kopule;
- znak relevantnog izvoda / polinoma;
- dovoljnost uslova u celom domenu;
- neophodnost, odnosno kontraprimer izvan granice;
- tretman granicnih slucajeva parametara.

Za ostale familije, `granice.parametar` trenutno sadrzi mesavinu analitickih tvrdnji
i rezultata za koje je u docstring-u eksplicitno navedena samo neophodnost.
Te rezultate ne treba predstavljati kao potpune karakterizacije dok se dokazi
ne dopune i nezavisno pregledaju.

## Numericki eksperimenti

### Wine parovi i trojke

- 70/30 stratifikovana podela;
- pragovi su trening-kvantili 25%, 50% i 75%;
- 78 parova i 286 trojki;
- 40 ponovljenih holdout podela u `experiments/wine/podele.py`.

Ponavljane podele dele originalna opažanja, pa rezultati nisu nezavisni uzorci.
Srednje vrednosti i standardne devijacije su deskriptivne. Ne koristiti obican t-test
tretirajuci 40 podela kao nezavisne jedinice.

Za trojke se koristi srednja vrednost tri parne Spearman korelacije kao jedno-parametarska
kalibraciona heuristika. Ona nije potpuna karakterizacija trodimenzionalne zavisnosti.

Korelaciona kalibracija koristi simetrijski prilagodjenu Gauss-Legendre kvadraturu na
trouglu, cime se izbegava numericko integrisanje preko dijagonalnog preloma minimum-kopule.
Postojeci CSV izlazi iz prethodne verzije algoritma nisu finalni: nakon izmena fitovanja i
kvadrature potrebno je ponovo pokrenuti eksperimente pre koriscenja brojeva u rukopisu.

### Pretrage minimuma atoma

`luk_min/eksperiment1.py`, `zajednicko.py` i `pragovi.py` koriste slucajne tacke,
tacke uz ivice, specijalne konfiguracije i lokalnu optimizaciju. Takva pretraga
moze pronaci kontraprimer, ali ne moze dokazati da negativan atom ne postoji
u ostatku kontinuiranog domena.

### Tolerisana negativna masa

`N(x) = sum_S max(-p_S(x), 0)`.

U `luk_min/prag_greska.py`:
- `prag_sr` je prag za srednju vrednost negativne mase na datom uzorku;
- `prag_max` je heuristicka pretraga najboljeg pronadjenog maksimuma;
- heuristicki maksimum nije sertifikovana gornja granica supremuma;
- kod prijavljuje slucajeve kada je prag vec ispod posmatranog opsega
  i proverava monotonost posmatranih srednjih vrednosti.

## Pokretanje

Koristiti Python 3.12 (NumPy 2.5.3 u `requirements.txt` zahteva Python >=3.12).
Instalirati zavisnosti iz `requirements.txt`, pa iz korena repozitorijuma:

`python -m pytest -q`

`python -m experiments.wine.run`

`python -m experiments.wine.podele 40`

`python -m experiments.wine.trojke`

Komanda `podele.py` cuva sirove metrike po seedu u tidy long-form CSV formatu,
detaljne parne i trojne rezultate, kalibracione parametre i `podele_metadata.json`;
zato se agregati mogu nezavisno ponovo izracunati, a ne samo preuzeti kao gotov CSV.

Workflow `.github/workflows/tests.yml` automatski pokrece pytest, regenerise tabelu
parametarskih granica i izvrsava Wine eksperimente i smoke test dve ponovljene podele.
Puni ponovljeni eksperiment pokrece se u GitHub Actions kroz workflow
`.github/workflows/full-repeated-wine-validation.yml` (Actions → Full repeated Wine validation
→ Run workflow; podrazumevano 40 seed-ova).
Eksperimente pokretati u cistom okruzenju. Rezultate navoditi zajedno sa verzijama
Python-a i biblioteka, random seed vrednostima i Git commit SHA.

## Ograničenja trenutne verzije

- Nisu svi pragovi za osam parametarskih familija potkrepljeni potpunim dokazom u kodu.
- Numericka optimizacija nije formalna globalna optimizacija.
- Wine je mali demonstracioni skup; potrebna je eksterna validacija.
- Ponovljeni holdout rezultati ne daju automatski validan test znacajnosti.
