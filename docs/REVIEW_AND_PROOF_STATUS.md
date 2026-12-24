# Revizija matematickog i racunarskog statusa

Ovaj dokument evidentira sta je podrzano trenutnom implementacijom i testovima,
a sta zahteva potpuni dokaz ili dodatni eksperiment. On nije zamena za teorijski rukopis.

## 1. IBA atomi

Za dva atributa, uz q=T(x,y):

```text
p11 = T(x,y)
p10 = x - T(x,y)
p01 = y - T(x,y)
p00 = 1 - x - y + T(x,y)
```

Nenegativnost je ekvivalentna uslovu

```text
W(x,y) = max(0,x+y-1) <= T(x,y) <= min(x,y) = M(x,y).
```

Ovo je tacna algebarska ekvivalencija.

## 2. UGCD tabela

Prema centralizovanim definicijama u `ugcd.py` i enumeraciji u `tests/test_kod.py`:

- komutativnost: 17/17;
- asocijativnost: 6/17 — CC, CP, C, D, DP, DD;
- monotonost: 17/17;
- neutralni element 1: **4/17 — CC, CP, LHC, C**;
- nenegativni binarni atomi: 3/17 — CP, LHC, C;
- svih pet uslova: 2/17 — CP, C.

Ispravka: za drasticnu t-normu CC vazi CC(x,1)=x, pa CC zadovoljava neutralni element 1.
CC ne zadovoljava nenegativnost atoma za sve parove.

Test `test_ugcd_tabela` je enumeracija na konacnoj mrezi racionalnih tacaka
sa korakom 1/16. To je regression test, ali samo po sebi nije dokaz univerzalnih
svojstava na celom kontinuiranom domenu. Za naucnu tvrdnju treba prikazati analiticko
obrazlozenje za svaki operator.

## 3. Direktna n-arna LHC konstrukcija

Za S podskup indeksa, komplement S^c, i konvencije min(empty)=1, max(empty)=0,
Möbiusova inverzija daje:

```text
p_S = (1-lambda) max(0, min_{i in S} x_i - max_{j not in S} x_j)
      + lambda product_{i in S} x_i product_{j not in S} (1-x_j).
```

Dokazni put:

1. minimum je komonotona kopula;
2. proizvod je kopula nezavisnosti;
3. njihova konveksna kombinacija je n-kopula;
4. pravougaone zapremine n-kopule su nenegativne;
5. IBA atomi su upravo te zapremine.

Ovo daje dokaz nenegativnosti atoma za n>=2 i lambda u [0,1].

Binarna LHC nije asocijativna za 0<lambda<1. Za x=1/4, y=z=1/2,
defekt je lambda(1-lambda)/8. Direktna n-arna definicija nije iteracija binarne operacije.

## 4. Rekurzivni polinomi i granice

Implementacija u `granice.py` kodira sledece kandidate:

- Schweizer–Sklar: p <= 1/(n-1);
- Frank: s <= 1+r_n;
- Hamacher: h <= 1+r_(n+1).

Polinomi se rekurzivno definisu sa:

```text
Q_2(z)=1
Q_(k+1)(z) = [1-(k-1)z]Q_k(z) + z(1+z)Q'_k(z).
```

Koeficijenti, racunanje Sturmovog niza, brojanje korena i izolacioni intervali
koriste racionalnu aritmetiku (`Fraction`). Sturmov teorem u kodu proverava da je
u intervalu od nule do gornjeg kraja tacno jedan pozitivan koren, pa je izolovani
koren prvi pozitivan koren. Funkcija `koreni` ipak vraca float aproksimaciju; CSV
sa racionalnim krajevima intervala regenerise se komandom `python -m granice`.

Testovi u `tests/test_granice_intervali.py` nezavisno proveravaju racionalne krajeve intervala
i Sturm-ov broj prvih pozitivnih korena. Testovi u `tests/test_kod.py` dodatno proveravaju
znake diskretnih razlika blizu granice za konacan skup koraka h. To je verifikacija
racunarskog sertifikata korena, ali nije samo po sebi potpuni dokaz nuznog i dovoljnog
uslova za nenegativnost svih atoma.

## 5. Ostale familije

`granice.parametar` trenutno kodira:

- Dombi i Aczél–Alsina: granicni parametar 1;
- Sugeno–Weber: za n>=3 samo granicni slucaj proizvoda;
- Yager i Mayor–Torrens: za n=3 kod oznacava dokaz neophodnosti, dok je dovoljnost
  u docstring-u opisana kao numericki proveravana;
- osnova M–W: n=3 prag 1/2, n>=4 samo minimum.

Dok ne postoje potpuni pisani dokazi, ove stavke ne treba predstavljati kao potpune
karakterizacije. Potrebno je za svaku familiju navesti tacan opseg parametra, dokaz
neophodnosti, dokaz dovoljnosti i granicne slucajeve.

## 6. Mešavina proizvoda i Lukasijeviceve t-norme

Direktna konstrukcija

```text
P_t(x) = (1-t) product_i x_i + t max(0, sum_i x_i-(n-1))
```

nije n-kopula za n=3 i t>0; test `test_mesavina_p_w` sadrzi eksplicitan kontraprimer.
Ne mesati je sa LHC konstrukcijom (1-t)M+tΠ niti sa M-W mesavinom.

## 7. Odsecanje atoma

Za atome koji sumiraju na 1 definisimo negativnu masu

```text
N = sum_S max(-p_S,0).
```

Za odsecanje p'_S=max(p_S,0), zbir novih masa je 1+N. Za svaki Bulov izraz
koji odgovara izboru koeficijenata c_S u {0,1}, promena vrednosti je najvise N,
a jednakost se postize izborom skupa svih negativnih atoma. Posle normalizacije
p''_S=p'_S/(1+N), pozitivni atomi se smanjuju, a negativni uklanjaju; supremum
apsolutne promene nad svim takvim izborima je takodje N. U rukopisu treba navesti
da se maksimum uzima preko svih podskupova atoma (svih Bulovih formula u toj reprezentaciji).

## 8. Wine eksperimenti

Trenutno praceni fajl `experiments/wine/podele.csv` je legacy agregat za 40 ponovljenih
stratifikovanih holdout podela (semena 0–39), izracunat prethodnom verzijom fitovanja.
Novi `podele.py` cuva sirove metrike po seedu u tidy long-form CSV formatu, detalje po paru i trojci i metadata JSON.
Ponavljanja dele originalna opažanja i nisu nezavisni eksperimenti.

Deskriptivni MAE u procentnim poenima:

- parovi, pozitivna trening Spearman korelacija: Frank-korelacija 4.625898,
  Schweizer–Sklar-korelacija 4.670826, proizvod 6.164483;
- parovi, negativna korelacija: Frank-korelacija 4.715021,
  Schweizer–Sklar-korelacija 4.762802, proizvod 5.808738;
- trojke: empirijska ucestalost 3.743465, Frank-korelacija 4.118031,
  Frank-fit 4.128664, Schweizer–Sklar-korelacija 4.207875,
  Schweizer–Sklar-fit 4.195756, LHC-korelacija 4.440562, LHC-fit 4.387438,
  proizvod 5.205079.

Ovo su vec pohranjeni rezultati iz prethodne verzije optimizatora/kvadrature; nisu ponovo izracunati nakon izmena u ovoj grani i ne treba ih tretirati kao finalne rezultate ove verzije.
Za trojke se prosek tri parne Spearman korelacije koristi kao heuristika za jedan parametar,
a ne kao potpuna karakterizacija trodimenzionalne zavisnosti.

## 9. Poznati racunarski problemi

- `luk_min/prag_greska.py`: ispravljena je indeksna greska kada je prva tacka vec iznad
  tolerancije. `prag_sr` vraca status za prag van opsega i proverava monotonost uzorka;
  `prag_max` prvo proverava grub alpha-grid i primenjuje polovljenje samo kada je
  pronadjena monotonost na tom gridu. I dalje je rec o heuristici, ne globalnom sertifikatu.
- `najveca_masa` ostaje heuristicka lokalna pretraga; njena vrednost je pronadjena donja
  ocena maksimuma, ne sertifikovana gornja granica.
- `poredjenje.py`: integrali se sada racunaju simetrijski prilagodjenom Gauss-Legendre kvadraturom na trouglu, reda 1000; raniji CSV rezultati poređenja su legacy i moraju se regenerisati;
  potrebna je studija konvergencije na guscoj mrezi ili adaptivna kvadratura.
- `experiments/wine/run.py`: `best_parameter` sada koristi mrezu i refiniranje svakog pronadjenog
  lokalnog minimuma. Ovo je robusnije od jednog bounded poziva, ali nije sertifikovani globalni minimum.
- `experiments/wine/trojke.py`: poziv sa `return_details=True` cuva parametre, korelacioni status
  i MAE po trojci. `experiments/wine/podele.py` sada cuva sirove metrike po seedu, detalje
  po paru i po trojci, kao i metadata JSON sa verzijama, seed-ovima i Git commit SHA.
- `experiments/wine/podele.py`: ponovljeni holdout nije osnov za obican test znacajnosti;
  intervali pouzdanosti zahtevaju zaseban dizajn i bootstrap na nivou opažanja.

## 10. Status revizije

Ova grana sadrzi ispravku `prag_sr`, regression testove, CI workflow i dokumentaciju.
To nije tvrdnja da su svi eksperimenti ponovo izvrseni. Pre spajanja u main potrebno je:

1. uspesno pokrenuti ceo pytest paket u CI;
2. dopuniti potpune dokaze za svaku karakterizaciju parametarske granice;
3. uraditi studiju konvergencije kvadrature;
4. pokrenuti puni repeated-holdout eksperiment za svih 40 seed-ova na ovoj verziji i arhivirati sirove izlaze;
5. validirati metod na spoljnim skupovima podataka;
6. regenerisati `rezultati_poredjenja.csv` i sve finalne Wine CSV izlaze nakon promena kvadrature i optimizatora.