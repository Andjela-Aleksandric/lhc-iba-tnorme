# Pregled matematickog i eksperimentalnog statusa

Ovaj pregled je napisan da se iz njega jasno vidi sta je dokazano, sta je racunarski sertifikovano, a sta je jos samo kandidat. Nije cilj da svaka numericka vrednost zvuci kao teorema, vec da se tacno zna koliko joj se moze verovati.

## Sta je analiticki potkrepljeno

- Za dva atributa, nenegativnost cetiri IBA atoma ekvivalentna je Frechet uslovu
  \(\max(0,x+y-1)\leq T(x,y)\leq\min(x,y)\).
- Direktna n-arna LHC konstrukcija je konveksna kombinacija komonotone i nezavisne n-kopule. Zato je n-kopula za svako \(n\geq2\) i \(\lambda\in[0,1]\), pa su svi njeni atomi nenegativni.
- Binarna LHC nije asocijativna za unutrasnje vrednosti parametra. Kontraprimer i tacan defekt su navedeni u docs/MATHEMATICAL_SCOPE.md.
- Schweizer–Sklar granica \(p\leq1/(n-1)\) obrazlozena je preko n-monotonosti Archimedeovog generatora.
- Frank i Hamacher granice izvedene su iz n-monotonosti njihovih generatora i interlacing svojstva Eulerijanskih polinoma. Za dimenzije koje se koriste u racunanju, prvi pozitivni koreni dodatno su izolovani Sturm-ovim postupkom nad racionalnim brojevima. Detaljan izvod je u docs/MATHEMATICAL_SCOPE.md.

## Sta racunarski sertifikujemo

U granice.py polinomi se racunaju sa racionalnim koeficijentima. Sturm-ov niz i evaluacija krajeva intervala rade se tacnom racionalnom aritmetikom. Za svaku izracunatu dimenziju testovi proveravaju da izolacioni interval ima trazene znake i da sadrzi tacno jedan pozitivan koren od nule do gornjeg kraja intervala.

Sturm-ov postupak potvrđuje lokaciju prvog pozitivnog korena kodiranog polinoma za izracunate dimenzije. Analiticki izvod u docs/MATHEMATICAL_SCOPE.md pokazuje kako se taj koren povezuje sa n-monotonoscu Frankovog i Hamacherovog generatora. Ostale familije su i dalje odvojene kao numericki kandidati gde potpuni dokaz nije dodat.

Funkcija granice.parametar vraca status porekla svake granice, tako da se analiticki rezultati ne mesaju sa numerickim kandidatima.

## UGCD operatori

Definicije svih 17 operatora nalaze se u ugcd.py; testovi koriste bas te implementacije.

- komutativnost: 17/17;
- asocijativnost: 6/17 — CC, CP, C, D, DP, DD;
- monotonost: 17/17;
- neutralni element 1: 4/17 — CC, CP, LHC, C;
- nenegativni binarni atomi: 3/17 — CP, LHC, C;
- svih pet uslova: 2/17 — CP, C.

Klasifikacija u tests/test_kod.py proverava se na konacnoj mrezi racionalnih tacaka. To je dobar regression test, ali nije samostalni dokaz univerzalnih svojstava na celom kvadratu. Za naucnu prezentaciju svojstva koja se tvrde opste moraju imati i analiticko obrazlozenje.

## Fitovanje i globalnost

Fitovanje parova i trojki vise ne koristi lokalni optimizator kao da je nasao globalni minimum. Sada se ciljna funkcija iscrpno evaluira na unapred deklarisanoj konacnoj mrezi:
- 1025 tacaka na celom dozvoljenom intervalu;
- dodatnih 1025 tacaka na preseku intervala sa \([-4,4]\);
- duplikati se uklanjaju, a pri izjednacenju bira se najmanji parametar.

Prema tome, minimum je tacan globalni minimum na toj konacnoj mrezi. To nije dokaz globalnog minimuma na neprekidnom intervalu.

Skripta experiments/wine/optimizer_convergence.py ponavlja fitovanje na ugnjezdenim mrezama 257, 513 i 1025. Proverava da najbolja trening-greska ne raste pri rafiniranju i belezi maksimalnu promenu parametara. Ova provera pokazuje osetljivost na rezoluciju mreze; ne sme se opisivati kao dokaz konvergencije ka kontinuiranom optimumu.

## Wine protokol

- Skup: sklearn.datasets.load_wine, 178 opservacija i 13 numerickih atributa.
- Podela: stratifikovani train/test, 70/30, seed-ovi 0–39.
- Pragovi atributa: kvantili 25%, 50% i 75% izracunati samo na trening delu.
- Kalibracija: trening Spearman korelacija ili fitovanje preseka na trening delu.
- Evaluacija: MAE na test delu, iskazan u procentnim poenima.
- Rezultati po seed-u, paru i trojci cuvaju se odvojeno od agregata.

Ponovljene podele dele originalna opazanja. Zbog toga 40 seed-ova nisu 40 nezavisnih eksperimenata. Rezultati se prikazuju deskriptivno; ne koristi se naivni t-test nad seed-ovima.

podele_metadata.json sadrzi seed-ove, protokol podele, SHA-256 otisak podataka i ciljnih oznaka, verzije biblioteka, Git commit SHA i opis kalibracije i mreze za fitovanje.

## Status punog ponovljenog eksperimenta

Puni workflow je podesen za 40 seed-ova i cuva:
- agregatne rezultate;
- sirove rezultate po seedu i modelu u tidy CSV formatu;
- detalje po paru i trojci;
- metadata sa otiskom podataka i commit SHA.

Puni eksperiment se pokrece iz GitHub Actions na push-u ove grane. Dok se workflow ne zavrsi uspesno i dok se artefakti ne pregledaju, rezultati stare podele.csv tabele ostaju legacy i ne treba ih predstavljati kao rezultate nove verzije.

## Pre slanja profesoru

Za matematicki korektnu verziju rada trenutno je bezbedno isticati:
1. direktnu n-arnu LHC konstrukciju i dokaz nenegativnosti atoma;
2. neasocijativnost binarne LHC i razliku izmedju binarne i direktne n-arne definicije;
3. Schweizer–Sklar granicu uz analiticki dokaz;
4. analiticki izvedene Frank/Hamacher granice, uz tacno izolovane korene za dimenzije obuhvacene racunarskom tabelom;
5. Wine rezultate tek nakon uspesnog 40-seed workflow-a i provere artefakata;
6. fit-parametre kao minimizatore na deklarisanoj konacnoj mrezi, uz izvestaj o osetljivosti rezolucije.

Ovo je konzervativniji opseg tvrdnji, ali je naucno odbranjiv i ne obecava vise nego sto je zaista provereno.
