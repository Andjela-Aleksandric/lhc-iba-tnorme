# Sta je matematicki dokazano, a sta je provereno racunarski

Ovaj dokument razdvaja tri stvari koje ne treba mesati: matematicki dokaz, tacan racunarski sertifikat i numericki eksperiment. Cilj je da svaka tvrdnja bude predstavljena tacno onoliko jako koliko je zaista potkrepljena.

## 1. IBA atomi

Za dve marginalne verovatnoce \(x,y\in[0,1]\) i zajednicki presek \(q=T(x,y)\), cetiri atoma su

~~~
p11 = q
p10 = x - q
p01 = y - q
p00 = 1 - x - y + q.
~~~

Sva cetiri atoma su nenegativna ako i samo ako

~~~
max(0, x+y-1) <= T(x,y) <= min(x,y).
~~~

Ovo je neposredna ekvivalencija dobijena iz cetiri nejednakosti. Nije numericka aproksimacija.

## 2. Direktna n-arna LHC konstrukcija

Definisimo

~~~
H_lambda^(n)(x_1,...,x_n)
  = (1-lambda) min_i(x_i) + lambda product_i(x_i),
  0 <= lambda <= 1.
~~~

**Tvrdnja.** Za svaki \(n\geq2\) i \(\lambda\in[0,1]\), funkcija \(H_\lambda^{(n)}\) je n-kopula. Zato su sve njene pravougaone zapremine, odnosno svi IBA atomi, nenegativni.

**Dokaz.** Funkcija \(M_n(x)=\min_i x_i\) je komonotona n-kopula, a \(\Pi_n(x)=\prod_i x_i\) je kopula nezavisnosti. Konveksna kombinacija kopula je ponovo kopula, pa je \(H_\lambda^{(n)}=(1-\lambda)M_n+\lambda\Pi_n\) n-kopula. Po definiciji n-kopule, zapremina svakog pravougaonika \([a_1,b_1]\times\cdots\times[a_n,b_n]\), izracunata odgovarajucom alternirajucom sumom vrednosti kopule, nije negativna. IBA atomi su upravo takve zapremine za intervale \([0,x_i]\) ili \((x_i,1]\). Dakle, svaki atom je nenegativan. \(\square\)

Möbiusova inverzija daje i eksplicitnu formulu. Za skup indeksa \(S\subseteq\{1,\ldots,n\}\), uz konvencije \(\min\varnothing=1\) i \(\max\varnothing=0\),

~~~
p_S = (1-lambda) max(0, min_{i in S} x_i - max_{j not in S} x_j)
      + lambda product_{i in S} x_i product_{j not in S}(1-x_j).
~~~

Prvi sabirak je pravougaona zapremina komonotone kopule, a drugi je pravougaona zapremina kopule nezavisnosti. Oba su nenegativna, sto daje i direktan dokaz formule.

**Vazno razgranicenje.** Ovo je direktna n-arna definicija. Ona nije dobijena iteriranjem binarne LHC operacije. Binarna operacija
\(H_\lambda(x,y)=(1-\lambda)\min(x,y)+\lambda xy\)
nije asocijativna za \(0<\lambda<1\). Za \(x=1/4\) i \(y=z=1/2\), apsolutna razlika izmedju dva nacina zagradivanja iznosi
\(\lambda(1-\lambda)/8>0\).

## 3. Schweizer–Sklar granica: analiticki rezultat

Za \(p\ne0\), binarna Schweizer–Sklar t-norma je

~~~
T_p(x,y) = max(x^p + y^p - 1, 0)^(1/p).
~~~

Njena asocijativna n-arna iteracija je

~~~
T_p^(n)(x_1,...,x_n)
  = max(sum_i x_i^p - (n-1), 0)^(1/p).
~~~

Za \(p>0\), ovo je Archimedeova konstrukcija sa generatorom
\(g(x)=1-x^p\) i inverznim generatorom
\(\psi(t)=(1-t)_+^{1/p}\). N-arna Archimedeova konstrukcija je n-kopula tacno kada je generator n-monoton. Za \(a=1/p>0\), na intervalu \(0<t<1\) vazi

~~~
(-1)^k psi^(k)(t)
  = a(a-1)...(a-k+1) (1-t)^(a-k),   k >= 0.
~~~

Uslov n-monotonosti zahteva da su ove funkcije nenegativne do reda \(n-2\), a da je poslednja odgovarajuca funkcija opadajuca i konveksna. Za potencijalni generator \((1-t)_+^a\), konveksnost na poslednjem nivou, ukljucujuci prelaz u nulu u tacki \(t=1\), zahteva i daje \(a\geq n-1\). Dakle, za \(p>0\) uslov je \(p\leq1/(n-1)\).

Za \(p<0\), inverzni generator ima oblik
\(\psi(t)=(1+t)^{1/p}=(1+t)^{-b}\), \(b>0\). To je potpuno monotona funkcija, pa daje n-kopulu za svako n. Za \(p=0\) dobijamo proizvodnu kopulu kao granicni slucaj.

Prema tome, za celu Schweizer–Sklar familiju, ukljucujuci granicne slucajeve,

~~~
p <= 1/(n-1)
~~~

je analiticki uslov za n-kopulu i nenegativnost svih n-arnih atoma. Racunarski testovi u repozitorijumu sluze kao nezavisne regresione provere formule, ne kao zamena za ovaj dokaz.

## 4. Frank i Hamacher: sta sertifikat korena zaista potvrdjuje

Za Frankovu granicu kod se oslanja na rekurzivne polinome

~~~
Q_2(z) = 1
Q_(k+1)(z) = (1-(k-1)z) Q_k(z) + z(1+z) Q'_k(z).
~~~

Rekurzija se dobija diferenciranjem izraza
\(zQ_k(z)/(1+z)^k\). Modul granice.py racuna racionalne koeficijente, gradi Sturm-ov niz nad racionalnim brojevima i proverava da interval \((0,b)\) sadrzi tacno jedan pozitivan koren. Zato su izolacioni intervali za izracunate dimenzije tacni racunarski sertifikati, a ne samo decimalni aproksimati.

Za Hamacherovu familiju koristi se pomerena sekvenca korena. Medjutim, sam Sturm-ov sertifikat dokazuje samo lokaciju i redosled izolovanog korena za konkretan polinom. Ne dokazuje sam po sebi da je uslov \(s\leq1+r_n\), odnosno \(p\leq1+r_{n+1}\), nuzan i dovoljan uslov za n-monotonost odgovarajuceg generatora.

Zato se Frank i Hamacher granice u ovom repozitorijumu trenutno oznacavaju kao **kandidati sa tacno izolovanim korenom**, a ne kao potpuno dokazane karakterizacije. Za takvu tvrdnju potreban je jos kompletan izvod uslova n-monotonosti generatora, dokaz da su svi nizi uslovi zadovoljeni do iste granice i dokaz nuznosti izvan nje. Dok se taj izvod ne doda i nezavisno proveri, u radu ne treba koristiti formulaciju „dokazana nuzna i dovoljna granica” za ove dve familije.

Isti oprez vazi za Yager, Dombi, Aczél–Alsina, Sugeno–Weber, Mayor–Torrens i interpolacione osnove: numericki prag ili lokalni kontraprimer nije potpuna karakterizacija na kontinuiranom domenu. granice.parametar zato vraca eksplicitan status porekla svake vrednosti.

## 5. Fitovanje parametara: tacan minimum na konacnoj mrezi

Kontinuirani problem fitovanja uopsteno nije sertifikovan globalni optimizacioni problem. Jedan ili vise lokalnih minimuma mogu postojati, a ograniceni lokalni optimizator ne daje dokaz globalnosti.

Eksperimenti sada koriste deterministicku, unapred definisanu konacnu mrezu parametara. Za svaki fit se izracunava ciljna funkcija u svim tackama te mreze, a zatim se bira najmanja vrednost. Zato je rezultat **tacni globalni minimum na toj konacnoj mrezi**. U slucaju izjednacenja bira se najmanji parametar.

Mreza se sastoji od:
- 1025 ravnomerno rasporedjenih tacaka na celom dozvoljenom intervalu;
- dodatnih 1025 tacaka na preseku dozvoljenog intervala sa \([-4,4]\);
- uklanjanja duplikata.

Ovo ne dokazuje minimum na celom kontinuiranom intervalu. Da bi se utvrdila numericka stabilnost rezolucije, optimizer_convergence.py ponavlja fitovanje na ugnjezdenim mrezama od 257, 513 i 1025 tacaka po komponenti. Najbolja trening-greska ne sme da raste pri rafiniranju; cuvaju se i maksimalne promene parametara. Rezultati te provere su dijagnostika diskretizacije, a ne dokaz konvergencije ka kontinuiranom minimumu.

## 6. Repeated holdout: dizajn i granice tumacenja

Eksperiment koristi Wine skup sa 178 opservacija i 13 atributa. Za svaki seed radi se stratifikovana podela 70/30. Kvantili 25%, 50% i 75% racunaju se iskljucivo na trening delu; parametri se kalibrisu na trening podacima; MAE se meri na izdvojenom test delu u procentnim poenima.

Seed-ovi 0–39 daju 40 ponovljenih podela. Podeljeni skupovi se preklapaju i zato 40 rezultata nisu 40 nezavisnih eksperimenata. Srednje vrednosti, standardne devijacije i udeo pobeda po seed-u prikazuju se iskljucivo deskriptivno. Ne koristi se naivni t-test nad seed-ovima.

podele_metadata.json cuva:
- tacne seed-ove i protokol podele;
- SHA-256 otisak numerickih podataka i ciljnih oznaka Wine skupa;
- verzije Python-a i kljucnih biblioteka;
- Git commit SHA;
- definiciju kalibracije i rezoluciju mreze za fitovanje.

Time se moze proveriti da li je rezultat dobijen istim podacima, kodom, seed-ovima i parametrima okruzenja.

## 7. Sta se moze tvrditi u radu

Trenutno su dokazani:
1. ekvivalencija nenegativnosti dva IBA atoma i Frechet granica;
2. n-kopula i nenegativnost svih atoma direktne n-arne LHC konstrukcije;
3. neasocijativnost binarne LHC za unutrasnje vrednosti parametra;
4. Schweizer–Sklar granica \(p\leq1/(n-1)\), uz navedeni Archimedeov argument;
5. tacnost diskretnog izbora fit-parametra na deklarisanoj konacnoj mrezi.

Racunarski su sertifikovani:
1. izolacioni intervali i brojanje prvih pozitivnih korena kodiranih polinoma, za izracunate dimenzije;
2. regresione provere formula i svojstava na testnim tackama;
3. ponovljivost 40 stratifikovanih holdout podela kada se zavrsi puni workflow;
4. stabilnost izabranih fit-parametara pri rafiniranju deklarisane mreze, u meri koju pokazuju sacuvani rezultati.

Frank/Hamacher karakterizacije i pragovi ostalih familija ostaju van skupa potpunih teorema dok se ne dopune analitickim dokazima. To ogranicenje treba zadrzati i u prezentaciji i u abstract-u.
