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

## 4. Frank i Hamacher granice: analiticki izvod

Granice Frankove i Hamacherove familije mogu se izvesti iz n-monotonosti njihovih Archimedeovih generatora. Zajednicka polinomska sekvenca u kodu nije slucajna: ona je transformisana sekvenca Eulerijanskih polinoma.

Neka su \(A_m(x)\) Eulerijanski polinomi, definisani rekurzijom

~~~
A_1(x) = 1
A_(m+1)(x) = (1+m*x) A_m(x) + x(1-x) A'_m(x).
~~~

Vazi \(Q_n(z)=A_{n-1}(-z)\), uz \(Q_1=Q_2=1\). Zamenom \(x=-z\) dobija se upravo rekurzija implementirana u granice.py:

~~~
Q_(k+1)(z) = (1-(k-1)z) Q_k(z) + z(1+z) Q'_k(z).
~~~

Eulerijanski polinomi imaju jednostavne negativne nule koje se strogo preplicu izmedju uzastopnih stepena. To se moze videti indukcijom. Pretpostavimo da su nule \(A_m\) jednostavne i poredjane kao \(\alpha_1<\cdots<\alpha_{m-1}<0\). U svakoj od njih rekurzija daje
\(A_{m+1}(\alpha_i)=\alpha_i(1-\alpha_i)A'_m(\alpha_i)\).
Faktor \(\alpha_i(1-\alpha_i)\) je negativan, a znak izvoda se smenjuje izmedju uzastopnih prostih nula. Zato se znakovi vrednosti \(A_{m+1}(\alpha_i)\) smenjuju. Pored toga, \(A_{m+1}(0)=1>0\), a vodeci clan je \(x^m\), pa znak na \(-\infty\) suprotstavljen znaku u prvoj nuli. Te promene znaka daju po jednu nulu levo od \(\alpha_1\), izmedju svaka dva susedna \(\alpha_i\), i izmedju \(\alpha_{m-1}\) i nule. To je ukupno m nula, koliko je stepen polinoma \(A_{m+1}\), pa su sve proste i negativne. Time se dobija interlacing, a za transformisane polinome \(Q_n(z)=A_{n-1}(-z)\) sledi da najmanja pozitivna nula \(r_n\) strogo opada sa n.

### Frankova familija

Za \(s>0\), inverzni Archimedeov generator Frankove familije moze se zapisati kao

~~~
psi_s(t) = log(1 + (s-1) exp(-t)) / log(s).
~~~

Za \(0<s<1\), razvojem logaritma dobijamo

~~~
psi_s(t) = sum_(m>=1) ((1-s)^m / (m*(-log(s)))) exp(-m*t).
~~~

To je pozitivna mesavina eksponencijalnih funkcija, pa je generator potpuno monoton. Slucaj \(s=1\) je granicni slucaj proizvoda.

Za \(s>1\), stavimo \(z=(s-1)e^{-t}\) i oznacimo \(D=z\,d/dz\). Direktnim diferenciranjem sledi

~~~
(-1)^k psi_s^(k)(t) = z Q_k(z) / ((1+z)^k log(s)).
~~~

N-arna Archimedeova konstrukcija je n-kopula ako i samo ako je generator n-monoton. Za glatki generator to znaci da je \((-1)^k\psi^{(k)}(t)\geq0\) za \(k=0,\ldots,n-2\), a da je \((-1)^{n-2}\psi^{(n-2)}\) neopadajuca? Ne — ona mora biti neopadajuca u smeru opadanja, odnosno ne-rastuca, i konveksna. U glatkom slucaju to daje i potrebne znakove izvoda reda \(n-1\) i \(n\). Kako su najmanje pozitivne nule \(r_k\) strogo opadajuce, svi polinomi \(Q_k\), \(k\\leq n\), ostaju nenegativni na intervalu \(0\\leq z\\leq r_n\). Ako je \(s-1\\leq r_n\), onda je \(z\\leq r_n\) za svaki \(t\\geq0\), pa su svi potrebni izvodi odgovarajuceg znaka. Obrnuto, ako je \(s-1>r_n\), interval vrednosti z sadrzi tacke neposredno iza jednostavne prve nule \(r_n\), gde je \(Q_n(z)<0\); uslov n-monotonosti tada pada.

Prema tome, za \(n\\geq3\),

~~~
s <= 1 + r_n
~~~

je nuzan i dovoljan uslov za n-monotonost Frankovog generatora, odnosno za n-kopulu dobijenu iteracijom Frankove t-norme.

### Hamacherova familija

Za parametar \(p>0\), inverzni generator Hamacherove familije je

~~~
psi_p(t) = p / (exp(t) + p - 1).
~~~

Ako je \(0<p<1\), mozemo ga razviti u red

~~~
psi_p(t) = p * sum_(m>=1) (1-p)^(m-1) exp(-m*t).
~~~

To je pozitivna mesavina eksponencijalnih funkcija, pa je potpuno monoton. Za \(p=1\) dobijamo proizvod. Za \(p=0\), granicni Hamacherov proizvod ima inverzni generator \(1/(1+t)\), koji je takodje potpuno monoton.

Za \(p>1\), stavimo \(z=(p-1)e^{-t}\). Tada je
\(\psi_p(t)=\\frac{p}{p-1}\\frac{z}{1+z}\). Posto je
\(z/(1+z)=D\\log(1+z)\), diferenciranjem dobijamo

~~~
(-1)^k psi_p^(k)(t)
  = (p/(p-1)) * z Q_(k+1)(z) / (1+z)^(k+1).
~~~

N-monotonost zato zahteva da \(Q_{k+1}(z)\) bude nenegativan za sve potrebne redove \(k\\leq n\). Zbog strogog opadanja prvih pozitivnih nula, to je ekvivalentno uslovu \(z\\leq r_{n+1}\) na celom domenu \(t\\geq0\), odnosno \(p-1\\leq r_{n+1}\). Ako je \(p-1>r_{n+1}\), polinom \(Q_{n+1}\) menja znak neposredno posle svoje prve jednostavne nule, pa n-monotonost nije zadovoljena.

Dakle, za \(n\\geq2\),

~~~
p <= 1 + r_(n+1)
~~~

je nuzan i dovoljan uslov za n-monotonost Hamacherovog generatora i n-kopulu dobijenu iteracijom Hamacherove t-norme.

### Sta kod tacno sertifikuje

Analiticki dokaz koristi svojstvo Eulerijanskih polinoma i interlacing njihovih nula. Kod ne pokusava da zameni taj dokaz numerickom pretragom: Sturm-ov niz nad racionalnim brojevima daje tacne izolacione intervale za \(r_n\) u dimenzijama koje su potrebne u eksperimentima (trenutno \(n=3,\ldots,13\)). Time su decimalne granice koje se koriste u racunanju povezane sa tacno izolovanim korenima.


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

Frank i Hamacher granice sada imaju analiticki izvod preko n-monotonosti generatora i interlacing svojstva Eulerijanskih polinoma; Sturm-ovi intervali daju tacne racunarske vrednosti korena za dimenzije izracunate u tabeli. Pragovi Yager, Dombi, Aczél–Alsina, Sugeno–Weber, Mayor–Torrens i interpolacionih osnova ostaju kandidati tamo gde nije dodat potpun dokaz. To razgranicenje treba zadrzati i u prezentaciji i u abstract-u.
