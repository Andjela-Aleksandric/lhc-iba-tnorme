# Definicije, tvrdnje i dokazi

Za svaku tvrdnju piše da li je dokazana, da li je proverena računom ili je izmerena na podacima.

## 1. Definicije

**Osnovne t-norme.** $M(x,y)=\min(x,y)$, $\Pi(x,y)=xy$, $W(x,y)=\max(0,x+y-1)$, a $T_D(x,y)$ je $\min(x,y)$ ako je $\max(x,y)=1$, inače 0.

**Atomi.** Neka je $T_K(x)$ vrednost operatora na atributima iz skupa $K\subseteq\{1,\dots,n\}$, uz $T_\varnothing=1$ i $T_{\{i\}}=x_i$. Atom sa skupom potvrđenih atributa $S$ je

$$p_S(x)=\sum_{K\supseteq S}(-1)^{|K\setminus S|}\,T_K(x).$$

Broj negacija u atomu je $k=n-|S|$. Atom sa $S=\varnothing$ zove se prazan atom i označava se sa $E_n$.

**Dopustivost.** Operator je dopustiv za $n$ atributa ako je $p_S(x)\ge0$ za svako $S$ i svako $x\in[0,1]^n$.

**Uslovi za dva atributa.** t1 komutativnost, t2 asocijativnost, t3 monotonost, t4 neutralni element $T(x,1)=x$, t5 dopustivost za $n=2$. Iz definicije atoma neposredno sledi da je t5 ekvivalentno sa $W\le T\le M$.

**Konjunktivnost.** $\alpha(T)=2-3\iint T$. Zato je $\alpha(M)=1$, $\alpha(\Pi)=5/4$, $\alpha(W)=3/2$ i $\alpha(T_D)=2$.

**Generator.** Neprekidna Arhimedova t-norma je $T(x_1,\dots,x_n)=\psi(\varphi(x_1)+\dots+\varphi(x_n))$, gde je $\psi$ inverz aditivnog generatora $\varphi$ i $\psi(0)=1$.

## 2. Pomoćne tvrdnje

**Lema 1 (dodavanje jedinica).** Ako je operator sa neutralnim elementom dopustiv za $n$ atributa, dopustiv je i za svako $m<n$.

*Dokaz.* Stavimo $x_{m+1}=\dots=x_n=1$. Atomi u kojima je neki od tih atributa negiran jednaki su nuli, a ostali su tačno atomi od $m$ atributa. $\square$

Zato je za dokaz nedopustivosti za $n$ dovoljna jedna tačka sa negativnim atomom za neko $m\le n$.

**Lema 2 (atom preko generatora).** Neka je $u=\sum_{i\in S}\varphi(x_i)$ i $t_j=\varphi(x_j)$ za $j\notin S$. Tada je

$$p_S=\sum_{A\subseteq S^c}(-1)^{|A|}\,\psi\Big(u+\sum_{j\in A}t_j\Big).$$

Za $S\ne\varnothing$ broj $u\ge0$ je proizvoljan, a za $S=\varnothing$ je $u=0$.

**Lema 3 (mali koraci).** Ako je $\psi$ glatka u okolini nule zdesna, onda za $x_i=\psi(t)$ i $t\to0$ važi $E_m=(-1)^m\psi^{(m)}(0)\,t^m+o(t^m)$. Zato je $(-1)^m\psi^{(m)}(0)<0$ dovoljno za negativan prazan atom od $m$ atributa.

**Lema 4 (dovoljan uslov).** Ako je $T$ $n$-kopula, dopustiv je za $n$ atributa, jer je svaki atom zapremina kvadra čije su strane $[0,x_i]$ ili $[x_i,1]$. Arhimedova t-norma je $n$-kopula ako i samo ako je $\psi$ $n$-monotona (McNeil i Nešlehová, 2009, teorema 2.2).

**Napomena: obrnuto ne važi.** Za $n\ge3$ dopustivost je slabiji uslov od uslova $n$-kopule, jer traži nenegativnu zapreminu samo za kvadre iz leme 4. Za $n=3$ su mešavina $\frac12M+\frac12W$, Major-Torens sa $\lambda=\frac23$ i Jager sa $\lambda=2$ dopustivi, a nisu 3-kopule. Primer za mešavinu: na kvadru $[0{,}84,0{,}90]\times[0{,}66,0{,}72]\times[0{,}44,0{,}50]$ zapremina za $M$ je 0, a za $W$ je $-0{,}06$. Zato potrebni uslovi u odeljku 3 ne slede iz teoreme o $n$-kopulama, nego se dokazuju posebno.

## 3. Glavna teorema: tačne granice za osam familija

Neka je $r_n$ najmanji pozitivan koren polinoma $Q_n$, gde je

$$Q_2=1,\qquad Q_{k+1}(z)=(1-(k-1)z)\,Q_k(z)+z(1+z)\,Q_k'(z).$$

Uz Ojlerove polinome $A_m$ važi $Q_n(z)=A_{n-1}(-z)$. Vrednosti su $r_3=1$, $r_4=2-\sqrt3$, $r_5=5-2\sqrt6$.

**Teorema.** Operator iz date familije dopustiv je za $n$ atributa ako i samo ako parametar ispunjava uslov iz tabele.

| Familija | $n=2$ | $n=3$ | $n\ge4$ |
|:--|:--|:--|:--|
| Švajcer-Sklar | $p\le1$ | $p\le\frac12$ | $p\le\frac1{n-1}$ |
| Frank | svako $s$ | $s\le2$ | $s\le1+r_n$ |
| Hamaher | $p\le2$ | $p\le1+r_4\approx1{,}2679$ | $p\le1+r_{n+1}$ |
| Acel-Alsina | $\lambda\ge1$ | $\lambda\ge1$ | $\lambda\ge1$ |
| Dombi | $\lambda\ge1$ | $\lambda\ge1$ | $\lambda\ge1$ |
| Sugeno-Veber | $\lambda\ge0$ | samo $\lambda=\infty$, to jest $\Pi$ | samo $\Pi$ |
| Jager | $\lambda\ge1$ | $\lambda\ge\ln2/\ln\frac32\approx1{,}7095$ | samo $\lambda=\infty$, to jest $M$ |
| Major-Torens | svako $\lambda$ | $\lambda\le\frac23$ | samo $\lambda=0$, to jest $M$ |

**Direktne mešavine.**

| Mešavina | $n=2$ | $n=3$ | $n\ge4$ |
|:--|:--|:--|:--|
| $(1-\lambda)M+\lambda\Pi$ (LHC) | svako $\lambda\in[0,1]$ | svako $\lambda$ | svako $\lambda$ |
| $(1-t)M+tW$ | svako $t\in[0,1]$ | $t\le\frac12$ | samo $t=0$ |
| $(1-\mu)\Pi+\mu W$ | svako $\mu\in[0,1]$ | samo $\mu=0$ | samo $\mu=0$ |
| $(1-\nu)W+\nu T_D$ | samo $\nu=0$ | nijedno | nijedno |

**Posledica.** Sve t-norme iz osam familija koje su dopustive za svako $n$ imaju $\alpha\le5/4$. Iznad konjunktivnosti proizvoda dopustivost za svako $n$ ne postoji ni u jednoj od njih.

### 3.1 LHC

$M_n$ i $\Pi_n$ su $n$-kopule, pa je to i njihova konveksna kombinacija. Zatvoreni oblik atoma, uz $\min\varnothing=1$ i $\max\varnothing=0$, jeste

$$p_S=(1-\lambda)\max\Big(0,\min_{i\in S}x_i-\max_{j\notin S}x_j\Big)+\lambda\prod_{i\in S}x_i\prod_{j\notin S}(1-x_j).$$

Oba sabirka su nenegativna. $\square$

To je direktna $n$-arna definicija, a ne ponavljanje binarne operacije. Binarni LHC nije asocijativan za $0<\lambda<1$: za $x=\frac14$, $y=z=\frac12$ dva načina zagrađivanja razlikuju se za $\lambda(1-\lambda)/8$. Numerički je najveći defekt na $[0,1]^3$ oko 0,0490, za $\lambda\approx0{,}44$.

### 3.2 Švajcer-Sklar

*Dovoljno.* Za $p\le0$ generator $\psi(t)=(1-pt)^{1/p}$ (za $p=0$ je $e^{-t}$) potpuno je monoton. Za $p>0$ je $\psi(t)=(1-pt)_+^a$, $a=1/p$, i $n$-monoton je za $a\ge n-1$.

*Potrebno.* Neka je $p>\frac1{n-1}$ i neka je $m\le n$ najmanji broj sa $p>\frac1{m-1}$. Tada je $a<m-1$ i, za $m\ge3$, $a\ge m-2$.

- Ako je $m=2$ ili $a>m-2$, znak $(-1)^m\psi^{(m)}(0)$ jednak je znaku $a(a-1)\cdots(a-m+1)$. Samo je poslednji činilac negativan, pa tvrdnja sledi iz leme 3.
- Ako je $a=m-2$, $\psi$ je do prekida polinom stepena $m-2$ i njegova $m$-ta razlika je nula. Zato od $E_m$ ostaje samo odsečeni član. U skaliranoj promenljivoj $t'=pt\in(\frac1m,\frac1{m-1}]$ dobija se $E_m=-(mt'-1)^{m-2}<0$. $\square$

### 3.3 Frank i Hamaher

*Koreni.* Ojlerovi polinomi imaju proste negativne korene, a koreni uzastopnih polinoma strogo se prepliću. Zato je $r_3>r_4>\cdots$ i drugi koren od $Q_n$ veći je od $r_{n-1}$. Sledi $Q_n\ge0$ na $[0,r_n]$ i $Q_n<0$ na $(r_n,r_{n-1}]$, uz $r_2=\infty$. (Za $n=3$ je $Q_3=1-z$.)

*Izvodi.* Za Franka sa $s>1$ i $z=(s-1)e^{-t}$ važi, za $k\ge1$,

$$(-1)^k\psi^{(k)}(t)=\frac{z\,Q_k(z)}{(1+z)^k\ln s},\qquad Q_1=1.$$

Za Hamahera sa $p>1$ i $z=(p-1)e^{-t}$ je

$$(-1)^k\psi^{(k)}(t)=\frac{p}{p-1}\cdot\frac{z\,Q_{k+1}(z)}{(1+z)^{k+1}}.$$

*Dovoljno.* Za $s\le1$, odnosno $p\le1$, generator je mešavina funkcija $e^{-mt}$ sa nenegativnim težinama ili granični slučaj takvih mešavina, pa je potpuno monoton. Za $1<s\le1+r_n$ važi $z\le r_n\le r_k$ za svako $k\le n$, pa su svi izvodi do reda $n$ traženog znaka i $\psi$ je $n$-monotona. Isto važi za Hamahera sa $r_{n+1}$.

*Potrebno.* Neka je $s>1+r_n$ i neka je $m\le n$ najmanji broj sa $s-1>r_m$. Tada je $r_m<s-1\le r_{m-1}$, pa je $Q_m(s-1)<0$ i $(-1)^m\psi^{(m)}(0)<0$. Tvrdnja sledi iz leme 3. Za Hamahera se isti argument primenjuje na $Q_{m+1}$. $\square$

### 3.4 Acel-Alsina i Dombi

Neka je $\beta=1/\lambda$. Generatori su $\psi(t)=e^{-t^\beta}$ i $\psi(t)=1/(1+t^\beta)$.

*Dovoljno.* Za $\beta\le1$ funkcija $t^\beta$ je Bernštajnova, a $e^{-x}$ i $1/(1+x)$ su potpuno monotone. Zato je $\psi$ potpuno monotona i t-norma je $n$-kopula za svako $n$.

*Potrebno.* Za $\beta>1$ i $m=2$ je $E_2=1-2\psi(t)+\psi(2t)=(2-2^\beta)t^\beta+o(t^\beta)<0$ za malo $t$. Parametar $\lambda=0$ daje $T_D<W$. $\square$

### 3.5 Sugeno-Veber

*$n=2$.* Gde su obe vrednosti pozitivne važi $T-W=\lambda(1-x)(1-y)/(1+\lambda)$, pa je $T\ge W$ ako i samo ako je $\lambda\ge0$. Uslov $T\le M$ važi jer je $T$ t-norma.

*$n\ge3$.* Za $\lambda=0$ je $T=W$, a to je Švajcer-Sklar sa $p=1$, koji nije dopustiv za $n=3$. Neka je $0<\lambda<\infty$ i $c=1+\lambda$. Stavimo $x_i=(ca_i-1)/\lambda$, gde je $a_1=a_2=a$ i $a_3=1/(ca)$, uz $1/c<a<1$ i $a^2\ge1/c$. Tada je $T(x_1,x_3)=T(x_2,x_3)=0$, pa je

$$E_3=-\frac{c}{\lambda}(1-a)\Big(a+\frac1{ca}-1\Big).$$

Kada je $1-a<\frac1c$, izraz u zagradi je pozitivan jer je $\frac1{ca}>\frac1c>1-a$. Za $a$ dovoljno blizu 1 ispunjena su oba uslova, pa je $E_3<0$. Granični član $\lambda=\infty$ je $\Pi$. $\square$

### 3.6 Jager

Neka je $\beta=1/\lambda$, pa je $\psi(t)=(1-t^\beta)_+$ i $g(t)=1-\psi(t)=\min(t,1)^\beta$.

*$n=2$.* Za $\beta\le1$ funkcija $g$ je subaditivna, pa je $E_2=g(t_1)+g(t_2)-g(t_1+t_2)\ge0$. Za $\beta>1$ je $E_2<0$ za malo $t_1=t_2$.

*$n=3$.* Prema prethodnom mora biti $\beta\le1$. Tada je $\psi$ konveksna, pa su atomi sa jednom i dve negacije nenegativni. Za prazan atom je

$$E_3=\sum_i g(t_i)-\sum_{i<j}g(t_i+t_j)+g(t_1+t_2+t_3).$$

*Potrebno.* Za $t_1=t_2=t_3=\frac12$ je $E_3=3\cdot2^{-\beta}-2$, što je nenegativno ako i samo ako je $\beta\le\log_2\frac32$.

*Dovoljno.* Neka je $\beta\le\log_2\frac32$.

- Ako je neko $t_i\ge1$, $E_3$ se svodi na $g(t_j)+g(t_k)-g(t_j+t_k)\ge0$.
- Ako je $t_1+t_2+t_3\le1$, $E_3$ je treća razlika funkcije $t^\beta$. Ona je nenegativna jer je treći izvod te funkcije nenegativan.
- Inače, neka su svi $t_i<1$ i zbir veći od 1. Prema broju parova sa zbirom manjim od 1:
  - *Nijedan.* $E_3=\sum t_i^\beta-2$ je konkavna funkcija na poliedru $t_i+t_j\ge1$, $0\le t_i\le1$, pa je najmanja u temenu. U temenu $(\frac12,\frac12,\frac12)$ vrednost je $3\cdot2^{-\beta}-2\ge0$, a u ostalim temenima je 0 ili 1.
  - *Jedan*, $t_1+t_2<1$, $t_1\le t_2$. $E_3$ raste po $t_3$ i po $t_2$, pa je najmanja za $t_3=1-t_1$ i $t_2=t_1=t$. Dobija se $h(t)=(2-2^\beta)t^\beta+(1-t)^\beta-1$ na $[0,\frac12]$. Funkcija $h$ je konkavna, $h(0)=0$ i $h(\frac12)=3\cdot2^{-\beta}-2\ge0$, pa je $h\ge0$.
  - *Dva*, $t_1+t_2<1$ i $t_1+t_3<1$. $E_3=t_1^\beta+\phi(t_2)+\phi(t_3)$, gde je $\phi(x)=x^\beta-(t_1+x)^\beta$ rastuća i konkavna. Najmanja vrednost je za $t_2+t_3=1$, na kraju intervala $t_2=t_1$, i opet je jednaka $h(t_1)\ge0$.
  - *Sva tri.* $E_3=1+F(t)$, gde je $F(t)=\sum t_i^\beta-\sum(t_i+t_j)^\beta$ homogena stepena $\beta$. Ako je $F\ge0$, tvrdnja važi. Ako je $F<0$, $E_3$ opada duž poluprave iz nule, pa je najmanja kada zbir nekog para dostigne 1. To je granica prethodnog slučaja. $\square$

*$n\ge4$.* Neka je $\beta\le1$, $S=\{1\}$, $u=1-2t$ i tri negirana atributa sa $t_j=t$. Tada je

$$p_S=\psi(1-2t)-3\psi(1-t)=2\beta t-3\beta t+o(t)<0$$

za malo $t$. Ostali atributi se postave na 1. Zato nijedno konačno $\lambda$ nije dopustivo. $\square$

### 3.7 Mešavina $(1-t)M+tW$

Neka je $\tau_i=1-x_i$. Za $n=3$ prazan atom je $(1-t)\min_i\tau_i+t\,E^W$, a atomi sa jednom i dve negacije nenegativni su i za $M$ i za $W$.

*Tvrdnja: $E^W\ge-\min_i\tau_i$.* Zbir $\tau_1+\tau_2+\tau_3\le1$ daje $E^W=0$. Inače, za broj parova sa zbirom manjim od 1:

- nijedan: $E^W=\sum\tau_i-2$, a $E^W+\tau_1=(\tau_1+\tau_2)+(\tau_1+\tau_3)-2\ge0$, i isto za ostale,
- jedan, $\tau_1+\tau_2<1$: $E^W=\tau_3-1\ge-\min(\tau_1,\tau_2)$, a iz $2\tau_3\ge2-(\tau_1+\tau_2)>1$ sledi $\tau_3-1\ge-\tau_3$,
- dva, $\tau_1+\tau_2<1$ i $\tau_1+\tau_3<1$: $E^W=-\tau_1$, a $\tau_1$ je najmanji,
- sva tri: $E^W=1-\sum\tau_i\ge-\min_i\tau_i$, jer je zbir dva najveća manji od 1.

Zato je prazan atom najmanje $(1-2t)\min_i\tau_i\ge0$ za $t\le\frac12$. Za $x=(\frac12,\frac12,\frac12)$ jednak je tačno $\frac12-t$, pa je uslov i potreban. Za $n\ge4$ uzmemo $x_1=\dots=x_4=\frac23$, ostale atribute 1 i $S=\{1,5,\dots,n\}$. Atom za $M$ je 0, a za $W$ je $\frac23-3\cdot\frac13=-\frac13$, pa je ukupno $-t/3$. $\square$

### 3.8 Major-Torens

Familija je $W$ skaliran na $[0,\lambda]^2$, a van toga $M$.

*$n=3$.* Ako su sve tri vrednosti najviše $\lambda$, $x_i=\lambda y_i$, prazan atom je $1-\lambda+\lambda E^W(y)$. Najmanja vrednost $E^W$ je $-\frac12$: prema 3.7 važi $E^W\ge-\min\tau_i$ i $E^W\ge\sum\tau_i-2$ kada nijedan par nema zbir manji od 1, a u ostalim slučajevima je $E^W\ge-\frac12$. Dostiže se za $y=(\frac12,\frac12,\frac12)$. Zato je uslov $1-\frac32\lambda\ge0$. Ako je bar jedna vrednost veća od $\lambda$, na primer $x_3$, preseci sa $x_3$ računaju se kao minimum. Tada je prazan atom $1-x_3$, a atom $\{3\}$ je $x_3-x_1-x_2+T(x_1,x_2)\ge\lambda-x_1-x_2+T(x_1,x_2)\ge0$. Ostali atomi su nenegativni jer je $T\le M$ i $W$ je 2-kopula.

*$n\ge4$.* Za $x_1=\dots=x_4=\frac23\lambda$ i ostale jednake 1 atom $S=\{1,5,\dots,n\}$ je $-\lambda/3<0$ za svako $\lambda>0$. $\square$

### 3.9 Mešavine $\Pi$ i $W$, $W$ i $T_D$

Za $n=3$ i $\mu>0$ neka je $\tau_2+\tau_3\ge1$ i $\tau_1<\min(1-\tau_2,1-\tau_3)$. Tada je $E_3=\tau_1\big((1-\mu)\tau_2\tau_3-\mu\big)$. Za $\tau_3=1-\tau_2$ i $\tau_2$ dovoljno blizu 1 je $(1-\mu)\tau_2\tau_3<\mu$, pa je $E_3<0$. Za $n>3$ važi lema 1.

Za $\nu>0$ mešavina $W$ i $T_D$ manja je od $W$ u svakoj unutrašnjoj tački gde je $W>0$, pa nije dopustiva ni za $n=2$. Za $\nu=0$ je $W$, koji nije dopustiv za $n\ge3$. $\square$

## 4. Operatori gradirane logike (17 UGCD operatora)

| Uslov | Broj | Operatori |
|:--|:--|:--|
| t1 | 17 | svi |
| t2 | 6 | CC, CP, C, D, DP, DD |
| t3 | 17 | svi |
| t4 | 3 | CP, LHC, C |
| t5 | 3 | CP, LHC, C |
| svih pet | 2 | CP, C |

Za CC se koristi Dujmovićeva drastična konjunkcija $\lfloor xy\rfloor$, koja je 1 samo za $x=y=1$. Ako se umesto nje uzme drastična t-norma $T_D$, CC ispunjava i t4, pa je broj operatora u t4 jednak 4. Ostali redovi se ne menjaju.

**Dokazi važe za cele klase, ne samo za izabrane parametre.**

- *Sredine* (HC, TC, SC, A, SD, TD, HD). Za $x\ne y$ iz $(0,1)$ sredina je strogo između $\min$ i $\max$. Zato je $p_{10}$ ili $p_{01}$ negativno van dijagonale, pa t5 ne važi, i $T(x,1)>x$, pa t4 ne važi. Strogo rastuća idempotentna operacija nije asocijativna: iz $F(F(x,x),y)=F(x,F(x,y))$ sledilo bi $F(x,y)=F(x,F(x,y))$, odnosno $y=F(x,y)$. Isto važi za svaku stepenu sredinu sa konačnim eksponentom.
- *Disjunktivni operatori* (D, LHD, DP, HHD, DD). Svi su najmanje $\max(x,y)$ i $T(x,1)=1$, pa ne važe t4 i t5.
- *HHC*, $(xy)^c$, za svako $c>1$: $T(x,1)=x^c<x$, a za $x=y=1-\varepsilon$ je $T=1-2c\varepsilon+o(\varepsilon)<W$. Asocijativnost ne važi jer se eksponenti uz $x$ i $z$ razlikuju ($c^2$ i $c$). Isto važi za dual.
- *LHC* za svako $0<\lambda<1$: t2 ne važi prema 3.1, a ostalo sledi iz $W\le\Pi\le T\le M$.
- *CC*: za $x=y=0{,}9$ je $T=0<W=0{,}8$.

Prema lemi 1 operatori koji ne ispunjavaju t5 uz t4 nisu dopustivi ni za $n>2$. Za operatore bez t4 atomi za $n>2$ sadrže binarne atome kao zbirove, pa bi nenegativnost za $n$ povlačila nenegativnost za 2. Dopustivi za svako $n$ su samo C, CP i direktni LHC.

## 5. Veza sa podacima

**Dokazano.** Za binarnu kopulu je $\rho_S=12\iint C-3$, pa je $\alpha=(5-\rho_S)/4$. Za LHC sledi $\lambda=1-\rho_S$ za $\rho_S\ge0$. Za $\rho_S<0$ mešavina $(1-\mu)\Pi+\mu W$ ima $\mu=-\rho_S$. Zajedno daju linearni model za svako $\rho_S\in[-1,1]$:

$$T=(1-|\rho_S|)\,\Pi+|\rho_S|\cdot\begin{cases}M,&\rho_S\ge0\\ W,&\rho_S<0.\end{cases}$$

Za $\rho_S<0$ ovaj zapis je dopustiv samo za dva atributa (odeljak 3.9). Oblik za svako $n$ je u 5.1.

### 5.1 Različita zavisnost za svaki par atributa

Familije iz odeljka 3 i LHC imaju jedan parametar, pa su svi parovi jednako zavisni. Sledeći $n$-arni operator prima zaseban Spirmanov koeficijent $\rho_{ij}$ za svaki par.

**Definicija (blok-model).** Neka je $\pi$ podela skupa $\{1,\dots,n\}$ na blokove i neka svaki atribut ima znak $s_i\in\{-1,1\}$ (prvi atribut bloka ima znak $+$). Za blok $B$ neka je

$$C_B(x)=\max\Big(0,\ \min_{i\in B,\,s_i=1}x_i+\min_{i\in B,\,s_i=-1}x_i-1\Big),$$

gde je minimum po praznom skupu 1. Operator je $T(x)=\sum_\pi w_\pi\prod_{B\in\pi}C_B(x)$, uz $w_\pi\ge0$ i $\sum_\pi w_\pi=1$.

**Teorema 2.** Za svako $n$ i sve težine $w$ važi: (a) $T$ je $n$-kopula, pa su svi atomi nenegativni, (b) $T$ ima neutralni element 1 i monoton je, (c) $\rho_{ij}=\sum_\pi w_\pi\,s_is_j\,[\,i,j\text{ su u istom bloku}\,]$.

*Dokaz.* Za svaki blok uzmimo nezavisnu slučajnu veličinu $V_B$ sa ravnomernom raspodelom na $[0,1]$. Za $i\in B$ neka je $U_i=V_B$ ako je $s_i=1$, a $U_i=1-V_B$ ako je $s_i=-1$. Svako $U_i$ je ravnomerno raspodeljeno, a $P(U_i\le x_i,\ i\in B)=P\big(1-\min_{s_i=-1}x_i\le V_B\le\min_{s_i=1}x_i\big)=C_B(x)$. Proizvod po blokovima je zato $n$-kopula, a konveksna kombinacija $n$-kopula je $n$-kopula. Lema 4 daje (a), a (b) važi za svaku kopulu. Za (c): koeficijent $\rho_S$ je linearan po kopuli, a za par je $1$ ili $-1$ u istom bloku i $0$ u različitim blokovima. $\square$

**Posledica (LHC i linearni model su posebni slučajevi).** Težina $1-\lambda$ na jednom bloku sa svim znacima $+$ i težina $\lambda$ na podeli na pojedinačne atribute daju direktni LHC. Za $n=2$ dobija se linearni model za svako $\rho_S\in[-1,1]$. Negativna zavisnost je zato obuhvaćena za svako $n$, bez negativnih atoma. To nije u suprotnosti sa 3.9, jer se za $n\ge3$ ovde ne koristi $n$-arna iteracija $W$, nego operator koji negativnu zavisnost raspoređuje po parovima i blokovima.

**Koje su korelacije dostižne.** Dostižne matrice su konveksni omotač matrica iz (c). Za $n=3$ to je tačno skup određen sa četiri nejednakosti

$$1+\rho_{12}+\rho_{13}+\rho_{23}\ge0,\quad 1+\rho_{12}-\rho_{13}-\rho_{23}\ge0,\quad 1-\rho_{12}+\rho_{13}-\rho_{23}\ge0,\quad 1-\rho_{12}-\rho_{13}+\rho_{23}\ge0.$$

*Dokaz.* Nejednakosti važe za svaki član: ako su sva tri atributa u istom bloku, vektor $(s_1s_2,s_1s_3,s_2s_3)$ je $(1,1,1)$ ili ima jedno $1$ i dva $-1$, a ako nisu, najviše jedna koordinata nije nula. Obrnuto, četiri nejednakosti određuju tetraedar čija su temena $(1,1,1)$, $(1,-1,-1)$, $(-1,1,-1)$ i $(-1,-1,1)$, a to su upravo članovi sa jednim blokom. $\square$

**Izbor težina.** Zadate korelacije obično ne određuju težine jednoznačno. Bira se redom: najmanje kvadratno odstupanje od zadatih korelacija (nula kada su dostižne), najveća težina nezavisnosti, najmanja težina podela koje imaju blok sa oba znaka i najmanji zbir kvadrata težina. Poslednji korak je strogo konveksan, pa je rešenje jedinstveno. Treći korak je dodat posle prvog računa na podacima, da model uz pozitivne korelacije ne bi uvodio suprotne znake. Za jednake korelacije $\rho\ge0$ dobija se tačno LHC sa $\lambda=1-\rho$: težina podela različitih od nezavisnosti ne može biti manja od $\rho$, a jednaka je $\rho$ samo ako svaka od njih daje $1$ svakom paru, što važi samo za jedan blok sa istim znacima.

*Primer.* Za $\rho_{12}=0{,}6$ i $\rho_{13}=\rho_{23}=0{,}3$ je $T=0{,}4\,x_1x_2x_3+0{,}3\min(x_1,x_2)\,x_3+0{,}3\min(x_1,x_2,x_3)$.

**Svojstva koja se gube.** Uz različite korelacije operator nije simetričan po atributima (t1), jer sami parovi nisu ravnopravni, i nije iteracija jednog binarnog operatora (t2). Kao i direktni LHC, primenjuje se odmah na sve atribute.

**Gausova kopula.** Druga mogućnost je Gausova kopula sa $r_{ij}=2\sin(\pi\rho_{ij}/6)$. I ona je $n$-kopula, pa su atomi nenegativni za svako $n$. Zadate korelacije ostvaruje tačno kada je matrica $(r_{ij})$ pozitivno poludefinitna. Nema zatvoren oblik, pa se vrednosti računaju numerički.

### 5.2 Različite težine atributa

**Tvrdnja (težine nisu svojstvo generalizovanog proizvoda).** Ako operator ima neutralni element, oblik $\prod x_i^{v_i}$ moguć je samo za $v_i=1$, jer za $x_j=1$, $j\ne i$, mora da ostane $x_i$. Težina zato ulazi kroz logički izraz.

**Težine u agregaciji.** Za $f(x)=\sum_k\omega_k\varphi_k(x)$, gde su $\varphi_k$ IBA izrazi, $\omega_k\ge0$ i $\sum\omega_k=1$, važi $f(x)=\sum_Sa_Sp_S(x)$ sa $a_S\in[0,1]$. Uz nenegativne atome je $0\le f(x)\le1$ za sve težine. Ako operator ima negativne atome i oni se zamene nulom, sa normiranjem ili bez njega, greška je najviše $N(x)=\sum_S\max(-p_S,0)$, opet za sve težine.

*Dokaz.* Koeficijent $a_S$ je zbir težina $\omega_k$ izraza koji sadrže atom $S$, pa je iz $[0,1]$. Bez normiranja je greška $\sum a_S\max(-p_S,0)\in[0,N]$. Sa normiranjem su vrednosti $q_S=\max(p_S,0)/(1+N)$, pa je $\sum_{S}(q_S-p_S)=0$, a zbir pozitivnih razlika je $\sum_{p_S<0}(-p_S)=N$. Zato je i $|\sum a_S(q_S-p_S)|\le N$. $\square$

**Težine u konjunkciji.** Neka je $v_i\in[0,1]$ stepen u kome je atribut $i$ obavezan. Izraz $\bigwedge_i(a_i\vee\neg v_i)$, u kome su $v_i$ nezavisni međusobno i od atributa, ima vrednost

$$T_v(x)=\sum_{K\subseteq\{1,\dots,n\}}\ \prod_{i\in K}v_i\prod_{i\notin K}(1-v_i)\ T_K(x).$$

Za $v_i=1$ dobija se $T(x)$, a za $v_i=0$ atribut $i$ ne utiče. Za $T=\Pi$ je $T_v=\prod_i(1-v_i+v_ix_i)$. $T_v$ je konveksna kombinacija vrednosti $T_K$, pa je iz $[T(x),1]$, monoton po $x$ i ne traži nov uslov: dopustivost operatora $T$ ne zavisi od težina.

### 5.3 Merenja na podacima

`experiments/wine` i `experiments/skupovi` porede parametar iz $\rho_S$ sa proizvodom i sa učestalošću preseka na delu za obuku. `experiments/parovi` poredi jednu srednju korelaciju sa zasebnom korelacijom za svaki par, za preseke 2 do 5 atributa, na četiri mala i tri veća skupa. Pragovi, marginale i parametri računaju se samo na delu za obuku.

Podele 70/30 malih skupova se preklapaju, pa se tumače opisno. Veći skupovi (Diamonds, Housing, WineQuality) podeljeni su na 10 delova bez zajedničkih redova, a svaki deo ima svoju obuku i svoju proveru. Zato je za njih u `zbirno.csv` dat i 95 % interval srednje razlike (Studentova raspodela, 10 delova).

**Učenje parametra.** Najmanja greška na obuci traži se na unapred zadatoj konačnoj mreži od najviše 2050 tačaka. Rezultat je tačan minimum na toj mreži, a ne dokaz minimuma na celom intervalu. `optimizer_convergence.py` proverava osetljivost na gustinu mreže.

### 5.4 Mnogo atributa i odluka

Broj podela u blok-modelu brzo raste, pa se za više atributa koristi Gausova kopula sa $r_{ij}=2\sin(\pi\rho_{ij}/6)$. Ona je $n$-kopula za svaku pozitivno semidefinitnu matricu $(r_{ij})$, pa su svi atomi nenegativni za svako $n$, i tada tačno postiže sve zadate koeficijente. Ako uslov važi za sve atribute, važi i za svaki podskup. U `experiments/odluka` uslov je ispunjen u svim slučajevima, za najviše 30 atributa (`matrica.csv`). Kopula se računa na 16384 Sobolove tačke, pa su vrednosti numeričke.

**Preseci (`preseci.csv`).** Za 5 do 20 atributa Gausova kopula ima manju srednju grešku od proizvoda i od svih modela sa jednom srednjom korelacijom. Na skupu Loans za 10 atributa MAE je 1,32 prema 2,03 procentna poena za proizvod. Za 15 i 20 atributa preseci su retki, pa je relativna greška svih modela na tom skupu velika (35 i 59 % za Gausovu kopulu).

**Odluka (`odluka.csv`).** Ocena grupe je udeo članova za koje važi (svi obavezni) i (bar jedan poželjan) atribut.

- Pogrešno prihvaćenih ili odbijenih grupa ima manje nego sa proizvodom u svih šest slučajeva: Diamonds 2,5 prema 12,3 % i 9,3 prema 22,7 %, Housing 8,4 prema 22,8 % i 10,2 prema 19,0 %, Loans 41,8 prema 43,5 % i 37,5 prema 41,8 % (isti, pa mešoviti smer atributa).
- Izbor najbolje grupe bolji je samo kada su smerovi atributa mešoviti, na skupovima Diamonds (55 prema 48 %) i Housing (59 prema 53 %). Za isti smer i na skupu Loans razlike nema ili je mala. Kada model svim grupama menja ocenu na sličan način, redosled ostaje isti.

## 6. Šta je dokazano, šta je izračunato

| Tvrdnja | Status | Provera u kodu |
|:--|:--|:--|
| Granice za osam familija i četiri mešavine, svako $n\ge2$ | dokaz, odeljak 3 | `experiments/atomi/svedoci.py`, $n=2$ do 8 |
| Vrednosti $r_n$ | tačna racionalna izolacija korena (Šturm) | `granice.py` |
| UGCD tabela | dokaz, odeljak 4 | `tests/test_kod.py` |
| $\lambda=1-\rho_S$, $\mu=-\rho_S$ | dokaz, odeljak 5 | `tests/test_dopuna.py` |
| Odstupanja familija od LHC | numerički, slučajan uzorak | `poredjenje.py`, `poredjenje_n.py` |
| Granica uz grešku 0,05 | numerički, lokalna pretraga (gornja ocena) | `luk_min/prag_greska.py` |
| Blok-model: nenegativni atomi, zadate korelacije, uslov za $n=3$ | dokaz, odeljak 5.1 | `tests/test_blokovi.py` |
| Težine atributa i granica greške $N(x)$ | dokaz, odeljak 5.2 | `tests/test_blokovi.py` |
| Granice, nezavisan račun | svedoci u intervalnoj aritmetici, polinomi u celim brojevima | `experiments/atomi/sertifikat.py` |
| Preseci do 20 atributa i provera odluke | izmereno, odeljak 5.4 | `experiments/odluka/` |
| Greške na skupovima podataka | izmereno, 40 podela ili 10 odvojenih delova | `experiments/` |

**Šta je poznato od ranije.** Granica za Švajcer-Sklara je granica Klejtonove kopule $\theta\ge-1/(n-1)$, a kriterijum $n$-monotonosti je iz rada McNeil i Nešlehová (2009). Granice Franka i Hamahera za fiksno $n$ nisu nađene u pregledanoj literaturi, što nije potvrda prioriteta. Mešavine komonotonih i kontramonotonih vektora i Gausova kopula su poznate konstrukcije. Ovde se koriste kao generalizovani proizvod u IBA.

## 7. GL hiperkonjunkcija i t-norme pri istoj n-arnoj itosti

**N-arna itost.** Za operator sa srednjom vrednošću $\mathbb E\,T$ na nezavisnim ulazima ravnomerno raspoređenim na $[0,1]$ (Dujmović i Torra, 2021, strana 1368)

$$\alpha_n(T)=\frac{n-(n+1)\,\mathbb E\,T}{n-1}.$$

Itost minimuma je 1, itost proizvoda je $\alpha_n(\Pi)=\frac{n2^n-n-1}{(n-1)2^n}$, a itost Lukašijevičeve t-norme je $\frac{n-1/n!}{n-1}$, jer je $\mathbb E\,W=1/(n+1)!$. Za $n=2$ ovo je konjunktivnost iz odeljka 1.

**GL operator** (Dujmović, 2025, strane 192 do 195, simetričan slučaj). Za $1\le\alpha\le\alpha_n(\Pi)$ je $(1-\lambda)M+\lambda\Pi$, $\lambda=\frac{\alpha-1}{\alpha_n(\Pi)-1}$. Za veće $\alpha$ je $\Pi^c$, $c=\big(\frac{n+1}{n-(n-1)\alpha}\big)^{1/n}-1$. Parametar se određuje jednom, za svih $n$ ulaza, i koristi se za svaki presek najmanje dva atributa.

**Teorema 3 (srednje rastojanje).** Neka su $0\le A,B\le M$ i neka je $\mathbb E A=\mathbb E B=m$. Tada je

$$\mathbb E|A-B|\le2\min\Big(m,\ \tfrac1{n+1}-m\Big)\le\tfrac1{n+1}.$$

*Dokaz.* Iz $\mathbb E(A-B)=0$ sledi $\mathbb E|A-B|=2\,\mathbb E(A-B)_+$. Važi $(A-B)_+\le A$ i $(A-B)_+\le M-B$, a $\mathbb E M=\frac1{n+1}$. Najveća vrednost izraza $2\min(m,\frac1{n+1}-m)$ je $\frac1{n+1}$, za $m=\frac1{2(n+1)}$. $\square$

Granica opada zato što opadaju i vrednosti operatora. Relativna razlika $\mathbb E|A-B|/m$ ne mora da opada.

**Teorema 4 (GL operator).** Za $1\le\alpha\le\alpha_n(\Pi)$ GL operator je dopustiv za svako $n$. Za $\alpha>\alpha_n(\Pi)$ nije dopustiv ni za jedno $n\ge2$.

*Dokaz.* Prvi deo je odeljak 3.1. Za drugi deo neka je $x_1=x\in(0,1)$ i $x_2=\dots=x_n=1$. Preseci bez prvog atributa jednaki su 1, sam prvi atribut ima vrednost $x$, a svaki veći presek koji ga sadrži ima vrednost $x^c$. Zato je prazan atom $E_n=x^c-x<0$, jer je $c>1$. $\square$

**Teorema 5 (Arhimedove t-norme).** Ako je neprekidna Arhimedova t-norma dopustiva za svako $n$, tada je $T\ge\Pi$, pa je $\alpha_n(T)\le\alpha_n(\Pi)$ za svako $n$.

*Dokaz.* Prema lemi 2, za svako $u\ge0$, $t\ge0$ i $k\ge0$ važi $\sum_{j=0}^k(-1)^j\binom kj\psi(u+jt)\ge0$. Prema Bernštajnovoj teoremi je $\psi(t)=\int_0^\infty e^{-st}\,d\mu(s)$, gde je $\mu$ verovatnosna mera. Iz Koši-Švarcove nejednakosti sledi da je $\ln\psi$ konveksna, a pošto je $\ln\psi(0)=0$, važi $\ln\psi(s+t)\ge\ln\psi(s)+\ln\psi(t)$. Za $s=\varphi(x)$ i $t=\varphi(y)$ to je $T(x,y)\ge xy$. $\square$

Tvrdnja je poznata iz teorije Arhimedovih kopula (Kimberling, 1974, McNeil i Nešlehová, 2009, odeljak 4.3). Ovde je izvedena iz nenegativnosti atoma.

**Provera.** `experiments/hiperkonjunkcija/` sadrži poređenje svih osam familija za $n=2$ do 10 (`poredjenje.py`), svedoke i najveću dopustivu itost (`dopustivost.py`) i slike (`slike.py`). Testovi su u `tests/test_hiperkonjunkcija.py`. Srednje vrednosti su numeričke (Sobolove tačke, dva semena), a teoreme 3 do 5 su dokazi.
