# Wine: prvo korelacija, zatim učenje

Pokretanje iz korena repozitorijuma: `python -m experiments.wine.run`. Potrebni su NumPy, pandas, SciPy i scikit-learn (provereno sa 2.3.5, 2.2.3, 1.17.0 i 1.8.0, tim redom). Wine je uključen u scikit-learn; nema preuzimanja tokom izvršavanja. Izvor podataka: [UCI Wine](https://archive.ics.uci.edu/dataset/109/wine).

178 stvarnih uzoraka vina, 13 hemijskih merenja i 78 parova. Oznaka sorte služi za stratifikovanu podelu na 124 trening i 54 test uzorka (seme 2026). Ishod za ovaj zadatak je opaženi zajednički događaj, a ne klasa vina. Za svaki kriterijum uzimaju se trening kvartili 25%, 50%, 75%; događaj znači da je merenje manje ili jednako odgovarajućem pragu. Uparivanjem nastaje devet preseka po paru. Marginalne ocene su empirijske trening verovatnoće na pragovima. Na testu koristimo iste fizičke pragove i brojimo istovremena ispunjenja. Greška uključuje i razliku između trening i test marginala.

1. Izračunati Spearmanovu korelaciju na trening merenjima za svaki par (srednji rang vezanih vrednosti).
2. Za nenegativnu korelaciju kalibrisati težinu proizvoda u LHC kao 1 − rho. Zbog zaokruživanja merenja postoje vezani rangovi, pa je ovo empirijska kalibracija motivisana modelom sa neprekidnim marginama. Negativni parovi se izdvajaju; LHC se na njima ne ocenjuje.
3. Paralelno kalibrisati Frankovu i Schweizer–Sklarovu kopulu iz 12 puta zapremine minus 3. Numerička inverzija koristi Gauss–Legendre kvadraturu sa 64 čvora po osi. Za negativne korelacije primenjuje se njihova grana proizvod–Lukašijevič.
4. Za iste familije odvojeno učiti jedan parametar po paru minimizacijom srednje kvadratne greške devet trening preseka. Kod LHC ograničeno rešenje najmanjih kvadrata je eksplicitno. Kod Frankove i SS vrši se skalarna minimizacija na grani određenoj trening korelacijom; kod proverava i krajeve intervala pretrage.
5. Oceniti obe procene na istim test događajima. Osnovni reperi su minimum i proizvod. MAE je prosečna apsolutna greška verovatnoće. Množenjem sa 100 dobijaju se procentni poeni. RMSE je koren prosečne kvadratne greške preko svih parova i pragova u grupi.

## Rezultati

Za 47 nenegativnih parova MAE u procentnim poenima iznosi 5,07 za korelacioni LHC i 4,73 za učeni LHC, prema 4,53 za proizvod i 12,53 za minimum. Prosečna apsolutna razlika dve ocene parametra iznosi 0,04475. Frank daje 4,77 i 4,79, a SS 4,62 i 4,60. Na 31 negativnom paru Frank daje 5,37 i 5,34, SS 5,64 i 5,62, a proizvod 7,92. Redosled uvek označava korelacioni pa učeni parametar. Jedna relativno mala test podela omogućava opis poređenja, dok utvrđivanje pouzdane prednosti zahteva ponovljene podele ili nove podatke. Parovi i preseci dele ista vina i međusobno su zavisni.

- summary.csv: grupisane test metrike u jedinicama verovatnoće.
- pairs.csv: korelacija, znak, parametar i test greške po paru i modelu. Frankov parametar je s, SS parametar je eksponent p iz tnorme.py.
- events.csv: fizički pragovi, trening margine i preseci, broj pogodaka i veličina test uzorka. Ovi podaci omogućavaju ponovni obračun po događaju.
