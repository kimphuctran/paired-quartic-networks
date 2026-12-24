# Gepaarde vierdegraadsnetwerken

[English](README.md) · [Français](README.fr.md) · **Nederlands** · [Tiếng Việt](README.vi.md)

Code, gegevens en certificaten bij de studie *Directed sum-of-squares certificates and Newton comparisons for paired quartic networks*.

Kim Phuc Tran · [kim-phuc.tran@ensait.fr](mailto:kim-phuc.tran@ensait.fr)

1. Univ. Lille, ENSAIT, ULR 2461 – GEMTEX – Génie et Matériaux Textiles, F-59000 Lille, France
2. International Chair in Data Science and Explainable Artificial Intelligence, International Research Institute for Artificial Intelligence and Digital Transformation (IAD), Dong A University, Da Nang, Vietnam

## Resultatendashboard

Download of kloon de repository en open het [dashboard](docs/results-dashboard.html) in een browser. Het werkt offline. Kies **Nederlands** in het menu bovenaan.

![Resultatendashboard](docs/images/interface.webp)

Voorbeeld van Fig2.pdf. De verhoudingen vergelijken gemeten rekentijden met die van de blokmethode van Newton in het gearchiveerde experiment. Op andere systemen is die snelheidswinst niet gegarandeerd.

[Convexificatie (PDF)](Fig1.pdf) · [Rekentijden van Newtonmethoden (PDF)](Fig2.pdf)

## Resultaten reproduceren

Gebruik voor een ouder archief een ongewijzigde kopie van de oorspronkelijke Git-revisie. Het script controleert de SHA-256-controlesommen en werkt vervolgens in een tijdelijke map. De eerste opdracht vereist alleen Python. De volgende twee installeren de numerieke afhankelijkheden en voeren de volledige controle met de native solvers uit. Gebruik een recente Linux-versie, make en een C++17-compiler. Schakel Python-optimalisatie uit. De vastgelegde omgeving gebruikte Python 3.12.16 en GCC 14.2.

~~~sh
python -B verify_all.py --stdlib
python -m pip install -r requirements.txt
python -B verify_all.py
~~~

De volledige controle bouwt drie bibliotheken opnieuw op en controleert 2.100 eindpunten op 100 paden volgens drie protocollen en 225 extra eindpunten voor de koppeling. De statistieken worden opnieuw berekend met de oorspronkelijke tijden. Ook de overige experimenten en figuren worden gecontroleerd of opnieuw gegenereerd. Voor lokale tijdmetingen voert u op een aparte kopie `make` en daarna `python -B compare.py` uit in `warm/`, `cold/` en `hybrid/`. Tabellen kunnen daarbij worden overschreven.

## Inhoud van de repository

[gain](gain) · [envelope_demo](envelope_demo) · [gram](gram) — Toetsen van coëfficiënten, omhullende op 491 punten en gehele Grammatrices.

[scale](scale) · [networks](networks) · [asymmetric](asymmetric) — Netwerken met 10, 24 en 50 locaties, verbindingen met of zonder teken en groepen van verschillende grootte.

[warm](warm) · [cold](cold) · [hybrid](hybrid) — Zes methoden met of zonder gemeenschappelijk startpunt en negen hybride schema’s.

[bbtiny](bbtiny) · [pilot](pilot) · [verify_boundary.py](verify_boundary.py) · [figures.py](figures.py) — Ruimtelijke partities, laag-rangregeling, rationaal tegenvoorbeeld en vectorfiguren.

Tenzij anders aangegeven staan drijvendekommagetallen voor de exact opgeslagen binaire waarden. Het paar met verbinding 1/10 en de driehoek met tekens gebruiken rationale coëfficiënten. De gegevens zijn synthetisch.
