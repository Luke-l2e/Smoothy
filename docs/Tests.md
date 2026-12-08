# Tests: Smoothy vs Kraken2/Bracken auf simulierten Reads (Projekt protozoa)

Ablauf, um den Vergleich auf dem Projekt `protozoa` nachzustellen: gleiche Datenbank für
Genestrip (core und FT) und Kraken2/Bracken, simulierte Reads mit bekannter Wahrheit (einmal
fehlerfrei, einmal mit 10 % Fehlern), Klassifikation mit allen Werkzeugen, Auswertung.

Voraussetzungen:

- Genestrip-Datenbanken für `protozoa` sind gebaut
- WSL mit den Conda-Umgebungen `kraken` (kraken2, bracken) und `iss` (InSilicoSeq 2.0.1)
- Eine Python-Umgebung mit matplotlib für die Auswertung (nur für die Plots nötig)

Pfade, die in WSL verwendet werden:

```bash
SM=/mnt/x/Bachelor/smoothy           # Repository
P=$SM/data/projects/protozoa         # Projekt
DB=~/kraken_db/protozoa              # Kraken2-Datenbank (In WSL)
```

Genestrip-Befehle laufen unter Windows im Repository-Ordner `X:\Bachelor\smoothy`.

---

## 1. Referenzgenome aus Genestrip exportieren

Windows:

```bat
bin\smoothy.cmd protozoa extractrefseqcsv
```

Schreibt eine FASTA-Datei pro Accession nach `data/projects/protozoa/fasta` mit Headern der Form
`>ACC|kraken:taxid|TAXID`. Damit kennt Kraken2 die Taxonomie jeder Sequenz, und die Kraken-DB
enthält genau dieselben Genome wie die Genestrip-DB.

## 2. Kraken2-Datenbank bauen

```bash
wsl
conda activate kraken
mkdir -p $DB/taxonomy
cp $SM/data/common/nodes.dmp $SM/data/common/names.dmp $DB/taxonomy/
```

Alle FASTA-Dateien zu einer Bibliothek zusammenfassen.

```bash
find $P/fasta -name '*.fa' -print0 | xargs -0 cat > ~/kraken_db/protozoa_library.fa
grep -c '^>' ~/kraken_db/protozoa_library.fa      # erwartet: 76289
```

Bibliothek hinzufügen und DB bauen (k = 35, Default; ohne Masking wie Genestrip):

```bash
kraken2-build --no-masking --add-to-library ~/kraken_db/protozoa_library.fa --db $DB
kraken2-build --build --no-masking --threads 20 --db $DB
```

## 3. Bracken-Datenbank bauen

Die Dateien (`database.kraken`,`database301mers.kmer_distrib`, …) landen direkt in `$DB`.\
`-l 301` = 301 bp (Basen pro Read)

```bash
bracken-build -d $DB -t 20 -k 35 -l 301
```

## 4. Testdaten mit InSilicoSeq erzeugen

### 4.1 InSilicoSeq patchen (einmalig)

```bash
conda deactivate
conda activate iss
python $SM/scripts/patch_iss.py
```

Behebt den Absturz von `--mode perfect` (der sonst mit Exit-Code 0 und ohne Ausgabe endet) und
macht Read-Länge und Fehlerrate über Umgebungsvariablen einstellbar:

| Variable                  | Modell  | Bedeutung                                                   |
|---------------------------|---------|-------------------------------------------------------------|
| `ISS_PERFECT_READ_LENGTH` | perfect | Read-Länge (sonst 125)                                      |
| `ISS_PERFECT_INSERT_SIZE` | perfect | Insert-Größe (sonst 2 × Read-Länge, min. 200)               |
| `ISS_BASIC_PHRED`         | basic   | mittlere Phred-Qualität q, Fehlerrate 10^(−q/10) (sonst 30) |
| `ISS_BASIC_READ_LENGTH`   | basic   | Read-Länge (sonst 125)                                      |

### 4.2 Genom-Mix festlegen

`data/projects/protozoa/insilicoseq/mix.tsv` enthält Taxid und Read-Anteil der 17 simulierten
Genome. `iss_sample.py` sammelt
deren Records aus `fasta/` ein und verteilt den Anteil eines Genoms auf seine Records (ISS vergibt
Abundanzen pro Record, nicht pro Genom):

```bash
python $SM/scripts/iss_sample.py --fasta $P/fasta \
  --genomes $P/insilicoseq/mix.tsv --out $P/insilicoseq/mix
```

Ergebnis in `insilicoseq/`: `mix_genomes.fna`, `mix_abundance.txt`, `mix_truth.tsv`.

Die geplanten Testproben liegen als gleich aufgebaute Dateien in `insilicoseq/samples/`
(Übersicht im Browser: Abschnitt 8):

| Datei                        | Probe                                                                   |
|------------------------------|-------------------------------------------------------------------------|
| `p1_equal`, `p1_skew`        | 1: weit entfernte Gattungen, Kontrolle (6 Genome)                       |
| `p2_equal`, `p2_skew_a/b`    | 2: eng verwandt, alle Verwandten in der Probe (7 Genome, 3 Gruppen)     |
| `p3a_*`, `p3b_*`             | 3: nur ein Verwandter je Gruppe in der Probe, der andere nur in der DB  |
| `p4_<taxid>`                 | 4: Einzelgenom, je eins der 13 Genome aus Probe 1–3                     |

`equal`: gleiche Read-Anteile. `skew`: Spreizung 20 : 1 (Probe 1 geometrisch von 20 bis 1,
Probe 2 innerhalb jeder Gruppe, `b` gespiegelt, Probe 3 geometrisch 20 : 4.5 : 1). Die Gewichte
werden von `iss_sample.py` normiert, nur ihr Verhältnis zählt.

### 4.3 Reads simulieren

Beide Sätze mit 301 bp (MiSeq-Länge), damit sie sich nur im Fehler unterscheiden.
`--n_reads` zählt beide Mates: 1M ergibt 500k Read-Paare.

Fehlerfrei:

```bash
mkdir -p $P/fastq
ISS_PERFECT_READ_LENGTH=301 iss generate --genomes $P/insilicoseq/mix_genomes.fna \
  --abundance_file $P/insilicoseq/mix_abundance.txt --mode perfect \
  --n_reads 1M --cpus 20 --compress --output $P/fastq/mix_perfect
```

10 % Substitutionsfehler (Phred 10):

```bash
ISS_BASIC_PHRED=10 ISS_BASIC_READ_LENGTH=301 iss generate --genomes $P/insilicoseq/mix_genomes.fna \
  --abundance_file $P/insilicoseq/mix_abundance.txt --mode basic \
  --n_reads 1M --cpus 20 --compress --output $P/fastq/mix_err10
conda deactivate
```

Die Herkunft jedes Reads steht in seinem Namen (`ACC|kraken:taxid|TAXID_…`). Kontrolle der
Read-Verteilung:

```bash
zcat $P/fastq/mix_perfect_R1.fastq.gz | awk 'NR%4==1' \
  | sed 's/.*kraken:taxid|\([0-9]*\)_.*/\1/' | sort | uniq -c
```

## 5. Genestrip: Match und Topic-Model

`data/projects/protozoa/fastq/fqmap.txt` ordnet jedem Probennamen seine Fastq-Dateien zu:

```text
mix_perfect X:/Bachelor/smoothy/data/projects/protozoa/fastq/mix_perfect_R1.fastq.gz
mix_perfect X:/Bachelor/smoothy/data/projects/protozoa/fastq/mix_perfect_R2.fastq.gz
mix_err10 X:/Bachelor/smoothy/data/projects/protozoa/fastq/mix_err10_R1.fastq.gz
mix_err10 X:/Bachelor/smoothy/data/projects/protozoa/fastq/mix_err10_R2.fastq.gz
```

### 5.1 Mit Konsistenzgewicht (Default `smoothy.consistencySeverity=0.5`)

```bat
bin\smoothy.cmd protozoa match topicmodelcsv ftmatch fttopicmodelcsv -m data\projects\protozoa\fastq\fqmap.txt
```

Ausgaben aus `data\projects\protozoa\csv\` verschieben:

```powershell
$P = "data\projects\protozoa"
foreach ($v in "perfect", "err10") {
  New-Item -ItemType Directory -Force "$P\eval\weighted\$v", "$P\eval\results\$v" | Out-Null
  Move-Item "$P\csv\protozoa_*topicmodelcsv_mix_$v.csv" "$P\eval\weighted\$v\"
  Move-Item "$P\csv\protozoa_*match_mix_$v.csv" "$P\eval\results\$v\"
}
```

### 5.2 Ohne Konsistenzgewicht

Der Schlüssel braucht das Präfix `smoothy.`: ein unbekannter Schlüssel wird ohne Warnung ignoriert.
Die Match-Ergebnisse hängen nicht vom Gewicht ab und werden nicht erneut gebraucht.

```bat
bin\smoothy.cmd protozoa topicmodelcsv fttopicmodelcsv -m data\projects\protozoa\fastq\fqmap.txt -C smoothy.consistencySeverity=0
```

```powershell
foreach ($v in "perfect", "err10") {
  New-Item -ItemType Directory -Force "$P\eval\unweighted\$v" | Out-Null
  Move-Item "$P\csv\protozoa_*topicmodelcsv_mix_$v.csv" "$P\eval\unweighted\$v\"
}
```

## 6. Kraken2 und Bracken klassifizieren

`--confidence 0 --minimum-hit-groups 1`: jeder Read mit mindestens einem Treffer wird
klassifiziert, wie bei Genestrip.

```bash
wsl
conda activate kraken
mkdir -p $P/kraken
for s in mix_perfect mix_err10; do
  kraken2 --db $DB --threads 20 --paired --confidence 0 --minimum-hit-groups 1 \
    --report $P/kraken/$s.kreport --output /dev/null \
    $P/fastq/${s}_R1.fastq.gz $P/fastq/${s}_R2.fastq.gz
  bracken -d $DB -i $P/kraken/$s.kreport -o $P/kraken/${s}_S.bracken \
    -w $P/kraken/${s}_bracken_species.kreport -r 301 -l S
done
conda deactivate
```

`-r` muss zur Read-Länge passen, für die in Schritt 3 eine Verteilung gebaut wurde.

## 7. Auswertung

`scripts/compare_abundances.py` vergleicht alle Methoden mit der Wahrheit aus den Read-Namen.
Es reicht R1, da R2 dieselben Namen trägt. Die Genomlängen für die Organismenanteile kommen aus
`mix_genomes.fna`.

```bash
cd $SM/scripts
D=../data/projects/protozoa
E=$D/eval
```

### 7.1 Genomebene

Topic-Model (core, FT, je mit und ohne Gewicht) gegen naive Match-Zählung:

```bash
for v in perfect err10; do
  s=mix_$v; R=$E/results/$v; mkdir -p $R/genome
  python compare_abundances.py --fastq $D/fastq/${s}_R1.fastq.gz \
    --genomes $D/insilicoseq/mix_genomes.fna \
    --match $R/protozoa_match_$s.csv --ftmatch $R/protozoa_ftmatch_$s.csv \
    --topics weighted=$E/weighted/$v/protozoa_topicmodelcsv_$s.csv \
             unweighted=$E/unweighted/$v/protozoa_topicmodelcsv_$s.csv \
             "FT weighted=$E/weighted/$v/protozoa_fttopicmodelcsv_$s.csv" \
             "FT unweighted=$E/unweighted/$v/protozoa_fttopicmodelcsv_$s.csv" \
    --out $R/genome/${s}_genome_comparison.csv \
    --summary-out $R/genome/${s}_genome_summary.csv \
    --plot $R/genome/${s}_genome_scatter.png
done
```

### 7.2 Speziesebene

Zusätzlich Kraken2 und Bracken; `--genomes` wird hier nicht gebraucht.

```bash
for v in perfect err10; do
  s=mix_$v; R=$E/results/$v; mkdir -p $R/species
  python compare_abundances.py --level species --taxonomy ../data/common/nodes.dmp \
    --fastq $D/fastq/${s}_R1.fastq.gz \
    --match $R/protozoa_match_$s.csv --ftmatch $R/protozoa_ftmatch_$s.csv \
    --topics weighted=$E/weighted/$v/protozoa_topicmodelcsv_$s.csv \
             unweighted=$E/unweighted/$v/protozoa_topicmodelcsv_$s.csv \
             "FT weighted=$E/weighted/$v/protozoa_fttopicmodelcsv_$s.csv" \
             "FT unweighted=$E/unweighted/$v/protozoa_fttopicmodelcsv_$s.csv" \
    --kreport $D/kraken/$s.kreport --bracken $D/kraken/${s}_S.bracken \
    --out $R/species/${s}_species_comparison.csv \
    --summary-out $R/species/${s}_species_summary.csv \
    --plot $R/species/${s}_species_scatter.png
done
```

### 7.3 Ergebnisdateien

Pro Variante unter `eval/results/<perfect|err10>/<genome|species>/`:

| Datei              | Inhalt                                                                                           |
|--------------------|--------------------------------------------------------------------------------------------------|
| `*_comparison.csv` | pro Genom bzw. Spezies: Wahrheit und Schätzung jeder Methode, als Read- und als Organismenanteil |
| `*_summary.csv`    | pro Methode L1 (Read-/Organismenanteil), MAPE (k-mer-/Organismenanteil), Nicht-Genom-, FP-Masse |
| `*_scatter.png`    | Schätzung gegen Wahrheit, aus der Comparison                                                     |

#### Methoden

| Methode                        | Bedeutung                                         |
|--------------------------------|---------------------------------------------------|
| `naive`                        | Reads am Genomknoten / alle klassifizierten Reads |
| `naive renorm.`                | Reads am Genomknoten / Reads an Genomknoten       |
| `FT naive`, `FT naive renorm.` | dasselbe auf dem FT-Match                         |
| `weighted`, `unweighted`       | Topic-Model core, mit bzw. ohne Konsistenzgewicht |
| `FT weighted`, `FT unweighted` | Topic-Model FT                                    |
| `Kraken2`, `Kraken2 renorm.`   | Kraken-Report, analog zu naive                    |
| `Bracken`                      | `new_est_reads` / von Kraken klassifizierte Reads |
| `Bracken renorm.`              | `fraction_total_reads`                            |

Organismenanteil (`org`): Read-Anteil geteilt durch Genomlänge, normiert. Bei den nicht
renormierten Methoden gehen Reads an höheren Knoten mit ihrem Read-Anteil als Fehler ein, da sie
keine Länge haben.

Genomlänge ist die Länge der simulierten Records (`--genomes`): `iss_sample.py` lässt Records unter
`--min-length` (Default 1000 bp) weg, dem simulierten Organismus fehlen sie also. Betroffen sind
944170 (299 Records, 1,5 % der k-mer-Positionen) und 508771 (1005 Records, 1,0 %), kaum 435258
(2 Records). Das Topic Model teilt dagegen durch E_m, die k-mer-Positionen des ganzen Genoms in der
DB. Für einen echten Organismus ist das richtig, für den simulierten nicht. Damit Wahrheit, naive und
Topic Model dasselbe Genom meinen, nimmt `compare_abundances.py` für jedes simulierte Genom als Divisor
die gültigen k-mer-Positionen seiner simulierten Records (k aus `--kmer-size`, Default 31):
`abundance · E_m / E'_m`, über alle Topics neu normiert. Taxon-Topics und nicht simulierte Genome
behalten E_m. Welche Genome betroffen sind, steht im Report. Die `abundance` in den Topic-CSVs bleibt
der unveränderte Wert von smoothy.

#### Fehlermaße

| Spalte                  | Bedeutung                                                                                   |
|-------------------------|---------------------------------------------------------------------------------------------|
| `l1 read`, `l1 org`     | Σ \|Schätzung − Wahrheit\| über alle Genome, plus Masse nicht an einem Genom; 0 bis 2       |
| `mape kmer`, `mape org` | 100/n · Σ \|(Wahrheit − Schätzung) / Wahrheit\| über die n Genome der Wahrheit, in Prozent |
| `fp read`, `fp org`     | Anteil, den die Methode Genomen gibt, die nicht in der Probe sind                           |

Zur MAPE: Sie läuft über die k-mer-Anteile. Wahrheit ist der Anteil eines Genoms an den k-meren der
Probe, Schätzung der Anteil, den eine Methode ihm gibt (beim Topic Model θ, `kmer share`). Da alle
Reads gleich lang sind, ist der k-mer-Anteil der Wahrheit gleich ihrem Read-Anteil und wird aus den
Reads gezählt; naive, Kraken2 und Bracken liefern ohnehin nur Reads. `mape org` ist dasselbe über
die Organismenanteile. Ein Genom, das eine Methode nicht nennt, zählt mit
100 %. Überschätzen kann über 100 % gehen (Wahrheit 1 %, Schätzung 3 % sind 200 %). Genome mit
Wahrheit 0 fallen heraus, weil der Fehler dort undefiniert ist; sie stehen in `fp`. Kleine Genome
wiegen so viel wie große.

## 8. Übersicht der Testproben (HTML)

`docs/proben-taxtree/index.html` zeigt, welche Genome in welcher Testprobe stecken und wo ihre
k-mers im Standard- und im verfeinerten (FT) TaxTree der Projekt-DB liegen: je Genom eine Spalte mit
dem Anteil seiner k-mers an jedem Knoten, rechts der Baum. Umschaltbar: Projekt, Probe oder ein
einzelnes Genom, Standard-/FT-Baum, nur die Pfade der Probe oder der ganze Baum. Ein Klick auf ein
Genom im Baum nimmt es in die Auswahl auf oder nimmt es heraus.

Wie die Seite in 8.1 enthält sie keine Daten. Im Browser öffnen, dann **Ordner wählen** (oder Ordner
auf die Seite ziehen): ein Projektordner wie `data/projects/protozoa` oder gleich `data/projects`.
Als Projekt zählt jeder Ordner mit `db/<Projekt>_kmergenomepathcountscsv.csv`. Gelesen werden nur
die beiden Baum-CSVs aus `db/` und die Proben `insilicoseq/samples/*.tsv` und `insilicoseq/mix.tsv`.
Titel und Beschreibung einer Probe kommen aus dem Kommentarkopf ihrer Datei (der erste Satz ist der
Titel), die Gruppe aus dem Dateinamen vor dem ersten `_` (`p1`, `p2`, …). Eine neue Probe braucht
also nur eine weitere Datei in `insilicoseq/samples/`. Einem Genom ordnet die Seite die Tax-ID des
ersten Taxons über seinem Genomknoten zu, wie die Proben und InSilicoSeq sie nutzen; das gilt auch,
wo die DB Genome nach Accession benennt (viral). Eine Tax-ID mit mehreren Genomen (segmentierte Viren)
bringt alle mit. Genome einer Probe, die in der DB des Projekts fehlen (Leave-one-out, Probe 5), nennt
die Seite über der Tabelle. **Neu einlesen** liest die geladenen Projekte erneut.

Den FT-Baum liest die Seite erst für das angezeigte Projekt und im Hintergrund. Bei viral sind das
271 MB und einige Sekunden; bis dahin zeigt der Knopf „Verfeinert (ft)" den Fortschritt. „Ganzer Baum"
klappt Knoten nur so weit auf, dass höchstens etwa 2500 Zeilen sichtbar sind (viral hat rund
70 000 Knoten). Tiefere Knoten klappt man per Klick auf ▸ auf.

Das Wählen, Ziehen und Durchlaufen der Ordner teilen sich beide Seiten in `docs/lib/folders.js`, ebenso
das zeilenweise Lesen großer CSVs. Wer eine Seite an einen anderen Ort kopiert, kopiert `lib/` mit.

### 8.1 Topic-Model-Ergebnisse der Testläufe (HTML)

`docs/topic-ergebnisse/index.html` zeigt für jeden fertigen Testlauf (Kapitel 9 und 10), welche Topics
das Topic Model belegt: links alle Topics als Balken (nach Anteil oder Taxonomie sortiert, die Wahrheit
als Strich), rechts ein Baum nur aus den Topics des Laufs, jedes unter seinem nächsten Vorfahren, der
ebenfalls ein Topic ist, gefärbt von kalt (blau) bis heiß (rot). Umschaltbar: Projekt, Lauf,
Standard-/FT-Baum (beide ohne Konsistenzgewicht), k-mer-Anteil θ oder Organismen-Anteil a, Skala.

Die Seite enthält keine Daten, sie liest die CSVs selbst. Im Browser öffnen, dann **Ordner wählen**
(oder Ordner auf die Seite ziehen): ein Projektordner wie `data/projects/protozoa` oder gleich
`data/projects` für alle Projekte mit Testläufen. Gelesen werden nur die Baum-CSVs aus `db/`,
`taxids.txt` und von jedem Lauf mit `done` die Topic-CSVs aus `unweighted/`, `genome_comparison.csv`
und `genome_summary.csv`. Projekte ohne fertige Läufe werden übersprungen. Sind weitere Läufe fertig,
liest **Neu einlesen** die geladenen Projekte erneut. Den Namen eines Leave-one-out-Genoms kennt die
Seite nur, wenn das volle Projekt mitgeladen ist. Firefox hat keinen eigenen Ordner-Dialog und zählt
beim Wählen jede Datei des Ordners auf. Dort geht es schneller, den Ordner auf die Seite zu ziehen.
`vor_other_fix.html` ist eine ältere Fassung mit eingebetteten Daten (Stand vor dem OTHER-Blatt-Fix).

### 8.2 L1-Diagramme je Probengruppe

`scripts/plot_tests.py` zeichnet aus `summary_genome.csv` und `summary_species.csv` je Gruppe p1–p4 den
L1-Abstand zur Wahrheit (Genomebene Read- und Organismen-Anteil: naive, Topic Model core und FT;
Artebene: core, FT, Bracken) nach `tests/plots/l1_<gruppe>.png/.pdf`. Die Topic Models sind in allen
drei Diagrammarten dieses Abschnitts die ohne Konsistenzgewicht (Spalten `unweighted`, `FT unweighted`),
die einzigen, die die Tests noch rechnen (Abschnitt 9). Es braucht matplotlib, z. B. im Docker-Image:

```powershell
docker run --rm -v X:\Bachelor\smoothy\data:/data -v X:\Bachelor\smoothy\scripts:/s --entrypoint conda smoothy-tests run --no-capture-output -n tools python /s/plot_tests.py /data/projects/protozoa/tests /data/projects/protozoa/insilicoseq/samples
```

`scripts/plot_mape.py` zeichnet im selben Aufbau den MAPE (mittlerer absoluter prozentualer Fehler über die
wahren Genome bzw. Arten) nach `tests/plots/mape_<gruppe>.png/.pdf`, mit logarithmischer y-Achse
(Werte unter 0,01 % auf der gepunkteten Linie). Dieselben Werte schreibt es als Tabellen nach
`mape_<gruppe>.md` (je Zeile des Diagramms eine Tabelle: Proben × Fehlerstufe und Methode,
Mittelwert ± Standardabweichung in %) und, ein Wert pro Zeile, nach `mape_<gruppe>.csv`. Die älteren
Diagramme mit linearer Achse liegen als `mape_linear_<gruppe>.png/.pdf` daneben; neu erzeugt werden sie
nicht mehr. Das Skript rechnet den MAPE aus den `genome_comparison.csv` und `species_comparison.csv` der
Läufe, braucht also keine neu verglichenen Läufe:

```powershell
docker run --rm -v X:\Bachelor\smoothy\data:/data -v X:\Bachelor\smoothy\scripts:/s --entrypoint conda smoothy-tests run --no-capture-output -n tools python /s/plot_mape.py /data/projects/protozoa/tests /data/projects/protozoa/insilicoseq/samples
```

`scripts/plot_scatter.py` zeichnet im selben Aufbau Schätzung gegen Wahrheit, beide Achsen logarithmisch, nach
`tests/plots/scatter_<gruppe>.png/.pdf`: ein Punkt je wahrem Genom (bzw. Art) und Probe, Mittelwert über die
Seeds, Strich = ± eine Standardabweichung, Diagonale = exakt. Verfehlte Genome (Schätzung 0) liegen auf der
unteren Linie, Falsch-Positive fehlen, weil eine Wahrheit von 0 auf der log-Achse keinen Platz hat. Es liest
ebenfalls die `*_comparison.csv` der Läufe:

```powershell
docker run --rm -v X:\Bachelor\smoothy\data:/data -v X:\Bachelor\smoothy\scripts:/s --entrypoint conda smoothy-tests run --no-capture-output -n tools python /s/plot_scatter.py /data/projects/protozoa/tests /data/projects/protozoa/insilicoseq/samples
```

## 9. Alle Testproben automatisch rechnen (Docker)

Das Image `smoothy-tests` enthält alle Werkzeuge mit festen Versionen (InSilicoSeq 2.0.1 mit
`patch_iss.py`, Kraken2 2.17.2, Bracken 3.1, Java 21, Python mit matplotlib) und smoothy, aus dem
Quellcode dieses Repositorys gebaut. Die Daten bleiben auf der Platte und werden eingebunden.

Image bauen (im Repository-Ordner, nach jeder Änderung an `src/` oder `scripts/` neu):

```powershell
docker build -f docker/Dockerfile -t smoothy-tests .
```

Alle Proben rechnen:

```powershell
docker run --rm -v X:\Bachelor\smoothy\data:/data -v smoothy-cache:/cache smoothy-tests
```

Nur bestimmte Proben (Dateinamen ohne `.tsv`):

```powershell
docker run --rm -v X:\Bachelor\smoothy\data:/data -v smoothy-cache:/cache smoothy-tests p1_equal p3a_skew
```

`--rm` entfernt nach dem Ende nur den Container, keine Ergebnisse: Die liegen im eingebundenen
`data`-Ordner und bleiben. So gestartet läuft der Test im Vordergrund und zeigt sein Log im Terminal.
Strg+C stoppt ihn dann (fortsetzbar, siehe unten), und ob er das Schließen des Terminals überlebt, ist
nicht garantiert.

**Für lange Läufe im Hintergrund starten** (`-d`, mit Namen, ohne `--rm`):

```powershell
docker run -d --name smoothy-protozoa -v X:\Bachelor\smoothy\data:/data -v smoothy-cache:/cache smoothy-tests
```

Log anzeigen, jederzeit und beliebig oft; Strg+C oder Schließen des Terminals beendet nur die Anzeige,
nicht den Test:

```powershell
docker logs -f smoothy-protozoa
```

Ohne `--rm` bleibt der beendete Container mit seinem Log erhalten (`docker ps -a`); danach entfernen
mit `docker rm smoothy-protozoa`. Die smoothy-Logs jedes Batches stehen ohnehin unter
`tests/logs/`.

Mehrere Projekte nie gleichzeitig mit `-d` starten, sie laufen sonst parallel und der Speicher reicht
nicht. Den nächsten erst starten, wenn `docker ps` den vorigen nicht mehr zeigt, oder warten lassen
(das Terminal muss dafür offen bleiben):

```powershell
docker wait smoothy-protozoa; docker run -d --name smoothy-loo-435258 -v X:\Bachelor\smoothy\data:/data -v smoothy-cache:/cache -e PROJECT=protozoa_loo_435258 -e FASTA=/data/projects/protozoa/fasta -e BATCH=12 smoothy-tests
```

Für jede Datei `insilicoseq/samples/<name>.tsv`, jede Fehlerstufe und jeden Seed läuft
`scripts/run_tests.sh` die Schritte 4–7 ab: `iss_sample.py`, ISS, smoothy (Match und Topic-Model,
core und FT, nur ohne Konsistenzgewicht, also `smoothy.consistencySeverity=0`), Kraken2/Bracken,
`compare_abundances.py` auf Genom- und Speziesebene. Die Variante mit Konsistenzgewicht wird nicht
mehr getestet. Fertige Läufe werden übersprungen: Eine neue `.tsv` kostet nur ihre eigenen Läufe.
Ändert sich eine `.tsv`, werden ihre alten Ergebnisse gelöscht und neu gerechnet. Fehlt die
Kraken-DB unter `krakendb/`, baut das Skript sie aus `fasta/` (Schritte 2–3).

Anhalten und Fortsetzen geht jederzeit (`docker stop <name>`, dann `docker start <name>` oder ein neues
`docker run`): ISS schreibt erst unter einem temporären Namen und benennt nach Erfolg um, und ein
smoothy-Aufruf läuft nur für Läufe, deren Ergebnisse dieses Aufrufs noch fehlen. Verloren ist nur der
Schritt, der gerade lief.


`-v smoothy-cache:/cache` bindet ein Docker-Volume ein. Beim ersten Lauf kopiert das Skript die
Genestrip- und Kraken-DBs und die Taxonomie dorthin (einmalig, etwa 25 GB), danach liest es sie von
dort statt vom Windows-Laufwerk, das in Docker Desktop nur etwa 30 MB/s schafft. Ändert sich eine
DB-Datei, wird nur sie neu kopiert. Ohne das Volume läuft alles genauso, nur langsamer. Volume
löschen: `docker volume rm smoothy-cache`.

Einstellungen über `-e NAME=WERT` beim `docker run`:

| Variable      | Default                  | Bedeutung                                                     |
|---------------|--------------------------|---------------------------------------------------------------|
| `SEEDS`       | `1 1360937 20270205`     | ISS-Seeds, ein Lauf pro Seed                                  |
| `SINGLE_SEED` | `p4_*`                   | Proben, die nur mit dem ersten Seed laufen                    |
| `ERRORS`      | `perfect err10`          | Fehlerstufen; `errQ` = Phred Q, also 10^(−Q/10) Fehler je Base |
| `N_READS`     | `1M`                     | Reads pro Lauf (beide Mates gezählt)                           |
| `READ_LENGTH` | `301`                    | Read-Länge; Bracken braucht eine passende Verteilung           |
| `GS_XMX`      | `24g`                    | Java-Heap für smoothy                                         |
| `BATCH`       | `24`                     | Läufe pro smoothy-Aufruf (die DB wird einmal je Batch geladen) |
| `THREADS`     | alle CPUs                | Threads für ISS und Kraken2                                   |
| `OUT`         | `/data/projects/protozoa/tests` | Ausgabeordner                                          |

Der Heap muss in den Speicher der Docker-VM passen. Docker Desktop nutzt die WSL-2-VM; ihr
Speicher steht in `%USERPROFILE%\.wslconfig` (`[wsl2]`, `memory=48GB`), danach `wsl --shutdown`.

Ergebnisse unter `data/projects/protozoa/tests/`:

| Pfad                                   | Inhalt                                                                  |
|----------------------------------------|-------------------------------------------------------------------------|
| `samples/<name>/`                      | Ausgabe von `iss_sample.py` und eine Kopie der `.tsv`                   |
| `runs/<name>_<fehler>_s<seed>/`        | Reads, smoothy-CSVs (`unweighted/`), Kraken/Bracken, `genome_*` und `species_*` von `compare_abundances.py`, `done` mit den Parametern |
| `summary_genome.csv`, `summary_species.csv` | pro Probe, Fehlerstufe und Methode: Zahl der Seeds, Mittelwert und Standardabweichung jeder Fehlerspalte |
| `logs/<batch>.unweighted.log`          | Log jedes smoothy-Aufrufs (und die fqmap, mit der er lief) |
| `runs/<lauf>/timings.csv`            | Sekunden je Schritt: `iss`, `kraken2`, `bracken`, `compare genome`, `compare species` |
| `timings_runs.csv`, `timings_summary.csv` | alle Laufzeiten bzw. Mittelwert und Standardabweichung je Fehlerstufe, Read-Zahl und Schritt |
| `smoothy_timings.csv`                  | pro Batch und Aufruf: Zahl der Läufe, Gesamtdauer und die Zeiten der Genestrip-Goals (`Making … took`) |

## 10. Leave-one-out (Probe 5)

Was passiert, wenn ein Genom in der Probe ist, aber nicht in der Datenbank, etwa eine neue Variante
mit Verwandten in der DB? Dafür gibt es je ein eigenes Projekt, dessen Datenbanken genau ein Genom
weglassen:

| Projekt                 | weggelassen                          | k-mers am Genomknoten | Verwandter, der in der DB bleibt          |
|-------------------------|--------------------------------------|-----------------------|-------------------------------------------|
| `protozoa_loo_435258`   | *Leishmania infantum* JPCM5          | 15 %                  | *L. donovani* (68 % am species complex)   |
| `protozoa_loo_353152`   | *Cryptosporidium parvum* Iowa II     | 55 %                  | *C. hominis* TU502 (44 % an der Gattung)  |
| `protozoa_loo_484906`   | *Babesia bovis* T2Bo                 | 99,8 %                | keiner                                    |

*Giardia* wäre der naheliegende Fall ohne Verwandte, hat aber 3,35 % `N` im Genom, was die Reads
unabhängig vom Weglassen verliert. *B. bovis* hat keine `N`.

Jedes Projekt ist eine Kopie von `protozoa` (`categories.txt`, `taxids.txt`, `config.properties`)
mit zwei Unterschieden:

- `taxids.txt` endet mit `-<taxid>`: Das Genom samt Teilbaum kommt nicht in die DB. Unter den drei
  Arten gibt es in der Protozoa-DB keine weiteren Genome, das Weglassen ist also vollständig.
- `config.properties` setzt `refseq.updateScope=allButExcluded`: Das Genom nimmt auch nicht am
  LCA-Update teil. Mit dem Default `all` würden seine Contigs aus dem RefSeq-Release die geteilten
  k-mers trotzdem zum gemeinsamen Vorfahren anheben, und die DB würde das fehlende Genom indirekt
  kennen. `strictConfigCheck=true` bricht ab, falls die Genestrip-Version den Wert nicht kennt,
  statt still mit `all` zu bauen.

Proben in `insilicoseq/samples/` jedes Projekts:

- `p5_<taxid>`: nur das weggelassene Genom. Richtig wäre, dass kein Genom der DB Anteil bekommt.
- `p5_<taxid>_mix`: das weggelassene Genom mit den sechs Kontrollgenomen aus Probe 1, gleiche
  Anteile (bei `484906` ist das genau `p1_equal`).

### 10.1 Datenbanken bauen (Windows, nativ)

Der Bau braucht mehr Heap, als die Docker-VM hat (beim Protozoa-Bau rund 43 GB belegt), deshalb
nativ mit `bin\smoothy.cmd` (Default `GS_XMX=56g`). Pro Projekt core- und FT-DB, Pfadzählungen und
der FASTA-Export für Kraken2:

```bat
bin\smoothy.cmd protozoa_loo_435258 kmergenomepathcountsser kmergenomepathcountscsv ftkmergenomepathcountsser ftkmergenomepathcountscsv extractrefseqcsv
bin\smoothy.cmd protozoa_loo_353152 kmergenomepathcountsser kmergenomepathcountscsv ftkmergenomepathcountsser ftkmergenomepathcountscsv extractrefseqcsv
bin\smoothy.cmd protozoa_loo_484906 kmergenomepathcountsser kmergenomepathcountscsv ftkmergenomepathcountsser ftkmergenomepathcountscsv extractrefseqcsv
```

Danach prüfen, dass das Genom wirklich fehlt (beide Befehle sollen nichts ausgeben):

```powershell
Select-String -Path data\projects\protozoa_loo_435258\csv\protozoa_loo_435258_extractrefseqcsv.csv -Pattern ';435258;'
Select-String -Path data\projects\protozoa_loo_435258\db\protozoa_loo_435258_kmergenomepathcountscsv.csv -Pattern ';435258;0;'
```

### 10.2 Testen

Dieselbe Pipeline wie in Abschnitt 9, mit dem Projekt und den Reads aus dem vollen Projekt (das
eigene `fasta/` enthält das weggelassene Genom ja nicht). Die Kraken-DB baut das Skript beim ersten
Lauf aus dem `fasta/` des Projekts, also ebenfalls ohne das Genom; es bricht ab, falls der Export
die ausgeschlossene Taxid doch enthält. 2 Proben × 2 Fehlerstufen × 3 Seeds = 12 Läufe pro Projekt:

```powershell
docker run -d --name smoothy-loo-435258 -v X:\Bachelor\smoothy\data:/data -v smoothy-cache:/cache -e PROJECT=protozoa_loo_435258 -e FASTA=/data/projects/protozoa/fasta -e BATCH=12 smoothy-tests
```

Für die anderen beiden Projekte die Taxid ersetzen. Die Läufe nacheinander starten, nicht
gleichzeitig: Jeder smoothy-Aufruf belegt fast den ganzen Heap der VM. Ergebnisse unter
`data/projects/protozoa_loo_<taxid>/tests/`.

Auswertung: Bei `p5_<taxid>` ist die Wahrheit 100 % für ein Genom, das keine Methode kennen kann.
Interessant ist daher, wie viel Anteil die Methoden anderen Genomen geben (Spalte `fp read` in
`summary_*.csv`, bzw. wie viel beim Verwandten landet) und wie viel an inneren Knoten bleibt
(`not at genome read`).
