# VegasSNP

Aliniere + variant calling cu programe standard, rulate **local, nativ** (fără limită de memorie sau de dimensiune a fișierelor), cu interfață web pentru rezultate. Face parte din pipeline-ul VeGAS.

| Pas | Program |
|---|---|
| Aliniere | **bowtie2** (implicit, `--very-sensitive` ca în VeGAS) sau **BWA-MEM** dacă e instalat |
| Sortare, index, adâncime, statistici | samtools |
| Variante (VCF) și consens | bcftools (`mpileup`, `call --ploidy 1 -mv`, `consensus`) |

Python are doar rol de orchestrare (bibliotecă standard, fără dependențe). Programele de mai sus trebuie să fie în `PATH` **pe calculatorul tău** (nu doar în containerul Docker al pipeline-ului): `conda install -c bioconda bowtie2 samtools bcftools`.

## Pornire

**Din pipeline-ul VeGAS** (link în terminal, ca la IGV):
- `bash run.sh` pornește VegasSNP după pipeline și afișează `http://localhost:8001/` (IGV rămâne pe 8000).
- `python src/main.py ...` rulat direct pe calculator îl pornește tot automat și afișează linkul. Opțiuni: `--vegassnp-port 8002`, `--no-vegassnp`.
- Manual: `bash scripts/start_vegassnp_server.sh [PORT] [LOGDIR]` (rulează în fundal, log în `data/output/logs/vegassnp_server.log`, oprire cu `kill PID`).

**Singur**, fără pipeline:
```
python3 vegasSNP/server.py            # http://localhost:8001
python3 vegasSNP/server.py --port 8080 --threads 8 --workdir /mare/disc/temp
```

Serverul ascultă doar pe `127.0.0.1` și respinge cererile cu `Host`/`Origin` străine. Fișierele temporare se șterg la oprire (Ctrl+C sau `kill`); folosește `--workdir` (sau variabila `VEGASSNP_WORKDIR` la script) dacă `/tmp` nu are loc pentru fișiere mari.

## Cum evită limitele de memorie
- Fișierele se trimit în blocuri de 1 MB direct pe disc (FASTQ `.gz` sau necomprimat, orice dimensiune).
- bowtie2/BWA → `samtools sort` rulează ca pipe, fără a păstra SAM-ul în memorie.
- Browserul nu primește alinierea întreagă: viewer-ul cere de la server doar regiunea vizibilă (acoperire pe bază + citiri la zoom mare, profil de adâncime agregat la zoom mic).

## Funcții
- **Input:** referință FASTA (opțional `.gz`), R1 FASTQ(`.gz`), R2 opțional.
- **Output descărcabil:** BAM + BAI (sortat, indexat), VCF filtrat, FASTA consens (poziții sub adâncimea minimă = `N`).
- **Calitate:** „Standard (Q13)” (implicit bcftools) sau Phred personalizat; se aplică la `bcftools mpileup -Q`, `samtools depth -q`/`mpileup -Q`. MAPQ minim se aplică prin `-q`/`-Q`.
- **Setări:** parametrii BWA (`-k -A -B -O -E`) sunt goi = setările standard ale programului. „Perechi anormale” = `-A` la mpileup (implicit ignorate, ca în bcftools/samtools).
- **Filtre variante** (peste rezultatul `bcftools call`): QUAL, adâncime (DP), fracția alelei din FORMAT/AD.
- **Vizualizare:** acoperire, variante, referință, citiri aliniate; zoom/pan, tooltip, tabel de variante.
- **Nucleotide:** click pe o citire sau pe o poziție → nucleotidul din referință, din citirea selectată și distribuția A/C/G/T/deleție/inserții din toate citirile aliniate acolo.

## Verificare
`python3 -m unittest test_engine` rulează teste unitare și un test de integrare cu programele reale (date simulate: 3 SNP + o deleție; consensul trebuie să fie identic cu secvența reală).

Testat și pe 1.000.000 de perechi de citiri 2×150 (`.gz`, ~1000x pe un genom de 300 kb): ~1 minut, toate cele 40 de SNP-uri introduse găsite, fără fals pozitive; procesul Python a rămas sub 35 MB.

## Fișiere
`server.py` (HTTP, încărcare, descărcări), `engine.py` (pipeline și interogări pe regiuni), `index.html` + `app.js` + `viewer.js` (interfața).
