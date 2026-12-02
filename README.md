# genestudy

Private, local insights from your own 23andMe raw data. Your genome never leaves your machine.

## Quick start (Docker)

```bash
docker build -t genestudy .
```

Put your 23andMe raw file in a folder, e.g. `~/my-genome/genome.txt`, then:

```bash
docker run --rm -v ~/my-genome:/data genestudy import genome.txt --db genome.db
docker run --rm -v ~/my-genome:/data genestudy lookup rs762551 --db genome.db
```

Download the [GWAS Catalog](https://www.ebi.ac.uk/gwas/) (public reference data, ~70 MB) and see matches:

```bash
docker run --rm -v ~/my-genome:/data genestudy fetch-gwas --ref reference.db
docker run --rm -v ~/my-genome:/data genestudy matches --trait caffeine
```

Add [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/) (clinically classified variants, ~440 MB download):

```bash
docker run --rm -v ~/my-genome:/data genestudy fetch-clinvar --ref reference.db
docker run --rm -v ~/my-genome:/data genestudy clinvar
```

> Consumer chips often mis-call rare variants. Treat any ClinVar finding as a reason to get a clinical test, not as a diagnosis.

Add [Reactome](https://reactome.org) pathways (plus NCBI gene info, ~45 MB) to see which biological pathways your findings touch:

```bash
docker run --rm -v ~/my-genome:/data genestudy fetch-reactome --ref reference.db
docker run --rm -v ~/my-genome:/data genestudy pathways --category Metabolism
```

Re-run `fetch-gwas` / `fetch-clinvar` / `fetch-reactome` any time; it only re-downloads when a new Catalog release is out.

No data? Generate a synthetic file:

```bash
docker run --rm -v ~/my-genome:/data genestudy synthetic sample.txt
```

## Without Docker

```bash
pip install -e ".[dev]"
genestudy --help
pytest
```
