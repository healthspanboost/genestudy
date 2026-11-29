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
