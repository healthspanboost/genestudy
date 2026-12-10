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

On Linux, add `--user $(id -u):$(id -g)` to each `docker run` so the container can write to your folder, and make sure the folder exists first (Docker creates a missing one owned by root). If a command can't open a database it says why: the path, owner and fix.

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

The same command also loads Reactome's reactions (plus HGNC gene symbols and ChEBI molecule names, ~100 MB), so you can follow a molecule step by step through your metabolism, with the enzyme genes at each step:

```bash
docker run --rm -v ~/my-genome:/data genestudy trace "alpha-linolenic acid"
```

If your genome is imported (`--db`, default `genome.db`), `trace` also shows your genotype at each enzyme gene: your SNPs with GWAS associations there, traits about the pathway's own molecules first (e.g. DHA levels for FADS2), plus notable ClinVar variants. Each step also shows which minerals and vitamins its enzymes depend on (from [UniProt](https://www.uniprot.org)). To see everywhere a nutrient is needed:

```bash
docker run --rm -v ~/my-genome:/data genestudy cofactor zinc
docker run --rm -v ~/my-genome:/data genestudy cofactor iron --pathway linolenic
```

Re-run `fetch-gwas` / `fetch-clinvar` / `fetch-reactome` any time; it only re-downloads when a new Catalog release is out.

## Ask questions (AI agent)

The agent answers in plain language by calling local tools. Only your question and the few rows those tools return are sent to the LLM; your genome file never is. Add `--show-data` to see exactly what is sent.

With Claude (default):

```bash
docker run --rm -it -e ANTHROPIC_API_KEY -v ~/my-genome:/data genestudy chat
```

Fully local with [Ollama](https://ollama.com) (nothing leaves your machine):

```bash
docker run --rm -it -v ~/my-genome:/data genestudy chat --provider ollama --model llama3.1 --base-url http://host.docker.internal:11434/v1
```

To keep a record of every request and response sent to the LLM (with token usage), add `--log /data/logs/api.jsonl` or set `GENESTUDY_LOG`. One JSON line per event; the file contains genome-derived data, so keep it private.

Any other OpenAI-compatible endpoint: `--provider openai --model <name> --base-url <url>` with `OPENAI_API_KEY` set.

No data? Generate a synthetic file:

```bash
docker run --rm -v ~/my-genome:/data genestudy synthetic sample.txt
```

## Without Docker

```bash
pip install -e ".[all,dev]"
genestudy --help
pytest
```
