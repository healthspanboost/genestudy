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

Add [Reactome](https://reactome.org) pathways (plus NCBI gene info, enzyme cofactors and gene regulation, ~60 MB) to see which biological pathways your findings touch:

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

### Investigations

Ask in your own words. genestudy works out what kind of question it is, finds the
matching terms in its databases, shows you that framing, and then searches the biology
behind it step by step: which genes and molecules are involved, whether you carry
variants in them, and which non-medical options research supports.

```bash
docker run --rm -it -e ANTHROPIC_API_KEY -v ~/my-genome:/data genestudy investigate "how do I eat ghee without raising my ApoB?"
```

Questions it handles: why you have a trait or condition, how a food or habit affects a
trait, how to improve something (e.g. sleep), and why a lab value is high or low ("my
homocysteine is 14 µmol/L"; judged against clinical and functional ranges in
`src/genestudy/data/lab_ranges.tsv`). "Do I need more folate?" or "is high-dose
vitamin A safe for me?" get a shorter check: your variants at the genes that process
it, its safe upper limit, and research on that one remedy. Risk questions, single
SNPs or genes, and carrier status get a quick answer from the databases alone; drug
dosing, diagnoses and other people's genomes are out of scope.

Before anything costly runs, it shows how it understood the question and the database
terms it will use, each with how many of your variants it touches. Press Enter to start,
type numbers to choose other terms (e.g. `1,3`), or type a correction. `--yes` skips
this (as does running without a terminal). If your question had several parts, the main
one runs first and the others are offered afterwards.

It prints a short answer and writes a folder in `~/my-genome/reports/` with
`report.md`, `tree.json` and `tree.html` (open it in a browser to see every step and
its sources; works offline). In `chat`, the agent confirms the framing with you before
starting one.

- `--mode quick | standard | deep`: how far it searches (standard: 30 steps, ~$0.40-2.00
  at `balanced`, stops at $2). `--max-cost 5` raises the ceiling; `0` removes it.
- Before it starts, it shows the model for each step, where data goes and the estimated cost.
- Remedies come only from PubMed papers actually retrieved during the run. Searches go
  to NCBI and contain biology terms only, never your genotypes. `--no-pubmed` turns this
  off (and it is off with the `local` preset); remedies are then not researched.
- Expect several minutes per investigation. Run `genestudy fetch-reactome` first:
  without its metabolism and gene regulation data, foods can't be traced and regulators
  can't be checked (it warns you).

### Choosing models

Pick a preset with `--preset` (or `preset = ...` in a `genestudy.toml` config file; see
`genestudy.example.toml` for per-job overrides). The chat shows which model is used,
where your data goes and the estimated cost before you start, and the actual cost after
each answer.

| Preset | Models | Data goes to | Typical chat question |
|---|---|---|---|
| `best` | Claude Opus 5.5 | Anthropic | ~$0.04-0.18 |
| `balanced` (default) | Sonnet 5.5; Haiku 5.5 for investigation steps | Anthropic | ~$0.02-0.09 |
| `budget` | Claude Haiku 5.5 | Anthropic | under $0.01 |
| `local` | Ollama (default `llama3.1`) | nowhere: your machine | free |

Costs are estimates from list prices (2026-11) and will be replaced with measured
figures. To keep a record of every request and response sent to the LLM (with token usage), add `--log /data/logs/api.jsonl` or set `GENESTUDY_LOG`. One JSON line per event; the file contains genome-derived data, so keep it private.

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

## Data sources and credits

genestudy ships **no data**. Each user's copy downloads these public resources directly
from their providers and builds a local database. We are grateful to the teams who
make them freely available. If you publish work that uses genestudy, please cite the
resources you relied on, using the citation each provider asks for (linked below).

| Resource | Provider | Used for | License |
|---|---|---|---|
| [GWAS Catalog](https://www.ebi.ac.uk/gwas/) | NHGRI-EBI | SNP-trait associations | Free to use, [EMBL-EBI terms](https://www.ebi.ac.uk/about/terms-of-use) |
| [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/) | NCBI | Clinically classified variants | Public domain ([NCBI policy](https://www.ncbi.nlm.nih.gov/home/about/policies/)) |
| [Reactome](https://reactome.org) | Reactome consortium | Pathways and reactions | [CC0](https://reactome.org/license) |
| [NCBI Gene](https://www.ncbi.nlm.nih.gov/gene/) | NCBI | Gene symbols and descriptions | Public domain ([NCBI policy](https://www.ncbi.nlm.nih.gov/home/about/policies/)) |
| [HGNC](https://www.genenames.org) | HUGO Gene Nomenclature Committee | Official gene names | Free to use, [HGNC terms](https://www.genenames.org/about/) |
| [ChEBI](https://www.ebi.ac.uk/chebi/) | EMBL-EBI | Molecule names and synonyms | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) (attribution required) |
| [UniProt](https://www.uniprot.org) | UniProt Consortium | Enzyme cofactors | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) (attribution required) |
| [CollecTRI](https://github.com/saezlab/CollecTRI) via [OmniPath](https://omnipathdb.org) | Saez-Rodriguez lab | Which transcription factors regulate each gene | Licenses of its underlying resources; downloaded with OmniPath's filter for resources that permit commercial use |
| [PubMed](https://pubmed.ncbi.nlm.nih.gov) / [PMC](https://www.ncbi.nlm.nih.gov/pmc/) (E-utilities) | NCBI | Live literature search during investigations; nothing is stored beyond a local cache | Abstracts: [NCBI policy](https://www.ncbi.nlm.nih.gov/home/about/policies/); full texts: each article's own license |

How to cite: [GWAS Catalog](https://www.ebi.ac.uk/gwas/docs/about),
[ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/docs/maintenance_use/),
[Reactome](https://reactome.org/cite),
[NCBI Gene](https://www.ncbi.nlm.nih.gov/gene/),
[HGNC](https://www.genenames.org/about/),
[ChEBI](https://www.ebi.ac.uk/chebi/aboutChebiForward.do),
[UniProt](https://www.uniprot.org/help/publications),
CollecTRI (Müller-Dott et al., *Nucleic Acids Research* 2023, [repository](https://github.com/saezlab/CollecTRI)).

Three tables are curated in this repository (`src/genestudy/data/`) and welcome
corrections: **lab reference ranges** for 129 blood and urine tests, compiled by the
maintainers, with a clinical range (conventional lab range) and a functional range (a
narrower holistic range; not a medical standard) for each sex; **nutrient-sensing
regulators** (each row cites a review by PMID); and
**safe upper intake limits** (Institute of Medicine / National Academies Dietary
Reference Intakes for adults, as summarised by the
[NIH Office of Dietary Supplements](https://ods.od.nih.gov/HealthInformation/nutrientrecommendations.aspx)).

23andMe is a trademark of 23andMe, Inc. genestudy is an independent project, not
affiliated with or endorsed by 23andMe or any of the providers above.
