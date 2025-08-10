# Tukey Morphism — Python port of R thesis code

This project reproduces and improves the R code used to enumerate finite relations, compute skeleton bimorphic forms,
compute domination numbers, and classify morphisms between relations.

## Setup

Create venv & install:

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## Run Example
```bash
python main.py --usize 5 --vsize 5 --batch 100000 --outdir data/output
```

## Outputs

- Morphisms_<UxV>.csv — boolean morphism matrix

- Skeleton_Characteristics_<UxV>.csv — info per unique skeleton relation

- optional graphs saved into data/output/graphs/