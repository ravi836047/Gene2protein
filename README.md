# Gene2protein

This project provides a Python-based CDK2 pipeline using Jupyter and VS Code. It follows the same workflow as the provided R code but uses Python and Ensembl REST API access for a VS Code-friendly project.

## Gene information

- Gene symbol: CDK2
- Ensembl ID: ENSG00000123374
- Biological context: cancer, drives cell cycle progression

## Files

- `gene2protein_pipeline.py`: Python script that fetches CDK2 transcripts, proteins, and protein-to-genome mapping from Ensembl and writes CSV outputs.
- `Gene2protein.ipynb`: Jupyter notebook that reads the generated CSV files and summarizes the CDK2 transcript/protein data.
- `transcripts.csv`: transcript metadata for CDK2.
- `proteins.csv`: protein metadata derived from CDK2 protein-coding transcripts.
- `protein_genome_map.csv`: protein-to-genome mapping for CDK2 CDS exons.

