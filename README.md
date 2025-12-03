
## Steps to run the code

1. Unzip 2541_datasets.zip

2. Unzip the `Homo_sapiens.gene_info.gz` in this repo

3. Make sure all gene names in the `dsr1_structured.csv` use the **official** gene symbol from NCBI by running: `python 1_transform_gwas_csv.py --input_csv dsr1_structured.csv --output_csv dsr1_structured_transformed.csv`

4. Given a gene, we can extract all the pathways that this gene is involed in by running `python 2_get_pathways_from_gene.py --input_gene <INPUT GENE OF INTEREST> --output_pathways_csv <OUTPUT PATH (e.g) egfr_pathways.csv>`

5. Given a pathways csv from `2_get_pathways_from_gene`, we can extract all the gene edges from that pathway by running `python 3_get_edges_from_pathways.py --gene_pathways_input_csv <OUTPUT PATH FROM 2_get_pathways_from_gene.py> --gene_edges_output_csv <GENE EDGES OUTPUT PATH>`

6. Run `prompts_extraction_pipeline.py` to extract the prompts from our framework

7. Run `launch_llm_prompts.py` with an OpenAI API key to extract the LLM responses for each prompt

8. Run `evaluate_correct_txts_original.ipynb` to evaluate responses on the in-house dataset, and `evaluate_correct_txts_weeks.ipynb` to evaluate on the weeks dataset

9. Run `evaluate_brier_scores.py` to compute the Brier score evaluation