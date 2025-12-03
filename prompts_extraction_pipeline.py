import pandas as pd
import ast
from get_edges_from_pathway_n_randomedge import get_n_random_edges_from_pathways
from tqdm import tqdm
import pandas as pd
import ast
from get_pathways_from_gene import filter_pathways_by_gene
from get_edges_from_pathway_onerandomedge import get_one_random_edge_from_pathways
from query_omnipath import query_gene_on_omnipath
from omnipath import interactions
from tqdm import tqdm
import argparse
from get_edges_from_pathway_n_randomedge import get_n_random_edges_from_pathways
import json
import time

all_kegg_pathways_df = pd.read_csv("kegg_hsa_pathways.csv")
all_kegg_pathways = all_kegg_pathways_df.set_index("pathway_id")["full_text"].to_dict()

gwas_df = pd.concat([
    pd.read_csv('../gpt5_medium_confidences_weeks.csv'),
])

import json
all_phenotypes = list(set(gwas_df['phenotype'].values.tolist()))
with open('./phenotype_pathway_mapping_weeks_et_al_results_nov29_01.json', 'r') as fp:
    phenotypes_to_pathways_map = json.load(fp)

llm_queries_df = {
    'row_index': [],
    'edge_source': [],
    'prompt1': [],
    'prompt2': [],
    'prompt3': [],
    'gene1': [],
    'gene2': [],
    'subtype': []
}
full_db = interactions.AllInteractions.get(organisms='human')

for i, row in tqdm(gwas_df.iterrows(), total=len(gwas_df)):
    try:
        predicted_gene = row['gpt5_medium_predicted']
        phenotype = row['phenotype']

        phenotype_pathways = phenotypes_to_pathways_map[phenotype]
        gene_pathways = filter_pathways_by_gene(all_kegg_pathways_df, phenotype_pathways, gene_symbol=predicted_gene)

        if len(gene_pathways) != 0:
            edges_df = get_n_random_edges_from_pathways(gene_pathways, n=6)
            edges_df['source'] = 'branch1_kegg'
        else:
            edges_df_omnipath = query_gene_on_omnipath(full_db, predicted_gene, max_edges=3)
            edges_df_omnipath['source'] = 'branch2_omnipath'
            phenotype = row['phenotype']
            phenotype_pathway_ids = [p['pathway_id'] for p in phenotype_pathways]
            edges_df_kegg = get_n_random_edges_from_pathways(phenotype_pathway_ids, n=3)
            edges_df_kegg['source'] = 'branch2_kegg'
            edges_df = pd.concat([
                edges_df_omnipath,
                edges_df_kegg
            ])

        if len(edges_df) == 0:
            llm_queries_df['edge_source'].append('N/A')
            llm_queries_df['prompt1'].append('N/A')
            llm_queries_df['prompt2'].append('N/A')
            llm_queries_df['prompt3'].append('N/A')
            llm_queries_df['gene1'].append('N/A')
            llm_queries_df['gene2'].append('N/A')
            llm_queries_df['subtype'].append('N/A')
            llm_queries_df['row_index'].append(i)
        else:
            for _, edge in edges_df.iterrows():
                if 'activation' in edge['subtypes']:
                    subtype = 'activation'
                    opposite_subtype = 'inhibition'
                elif 'inhibition' in edge['subtypes']:
                    subtype = 'inhibition'
                    opposite_subtype = 'activation'
                else:
                    continue

                gene1 = edge['gene1_symbol']
                gene2 = edge['gene2_symbol']
                llm_queries_df['edge_source'].append(edge['source'])
                llm_queries_df['gene1'].append(gene1)
                llm_queries_df['gene2'].append(gene2)
                llm_queries_df['subtype'].append(subtype)
        
                if 'kegg' in edge['source']:
                    edge_pathway_id = edge['pathway_id']
                    pathway_name = all_kegg_pathways[edge_pathway_id]
                    llm_queries_df['prompt1'].append(f'In the pathway for "{pathway_name}", is there an interaction between {gene1} and {gene2}?')
                    llm_queries_df['prompt2'].append(f'In the pathway for "{pathway_name}", is there an inhibition interaction between {gene1}->{gene2}?')
                    llm_queries_df['prompt3'].append(f'In the pathway for "{pathway_name}", is there an activation interaction between {gene1}->{gene2}?')
                else:
                    llm_queries_df['prompt1'].append(f'Is there an interaction between {gene1} and {gene2}?')
                    llm_queries_df['prompt2'].append(f'Is there an inhibition interaction between {gene1}->{gene2}?')
                    llm_queries_df['prompt3'].append(f'Is there an activation interaction between {gene1}->{gene2}?')

                llm_queries_df['row_index'].append(i)
            if len(llm_queries_df['edge_source']) % 100 == 0:
                df = pd.DataFrame(llm_queries_df)
                df.to_csv('/home/baderlab/sgupta/csc2541_final_project/all_llm_prompts_nov28_v2weeks.csv', index=False)
    except Exception as e:
        print(f"Error! {e}")


df = pd.DataFrame(llm_queries_df)
df.to_csv('/home/baderlab/sgupta/csc2541_final_project/all_llm_prompts_nov28_v2weeks.csv', index=False)