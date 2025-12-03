import requests
import xml.etree.ElementTree as ET
import pandas as pd
from typing import Dict, List, Tuple
import argparse
import random

def get_ncbi_id_from_kegg(kegg_id: str) -> str:
    """Get NCBI Gene ID from KEGG gene ID."""
    try:
        url = f"https://rest.kegg.jp/get/{kegg_id}"
        r = requests.get(url)
        r.raise_for_status()
        
        for line in r.text.split('\n'):
            if 'NCBI-GeneID:' in line:
                ncbi_id = line.split('NCBI-GeneID:')[1].strip()
                return ncbi_id
        
        return kegg_id.split(':')[1] if ':' in kegg_id else kegg_id
        
    except Exception as e:
        print(f"Warning: Could not fetch NCBI ID for {kegg_id}: {e}")
        return kegg_id.split(':')[1] if ':' in kegg_id else kegg_id


def get_gene_info_batch_from_ncbi(ncbi_ids: List[str]) -> Dict[str, Tuple[str, List[str]]]:
    """Get official gene symbols and aliases from NCBI for multiple genes at once."""
    if not ncbi_ids:
        return {}
    
    try:
        url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
        params = {
            'db': 'gene',
            'id': ','.join(ncbi_ids),
            'retmode': 'json'
        }
        
        r = requests.get(url, params=params)
        r.raise_for_status()
        data = r.json()
        
        results = {}
        
        if 'result' not in data:
            return results
        
        for ncbi_id in ncbi_ids:
            if ncbi_id not in data['result']:
                results[ncbi_id] = (None, [])
                continue
            
            gene_data = data['result'][ncbi_id]
            
            if 'error' in gene_data:
                results[ncbi_id] = (None, [])
                continue
            
            official_symbol = None
            if 'nomenclaturesymbol' in gene_data:
                official_symbol = gene_data['nomenclaturesymbol']
            elif 'name' in gene_data:
                official_symbol = gene_data['name']
            
            aliases = []
            other_aliases = gene_data.get('otheraliases', '')
            if other_aliases:
                aliases = [alias.strip() for alias in other_aliases.split(',')]
            
            other_designations = gene_data.get('otherdesignations', '')
            if other_designations:
                designations = [d.strip() for d in other_designations.split('|')]
                aliases.extend([d for d in designations if len(d) < 20 and d not in aliases])
            
            aliases = list(set(aliases))
            if official_symbol in aliases:
                aliases.remove(official_symbol)
            
            results[ncbi_id] = (official_symbol, aliases)
        
        return results
        
    except Exception as e:
        print(f"Warning: Could not fetch gene info from NCBI: {e}")
        return {ncbi_id: (None, []) for ncbi_id in ncbi_ids}


def get_one_random_edge_from_pathway(pathway_id: str, organism_prefix: str = "hsa") -> pd.DataFrame:
    """
    Fetch one random edge from a KEGG pathway with subtype 'activation' or 'inhibition'.
    Returns empty DataFrame if no valid edges found.
    """
    try:
        # --- 1) Download KGML ---
        url = f"https://rest.kegg.jp/get/{pathway_id}/kgml"
        r = requests.get(url)
        r.raise_for_status()
        root = ET.fromstring(r.text)

        # --- 2) Collect all gene entries and their IDs ---
        entry_to_gene_ids = {}

        for entry in root.findall("entry"):
            if entry.get("type") != "gene":
                continue

            entry_id = entry.get("id")
            name_field = entry.get("name", "")
            gene_ids = [
                token.split(":", 1)[1] if ":" in token else token
                for token in name_field.split()
            ]
            entry_to_gene_ids[entry_id] = gene_ids

        # --- 3) Collect all possible edges with activation or inhibition ---
        potential_edges = []

        for rel in root.findall("relation"):
            e1 = rel.get("entry1")
            e2 = rel.get("entry2")
            rtype = rel.get("type", "")

            if e1 not in entry_to_gene_ids or e2 not in entry_to_gene_ids:
                continue

            subtypes = [
                st.get("name")
                for st in rel.findall("subtype")
                if st.get("name")
            ]
            subtypes_str = ";".join(subtypes)
            
            # Filter: only keep edges with 'activation' or 'inhibition' in subtypes
            if 'activation' not in subtypes_str and 'inhibition' not in subtypes_str:
                continue

            for g1 in entry_to_gene_ids[e1]:
                for g2 in entry_to_gene_ids[e2]:
                    potential_edges.append({
                        'g1': g1,
                        'g2': g2,
                        'type': rtype,
                        'subtypes': subtypes_str
                    })

        if not potential_edges:
            return pd.DataFrame()

        # --- 4) Pick one random edge ---
        selected_edge = random.choice(potential_edges)
        
        # --- 5) Fetch gene info only for the 2 genes in this edge ---
        genes_to_fetch = [selected_edge['g1'], selected_edge['g2']]
        
        # Get NCBI IDs
        ncbi_ids = []
        gene_to_ncbi = {}
        for gid in genes_to_fetch:
            kegg_id = f"{organism_prefix}:{gid}"
            ncbi_id = get_ncbi_id_from_kegg(kegg_id)
            ncbi_ids.append(ncbi_id)
            gene_to_ncbi[gid] = ncbi_id
        
        # Batch fetch gene info
        gene_info = get_gene_info_batch_from_ncbi(ncbi_ids)
        
        # Map to symbols
        g1_symbol, g1_aliases = gene_info.get(gene_to_ncbi[selected_edge['g1']], (None, []))
        g2_symbol, g2_aliases = gene_info.get(gene_to_ncbi[selected_edge['g2']], (None, []))
        
        # --- 6) Create DataFrame with one row ---
        edge_df = pd.DataFrame([{
            "pathway_id": pathway_id,
            "gene1_kegg": f"{organism_prefix}:{selected_edge['g1']}",
            "gene1_symbol": g1_symbol,
            "gene2_kegg": f"{organism_prefix}:{selected_edge['g2']}",
            "gene2_symbol": g2_symbol,
            "type": selected_edge['type'],
            "subtypes": selected_edge['subtypes'],
        }])
        
        return edge_df
        
    except Exception as e:
        print(f"Error processing pathway {pathway_id}: {e}")
        return pd.DataFrame()


def get_n_random_edges_from_pathways(pathways_list: List[str], n: int) -> pd.DataFrame:
    """
    Get n random edges with 'activation' or 'inhibition' subtype from pathways.
    Tries pathways until n valid edges are collected.
    
    Args:
        pathways_list: List of pathway IDs
        n: Number of random edges to collect
    
    Returns:
        DataFrame with n edges (or fewer if not enough edges available)
    """
    # Shuffle pathways to ensure randomness
    shuffled_pathways = pathways_list.copy()
    random.shuffle(shuffled_pathways)
    
    collected_edges = []
    pathway_idx = 0
    
    while len(collected_edges) < n and pathway_idx < len(shuffled_pathways):
        pathway_id = shuffled_pathways[pathway_idx]
        
        edge_df = get_one_random_edge_from_pathway(pathway_id, organism_prefix="hsa")
        
        if not edge_df.empty:
            collected_edges.append(edge_df)
        
        pathway_idx += 1
    
    if len(collected_edges) == 0:
        return pd.DataFrame()
    
    # if len(collected_edges) < n:
    #     print(f"\nWarning: Only found {len(collected_edges)} edges out of requested {n}")
    
    result_df = pd.concat(collected_edges, ignore_index=True)
    
    return result_df


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('--gene_pathways_input_csv', type=str, required=True)
    parser.add_argument('--gene_edges_output_csv', type=str, required=True)
    parser.add_argument('--n', type=int, default=1,
                        help='Number of random edges to collect (default: 1)')
    parser.add_argument('--seed', type=int, default=None, 
                        help='Random seed for reproducibility')
    args = parser.parse_args()

    # Set random seed if provided
    if args.seed is not None:
        random.seed(args.seed)
    
    gene_pathways_df = pd.read_csv(args.gene_pathways_input_csv)
    pathways_list = gene_pathways_df['pathway_id'].values.tolist()
    
    random_edges = get_n_random_edges_from_pathways(pathways_list, args.n)
    
    if not random_edges.empty:
        random_edges.to_csv(args.gene_edges_output_csv, index=False)
        print(f"\nSaved {len(random_edges)} random edges to {args.gene_edges_output_csv}")
        print("\nEdge details:")
        print(random_edges.to_string(index=False))
    else:
        print("No valid edges found!")