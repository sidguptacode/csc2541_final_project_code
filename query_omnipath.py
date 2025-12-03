"""
OmniPath Gene Network Query Tool
Query OmniPath and visualize gene regulatory networks
"""

import pandas as pd
import networkx as nx
# import matplotlib.pyplot as plt
import requests
import gzip
import pickle
from pathlib import Path
from typing import List, Optional, Dict, Tuple
from omnipath import interactions


# =============================================================================
# GENE SYMBOL <-> UNIPROT ID CONVERSION
# =============================================================================

def get_uniprot_from_gene(gene: str, species: str = 'human') -> str:
    """Convert gene symbol to UniProt ID."""
    url = "http://mygene.info/v3/query"
    params = {'q': gene, 'species': species, 'fields': 'uniprot', 'size': 1}
    
    try:
        data = requests.get(url, params=params).json()
        
        if 'hits' in data and len(data['hits']) > 0:
            uniprot_data = data['hits'][0].get('uniprot', {})
            
            if isinstance(uniprot_data, dict):
                uniprot_id = uniprot_data.get('Swiss-Prot', uniprot_data.get('TrEMBL', ''))
            else:
                uniprot_id = uniprot_data
            
            if uniprot_id:
                print(f"  {gene} → {uniprot_id}")
                return uniprot_id
        
        print(f"  WARNING: No UniProt ID found for {gene}")
        return gene
        
    except Exception as e:
        print(f"  ERROR: {e}")
        return gene


def batch_genes_to_uniprot(genes: List[str], species: str = 'human') -> Dict[str, str]:
    """Convert multiple gene symbols to UniProt IDs."""
    url = "http://mygene.info/v3/query"
    query = ' OR '.join([f'symbol:{g}' for g in genes])
    params = {'q': query, 'species': species, 'fields': 'symbol,uniprot', 'size': len(genes)}
    
    mapping = {}
    
    try:
        data = requests.get(url, params=params).json()
        
        for hit in data.get('hits', []):
            symbol = hit.get('symbol', '').upper()
            uniprot_data = hit.get('uniprot')
            
            if uniprot_data:
                if isinstance(uniprot_data, dict):
                    uniprot_id = uniprot_data.get('Swiss-Prot', uniprot_data.get('TrEMBL', ''))
                else:
                    uniprot_id = uniprot_data
                
                if uniprot_id:
                    mapping[symbol] = uniprot_id
        
        return mapping
        
    except Exception as e:
        print(f"  ERROR: {e}")
        return {}


def download_uniprot_mapping(cache_file: str = 'human_uniprot_gene_mapping.pkl') -> Dict[str, str]:
    """Download and cache complete UniProt->Gene mapping (one-time)."""
    cache_path = Path(cache_file)
    
    # Use cached file if exists
    if cache_path.exists():
        print(f"  Loading cached mapping...")
        with open(cache_file, 'rb') as f:
            return pickle.load(f)
    
    print("  Downloading UniProt->Gene mapping (~2 min, one-time)...")
    
    url = "https://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/idmapping/by_organism/HUMAN_9606_idmapping.dat.gz"
    
    mapping = {}
    
    try:
        response = requests.get(url, stream=True)
        
        with gzip.open(response.raw, 'rt') as f:
            for line in f:
                parts = line.strip().split('\t')
                if len(parts) >= 3 and parts[1] == 'Gene_Name':
                    mapping[parts[0]] = parts[2]
        
        print(f"  Downloaded {len(mapping)} mappings")
        
        # Cache for future use
        with open(cache_file, 'wb') as f:
            pickle.dump(mapping, f)
        
        return mapping
    
    except Exception as e:
        print(f"  ERROR: {e}")
        return {}


def batch_uniprot_to_genes(uniprot_ids: List[str]) -> Dict[str, str]:
    """Convert UniProt IDs to gene symbols using cached mapping."""
    full_mapping = download_uniprot_mapping()
    
    mapping = {}
    for uid in uniprot_ids:
        mapping[uid] = full_mapping.get(uid, uid)
    
    converted = sum(1 for v in mapping.values() if v in full_mapping.values())
    print(f"  Converted {converted}/{len(uniprot_ids)} IDs to gene symbols")
    
    return mapping


# =============================================================================
# NETWORK BUILDING
# =============================================================================

def get_gene_network(full_db, gene: str, max_edges: int, hops: int = 1, organism: str = 'human') -> nx.DiGraph:
    """Build regulatory network around a gene."""
    
    # Convert gene to UniProt ID
    uniprot_id = get_uniprot_from_gene(gene, species=organism)
    if uniprot_id == gene:
        return nx.DiGraph()

    # Expand network by hops
    all_ids = {uniprot_id}
    all_interactions = []
    ids_to_query = {uniprot_id}
    
    for hop in range(hops):
        hop_df = full_db[
            full_db['source'].isin(ids_to_query) | 
            full_db['target'].isin(ids_to_query)
        ].copy()
        
        if len(hop_df) == 0:
            break
        
        all_interactions.append(hop_df)
        
        new_ids = set(hop_df['source'].unique()) | set(hop_df['target'].unique())
        ids_to_query = new_ids - all_ids
        all_ids.update(new_ids)
    
    if not all_interactions:
        return nx.DiGraph()
    
    combined_df = pd.concat(all_interactions, ignore_index=True).drop_duplicates()

    if len(combined_df) > max_edges:
        combined_df = combined_df.sample(frac=1).reset_index(drop=True)
        combined_df = combined_df.head(max_edges)

    # Convert UniProt IDs to gene symbols
    all_uniprots = list(set(combined_df['source'].unique()) | set(combined_df['target'].unique()))
    uniprot_to_gene = batch_uniprot_to_genes(all_uniprots)
    
    # Build graph
    G = nx.DiGraph()
    
    for _, row in combined_df.iterrows():
        source = uniprot_to_gene.get(row['source'], row['source'])
        target = uniprot_to_gene.get(row['target'], row['target'])
        
        sign = 0
        if row.get('is_stimulation', 0) and not row.get('is_inhibition', 0):
            sign = 1
        elif row.get('is_inhibition', 0) and not row.get('is_stimulation', 0):
            sign = -1
        
        G.add_edge(source, target, sign=sign)
    
    return G



# =============================================================================
# EXPORT
# =============================================================================

def export_to_dataframe(G: nx.DiGraph) -> pd.DataFrame:
    """Export network to DataFrame."""
    edges = []
    
    for source, target, data in G.edges(data=True):
        sign = data.get('sign', 0)
        
        edges.append({
            'source': source,
            'target': target,
            'sign': sign,
            'type': 'activation' if sign > 0 else 'inhibition' if sign < 0 else 'unknown'
        })
    
    return pd.DataFrame(edges)

# =============================================================================
# EXAMPLES
# =============================================================================

def query_gene_on_omnipath(full_db, gene_symbol, max_edges):
    G = get_gene_network(full_db, gene_symbol, max_edges=max_edges, hops=1)
    df = export_to_dataframe(G)
    df = df.rename(columns={'source': 'gene1_symbol', 'target': 'gene2_symbol', 'type': 'subtypes'})
    df = df[df['subtypes'].isin(['activation', 'inhibition'])]
    return df

