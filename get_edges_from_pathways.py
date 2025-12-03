import requests
import xml.etree.ElementTree as ET
import pandas as pd
from typing import Dict, List, Tuple
import time
import argparse
from tqdm import tqdm

def get_ncbi_id_from_kegg(kegg_id: str) -> str:
    """
    Get NCBI Gene ID from KEGG gene ID.
    
    Args:
        kegg_id: KEGG gene ID (e.g., 'hsa:124')
    
    Returns:
        NCBI Gene ID (e.g., '124')
    """
    try:
        url = f"https://rest.kegg.jp/get/{kegg_id}"
        r = requests.get(url)
        r.raise_for_status()
        
        # Parse DBLINKS section for NCBI-GeneID
        for line in r.text.split('\n'):
            if 'NCBI-GeneID:' in line:
                ncbi_id = line.split('NCBI-GeneID:')[1].strip()
                return ncbi_id
        
        # If no NCBI-GeneID found, the numeric part of KEGG ID often matches
        # e.g., hsa:124 -> 124
        return kegg_id.split(':')[1] if ':' in kegg_id else kegg_id
        
    except Exception as e:
        print(f"Warning: Could not fetch NCBI ID for {kegg_id}: {e}")
        return kegg_id.split(':')[1] if ':' in kegg_id else kegg_id


def get_gene_info_from_ncbi(ncbi_id: str) -> Tuple[str, List[str]]:
    """
    Get official gene symbol and aliases from NCBI.
    
    Args:
        ncbi_id: NCBI Gene ID (e.g., '124')
    
    Returns:
        Tuple of (official_symbol, [aliases])
    """
    try:
        # Use NCBI E-utilities esummary endpoint
        url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
        params = {
            'db': 'gene',
            'id': ncbi_id,
            'retmode': 'json'
        }
        
        r = requests.get(url, params=params)
        r.raise_for_status()
        data = r.json()
        
        # Navigate the response structure
        if 'result' in data and ncbi_id in data['result']:
            gene_data = data['result'][ncbi_id]
            
            # Check if this is an error response
            if 'error' in gene_data:
                print(f"NCBI error for gene {ncbi_id}: {gene_data.get('error')}")
                return (None, [])
            
            # Official symbol - try multiple possible field names
            official_symbol = None
            if 'nomenclaturesymbol' in gene_data:
                official_symbol = gene_data['nomenclaturesymbol']
            elif 'name' in gene_data:
                official_symbol = gene_data['name']
            
            # Debug: print what we got
            if official_symbol is None:
                print(f"Debug: Available fields for {ncbi_id}: {list(gene_data.keys())}")
            
            # Aliases from 'otheraliases' field (comma-separated string)
            aliases = []
            other_aliases = gene_data.get('otheraliases', '')
            if other_aliases:
                aliases = [alias.strip() for alias in other_aliases.split(',')]
            
            # Also check 'otherdesignations' which sometimes has additional names
            other_designations = gene_data.get('otherdesignations', '')
            if other_designations:
                designations = [d.strip() for d in other_designations.split('|')]
                # Only add if not too long (to avoid full names)
                aliases.extend([d for d in designations if len(d) < 20 and d not in aliases])
            
            # Remove duplicates and the official symbol from aliases
            aliases = list(set(aliases))
            if official_symbol in aliases:
                aliases.remove(official_symbol)
            
            return (official_symbol, aliases)
        else:
            print(f"Debug: NCBI response structure for {ncbi_id}: {data}")
        
        return (None, [])
        
    except Exception as e:
        print(f"Warning: Could not fetch gene info from NCBI for {ncbi_id}: {e}")
        return (None, [])


def build_gene_symbol_and_alias_maps(gene_ids: list, organism_prefix: str = "hsa") -> Tuple[Dict[str, str], Dict[str, List[str]]]:
    """
    Build mappings from KEGG gene IDs to official symbols and aliases.
    
    Args:
        gene_ids: List of numeric KEGG gene IDs (e.g., ['124', '125'])
        organism_prefix: KEGG organism prefix (e.g., 'hsa')
    
    Returns:
        Tuple of (kegg_to_symbol, kegg_to_aliases) dictionaries
    """
    kegg_to_symbol = {}
    kegg_to_aliases = {}
    
    for gid in gene_ids:
        kegg_id = f"{organism_prefix}:{gid}"
        
        # Step 1: Get NCBI ID from KEGG
        ncbi_id = get_ncbi_id_from_kegg(kegg_id)
        
        # Step 2: Get official symbol and aliases from NCBI
        official_symbol, aliases = get_gene_info_from_ncbi(ncbi_id)
        
        kegg_to_symbol[gid] = official_symbol
        kegg_to_aliases[gid] = aliases
        
    
    return kegg_to_symbol, kegg_to_aliases


def get_kegg_pathway_edges_with_symbols(pathway_id: str, organism_prefix: str = "hsa") -> Tuple[pd.DataFrame, Dict[str, List[str]], Dict[str, List[str]]]:
    """
    Fetch a KEGG pathway KGML and return edges DataFrame with official NCBI symbols,
    plus separate alias dictionaries.

    Returns:
        Tuple of:
        - edges_df: DataFrame with columns gene1_kegg, gene1_symbol, gene2_kegg, gene2_symbol, type, subtypes
        - gene1_aliases: Dict mapping gene1_kegg -> list of aliases
        - gene2_aliases: Dict mapping gene2_kegg -> list of aliases
    """
    # --- 1) Download KGML ---
    url = f"https://rest.kegg.jp/get/{pathway_id}/kgml"
    r = requests.get(url)
    r.raise_for_status()
    root = ET.fromstring(r.text)

    # --- 2) Collect all gene entries and their IDs ---
    entry_to_gene_ids = {}
    all_gene_ids = set()

    for entry in root.findall("entry"):
        if entry.get("type") != "gene":
            continue

        entry_id = entry.get("id")
        name_field = entry.get("name", "")  # e.g. "hsa:3098 hsa:5230"
        gene_ids = [
            token.split(":", 1)[1] if ":" in token else token
            for token in name_field.split()
        ]
        entry_to_gene_ids[entry_id] = gene_ids
        all_gene_ids.update(gene_ids)

    # --- 3) Fetch official symbols and aliases from NCBI ---
    print(f"Fetching symbols and aliases for {len(all_gene_ids)} unique genes from NCBI...")
    numeric_to_symbol, numeric_to_aliases = build_gene_symbol_and_alias_maps(
        list(all_gene_ids), organism_prefix
    )

    # --- 4) Parse relations and expand to gene–gene edges ---
    rows = []

    for rel in root.findall("relation"):
        e1 = rel.get("entry1")
        e2 = rel.get("entry2")
        rtype = rel.get("type", "")

        # we only care about relations where both ends are gene entries
        if e1 not in entry_to_gene_ids or e2 not in entry_to_gene_ids:
            continue

        subtypes = [
            st.get("name")
            for st in rel.findall("subtype")
            if st.get("name")
        ]
        subtypes_str = ";".join(subtypes)

        for g1 in entry_to_gene_ids[e1]:
            for g2 in entry_to_gene_ids[e2]:
                rows.append({
                    "gene1_kegg": f"{organism_prefix}:{g1}",
                    "gene1_symbol": numeric_to_symbol.get(g1),
                    "gene2_kegg": f"{organism_prefix}:{g2}",
                    "gene2_symbol": numeric_to_symbol.get(g2),
                    "type": rtype,
                    "subtypes": subtypes_str,
                })

    edges_df = pd.DataFrame(rows)
    
    # --- 5) Build alias dictionaries with full KEGG IDs as keys ---
    gene1_aliases = {f"{organism_prefix}:{gid}": aliases 
                     for gid, aliases in numeric_to_aliases.items()}
    gene2_aliases = gene1_aliases.copy()  # Same mapping for both
    
    return edges_df, gene1_aliases, gene2_aliases


# ---- Example: human glycolysis / gluconeogenesis ----

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('--gene_pathways_input_csv', type=str, required=True)
    parser.add_argument('--gene_edges_output_csv', type=str, required=True)
    args = parser.parse_args()

    gene_pathways_df = pd.read_csv(args.gene_pathways_input_csv)
    all_gene_edges = []
    for gene_pathway_id in tqdm(gene_pathways_df['pathway_id'].values.tolist()):
        edges_df, gene1_aliases, gene2_aliases = get_kegg_pathway_edges_with_symbols(gene_pathway_id, organism_prefix="hsa")

        # We don't use gene1_aliases nor gene2_aliases since our code up to this point only uses the official gene symbol
        all_gene_edges.append(edges_df)
    
    pd.concat(all_gene_edges).to_csv(args.gene_edges_output_csv, index=False)