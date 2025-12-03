import requests
import pandas as pd
import argparse

def list_kegg_pathways(organism: str = "hsa") -> pd.DataFrame:
    """
    Get all KEGG pathways for a given organism.

    Returns a DataFrame with columns:
    - pathway_id  (e.g. 'hsa00010')
    - name        (e.g. 'Glycolysis / Gluconeogenesis')
    - full_text   (full description string)
    """
    url = f"https://rest.kegg.jp/list/pathway/{organism}"
    r = requests.get(url)
    r.raise_for_status()

    rows = []
    for line in r.text.splitlines():
        line = line.strip()
        if not line:
            continue

        # Expect something like:
        # "hsa00010 Glycolysis / Gluconeogenesis - Homo sapiens (human)"
        parts = line.split(None, 1)  # split on whitespace, max 1
        if len(parts) < 2:
            continue

        pathway_id, desc = parts[0], parts[1]

        # Take everything before the " - " as the pathway name
        name = desc.split(" - ")[0].strip()

        rows.append({
            "pathway_id": pathway_id,
            "name": name,
            "full_text": desc,
        })

    return pd.DataFrame(rows)


def get_kegg_gene_id(gene_symbol: str, organism: str = "hsa") -> str:
    """
    Convert an official gene symbol to a KEGG gene ID.
    
    Args:
        gene_symbol: Official gene symbol (e.g. 'ASXL1', 'TP53')
        organism: Organism code (default: 'hsa' for human)
    
    Returns:
        KEGG gene ID (e.g. 'hsa:80201') or None if not found
    """
    url = f"https://rest.kegg.jp/find/{organism}/{gene_symbol}"
    r = requests.get(url)
    
    if r.status_code == 404:
        print(f"Gene symbol '{gene_symbol}' not found in KEGG")
        return None
    
    r.raise_for_status()
    
    # Parse the response to find exact matches
    for line in r.text.splitlines():
        line = line.strip()
        if not line:
            continue
        
        # Format is: "hsa:80201    ASXL1, BOPS; additional sex combs like 1, transcriptional regulator (Drosophila); K11647 ..."
        parts = line.split(None, 1)
        if len(parts) < 2:
            continue
        
        gene_id = parts[0]
        description = parts[1]
        
        # Check if the gene symbol appears at the start of the description
        # (to avoid partial matches)
        desc_parts = description.split(";")[0].split(",")
        symbols = [s.strip() for s in desc_parts]
        
        if gene_symbol.upper() in [s.upper() for s in symbols]:
            return gene_id
    
    return None


def get_pathways_for_gene(gene_id: str) -> set:
    """
    Get all pathway IDs that contain a specific gene.
    
    Args:
        gene_id: KEGG gene ID (e.g. 'hsa:80201')
    
    Returns:
        Set of pathway IDs (e.g. {'hsa00010', 'hsa00020'})
    """
    url = f"https://rest.kegg.jp/link/pathway/{gene_id}"
    r = requests.get(url)
    r.raise_for_status()
    
    pathway_ids = set()
    for line in r.text.splitlines():
        line = line.strip()
        if not line:
            continue
        
        # Format is: "hsa:80201    path:hsa00010"
        parts = line.split()
        if len(parts) >= 2:
            pathway = parts[1].replace("path:", "")
            pathway_ids.add(pathway)
    
    return pathway_ids


def list_kegg_pathways_filtered(df_pathways, 
                                gene_id: str = None, 
                                gene_symbol: str = None, organism='hsa') -> pd.DataFrame:
    """
    Get KEGG pathways for an organism, optionally filtered by a query gene.
    
    Args:
        organism: Organism code (default: 'hsa' for human)
        gene_id: Optional KEGG gene ID to filter by (e.g. 'hsa:80201')
        gene_symbol: Optional official gene symbol to filter by (e.g. 'ASXL1', 'TP53')
                    If both gene_id and gene_symbol are provided, gene_id takes precedence
    
    Returns:
        DataFrame with columns: pathway_id, name, full_text
    """
    # Determine which gene to use for filtering
    query_gene_id = gene_id
    
    
    if query_gene_id is None and gene_symbol is not None:
        # Look up the KEGG gene ID from the symbol
        query_gene_id = get_kegg_gene_id(gene_symbol, organism)
        if query_gene_id is None:
            print(f"Warning: Could not find KEGG ID for symbol '{gene_symbol}', returning all pathways")
            return df_pathways
    
    # If no gene filter, return all pathways
    if query_gene_id is None:
        return df_pathways
    
    # Get pathways containing the query gene
    gene_pathways = get_pathways_for_gene(query_gene_id)
    
    # Filter the dataframe
    df_filtered = df_pathways[df_pathways['pathway_id'].isin(gene_pathways)].copy()
    
    return df_filtered

def filter_pathways_by_gene(all_kegg_pathways_df, pathways_list, gene_symbol, organism='hsa'):
    gene_pathways = list_kegg_pathways_filtered(all_kegg_pathways_df, gene_symbol=gene_symbol)
    gene_pathway_ids = gene_pathways['pathway_id'].values.tolist()
    pathways_to_keep = []
    for pathway in pathways_list:
        if pathway['pathway_id'] in gene_pathway_ids:
            pathways_to_keep.append(pathway['pathway_id'])
    return pathways_to_keep


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument('--input_gene', type=str, required=True)
    parser.add_argument('--output_pathways_csv', type=str, required=True)
    args = parser.parse_args()

    official_gene_symbol = args.input_gene

    print("\n" + "="*60)
    print("Example 3: Filter by gene symbol")
    print("="*60)
    df_filtered_symbol = list_kegg_pathways_filtered("hsa", gene_symbol=official_gene_symbol)
    print(f"\nPathways containing {official_gene_symbol}:")
    print(df_filtered_symbol)
    print(f"\nTotal pathways: {len(df_filtered_symbol)}")

    df_filtered_symbol.to_csv(args.output_pathways_csv, index=False)
