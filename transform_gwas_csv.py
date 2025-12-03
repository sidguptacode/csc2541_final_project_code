import pandas as pd
import ast
import requests
import time
from typing import Dict, List, Set
import sys
import argparse

def build_ncbi_mapping(gene_info_file: str = "Homo_sapiens.gene_info") -> Dict[str, str]:
    """Build gene mapping from NCBI gene_info file."""
    print("Loading NCBI gene database...")
    
    df = pd.read_csv(
        gene_info_file,
        sep='\t',
        dtype=str,
        usecols=['#tax_id', 'GeneID', 'Symbol', 'Synonyms', 'dbXrefs'],
        na_values=['-']
    )
    
    df = df[df['#tax_id'] == '9606'].copy()
    print(f"Loaded {len(df)} human genes from NCBI")
    
    gene_map = {}
    
    for idx, row in df.iterrows():
        symbol = row['Symbol']
        
        # Official symbol -> itself
        gene_map[symbol] = symbol
        
        # Entrez ID -> symbol
        gene_map[row['GeneID']] = symbol
        
        # Synonyms -> symbol
        if pd.notna(row['Synonyms']):
            for syn in row['Synonyms'].split('|'):
                syn = syn.strip()
                if syn and syn not in gene_map:
                    gene_map[syn] = symbol
        
        # Ensembl IDs -> symbol
        if pd.notna(row['dbXrefs']):
            for ref in row['dbXrefs'].split('|'):
                if ref.startswith('Ensembl:'):
                    ensembl_id = ref.replace('Ensembl:', '').strip()
                    gene_map[ensembl_id] = symbol
    
    print(f"Built NCBI mapping with {len(gene_map)} total identifiers")
    return gene_map

def query_ensembl_batch(ensembl_ids: List[str]) -> Dict[str, str]:
    """Query Ensembl REST API for gene symbols."""
    if not ensembl_ids:
        return {}
    
    print(f"Querying Ensembl API for {len(ensembl_ids)} unmapped ENSG IDs...")
    
    ensembl_map = {}
    batch_size = 200
    
    for i in range(0, len(ensembl_ids), batch_size):
        batch = ensembl_ids[i:i+batch_size]
        
        try:
            url = "https://rest.ensembl.org/lookup/id"
            headers = {
                "Content-Type": "application/json",
                "Accept": "application/json"
            }
            
            response = requests.post(url, json={"ids": batch}, headers=headers, timeout=30)
            
            if response.status_code == 200:
                results = response.json()
                
                for ensembl_id, info in results.items():
                    if info and 'display_name' in info:
                        symbol = info['display_name']
                        ensembl_map[ensembl_id] = symbol
                        print(f"  Ensembl API: {ensembl_id} -> {symbol}")
                    else:
                        ensembl_map[ensembl_id] = ensembl_id
                        print(f"  Ensembl API: {ensembl_id} (no symbol found)")
            else:
                print(f"  Warning: Ensembl API returned status {response.status_code}")
                for eid in batch:
                    ensembl_map[eid] = eid
            
            time.sleep(0.1)
            
        except Exception as e:
            print(f"  Error querying Ensembl: {e}")
            for eid in batch:
                if eid not in ensembl_map:
                    ensembl_map[eid] = eid
    
    return ensembl_map

def map_genes_comprehensive(df: pd.DataFrame, 
                           gene_info_file: str = "Homo_sapiens.gene_info",
                           use_ensembl_fallback: bool = True) -> pd.DataFrame:
    """Map genes using NCBI + Ensembl fallback."""
    
    # Step 1: Load NCBI mapping
    gene_map = build_ncbi_mapping(gene_info_file)
    
    # Step 2: Parse genes from YOUR data
    print("\nParsing genes from your data...")
    all_genes = set()
    candidate_genes_parsed = []
    true_genes_parsed = []
    
    for idx, row in df.iterrows():
        try:
            cand = ast.literal_eval(row['candidate_genes'])
            true = ast.literal_eval(row['true_genes'])
        except:
            cand = []
            true = []
        
        candidate_genes_parsed.append(cand)
        true_genes_parsed.append(true)
        
        all_genes.update(cand)
        all_genes.update(true)
    
    print(f"Found {len(all_genes)} unique genes in your data")
    
    # Step 3: Check which genes from YOUR data are in NCBI
    genes_in_ncbi = {g for g in all_genes if g in gene_map}
    genes_not_in_ncbi = all_genes - genes_in_ncbi
    
    print(f"\nNCBI Mapping Results:")
    print(f"  Genes found in NCBI: {len(genes_in_ncbi)}")
    print(f"  Genes NOT in NCBI: {len(genes_not_in_ncbi)}")
    
    # Step 4: Query Ensembl for unmapped ENSG IDs from YOUR data
    unmapped_ensg = [g for g in genes_not_in_ncbi if g.startswith('ENSG')]
    
    if use_ensembl_fallback and unmapped_ensg:
        print(f"\nQuerying Ensembl for {len(unmapped_ensg)} unmapped ENSG IDs from your data...")
        ensembl_map = query_ensembl_batch(unmapped_ensg)
        gene_map.update(ensembl_map)
    
    # Add unmapped genes to map (they map to themselves)
    for g in all_genes:
        if g not in gene_map:
            gene_map[g] = g
    
    # Step 5: Apply mapping
    print("\nApplying mappings to your dataframe...")
    mapped_candidate = []
    mapped_true = []
    
    for cand, true in zip(candidate_genes_parsed, true_genes_parsed):
        mapped_candidate.append([gene_map.get(g, g) for g in cand])
        mapped_true.append([gene_map.get(g, g) for g in true])
    
    # Create output
    df_out = df.copy()
    df_out['candidate_genes_mapped'] = mapped_candidate
    df_out['true_genes_mapped'] = mapped_true
    
    # Step 6: Show what actually changed IN YOUR DATA
    print("\n" + "="*60)
    print("MAPPING SUMMARY FOR YOUR DATA")
    print("="*60)
    
    # Count changes
    unchanged_genes = []
    changed_genes = []
    
    for gene in sorted(all_genes):
        mapped = gene_map.get(gene, gene)
        if gene == mapped:
            unchanged_genes.append(gene)
        else:
            changed_genes.append((gene, mapped))
    
    print(f"\nTotal unique genes in your data: {len(all_genes)}")
    print(f"Genes unchanged (already official symbols or not found): {len(unchanged_genes)}")
    print(f"Genes mapped to different symbols: {len(changed_genes)}")
    
    # Show what changed
    if changed_genes:
        print(f"\n{len(changed_genes)} genes from YOUR data were mapped:")
        print("-" * 60)
        for orig, mapped in sorted(changed_genes):
            print(f"  {orig} -> {mapped}")
    else:
        print("\nNo genes were changed (all are already official symbols)")
    
    # Show unmapped genes
    still_unmapped = [g for g in all_genes if g not in genes_in_ncbi and not g.startswith('ENSG')]
    if still_unmapped:
        print(f"\n{len(still_unmapped)} genes from YOUR data could not be mapped:")
        print("-" * 60)
        for gene in sorted(still_unmapped)[:20]:
            print(f"  {gene}")
        if len(still_unmapped) > 20:
            print(f"  ... and {len(still_unmapped) - 20} more")
    
    # Show ENSG IDs without symbols
    unmapped_ensg_final = [g for g in all_genes if g.startswith('ENSG') and gene_map.get(g, g) == g]
    if unmapped_ensg_final:
        print(f"\n{len(unmapped_ensg_final)} Ensembl IDs without official symbols:")
        print("-" * 60)
        for gene in sorted(unmapped_ensg_final)[:20]:
            print(f"  {gene} (likely novel transcript/lncRNA)")
        if len(unmapped_ensg_final) > 20:
            print(f"  ... and {len(unmapped_ensg_final) - 20} more")
    
    print("\n" + "="*60)
    
    return df_out

if __name__ == "__main__":
    parser = argparse.ArgumentParser()

    parser.add_argument('--input_csv', type=str, required=True)
    parser.add_argument('--output_csv', type=str, required=True)
    args = parser.parse_args()

    input_file = args.input_csv
    output_file = args.output_csv
    
    # Read data
    df = pd.read_csv(input_file)
    print(f"Loaded {len(df)} rows from input file")
    
    # Check required columns
    if 'candidate_genes' not in df.columns or 'true_genes' not in df.columns:
        print("\nError: Input file must have 'candidate_genes' and 'true_genes' columns")
        sys.exit(1)
    
    # Map genes
    df_mapped = map_genes_comprehensive(
        df,
        gene_info_file="Homo_sapiens.gene_info",
        use_ensembl_fallback=True
    )
    
    # Save
    df_mapped.to_csv(output_file, index=False)
    print(f"\n✓ Saved results to {output_file}")
    
    # Show sample
    print("\n" + "="*60)
    print("SAMPLE OF OUTPUT")
    print("="*60)
    cols = ['SNP', 'candidate_genes', 'candidate_genes_mapped', 
            'true_genes', 'true_genes_mapped']
    available = [c for c in cols if c in df_mapped.columns]
    print(df_mapped[available].head(3).to_string())