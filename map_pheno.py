import os
import json
import re
from typing import List, Dict, Tuple, Optional

import pandas as pd
import requests
from openai import OpenAI


KEGG_BASE_URL = "https://rest.kegg.jp"


def kegg_request(operation: str, *args: str, timeout: int = 20) -> str:
    url = "/".join([KEGG_BASE_URL, operation] + list(args))
    resp = requests.get(url, timeout=timeout)
    resp.raise_for_status()
    return resp.text


def find_diseases_by_name(query: str, max_hits: int = 5) -> List[Tuple[str, str]]:
    if not query:
        return []

    text = kegg_request("find", "disease", query)
    hits: List[Tuple[str, str]] = []

    for line in text.strip().splitlines():
        parts = line.split("\t")
        if len(parts) < 2:
            continue

        dis_id = parts[0].strip()          
        name = parts[1].split(";", 1)[0].strip()
        hits.append((dis_id, name))

    return hits[:max_hits]


def get_disease_pathways_via_get(disease_id: str) -> List[Tuple[str, str]]:
    """
    Returns: list of (pathway_id, pathway_name).
    """
    text = kegg_request("get", disease_id)

    pathways: List[Tuple[str, str]] = []
    current_field: Optional[str] = None

    for line in text.splitlines():
        if not line.strip():
            continue

        field = line[:12].strip()
        content = line[12:].strip()

        if field:
            current_field = field

        if current_field == "PATHWAY":
            parts = content.split(None, 1)
            if len(parts) == 2:
                pw_id, pw_name = parts
                pathways.append((pw_id, pw_name))

    return pathways


def load_kegg_pathways_csv(path: str) -> pd.DataFrame:
    df = pd.read_csv(path)
    df["pathway_id"] = df["pathway_id"].astype(str).str.strip()
    return df


def make_pathway_text_dict(pathways_df: pd.DataFrame) -> Dict[str, str]:
    """
    """
    return pathways_df.set_index("pathway_id")["full_text"].to_dict()



def parse_response_to_json(response):
    
    response = response.strip()
    
    
    if response.startswith("```json"):
        response = response[7:]
    elif response.startswith("```"):
        response = response[3:]
    
    
    if response.endswith("```"):
        response = response[:-3]
    
    
    response = response.strip()
    
    try:
        answer = json.loads(response)
        return answer
    except json.decoder.JSONDecodeError as e:
        print("Error parsing JSON response:")
        print(response)
        print(e)
        return []


def get_related_pathways(phenotype, df_dict):
    """
    Call OpenAI to pick KEGG pathway IDs and names related to `phenotype`.
    
    Returns the raw JSON response content from the model.
    """
    client = OpenAI()
    
    response = client.chat.completions.create(
        model="gpt-5.1-2025-11-13",
        reasoning_effort="low",
        messages=[
            {
                "role": "system",
                "content": "Use the following list of pathways with IDs for your response" + str(df_dict)
            },
            {
                "role": "user",
                "content": """Which pathways (from the given list) are related to the provided phenotype? The pathways should be directly related, not just pathways for phenotypes that are correlated to the given phenotype. Output both the pathway names and IDs as a dictionary. Return your answer in JSON format. Phenotype: {phenotype}""".format(phenotype=phenotype)
            }
        ],
        seed=0
    )

    return response.choices[0].message.content


def get_related_pathways_openai(
    phenotype: str,
    pathway_text_dict: dict,
    top_k: int = 5,
    model: str = "o4-mini",
    dry_run: bool = False,
) -> list:
    """
    Call OpenAI to pick KEGG pathway IDs related to `phenotype`.
    
    Uses the new get_related_pathways function and parses the response.
    
    If dry_run=True, returns empty list without making actual API call.
    """
    if dry_run:
        
        return []
    
    
    raw_response = get_related_pathways(phenotype, pathway_text_dict)

    # Parse the response
    data = parse_response_to_json(raw_response)
    
    # pathway_ids = []
    
    # # Handle list of dictionaries format: [{'pathway_id': 'hsa00860', 'pathway_name': '...'}, ...]
    # if isinstance(data, list):
    #     for item in data:
    #         if isinstance(item, dict) and "pathway_id" in item:
    #             pathway_ids.append(item["pathway_id"])
    
    # # Handle dictionary format with pathway_id or pathway_ids keys
    # elif isinstance(data, dict):
    #     if "pathway_id" in data:
    #         pw_id = data["pathway_id"]
    #         if isinstance(pw_id, list):
    #             pathway_ids = pw_id
    #         else:
    #             pathway_ids = [pw_id]
    #     elif "pathway_ids" in data:
    #         pw_ids = data["pathway_ids"]
    #         if isinstance(pw_ids, list):
    #             pathway_ids = pw_ids
    #         else:
    #             pathway_ids = [pw_ids]
    
    # # Clean and filter pathway IDs
    # cleaned = [
    #     p for p in pathway_ids
    #     if isinstance(p, str) and p.startswith("hsa")
    # ]

    cleaned = list(data.keys())
    
    return cleaned


def map_phenotype_to_pathways(
    phenotype: str,
    pathways_df: pd.DataFrame,
    pathway_text_dict: Dict[str, str],
    max_disease_hits: int = 3,
    use_openai_fallback: bool = True,
    openai_top_k: int = 5,
    dry_run: bool = False,
) -> Tuple[pd.DataFrame, int]:
    phenotype_clean = phenotype.strip()

    rows = []
    llm_calls_count = 0

    # ---------- Step 1: KEGG disease-based mapping ----------
    # disease_hits = find_diseases_by_name(phenotype_clean, max_hits=max_disease_hits)

    # for dis_id, dis_name in disease_hits:
    #     pw_list = get_disease_pathways_via_get(dis_id)
    #     for pw_id, pw_name in pw_list:
    #         if not pw_id.startswith("hsa"):
    #             continue

    #         row = {
    #             "phenotype": phenotype_clean,
    #             "source": "kegg_disease",
    #             "kegg_disease_id": dis_id,
    #             "kegg_disease_name": dis_name,
    #             "pathway_id": pw_id,
    #             "pathway_name_from_disease": pw_name,
    #         }

    #         match = pathways_df[pathways_df["pathway_id"] == pw_id]
    #         if not match.empty:
    #             row["pathway_name"] = match["name"].iloc[0]
    #             row["pathway_full_text"] = match["full_text"].iloc[0]
    #         else:
    #             row["pathway_name"] = None
    #             row["pathway_full_text"] = None

    #         rows.append(row)

    if rows or not use_openai_fallback:
        return pd.DataFrame(rows), llm_calls_count

    # Would make an LLM call here
    llm_calls_count += 1
    
    llm_pathway_ids = get_related_pathways_openai(
        phenotype_clean,
        pathway_text_dict=pathway_text_dict,
        top_k=openai_top_k,
        dry_run=dry_run,
    )

    for pw_id in llm_pathway_ids:
        match = pathways_df[pathways_df["pathway_id"] == pw_id]

        if not match.empty:
            pathway_name = match["name"].iloc[0]
            pathway_full_text = match["full_text"].iloc[0]
        else:
            pathway_name = None
            pathway_full_text = None

        rows.append({
            "phenotype": phenotype_clean,
            "source": "openai_semantic",
            "kegg_disease_id": None,
            "kegg_disease_name": None,
            "pathway_id": pw_id,
            "pathway_name_from_disease": None,
            "pathway_name": pathway_name,
            "pathway_full_text": pathway_full_text,
        })


    return pd.DataFrame(rows), llm_calls_count


def map_many_phenotypes_to_pathways(
    phenotypes: List[str],
    pathways_df: pd.DataFrame,
    pathway_text_dict: Dict[str, str],
    max_disease_hits: int = 3,
    use_openai_fallback: bool = True,
    openai_top_k: int = 5,
    dry_run: bool = False,
) -> Tuple[Dict[str, List[Dict]], int]:
    """
    Convenience wrapper over multiple phenotypes.
    Returns (dictionary mapping phenotypes to pathway information, total_llm_calls_count)
    
    The dictionary has:
    - Keys: phenotype names (strings)
    - Values: list of dictionaries, each containing pathway information
    """
    result_dict = {}
    total_llm_calls = 0
    for idx, pheno in enumerate(phenotypes):
        print(f"Processing phenotype {idx + 1} of {len(phenotypes)}: {pheno}")
        cleaned_pheno = clean_trait_string(pheno)
        df_pheno, llm_count = map_phenotype_to_pathways(
            cleaned_pheno,
            pathways_df=pathways_df,
            pathway_text_dict=pathway_text_dict,
            max_disease_hits=max_disease_hits,
            use_openai_fallback=use_openai_fallback,
            openai_top_k=openai_top_k,
            dry_run=dry_run,
        )
        # Convert DataFrame to list of dictionaries
        if not df_pheno.empty:
            result_dict[pheno] = df_pheno.to_dict('records')
        else:
            result_dict[pheno] = []
        
        total_llm_calls += llm_count

    return result_dict, total_llm_calls



def clean_trait_string(trait: str) -> str:
    """
    Turn things like "30660_direct_bilirubin" into "direct bilirubin".
    """
    s = str(trait)
    if "_" in s:
        _, label = s.split("_", 1)
    else:
        label = s
    return label.replace("_", " ")


if __name__ == "__main__":
    
    pathways_df = load_kegg_pathways_csv("kegg_hsa_pathways.csv")
    pathway_text_dict = make_pathway_text_dict(pathways_df)
    dsr_df = pd.read_csv("weeks_et_al_processed.csv")

    raw_phenos = dsr_df["phenotype"].unique().tolist()
    cleaned_phenos = [clean_trait_string(p) for p in raw_phenos]

    results_dict3, llm_count3 = map_many_phenotypes_to_pathways(
        raw_phenos,
        pathways_df=pathways_df,
        pathway_text_dict=pathway_text_dict,
        dry_run=False,
    )
    
    # Save results to JSON file
    output_filename = "phenotype_pathway_mapping_weeks_et_al_results_nov29_01.json"
    with open(output_filename, 'w') as f:
        json.dump(results_dict3, f, indent=2)
    
    print(f"\nResults saved to {output_filename}")
    print(f"Total phenotypes processed: {len(results_dict3)}")
    print(f"Total LLM calls made: {llm_count3}")