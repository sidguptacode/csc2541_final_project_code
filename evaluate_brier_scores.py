import pandas as pd
import json

df2 = pd.read_csv("all_llm_prompts_nov28_v2original.csv")
df= pd.read_csv("all_llm_responses_nov28_v2original.csv")

def extract_answer(json_str):
    if pd.isna(json_str):
        return None
    try:
        return int(json.loads(json_str)["answer"])  # "1"/"0" -> 1/0
    except Exception:
        return None  # or handle/log errors differently

# Create new columns
df["answer_prompt1"] = df["prompt1_resp"].apply(extract_answer)
df["answer_prompt2"] = df["prompt2_resp"].apply(extract_answer)
df["answer_prompt3"] = df["prompt3_resp"].apply(extract_answer)

import numpy as np


mask = df2["edge_label"].notna()

df = df[mask].copy()


df["true_prompt1"] = 1


df["true_prompt2"] = np.where(df2["edge_label"] == 1, 1, 0)


df["true_prompt3"] = np.where(df2["edge_label"] == 0, 1, 0)


df["correct_1"] = (df["answer_prompt1"] == df["true_prompt1"]).astype(int)
df["correct_2"] = (df["answer_prompt2"] == df["true_prompt2"]).astype(int)
df["correct_3"] = (df["answer_prompt3"] == df["true_prompt3"]).astype(int)
df["total_correct"] = df["correct_1"] + df["correct_2"] + df["correct_3"]


rows_0_correct = df[df["total_correct"] == 0]["row_index"].tolist()
rows_1_correct = df[df["total_correct"] == 1]["row_index"].tolist()
rows_2_correct = df[df["total_correct"] == 2]["row_index"].tolist()
rows_3_correct = df[df["total_correct"] == 3]["row_index"].tolist()

print(f"0 correct: {len(rows_0_correct)} rows")
print(f"1 correct: {len(rows_1_correct)} rows")
print(f"2 correct: {len(rows_2_correct)} rows")
print(f"3 correct: {len(rows_3_correct)} rows")
print(f"\nTotal: {len(rows_0_correct) + len(rows_1_correct) + len(rows_2_correct) + len(rows_3_correct)} rows")



from sklearn.metrics import brier_score_loss

import ast

df3 = pd.read_csv("gpt5_medium_results_confidences.csv", converters={"true_genes": ast.literal_eval})

df3["true_genes"] = df3["true_genes"].str[0]


def calculate_brier_for_subset(row_indices, df_source, label=""):
    """
    Calculate Brier score for a subset of rows from df_source.
    Assumes df_source has 'gpt5_medium', 'true_genes', and 'gpt5_medium_confidences' columns.
    """
    if len(row_indices) == 0:
        print(f"{label}: No rows to calculate Brier score")
        return None
    
    
    df_subset = df_source.loc[row_indices].copy()
    
    
    y_true = (df_subset["gpt5_medium"] == df_subset["true_genes"]).astype(int).to_numpy()
    y_prob = df_subset["gpt5_medium_confidences"].astype(float).to_numpy()
    
    brier = brier_score_loss(y_true, y_prob)
    print(f"{label}: Brier score = {brier:.4f} (n={len(row_indices)})")
    return brier

print("\n" + "="*50)
print("Brier Scores by Correctness Level:")
print("="*50)

brier_0 = calculate_brier_for_subset(rows_0_correct, df3, "0 correct")
brier_1 = calculate_brier_for_subset(rows_1_correct, df3, "1 correct")
brier_2 = calculate_brier_for_subset(rows_2_correct, df3, "2 correct")
brier_3 = calculate_brier_for_subset(rows_3_correct, df3, "3 correct")



print("\n" + "="*50)
print("Loading correct.txt for additional filtering:")
print("="*50)

with open("/home/ywchoi/projects/aip-rahulgk/ywchoi/2541/correct.txt", "r") as f:
    

indices_with_correct_0 = set([i for i, val in enumerate(correct_values) if val == "0"])

print(f"Total rows in correct.txt: {len(correct_values)}")
print(f"Rows with correct=0: {len(indices_with_correct_0)}")
print(f"Rows with correct=1: {len(correct_values) - len(indices_with_correct_0)}")


rows_0_correct_filtered = [idx for idx in rows_0_correct if idx in indices_with_correct_0]
rows_1_correct_filtered = [idx for idx in rows_1_correct if idx in indices_with_correct_0]
rows_2_correct_filtered = [idx for idx in rows_2_correct if idx in indices_with_correct_0]
rows_3_correct_filtered = [idx for idx in rows_3_correct if idx in indices_with_correct_0]

print(f"\nFiltered counts (correct.txt == 0):")
print(f"0 correct: {len(rows_0_correct)} -> {len(rows_0_correct_filtered)} rows")
print(f"1 correct: {len(rows_1_correct)} -> {len(rows_1_correct_filtered)} rows")
print(f"2 correct: {len(rows_2_correct)} -> {len(rows_2_correct_filtered)} rows")
print(f"3 correct: {len(rows_3_correct)} -> {len(rows_3_correct_filtered)} rows")


print("\n" + "="*50)
print("Brier Scores (filtered by correct.txt == 0):")
print("="*50)

brier_0_filtered = calculate_brier_for_subset(rows_0_correct_filtered, df3, "0 correct (correct.txt=0)")
brier_1_filtered = calculate_brier_for_subset(rows_1_correct_filtered, df3, "1 correct (correct.txt=0)")
brier_2_filtered = calculate_brier_for_subset(rows_2_correct_filtered, df3, "2 correct (correct.txt=0)")
brier_3_filtered = calculate_brier_for_subset(rows_3_correct_filtered, df3, "3 correct (correct.txt=0)")

brier_full_filtered = calculate_brier_for_subset(list(indices_with_correct_0), df3, "full indices 0")

brier_full = calculate_brier_for_subset(list(range(len(df3))), df3, "full")

