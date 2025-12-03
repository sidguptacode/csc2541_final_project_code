import os
os.environ["OPENAI_API_KEY"] = OPENAI_API_KEY
from openai import OpenAI

import pandas as pd

df = pd.read_csv("all_llm_prompts_nov28_v1original.csv")

from tqdm import tqdm

client = OpenAI()

responses_df = {
    'row_index': [],
    'prompt_index': [],
    'prompt1_resp': [],
    'prompt2_resp': [],
    'prompt3_resp': [],
    'prompt1_obj': [],
    'prompt2_obj': [],
    'prompt3_obj': [],
}

prompt_start = """You are given the following question which has a yes or no answer. 
"""
# prompt_middle = """Is there an {subtype} interaction between {gene1}->{gene2}?"""
prompt_end = """Return your response in JSON format. JSON keys should be 'reason','answer'. 
    'answer' must be '0' if no, '1' if yes. Your response must start with '{' and end with '}'."""

for i, row in tqdm(df.iterrows(), total=len(df)):
    if i < 1160:
        continue
    try:
        response_prompt1 = client.chat.completions.create(
            model= "gpt-5.1-2025-11-13",
            reasoning_effort="low",
            messages=[{"role": "user",
                  "content": f"{prompt_start} {row['prompt1']} {prompt_end}"}]
            )
        response_prompt2 = client.chat.completions.create(
            model= "gpt-5.1-2025-11-13",
            reasoning_effort="low",
            messages=[{"role": "user",
                  "content": f"{prompt_start} {row['prompt2']} {prompt_end}"}]
            )
        response_prompt3 = client.chat.completions.create(
            model= "gpt-5.1-2025-11-13",
            reasoning_effort="low",
            messages=[{"role": "user",
                  "content": f"{prompt_start} {row['prompt3']} {prompt_end}"}]
            )
    except Exception as e:
        print(f"Error! {e}")
        continue
    responses_df['row_index'].append(row['row_index'])
    responses_df['prompt_index'].append(i)
    responses_df['prompt1_resp'].append(response_prompt1.__dict__['choices'][0].__dict__['message'].__dict__['content'])
    responses_df['prompt2_resp'].append(response_prompt2.__dict__['choices'][0].__dict__['message'].__dict__['content'])
    responses_df['prompt3_resp'].append(response_prompt3.__dict__['choices'][0].__dict__['message'].__dict__['content'])
    responses_df['prompt1_obj'].append(str(response_prompt1))
    responses_df['prompt2_obj'].append(str(response_prompt2))
    responses_df['prompt3_obj'].append(str(response_prompt3))
    if i % 10 == 0:
        pd.DataFrame(responses_df).to_csv('all_llm_responses_nov28_v1original_part2.csv', index=False)
pd.DataFrame(responses_df).to_csv('all_llm_responses_nov28_v1original_part2.csv', index=False)
        
