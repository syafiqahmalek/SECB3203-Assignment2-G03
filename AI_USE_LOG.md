# AI USE LOG

<!-- SECB3203 prompt log. Policy: PROPOSED - for approval by the SECB3203 course team before circulation to students. Fill in, then run: python tools/check_ai_log.py AI_USE_LOG.md --assessment <key> -->

- Course: SECB3203
- Assessment: Assignment 2
- Student name: Nur Syafiqah,
- Matric no: A24CS0167,
- Group ID: G03
- AI level: 2
- Tools cited: OpenAI (2026). ChatGPT. Retrieved 16 December 2026 from https://chatgpt.com

## Declaration (tick exactly one)

- [ ] NIL RETURN: I did not use any generative AI tool for this assessment.
- [X] I used AI. Every interaction that influenced my work is logged below. The log is true and complete.

## Entry 1

- Date: 16 December 2026, 20:45
- Tool: OpenAI (2026). ChatGPT (GPT-6). Retrieved [actual access date] from https://chatgpt.com
- Purpose: hint
- Prompt: "can you guide me on the requirements for T1 in a2_expression.py and explain how i should approach the data cleaning function and ExpressionDataset class?"
- Output: Explained the responsibilities of gene_columns(), clean_expression() and ExpressionDataset, including data validation, duplicate handling, missing-value treatment, properties and array conversion
- Verified by: Compared the implementation with the function docstrings and assignment requirements, then ran the available pytest tests
- My change: implemented the T1 functions based on the guidance, reviewed the validation conditions and adjusted the cleaning steps to follow the required order
- Used in: src/a2_expression.py (gene_columns, clean_expression, ExpressionDataset)

## Entry 2

- Date: 16 December 2026, 21:40
- Tool: OpenAI (2026). ChatGPT (GPT-6). Retrieved [actual access date] from https://chatgpt.com
- Purpose: review
- Prompt: "can you review my clean_expression() function and check whether the order of handling duplicate sample IDs, invalid conditions, negative gene values and missing gene values is correct according to the assignment requirements? i also want to make sure that the function keeps the correct duplicate row and does not modify the original input data"
- Output: Reviewed the data-cleaning sequence and explained why duplicate handling should consider the number of missing gene values, why the first row should be retained when there is a tie, and why invalid rows should be removed before filling missing values with gene medians
- Verified by: Compared the function with the cleaning rules in the assignment specification and ran the available pytest tests to check the implementation
- My change: Reviewed the cleaning sequence, checked the duplicate selection logic and confirmed that the original input DataFrame was preserved using a deep copy. Kept the implementation after checking it against the required cleaning rules
- Used in: src/a2_expression.py (clean_expression)
