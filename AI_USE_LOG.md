# AI USE LOG

<!-- SECB3203 prompt log. Policy: PROPOSED - for approval by the SECB3203 course team before circulation to students. Fill in, then run: python tools/check_ai_log.py AI_USE_LOG.md --assessment <key> -->

- Course: SECB3203
- Assessment: Assignment 2
- Student name: Nur Syafiqah, Nur Athirah Abasa, 
- Matric no: A24CS0167, A24CS0158, 
- Group ID: G03
- AI level: 2
- Tools cited: 
OpenAI (2026). ChatGPT. Retrieved 16 December 2026 from https://chatgpt.com
Anthropic (2026). Claude (Claude Sonnet 5.5). Retrieved 17 December 2026 from https://claude.ai

## Declaration (tick exactly one)

- [ ] NIL RETURN: I did not use any generative AI tool for this assessment.
- [X] I used AI. Every interaction that influenced my work is logged below. The log is true and complete.

## Entry 1

- Date: 16 December 2026, 20:45
- Tool: OpenAI (2026). ChatGPT (GPT-6). Retrieved 16 December 2026 from https://chatgpt.com
- Purpose: hint
- Prompt: "can you guide me on the requirements for T1 in a2_expression.py and explain how i should approach the data cleaning function and ExpressionDataset class?"
- Output: Explained the responsibilities of gene_columns(), clean_expression() and ExpressionDataset, including data validation, duplicate handling, missing-value treatment, properties and array conversion
- Verified by: Compared the implementation with the function docstrings and assignment requirements, then ran the available pytest tests
- My change: implemented the T1 functions based on the guidance, reviewed the validation conditions and adjusted the cleaning steps to follow the required order
- Used in: src/a2_expression.py (gene_columns, clean_expression, ExpressionDataset)

## Entry 2

- Date: 16 December 2026, 21:40
- Tool: OpenAI (2026). ChatGPT (GPT-6). Retrieved 16 December 2026 from https://chatgpt.com
- Purpose: review
- Prompt: "can you review my clean_expression() function and check whether the order of handling duplicate sample IDs, invalid conditions, negative gene values and missing gene values is correct according to the assignment requirements? i also want to make sure that the function keeps the correct duplicate row and does not modify the original input data"
- Output: Reviewed the data-cleaning sequence and explained why duplicate handling should consider the number of missing gene values, why the first row should be retained when there is a tie, and why invalid rows should be removed before filling missing values with gene medians
- Verified by: Compared the function with the cleaning rules in the assignment specification and ran the available pytest tests to check the implementation
- My change: Reviewed the cleaning sequence, checked the duplicate selection logic and confirmed that the original input DataFrame was preserved using a deep copy. Kept the implementation after checking it against the required cleaning rules
- Used in: src/a2_expression.py (clean_expression)

## Entry 3

- Date: 17 December 2026, 11:42
- Tool: Anthropic (2026). Claude (Claude Sonnet 5.5). Retrieved 17 December 2026 from https://claude.ai
- Purpose: explain
- Prompt: "HELP ME TO DO THIS ASSIGNMENT 2 WITH STEP BY STEP EXPLANATION" (with the starter zip and the lab brief uploaded)
- Output: A step-by-step plan: setup, checklist of Member 2's part from the brief: what with_metadata() and group_summary() must do, the tests to write, ruff and the Git commits. It contained no solution code.
- Verified by: Compared the plan with the lab brief and checked my code with python -m pytest and ruff check src
- My change: I accepted all the plan and working on the code myself and also referring to the lab brief document for any misunderstand i had
- Used in: src/a2_expression.py (with_metadata(), group_summary()) and tests/test_a2_expression.py (with_metadata() and group_summary() part)
