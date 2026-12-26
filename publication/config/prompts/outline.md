Task: plan the manuscript. Return one JSON object with exactly these keys: "plotting_plan", "intro_related_work_plan", "section_plan".

- "plotting_plan": an empty list. Figures already exist and are fixed.
- "intro_related_work_plan": {"introduction_strategy": {"hook_hypothesis": str, "problem_gap_hypothesis": str, "search_directions": []}, "related_work_strategy": {"overview": str, "subsections": []}}. Prior work is reviewed inside the Introduction.
- "section_plan": a list of {"section_title": str, "subsections": [{"subsection_title": str, "content_bullets": [str], "claim_ids": [str], "citation_hints": []}]} covering, in this order: Abstract, Author summary, Introduction, Results, Discussion, Materials and methods, Supporting information.

Rules for the plan. Each Results subsection answers one biological or methodological question and lists the claim ids (C01, C02, ...) it relies on. Every main claim id is used once in Results. Order the Results so that the matched comparison comes first, then the pancreatic cohort, then calibration, then alternative explanations. The Discussion plan includes each listed limitation.
