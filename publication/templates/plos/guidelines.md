# PLOS Computational Biology guidelines (summary for writing agents)
Source: journals.plos.org/ploscompbiol submission guidelines and LaTeX template v3.8, retrieved December 2026.

- Section order: Title, Authors, Abstract, Author summary, Introduction, Results, Discussion, Materials and methods, Supporting information, Acknowledgments, References. There is no separate Related Work, Experiments or Conclusion section.
- Title: at most 250 characters, sentence case.
- Abstract: at most 300 words, no citations, no headings, few abbreviations.
- Author summary: 150 to 200 words, first person, non-technical, distinct from the abstract.
- Introduction: context for non-experts, brief review of key literature, any disagreements in the field, and a closing statement of the aim and whether it was achieved.
- Results: past tense, subheadings that state what was found. Figures and tables are cited in order.
- Discussion: principal conclusions, relation to other work, limitations, what experiments are needed.
- Materials and methods: enough detail to reproduce. State units of inference, permutations, seeds and corrections.
- Headings: unnumbered starred commands, at most three levels, sentence case.
- Write "Fig" for figures: "Fig~\ref{fig1}". Place each figure and table right after the paragraph that first cites it.
- One single-column `.tex` file. No \input, no footnotes, no coloured text, no figure*. No page limit.
- Tables: plain tabular with \hline, one value per cell, no nested tabular, no booktabs.
- References: numbered, plos2025.bst, \cite{key}.
- Gene symbols in italics. SI units. Define abbreviations at first use.
- Funding, author contributions and competing interests are entered in the submission system, not in the text.
