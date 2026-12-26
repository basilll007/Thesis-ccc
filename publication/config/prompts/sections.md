Task: complete template.tex by writing every empty section according to outline.json, and return the complete file inside one ```latex block. Keep the preamble, the title and the Introduction as they are.

- Results: one subsection per planned question. State the finding, the number, the sample and the uncertainty, then what it does not show. Put a LaTeX comment `% claims: C03, C04` at the end of each paragraph that reports results.
- Materials and methods: write from "Methods details" and "Datasets". Give equations for M_exact, E and Q in display math. Place this text above the declarations block.
- Discussion: principal finding first, then relation to other work, limitations (all of those listed), and the experiments that would settle the question.
- Abstract and Author summary: write these last, within their word limits.
- Figures: use every file in the figures list once, as \begin{figure}[!h] \centering \includegraphics[width=\linewidth]{figures/NAME} \caption{\textbf{Short title.} Description.} \label{fig1} \end{figure}. Describe only what the caption and the log support. Use labels fig1, fig2 and so on.
- Tables: use them only where they help comparison.
- Supporting information: list items only if they exist in the log; otherwise write [PENDING VALIDATION: supporting information list].
