# Report II – Wave modelling (Overleaf-ready)

- `main.tex` – the report (compile with pdfLaTeX; no BibTeX needed). `main.pdf` is the compiled version.
- `figures/` – all figures and the two logos from Report I.
- `code/` – copies of the Python scripts quoted in Annex B (`\lstinputlisting`).

Overleaf: upload `Report_2_overleaf.zip` (New Project → Upload Project), or upload this folder.

Structure: main text (intro, design conditions, 2a, 2b, 2c, conclusion) = 9 pages; then Section 7, the Part I.B addendum
(missing from Report I, about 4 pages: BM+GEV, POT+GPD, comparison, Tp quantiles, direction; optional I-FORM omitted);
references; Annex A (figures) and Annex B (code).

## Points to check before submitting

1. **Manual wavelength (Part 2a).** The "manual" λ (266 m / 193 m) was obtained by counting crests along a
   transect on the exported Sentinel-2 image, not with the Copernicus Browser "Measure distance" ruler.
   The report says so. If you want the strict handout method, measure 5–10 crests with the browser ruler on
   2026-04-08 at the two tile centres and replace the two numbers in Table 2 (and in the Discussion).
2. **Peak force 0.75 N (Part 2c, Q6).** Read off Fig. 2 of the P7 handout (trace oscillates ≈ +0.75 / −0.73 N,
   reading range 0.65–0.80 N). Check the reading on the figure; the full-scale force scales linearly
   (228 kN per 0.75 N, Tables 8 and 9).
3. The date on the title page is set to 4 December 2026 (`\date{}` in `main.tex`).
