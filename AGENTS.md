# AGENTS.md

Guidance for AI agents working in this repository.

## What this repo is

A student repository for the university course **«Основы компьютерного моделирования
биомолекул»** (Fundamentals of Computer Modelling of Biomolecules; lecturer:
A. M. Andrianov). It holds course materials and a series of lab works
(`lab1`, `lab2`, `lab3`, ...) that form one continuous project on the
**BCR::ABL1 tyrosine kinase** — wild type (WT) vs. the T315I gatekeeper mutation
(drug resistance mutation against imatinib):

- **lab1** — identify the target (UniProt `P00519`), survey RCSB PDB, pick two
  experimental structures (**2HYY** = WT + imatinib, **3QRJ** = T315I + rebastinib),
  collect inhibitor activities (ChEMBL/PubChem), build a dataset (78 measurements,
  `BCR_ABL_dataset.csv` / `.xlsx`).
- **lab2** — take the structures from lab1: check quality/completeness, extract the
  protein chain and ligand, verify residue numbering, locate residue 315, superpose
  WT and T315I, compute RMSD (Kabsch + iterative pruning).
- **lab3** — predict the structure of the kinase domain (residues 242–493) from
  sequence (ESMFold / AlphaFold DB), assess confidence (pLDDT, PAE), compare
  predictions with the experimental structures from lab2 and WT vs. T315I.

Later labs are expected to continue the pipeline (docking, drug design).

## Repository layout

```
karpenka_labs/
├── AGENTS.md              # this file
├── dev.sh, .devcontainer/ # devcontainer management (./dev.sh up / exec / stop)
├── .gitattributes         # *.pdf and *.ppt are tracked via Git LFS
├── docs/
│   ├── lections/          # lecture slides by A. M. Andrianov (Russian, PDF + PPT);
│   │                      #   see docs/ИНДЕКС_ЛЕКЦИЙ.md for a per-file topic index
│   ├── articles/          # curated open-access papers for the course topics,
│   │                      #   with README.md indexing them by course section
│   └── ИНДЕКС_ЛЕКЦИЙ.md   # index of the lectures
├── lab1/ … lab3/          # lab works (structure below)
└── .venv/                 # shared Python venv for all labs, referenced by the lab
                           #   READMEs (may be absent on a fresh machine; Python 3.14:
                           #   gemmi, numpy, matplotlib, requests, openpyxl)
```

## Anatomy of a lab folder

Every lab follows the same layout (lab1 puts its dataset at the lab root instead
of `data/`; lab2/lab3 use domain subfolders `structures/`, `models/`, `sequences/`):

```
labN/
├── README.md            # overview: authors, what is where, how to rebuild from
│                        #   scratch, key results, submission note (in Russian)
├── report/
│   ├── report.tex       # the report — LaTeX, Russian; compiles to report.pdf
│   └── report.pdf       # compiled artifact (Git LFS)
├── guide/
│   ├── guide.tex        # the guide — LaTeX, Russian; compiles to guide.pdf
│   └── guide.pdf
├── scripts/*.py         # the whole pipeline, stage per script, numbered in
│                        #   docstrings; results written to data/ and figures/
├── data/*.json          # machine-readable results of every analysis step —
│                        #   the single source of truth for all numbers
├── figures/
│   ├── fig_*.png        # result figures (built from real coordinates/data)
│   └── th_*.png         # schematic diagrams made for the guide (lab3)
└── structures/ | models/ | sequences/   # domain working files (lab-specific)
```

Key facts about the pipeline:

- Scripts are deterministic and read/write only inside the repo. Cross-lab
  dependencies are direct folder reads: `lab2` reads `lab1/data/uniprot_P00519.json`;
  `lab3` reads from `lab1/` and `lab2/`. Keep lab folders as siblings.
- **All numbers** quoted in a report/guide must come from `data/*.json` or a
  verifiable source. Never hand-edit `data/` or `figures/` — re-run the scripts.
- LaTeX: `documentclass[12pt,a4paper]{article}` with `cmap`, `[T2A]fontenc`,
  `[russian]babel`. Compile with `pdflatex` **twice** (TOC and cross-references).
- Each lab README documents the exact rebuild commands and honest notes where the
  assignment's required tool was substituted (lab2: ChimeraX → `gemmi`; lab3:
  ColabFold → ESMFold API + AlphaFold DB, with a documented swap path in
  `lab3/scripts/common.py`).

## The two documents (both in Russian)

Each lab produces exactly two documents, both written in **Russian** in
`report/` and `guide/`:

### Report (`report/report.tex`) — the graded deliverable

Answers the assignment point by point. Style rules:

- **Short, dense, precise.** No filler, no narrative padding. One section per
  assignment item; a paragraph or a table per section is usually enough.
- **Correct terminology** (IC₅₀/K_d, pLDDT, PAE, RMSD, Cα-pairs, iterative pruning,
  DFG-in/DFG-out, gatekeeper residue, …). Use the names introduced in earlier labs.
- **Every claim is backed by a number** from `data/*.json` (with units and, where
  relevant, the denominator: e.g. «RMSD 0,815 Å по 242 парам Cα после итеративного
  отбрасывания; 1,292 Å по всем 257 парам»).
- Structure: title block (lab number, object of study, authors) → `\section*{Цель
  работы}` → `\section*{Исходные данные и инструменты}` (what is inherited from
  previous labs) → one `\section{}` per assignment item → summary passport
  («Target Data Passport» / «Паспорт структур») → «Итоговый вывод»/«Заключение»
  with the main takeaway → appendices only if genuinely useful (scripts list,
  submitted materials).

### Guide (`guide/guide.tex`) — self-study companion + defense prep

Explains the work from zero for a student who must understand **and defend** it.
Style rules:

- **Maximally clear and simple.** Define every term at first use; prefer a short
  plain-language explanation plus a small concrete example over formalism.
- **Must cover the whole work**, at minimum:
  1. what this lab is for and how it connects to the previous ones;
  2. minimal theory needed to understand it (with the actual formulas:
     Kabsch, RMSD, pLDDT bands, …), illustrated by `figures/th_*.png` schematics
     where it helps;
  3. what was done, step by step, with the real tools/commands;
  4. results and **how to interpret them** — including the «главный вывод»
     (the non-obvious takeaway each lab states in its README);
  5. code walkthrough of the non-trivial parts (numbering alignment, Kabsch +
     iterative pruning, …);
  6. honest limitations (what was substituted and why, what the methods cannot see);
  7. «Вероятные вопросы на защите» — likely defense questions with short answers,
     plus a «Термины одной строкой» glossary;
  8. full from-scratch reproduction guide: prerequisites, exact commands in order,
     troubleshooting.
- Length is not a problem here (guides run 700–1000 lines of LaTeX), but every
  paragraph must earn its place; no water.

### Language conventions

- Human-facing artifacts are in **Russian**: reports, guides, per-lab READMEs,
  script docstrings/comments, figures' labels.
- Agent-facing docs (this file) are in English.
- Numbers in Russian text use a comma as the decimal separator («0,815 Å»).

## Build & verify

```
# from the lab folder (see its README for the exact script list)
python scripts/<stage>.py        # regenerate data/ and figures/
cd report && pdflatex report.tex && pdflatex report.tex
cd ../guide  && pdflatex guide.tex  && pdflatex guide.tex
```

After changing any script, a report, or a guide: re-run the affected pipeline
stages, recompile both PDFs, and cross-check that every number in the text still
matches `data/*.json`.

## Git

- `*.pdf` and `*.ppt` are tracked via **Git LFS** (see `.gitattributes`) — commit
  compiled PDFs along with their sources.
- Commit messages are short and plain («lab1», «second lab», «fix lab2»,
  «Add lections»).
- Per-lab READMEs note the submission procedure (rename folder to `Group_N`,
  place into the shared `Lab_N` folder) — keep that section when editing.
