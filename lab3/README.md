# Лабораторная работа №3 — предсказание структуры ABL1 (WT и T315I)

Шпока Владислав, Пясецкий Кирилл — 4 курс, 3 группа.

Предсказание 3D-структуры киназного домена ABL1 по последовательности, оценка достоверности
(pLDDT, PAE), сравнение с экспериментальными структурами из работы №2 и сравнение WT с T315I.

## Что где лежит

```
report/report.tex        отчёт по заданию -> report/report.pdf
guide/guide.tex          подробный разбор с нуля: теория, формулы, ответы на защите -> guide/guide.pdf
sequences/               ABL1_WT.fasta, ABL1_T315I.fasta (252 а.о. каждая)
models/                  предсказанные и совмещённые структуры
models/colabfold/        выгрузки ColabFold по обоим вариантам (модель ранга 1, PAE, MSA, логи)
figures/                 fig_*.png — результаты; th_*.png — схемы для гайда
scripts/                 подготовка, анализ, наложение, рисунки
scripts/pymol_analysis.py  этапы 5-7 в PyMOL (ленты, остаток 315, align)
data/                    plddt.json, superposition.json, conformation.json, sequences.json
```

## Связь с предыдущими работами

- **Работа №1** → последовательность UniProt P00519 (`lab1/data/uniprot_P00519.json`),
  границы киназного домена 242–493, gatekeeper Thr315.
- **Работа №2** → экспериментальные структуры `WT_protein.pdb` (2HYY) и `T315I_protein.pdb` (3QRJ),
  а также проверенный факт, что их нумерация совпадает с UniProt.

Папки `lab1` и `lab2` должны лежать рядом — скрипты читают оттуда напрямую.

## Прогон ColabFold

Обе модели получены **ColabFold v1.6.3 (AlphaFold2)** в Google Colab на GPU Tesla T4
18 декабря 2026 г., каждый вариант — отдельным запуском. Параметры заданы по заданию и
сохранены прогоном в `config.json`: `num_relax=0`, `use_templates=false` (template_mode=none),
`msa_mode=mmseqs2_uniref_env`, `model_type=auto` → `alphafold2_ptm`, `num_recycles=3`,
`num_seeds=1`. Каждый запуск считает 5 моделей и ранжирует по pLDDT; в работе —
модель ранга 1 (в обоих случаях `model_4`).

Результаты лежат в `models/colabfold/ABL1_WT/` и `models/colabfold/ABL1_T315I/`:
модель ранга 1, `scores_rank_001.json` (pLDDT, pTM, PAE), `predicted_aligned_error.json`,
`msa.a3m.gz` (MSA от MMseqs2), `config.json`, `log.txt`, `coverage.png`.

Дополнительно используется запись **AlphaFold DB `AF-P00519-F1` v6** — модель AlphaFold2
для полной цепи ABL1 (1–1130). Варианта T315I в базе нет (установлено в работе №1),
поэтому она служит контролем для WT и примером того, почему нельзя усреднять pLDDT
по всему белку.

Источник моделей выбирает `scripts/common.py`: сначала смотрит в `models/colabfold/`,
затем — запасной вариант. Метка источника попадает в `data/*.json` и в таблицы отчёта.

## Как пересобрать всё с нуля

```
cd lab3
..\.venv\Scripts\python.exe scripts\prepare_sequences.py
..\.venv\Scripts\python.exe scripts\analyze_models.py
..\.venv\Scripts\python.exe scripts\superpose_models.py
..\.venv\Scripts\python.exe scripts\dfg_check.py
..\.venv\Scripts\python.exe scripts\make_figures.py
..\.venv\Scripts\python.exe scripts\make_guide_figures.py
..\.venv-pymol\Scripts\python.exe scripts\pymol_analysis.py

cd report && pdflatex report.tex && pdflatex report.tex
cd ..\guide && pdflatex guide.tex && pdflatex guide.tex
```

Окружение — общий venv лабораторных `karpenka_labs/.venv` (Python 3.14; gemmi, numpy, matplotlib, requests).
Для этапов 5–7 отдельное окружение `karpenka_labs/.venv-pymol` с `pymol-open-source` 3.2
(`pip install --pre pymol-open-source`): PyMOL тянет свою сборку numpy, поэтому стоит отдельно.

## Инструменты против задания

Задание предписывает ChimeraX. Его на машине нет, этапы 5–7 выполнены в **PyMOL 3.2
(open-source)** скриптом `scripts/pymol_analysis.py`: `show cartoon` вместо `cartoon #1/A`,
`show sticks ... resi 74` вместо `select/style sel stick`, `align` вместо
`matchmaker ... pairing ss`. RMSD по всем парам у PyMOL совпал с независимым расчётом
скриптом (5,040 и 4,927 Å); после отбрасывания выбросов числа отличаются (0,501 / 0,463 Å
у PyMOL против 0,648 / 0,588 Å у скрипта) — у программ разная политика отбрасывания.

Объём отчёта — 4 страницы по существу работы, как рекомендует задание, плюс пятая
страница с ответами на контрольные вопросы. Отчёт самодостаточен и на гайд не ссылается.

## Ключевые результаты

- Фрагмент **242–493**, длина **252** а.о.; позиция мутации внутри фрагмента
  **i = 315 − 242 + 1 = 74**; последовательности различаются ровно в одной позиции (проверено).
- Глубина MSA: 15 181 последовательность (WT) и 15 353 (T315I).
- Достоверность высокая: среднее pLDDT **92,64** (WT) и **92,50** (T315I),
  в позиции 315 — **95,56** и **94,94**, pTM **0,91** у обеих.
  Остатков с pLDDT < 70 восемь из 252 (3,2 %).
- У модели AlphaFold DB среднее по **всей** цепи 1130 а.о. — лишь **63,37**,
  а по киназному домену — **92,43**: усреднять по всему белку нельзя.
- Совпадение с экспериментом: RMSD **0,648 Å** (WT против 2HYY, 225 пар) и **0,588 Å**
  (T315I против 3QRJ, 217 пар) после итеративного отбрасывания
  (5,040 и 4,927 Å по всем парам).
- Предсказанные WT и T315I почти тождественны: RMSD **0,114 Å** по всем 252 парам,
  ни одна пара не превысила порог 2 Å.
- Расхождение с экспериментом до **33,8 Å** сосредоточено в петле активации (387–392),
  где pLDDT проседает до 67,9 (WT) и 65,6 (T315I), а PAE доходит до 26–27 Å.
  Причина измерена: Asp381–Lys271 равно 5,4 Å у моделей против 7,7 Å у кристаллов —
  модели дают **DFG-in**, эксперимент **DFG-out** (кристаллы получены с ингибиторами типа II).

**Главный вывод:** совпадение моделей WT и T315I не доказывает отсутствия функционального
эффекта мутации — предсказание не видит лиганда, не считает энергию связывания и выдаёт
конформацию, с которой иматиниб вообще не связывается.

## Сдача

Папку с материалами переименовать в `Group_N`, где N — порядковый номер в списке группы,
и положить в общую папку `Lab_3`.
