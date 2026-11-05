# Научные статьи по компьютерному моделированию биомолекул

Подборка актуальных обзорных и ключевых статей (открытый доступ) к курсу
«Основы компьютерного моделирования биомолекул» (Андрианов А.М.).
Структура повторяет разделы курса: структурная организация белков →
методы моделирования белков → виртуальный скрининг и докинг →
компьютерное конструирование лекарств.

## Раздел I. Принципы структурной организации белков

**Stollar E.J., Smith B.O. — Uncovering protein structure (Essays in Biochemistry, 2020, 64:649–680, DOI: 10.1042/EBC20190042)**
`2020_Stollar_Smith_Uncovering_protein_structure.pdf`

Стартовая статья курса. Современный обзор того, как определяются структуры
белков (рентген, ЯМР, крио-ЭМ) и что эти структуры говорят о функции белков —
от аминокислот и уровней организации до динамики и комплексов. Хорошо
связывает материал лекций 1–5 с современными методами структурной биологии.

## Раздел II. Методы компьютерного моделирования белков

**Jumper J. et al. — Highly accurate protein structure prediction with AlphaFold (Nature, 2021, 596:583–589, DOI: 10.1038/s41586-021-03819-2)**
`2021_Jumper_Highly_accurate_protein_structure_prediction_AlphaFold_Nature.pdf`

Веховая статья AlphaFold2: точность предсказания структуры белка по
аминокислотной последовательности на уровне экспериментальных методов.
Обязательная отправная точка по предсказанию структуры белков и «решению»
проблемы фолдинга (лекция 5 — парадокс Левинталя).

**Bertoline L.M.F. et al. — Before and after AlphaFold2: An overview of protein structure prediction (Frontiers in Bioinformatics, 2023, 3:1120370, DOI: 10.3389/fbinf.2023.1120370)**
`2023_Bertoline_Before_and_after_AlphaFold2_protein_structure_prediction_FrontBioinf.pdf`

Краткий обзор эволюции методов предсказания структуры: от гомологического
моделирования и threading до глубокого обучения (AlphaFold2, RoseTTAFold),
включая сильные и слабые стороны каждого подхода.

**Waterhouse A. et al. — SWISS-MODEL: homology modelling of protein structures and complexes (Nucleic Acids Research, 2018, 46:W296–W303, DOI: 10.1093/nar/gky427)**
`2018_Waterhouse_SWISS-MODEL_homology_modelling_NAR.pdf`

Классический метод, который остаётся рабочим инструментом: гомологическое
(сравнительное) моделирование на примере веб-сервиса SWISS-MODEL. Полезно
для лабораторных работ по построению моделей белков по гомологу.

**Wei H., McCammon J.A. — Structure and dynamics in drug discovery (npj Drug Discovery and Applications, 2024, 3:1, DOI: 10.1038/s44386-024-00001-2)**
`2024_Wei_Structure_and_dynamics_in_drug_discovery_npj.pdf`

Свежая перспектива о роли структурной и динамической информации
(молекулярная динамика, конформационные состояния, криптопockets) в
разработке лекарств — мост между моделированием белков и докингом.

## Раздел III. Виртуальный скрининг и молекулярный докинг

**Pinzi L., Rastelli G. — Molecular Docking: Shifting Paradigms in Drug Discovery (International Journal of Molecular Sciences, 2019, 20:4331, DOI: 10.3390/ijms20184331)**
`2019_Pinzi_Rastelli_Molecular_Docking_Shifting_Paradigms_IJMS.pdf`

Один из самых цитируемых обзоров молекулярного докинга: принципы,
алгоритмы (поза + оценка связывания), программы (AutoDock, Glide, GOLD и
др.) и стратегии structure-based drug design. Основа к разделу III курса.

**Oliveira T.A. et al. — Virtual Screening Algorithms in Drug Discovery: A Review Focused on Machine Learning (Drugs and Drug Candidates, 2023, 2:311–334, DOI: 10.3390/ddc2020017)**
`2023_Oliveira_Virtual_Screening_Algorithms_in_Drug_Discovery_Review_DDC.pdf`

Актуальный обзор алгоритмов виртуального скрининга — от классических
фильтров и докинга до машинного обучения; практические схемы пайплайнов
скрининга.

**Lyu J. et al. — Ultra-large library docking for discovering new chemotypes (Nature, 2019, 566:224–229, DOI: 10.1038/s41586-019-0917-9)**
`2019_Lyu_Ultra-large_library_docking_discovering_new_chemotypes_Nature.pdf`

Эталонная практическая работа: докинг сверхбольшой библиотеки (~170 млн
соединений) с экспериментальным подтверждением новых лигандов.
Демонстрирует возможности и ограничения виртуального скрининга «в действии».

**Moshawih S. et al. — Consensus holistic virtual screening for drug discovery (Journal of Cheminformatics, 2024, 16:62, DOI: 10.1186/s13321-024-00855-8)**
`2024_Moshawih_Consensus_holistic_virtual_screening_JCheminform.pdf`

Современный подход: консенсусный (структурный + лигандный + ML) пайплайн
виртуального скрининга. Показывает, как сегодня комбинируют методы
раздела III курса.

## Раздел IV. Методы компьютерного конструирования лекарств

**Niazi S.K., Mariam Z. — Computer-Aided Drug Design and Drug Discovery: A Prospective Analysis (Pharmaceuticals, 2024, 17:22, DOI: 10.3390/ph17010022)**
`2024_Niazi_Mariam_Computer-Aided_Drug_Design_and_Drug_Discovery_Pharmaceuticals.pdf`

Широкий современный обзор CADD: structure-based и ligand-based подходы,
успешные кейсы одобренных препаратов, место ИИ в конструировании лекарств.

**Wang K. et al. — Recent advances from computer-aided drug design to artificial intelligence drug design (RSC Medicinal Chemistry, 2024, 15:3978–3999, DOI: 10.1039/D4MD00522H)**
`2024_Wang_From_CADD_to_AI_drug_design_RSCMedChem.pdf`

Обзор перехода от классического CADD к ИИ-конструированию лекарств
(AIDD): глубокое обучение, генеративные модели, предсказание
АДМЭ-свойств. Логическое продолжение раздела IV курса.

---

Все файлы — легально распространяемые PDF открытого доступа
(CC BY / открытые архивы издателей и PMC). Для цитирования используйте DOI.
