# -*- coding: utf-8 -*-
"""
Лабораторная работа №3. Общие настройки и загрузка моделей.

ТОЧКА ПОДМЕНЫ НА ColabFold
--------------------------
Скрипты не знают, чем получена модель. Они спрашивают у этого модуля путь к
PDB-файлу для WT и для T315I. Порядок поиска такой:

  1. models/colabfold/  -- если там лежит результат ColabFold, берётся он.
     Распакуйте архивы из Colab в эту папку; нужен файл ранга 1, то есть
     имя вида  <jobname>_relaxed_rank_001_*.pdb  или
               <jobname>_unrelaxed_rank_001_*.pdb
     Вариант определяется по подстроке в имени: WT или T315I.
  2. models/ESMFold_ABL1_WT.pdb и models/ESMFold_ABL1_T315I.pdb -- запасной
     вариант, использованный, пока ColabFold недоступен.

То есть: положить файлы ColabFold в models/colabfold/ и заново запустить
analyze_models.py, superpose_models.py, make_figures.py -- всё пересчитается
на настоящем AlphaFold2, отчёт и гайд подхватят новые числа из data/*.json.
"""
import glob
import json
import os

import gemmi

HERE = os.path.dirname(os.path.abspath(__file__))
LAB3 = os.path.dirname(HERE)
ROOT = os.path.dirname(LAB3)
LAB2 = os.path.join(ROOT, 'lab2')

MODELS = os.path.join(LAB3, 'models')
COLABFOLD = os.path.join(MODELS, 'colabfold')
DATA = os.path.join(LAB3, 'data')
FIG = os.path.join(LAB3, 'figures')
SEQ = os.path.join(LAB3, 'sequences')

# Границы фрагмента (этап 1); модель нумеруется с 1
DOMAIN_START, DOMAIN_END = 242, 493
FRAGMENT_LEN = DOMAIN_END - DOMAIN_START + 1      # 252
MUT_POS_FULL = 315
MUT_POS_FRAGMENT = MUT_POS_FULL - DOMAIN_START + 1  # 74
OFFSET = DOMAIN_START - 1                          # номер в модели + OFFSET = UniProt

# Экспериментальные структуры из лабораторной работы №2
EXPERIMENTAL = {
    'WT': os.path.join(LAB2, 'structures', 'WT_protein.pdb'),
    'T315I': os.path.join(LAB2, 'structures', 'T315I_protein.pdb'),
}
EXPERIMENTAL_PDBID = {'WT': '2HYY', 'T315I': '3QRJ'}

# Полноразмерная модель AlphaFold DB (настоящий AlphaFold2), для справки
ALPHAFOLD_FULL = os.path.join(MODELS, 'AF-P00519-F1-model_v6.pdb')
ALPHAFOLD_PAE = os.path.join(DATA, 'AF-P00519-F1-pae_v6.json')

PLDDT_LEVELS = [
    (90, 100, 'очень высокая'),
    (70, 90, 'высокая'),
    (50, 70, 'низкая'),
    (0, 50, 'очень низкая'),
]


def plddt_level(value):
    for lo, hi, name in PLDDT_LEVELS:
        if value >= lo:
            return name
    return 'очень низкая'


def _colabfold_candidate(variant):
    """Файл ранга 1 из выгрузки ColabFold, если он есть."""
    if not os.path.isdir(COLABFOLD):
        return None
    pats = ['*relaxed_rank_001*.pdb', '*rank_001*.pdb', '*rank_1*.pdb']
    found = []
    for pat in pats:
        found += glob.glob(os.path.join(COLABFOLD, '**', pat), recursive=True)
    if not found:
        return None
    # отделяем WT от T315I по имени файла
    def is_mut(p):
        return 't315i' in os.path.basename(p).lower()
    want_mut = (variant == 'T315I')
    hits = [p for p in found if is_mut(p) == want_mut]
    if not hits:
        return None
    # relaxed предпочтительнее unrelaxed
    hits.sort(key=lambda p: (0 if 'relaxed' in os.path.basename(p).lower()
                             and 'unrelaxed' not in os.path.basename(p).lower()
                             else 1, p))
    return hits[0]


def colabfold_scores(variant):
    """
    Сопроводительные числа прогона ColabFold для варианта: pTM, max PAE,
    матрица PAE. Возвращает None, если моделей ColabFold нет.
    """
    cf = _colabfold_candidate(variant)
    if not cf:
        return None
    folder = os.path.dirname(cf)
    out = {'folder': os.path.relpath(folder, LAB3).replace('\\', '/')}

    scores = os.path.join(folder, 'scores_rank_001.json')
    if os.path.exists(scores):
        with open(scores, encoding='utf-8') as fh:
            d = json.load(fh)
        if 'ptm' in d:
            out['ptm'] = float(d['ptm'])
        if 'max_pae' in d:
            out['max_pae'] = float(d['max_pae'])

    pae = os.path.join(folder, 'predicted_aligned_error.json')
    if os.path.exists(pae):
        with open(pae, encoding='utf-8') as fh:
            d = json.load(fh)
        d = d[0] if isinstance(d, list) else d
        key = next((k for k in ('predicted_aligned_error', 'pae', 'distance')
                    if k in d), None)
        if key:
            out['pae'] = d[key]

    msa = os.path.join(folder, 'msa.a3m.gz')
    if os.path.exists(msa):
        import gzip
        n = 0
        with gzip.open(msa, 'rt', encoding='utf-8', errors='replace') as fh:
            for line in fh:
                if line.startswith('>'):
                    n += 1
        out['msa_depth'] = n          # число последовательностей в MSA

    cfg = os.path.join(folder, 'config.json')
    if os.path.exists(cfg):
        with open(cfg, encoding='utf-8') as fh:
            c = json.load(fh)
        out['config'] = {k: c[k] for k in (
            'version', 'model_type', 'msa_mode', 'num_recycles', 'num_seeds',
            'num_relax', 'use_templates', 'num_models', 'rank_by') if k in c}
    return out


def model_path(variant):
    """Путь к предсказанной модели варианта 'WT' или 'T315I' + метка источника."""
    cf = _colabfold_candidate(variant)
    if cf:
        return cf, 'ColabFold / AlphaFold2'
    fallback = os.path.join(MODELS, 'ESMFold_ABL1_%s.pdb' % variant)
    if os.path.exists(fallback):
        return fallback, 'ESMFold v1 (api.esmatlas.com)'
    raise FileNotFoundError('нет модели для варианта %s' % variant)


def is_amino_acid(res):
    info = gemmi.find_tabulated_residue(res.name)
    return info is not None and info.is_amino_acid()


def load_residues(path, chain_name=None):
    """Список аминокислотных остатков первой (или указанной) цепи."""
    st = gemmi.read_structure(path)
    st.setup_entities()
    model = st[0]
    chain = model[chain_name] if chain_name else model[0]
    return st, chain, [r for r in chain if is_amino_acid(r)]


def plddt_values(residues):
    """
    pLDDT по остаткам. AlphaFold пишет его в B-фактор в шкале 0-100,
    ESMFold -- в шкале 0-1; приводим к 0-100.
    """
    vals = []
    for res in residues:
        ca = res.find_atom('CA', '*')
        atom = ca if ca is not None else (res[0] if len(res) else None)
        vals.append(float(atom.b_iso) if atom is not None else 0.0)
    if vals and max(vals) <= 1.5:
        vals = [v * 100.0 for v in vals]
    return vals
