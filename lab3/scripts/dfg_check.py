# -*- coding: utf-8 -*-
"""
Лабораторная работа №3, дополнение к этапу 6.

Наложение показало расхождение до ~33 A в районе остатков 387-392 (петля
активации, 381-405). Самая вероятная причина -- разная конформация мотива DFG
(Asp381-Phe382-Gly383): экспериментальные структуры получены с ингибитором,
предсказание строится по одной последовательности, без лиганда.

Чтобы не утверждать это на глаз, считаем общепринятые геометрические признаки
DFG-in / DFG-out:

  d1 = Phe382(CZ) -- Lys271(CA)    в DFG-in фенилаланин в заднем кармане,
                                   рядом с каталитическим лизином
  d2 = Phe382(CZ) -- Glu286(CA)    расстояние до спирали alphaC
  d3 = Phe382(CZ) -- Thr/Ile315(CA) расстояние до gatekeeper

Результат: data/conformation.json

Запуск:  python scripts/dfg_check.py   (из папки lab3)
"""
import json
import os

import numpy as np

import common as C

PROBES = [
    ('Phe382_CZ__Lys271_CA', (382, 'CZ'), (271, 'CA')),
    ('Phe382_CZ__Glu286_CA', (382, 'CZ'), (286, 'CA')),
    ('Phe382_CZ__res315_CA', (382, 'CZ'), (315, 'CA')),
    ('Asp381_CG__Lys271_NZ', (381, 'CG'), (271, 'NZ')),
]


def atom_table(path, offset):
    """{(номер UniProt, имя атома): координаты}."""
    st, chain, residues = C.load_residues(path)
    out, names = {}, {}
    for res in residues:
        num = res.seqid.num + offset
        names[num] = res.name
        for a in res:
            out[(num, a.name)] = np.array([a.pos.x, a.pos.y, a.pos.z])
    return out, names


def measure(path, offset, label):
    atoms, names = atom_table(path, offset)
    row = {'label': label,
           'file': os.path.basename(path),
           'res381': names.get(381), 'res382': names.get(382),
           'res383': names.get(383), 'res315': names.get(315)}
    for key, a, b in PROBES:
        pa, pb = atoms.get(a), atoms.get(b)
        row[key] = (round(float(np.linalg.norm(pa - pb)), 2)
                    if pa is not None and pb is not None else None)
    return row


def main():
    rows = []
    # экспериментальные структуры (нумерация уже UniProt)
    for variant in ('WT', 'T315I'):
        rows.append(measure(C.EXPERIMENTAL[variant], 0,
                            'эксперимент %s (%s)'
                            % (variant, C.EXPERIMENTAL_PDBID[variant])))
    # предсказанные модели (нумерация 1..252)
    for variant in ('WT', 'T315I'):
        path, src = C.model_path(variant)
        rows.append(measure(path, C.OFFSET, 'модель %s (%s)' % (variant, src)))
    # AlphaFold DB
    af = os.path.join(C.MODELS, 'AlphaFoldDB_ABL1_WT_kinase_domain.pdb')
    if os.path.exists(af):
        rows.append(measure(af, C.OFFSET, 'AlphaFold DB, киназный домен'))

    hdr = ['label'] + [k for k, _, _ in PROBES]
    width = max(len(r['label']) for r in rows) + 2
    print(('%-' + str(width) + 's') % 'структура',
          '  '.join('%22s' % k for k, _, _ in PROBES))
    for r in rows:
        print(('%-' + str(width) + 's') % r['label'],
              '  '.join('%22s' % r[k] for k, _, _ in PROBES))
    print()
    for r in rows:
        print('%s: DFG = %s-%s-%s, остаток 315 = %s'
              % (r['label'], r['res381'], r['res382'], r['res383'], r['res315']))

    with open(os.path.join(C.DATA, 'conformation.json'), 'w', encoding='utf-8') as fh:
        json.dump({'probes': [k for k, _, _ in PROBES], 'rows': rows},
                  fh, ensure_ascii=False, indent=2)
    print('\n-> data/conformation.json')


if __name__ == '__main__':
    main()
