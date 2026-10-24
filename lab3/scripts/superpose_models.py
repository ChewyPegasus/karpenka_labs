# -*- coding: utf-8 -*-
"""
Лабораторная работа №3, этапы 6-7. Наложение структур.

Выполняет вычислительный эквивалент ChimeraX Matchmaker
    matchmaker #2/A to #1/A pairing ss
(совмещение методом Кабша + итеративное отбрасывание пар с отклонением
больше 2 A, как в Matchmaker по умолчанию) для трёх сравнений:

  1. предсказанная модель WT    vs экспериментальная WT    (2HYY, работа №2)
  2. предсказанная модель T315I vs экспериментальная T315I (3QRJ, работа №2)
  3. предсказанная модель WT    vs предсказанная модель T315I

и дополнительно для модели AlphaFold DB против эксперимента WT.

Пары остатков строятся по номеру в нумерации UniProt: у моделей номер
в файле + 241, у экспериментальных структур нумерация уже совпадает с UniProt
(проверено в лабораторной работе №2).

Результат: data/superposition.json + совмещённые PDB в models/

Запуск:  python scripts/superpose_models.py   (из папки lab3)
"""
import json
import os

import gemmi
import numpy as np

import common as C

PRUNE_CUTOFF = 2.0


def ca_map(path, offset, chain_name=None):
    """{номер в нумерации UniProt: (имя остатка, координаты CA)}."""
    st, chain, residues = C.load_residues(path, chain_name)
    out = {}
    for res in residues:
        ca = res.find_atom('CA', '*')
        if ca is not None:
            out[res.seqid.num + offset] = (
                res.name, np.array([ca.pos.x, ca.pos.y, ca.pos.z]))
    return st, out


def kabsch(P, Q):
    pc, qc = P.mean(axis=0), Q.mean(axis=0)
    H = (P - pc).T @ (Q - qc)
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, qc - R @ pc


def rmsd(P, Q):
    return float(np.sqrt(((P - Q) ** 2).sum(axis=1).mean()))


def matchmaker(ref_map, mob_map):
    """Возвращает словарь с RMSD до и после отбрасывания и матрицу поворота."""
    common = sorted(set(ref_map) & set(mob_map))
    Q = np.array([ref_map[n][1] for n in common])
    P = np.array([mob_map[n][1] for n in common])

    R, t = kabsch(P, Q)
    rmsd_all = rmsd((R @ P.T).T + t, Q)

    keep = np.ones(len(common), dtype=bool)
    it = 0
    for it in range(1, 21):
        R, t = kabsch(P[keep], Q[keep])
        dev = np.linalg.norm((R @ P.T).T + t - Q, axis=1)
        new_keep = dev <= PRUNE_CUTOFF
        if new_keep.sum() < 3 or (new_keep == keep).all():
            break
        keep = new_keep
    R, t = kabsch(P[keep], Q[keep])
    P_fit = (R @ P.T).T + t
    dev = np.linalg.norm(P_fit - Q, axis=1)

    worst = sorted(zip(common, dev), key=lambda x: -x[1])[:10]
    return {
        'n_pairs_initial': len(common),
        'rmsd_all_pairs': round(rmsd_all, 3),
        'prune_cutoff': PRUNE_CUTOFF,
        'iterations': it,
        'n_pairs_pruned': int(keep.sum()),
        'rmsd_pruned': round(rmsd(P_fit[keep], Q[keep]), 3),
        'largest_deviations': [[int(n), round(float(d), 2)] for n, d in worst],
        'per_residue_deviation': {int(n): round(float(d), 3)
                                  for n, d in zip(common, dev)},
        'deviation_at_315': (round(float(dev[common.index(C.MUT_POS_FULL)]), 3)
                             if C.MUT_POS_FULL in common else None),
    }, R, t


def save_transformed(st, R, t, out_path):
    tr = gemmi.Transform()
    tr.mat.fromlist([list(map(float, row)) for row in R])
    tr.vec.fromlist([float(x) for x in t])
    for model in st:
        for ch in model:
            for res in ch:
                for atom in res:
                    atom.pos = gemmi.Position(*tr.apply(atom.pos).tolist())
    st.setup_entities()
    st.write_pdb(out_path)


def describe(title, res):
    print('=' * 70)
    print(title)
    print('  пар до отбрасывания: %d, RMSD %.3f A'
          % (res['n_pairs_initial'], res['rmsd_all_pairs']))
    print('  после отбрасывания (%.1f A, %d итер.): %d пар, RMSD %.3f A'
          % (res['prune_cutoff'], res['iterations'],
             res['n_pairs_pruned'], res['rmsd_pruned']))
    if res['deviation_at_315'] is not None:
        print('  отклонение CA остатка 315: %.3f A' % res['deviation_at_315'])
    print('  наибольшие расхождения: %s'
          % ', '.join('%d:%.1f' % (n, d) for n, d in res['largest_deviations'][:6]))


def main():
    os.makedirs(C.DATA, exist_ok=True)
    out = {'prune_cutoff': PRUNE_CUTOFF, 'comparisons': {}, 'sources': {}}

    paths = {}
    for variant in ('WT', 'T315I'):
        p, src = C.model_path(variant)
        paths[variant] = p
        out['sources'][variant] = src

    # --- 1-2. модель против эксперимента ---
    for variant in ('WT', 'T315I'):
        exp_path = C.EXPERIMENTAL[variant]
        _, ref = ca_map(exp_path, 0)                 # эксперимент = неподвижный
        st_mob, mob = ca_map(paths[variant], C.OFFSET)
        res, R, t = matchmaker(ref, mob)
        res['reference'] = '%s (%s, работа №2)' % (os.path.basename(exp_path),
                                                   C.EXPERIMENTAL_PDBID[variant])
        res['mobile'] = os.path.basename(paths[variant])
        key = 'model_vs_experiment_%s' % variant
        out['comparisons'][key] = res
        save_transformed(st_mob, R, t,
                         os.path.join(C.MODELS,
                                      'model_%s_superposed_on_%s.pdb'
                                      % (variant, C.EXPERIMENTAL_PDBID[variant])))
        describe('Модель %s  ->  эксперимент %s'
                 % (variant, C.EXPERIMENTAL_PDBID[variant]), res)

    # --- 3. модель WT против модели T315I ---
    _, ref = ca_map(paths['WT'], C.OFFSET)
    st_mob, mob = ca_map(paths['T315I'], C.OFFSET)
    res, R, t = matchmaker(ref, mob)
    res['reference'] = os.path.basename(paths['WT'])
    res['mobile'] = os.path.basename(paths['T315I'])
    out['comparisons']['model_WT_vs_model_T315I'] = res
    save_transformed(st_mob, R, t,
                     os.path.join(C.MODELS, 'model_T315I_superposed_on_model_WT.pdb'))
    describe('Модель T315I  ->  модель WT', res)

    # --- 4. AlphaFold DB против эксперимента WT ---
    af_kd = os.path.join(C.MODELS, 'AlphaFoldDB_ABL1_WT_kinase_domain.pdb')
    if os.path.exists(af_kd):
        _, ref = ca_map(C.EXPERIMENTAL['WT'], 0)
        st_mob, mob = ca_map(af_kd, C.OFFSET)
        res, R, t = matchmaker(ref, mob)
        res['reference'] = 'WT_protein.pdb (2HYY, работа №2)'
        res['mobile'] = os.path.basename(af_kd)
        out['comparisons']['alphafolddb_vs_experiment_WT'] = res
        save_transformed(st_mob, R, t,
                         os.path.join(C.MODELS,
                                      'AlphaFoldDB_WT_superposed_on_2HYY.pdb'))
        describe('AlphaFold DB (киназный домен)  ->  эксперимент 2HYY', res)

    with open(os.path.join(C.DATA, 'superposition.json'), 'w', encoding='utf-8') as fh:
        json.dump(out, fh, ensure_ascii=False, indent=2)
    print('\n-> data/superposition.json')


if __name__ == '__main__':
    main()
