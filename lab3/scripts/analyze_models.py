# -*- coding: utf-8 -*-
"""
Лабораторная работа №3, этап 4. Анализ достоверности предсказанных моделей.

Для каждой модели считает среднее pLDDT, pLDDT в позиции остатка 315
(номер 74 внутри фрагмента) и распределение по уровням достоверности.
Дополнительно вырезает киназный домен из полноразмерной модели AlphaFold DB
и считает те же величины по ней.

Результат: data/plddt.json

Запуск:  python scripts/analyze_models.py   (из папки lab3)
"""
import json
import os

import gemmi

import common as C


def summarise(vals):
    n = len(vals)
    mean = sum(vals) / n
    buckets = {name: 0 for _, _, name in C.PLDDT_LEVELS}
    for v in vals:
        buckets[C.plddt_level(v)] += 1
    return {
        'n_residues': n,
        'mean': round(mean, 2),
        'min': round(min(vals), 2),
        'max': round(max(vals), 2),
        'levels_percent': {k: round(100.0 * v / n, 1) for k, v in buckets.items()},
    }


def crop_alphafold():
    """Вырезает 242-493 из полноразмерной модели AlphaFold DB и перенумеровывает с 1."""
    if not os.path.exists(C.ALPHAFOLD_FULL):
        return None
    st, chain, residues = C.load_residues(C.ALPHAFOLD_FULL)
    keep = [r for r in residues
            if C.DOMAIN_START <= r.seqid.num <= C.DOMAIN_END]
    out = gemmi.Structure()
    out.name = 'AF_ABL1_KD'
    model = gemmi.Model('1')
    ch = gemmi.Chain('A')
    for r in keep:
        r.seqid = gemmi.SeqId(r.seqid.num - C.OFFSET, ' ')
        ch.add_residue(r)
    model.add_chain(ch)
    out.add_model(model)
    out.setup_entities()
    path = os.path.join(C.MODELS, 'AlphaFoldDB_ABL1_WT_kinase_domain.pdb')
    out.write_pdb(path)
    return path, keep


def main():
    os.makedirs(C.DATA, exist_ok=True)
    report = {'fragment': {'start': C.DOMAIN_START, 'end': C.DOMAIN_END,
                           'length': C.FRAGMENT_LEN,
                           'mut_pos_fragment': C.MUT_POS_FRAGMENT},
              'models': {}}

    for variant in ('WT', 'T315I'):
        path, source = C.model_path(variant)
        st, chain, residues = C.load_residues(path)
        vals = C.plddt_values(residues)

        if len(residues) != C.FRAGMENT_LEN:
            print('ВНИМАНИЕ: в модели %s остатков %d, ожидалось %d'
                  % (variant, len(residues), C.FRAGMENT_LEN))

        idx = C.MUT_POS_FRAGMENT - 1
        res315 = residues[idx]
        info = summarise(vals)
        info.update({
            'variant': variant,
            'source': source,
            'file': os.path.relpath(path, C.LAB3).replace('\\', '/'),
            'residue_at_mut_pos': res315.name,
            'plddt_at_mut_pos': round(vals[idx], 2),
            'plddt_level_at_mut_pos': C.plddt_level(vals[idx]),
            'mean_level': C.plddt_level(info['mean']),
            'per_residue': [round(v, 2) for v in vals],
        })

        extra = C.colabfold_scores(variant)
        if extra:
            if 'ptm' in extra:
                info['ptm'] = round(extra['ptm'], 3)
            if 'max_pae' in extra:
                info['max_pae'] = round(extra['max_pae'], 2)
            if 'msa_depth' in extra:
                info['msa_depth'] = extra['msa_depth']
            if 'config' in extra:
                info['run_config'] = extra['config']
            if 'pae' in extra:
                import numpy as _np
                pae = _np.array(extra['pae'], dtype=float)
                info['pae_mean'] = round(float(pae.mean()), 2)
                info['pae_max'] = round(float(pae.max()), 2)
                lo = C.MUT_POS_FRAGMENT - 1
                info['pae_mean_at_mut_pos'] = round(float(pae[lo].mean()), 2)

        report['models'][variant] = info

        print('=' * 68)
        print('%s  <- %s' % (variant, source))
        print('  файл: %s' % info['file'])
        print('  остатков: %d, нумерация %d..%d'
              % (len(residues), residues[0].seqid.num, residues[-1].seqid.num))
        print('  среднее pLDDT: %.2f (%s)' % (info['mean'], info['mean_level']))
        print('  pLDDT в позиции %d (%s): %.2f (%s)'
              % (C.MUT_POS_FRAGMENT, res315.name, info['plddt_at_mut_pos'],
                 info['plddt_level_at_mut_pos']))
        print('  доли уровней: %s' % info['levels_percent'])

    # полноразмерная модель AlphaFold DB
    cropped = crop_alphafold()
    if cropped:
        path, keep = cropped
        st_full, ch_full, res_full = C.load_residues(C.ALPHAFOLD_FULL)
        vals_full = C.plddt_values(res_full)
        vals_kd = C.plddt_values(keep)
        idx = C.MUT_POS_FULL - C.DOMAIN_START
        afd = summarise(vals_kd)
        afd.update({
            'source': 'AlphaFold DB, AF-P00519-F1 v6 (AlphaFold2)',
            'file': os.path.relpath(path, C.LAB3).replace('\\', '/'),
            'full_length_mean': round(sum(vals_full) / len(vals_full), 2),
            'full_length_residues': len(res_full),
            'residue_at_mut_pos': keep[idx].name,
            'plddt_at_mut_pos': round(vals_kd[idx], 2),
            'plddt_level_at_mut_pos': C.plddt_level(vals_kd[idx]),
            'mean_level': C.plddt_level(afd['mean']),
            'per_residue': [round(v, 2) for v in vals_kd],
        })
        report['alphafold_db'] = afd
        print('=' * 68)
        print('AlphaFold DB (AF-P00519-F1), полная цепь %d а.о.: среднее pLDDT %.2f'
              % (afd['full_length_residues'], afd['full_length_mean']))
        print('  киназный домен 242-493: среднее pLDDT %.2f (%s)'
              % (afd['mean'], afd['mean_level']))
        print('  pLDDT в позиции 315 (%s): %.2f'
              % (afd['residue_at_mut_pos'], afd['plddt_at_mut_pos']))
        print('  -> %s' % os.path.basename(path))

    with open(os.path.join(C.DATA, 'plddt.json'), 'w', encoding='utf-8') as fh:
        json.dump(report, fh, ensure_ascii=False, indent=2)
    print('\n-> data/plddt.json')


if __name__ == '__main__':
    main()
