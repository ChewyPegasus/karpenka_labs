# -*- coding: utf-8 -*-
"""
Лабораторная работа №3, этапы 1-2. Подготовка последовательностей.

Берёт последовательность P00519 из выгрузки лабораторной работы №1,
вырезает киназный домен (границы — из UniProt и лабораторной работы №2),
строит вариант T315I и пишет два FASTA-файла.

Запуск:  python scripts/prepare_sequences.py   (из папки lab3)
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
LAB3 = os.path.dirname(HERE)
ROOT = os.path.dirname(LAB3)
UNIPROT_JSON = os.path.join(ROOT, 'lab1', 'data', 'uniprot_P00519.json')
SEQ_DIR = os.path.join(LAB3, 'sequences')
DATA = os.path.join(LAB3, 'data')

# Границы киназного домена: UniProt P00519, "Protein kinase domain"
DOMAIN_START, DOMAIN_END = 242, 493
MUT_POS_FULL = 315          # позиция в полной последовательности
WT_AA, MUT_AA = 'T', 'I'


def main():
    os.makedirs(SEQ_DIR, exist_ok=True)
    os.makedirs(DATA, exist_ok=True)

    with open(UNIPROT_JSON, encoding='utf-8') as fh:
        entry = json.load(fh)
    full = entry['sequence']['value']
    print('P00519: %d а.о.' % len(full))

    # проверка границ домена по самой записи UniProt
    dom = None
    for feat in entry.get('features', []):
        if feat.get('type') == 'Domain' and 'kinase' in feat.get('description', '').lower():
            dom = (feat['location']['start']['value'], feat['location']['end']['value'])
    print('Protein kinase domain по UniProt:', dom)
    assert dom == (DOMAIN_START, DOMAIN_END), 'границы домена разошлись с записью'

    # фрагмент WT
    wt = full[DOMAIN_START - 1:DOMAIN_END]
    n = DOMAIN_START
    i = MUT_POS_FULL - n + 1          # позиция мутации внутри фрагмента
    print('фрагмент %d-%d, длина %d' % (DOMAIN_START, DOMAIN_END, len(wt)))
    print('позиция 315 внутри фрагмента: i = 315 - %d + 1 = %d' % (n, i))

    assert full[MUT_POS_FULL - 1] == WT_AA, 'в позиции 315 полной последовательности не Thr'
    assert wt[i - 1] == WT_AA, 'в позиции i фрагмента не Thr'

    # вариант T315I
    mut = wt[:i - 1] + MUT_AA + wt[i:]

    assert len(wt) == len(mut), 'длины не совпали'
    diff = [k for k in range(len(wt)) if wt[k] != mut[k]]
    assert diff == [i - 1], 'последовательности различаются не в одной позиции'
    print('различие ровно одно: позиция %d фрагмента, %s -> %s'
          % (i, wt[i - 1], mut[i - 1]))

    for name, seq in (('ABL1_WT', wt), ('ABL1_T315I', mut)):
        path = os.path.join(SEQ_DIR, name + '.fasta')
        header = ('>%s|ABL1 kinase domain %d-%d|UniProt P00519%s'
                  % (name, DOMAIN_START, DOMAIN_END,
                     '' if name.endswith('WT') else '|T315I'))
        with open(path, 'w', encoding='utf-8', newline='\n') as fh:
            fh.write(header + '\n' + seq + '\n')
        print('-> %s (%d а.о.)' % (os.path.basename(path), len(seq)))

    info = {
        'uniprot': 'P00519',
        'full_length': len(full),
        'domain_start': DOMAIN_START,
        'domain_end': DOMAIN_END,
        'fragment_length': len(wt),
        'mut_pos_full': MUT_POS_FULL,
        'mut_pos_fragment': i,
        'wt_aa': WT_AA,
        'mut_aa': MUT_AA,
        'seq_wt': wt,
        'seq_t315i': mut,
    }
    with open(os.path.join(DATA, 'sequences.json'), 'w', encoding='utf-8') as fh:
        json.dump(info, fh, ensure_ascii=False, indent=2)
    print('-> data/sequences.json')
    print()
    print('WT   :', wt)
    print('T315I:', mut)


if __name__ == '__main__':
    main()
