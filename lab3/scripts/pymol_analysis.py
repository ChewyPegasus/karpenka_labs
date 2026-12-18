# -*- coding: utf-8 -*-
"""
Лабораторная работа №3, этапы 5--7 в PyMOL.

Делает то, что в задании предписано сделать руками в ChimeraX, но командами
PyMOL и без графического окна (режим pymol2.PyMOL, рендер через ray):

  * этап 5 -- ленточное представление обеих предсказанных моделей,
    остаток 315 (номер 74 внутри фрагмента) показан палочками;
  * этап 6 -- наложение каждой модели на экспериментальную структуру
    работы №2 командой align (аналог matchmaker ... pairing ss:
    выравнивание последовательностей + итеративное отбрасывание выбросов);
  * этап 7 -- наложение двух предсказанных моделей друг на друга.

Числа align (RMSD и число пар атомов после отбрасывания) пишутся в
data/pymol_align.json, картинки -- в figures/pml_*.png.

Запуск (отдельный venv, в котором стоит pymol-open-source):
    ..\\.venv-pymol\\Scripts\\python.exe scripts\\pymol_analysis.py
"""
import json
import os
import sys

import pymol2

HERE = os.path.dirname(os.path.abspath(__file__))
LAB3 = os.path.dirname(HERE)
ROOT = os.path.dirname(LAB3)
LAB2 = os.path.join(ROOT, 'lab2')
FIG = os.path.join(LAB3, 'figures')
DATA = os.path.join(LAB3, 'data')

DOMAIN_START = 242
MUT_POS_FULL = 315
MUT_POS_FRAGMENT = MUT_POS_FULL - DOMAIN_START + 1      # 74

MODELS = {
    'WT': os.path.join(LAB3, 'models', 'colabfold', 'ABL1_WT',
                       'ColabFold_ABL1_WT_unrelaxed_rank_001_model_4.pdb'),
    'T315I': os.path.join(LAB3, 'models', 'colabfold', 'ABL1_T315I',
                          'ColabFold_ABL1_T315I_unrelaxed_rank_001_model_4.pdb'),
}
EXPERIMENT = {
    'WT': (os.path.join(LAB2, 'structures', 'WT_protein.pdb'), '2HYY'),
    'T315I': (os.path.join(LAB2, 'structures', 'T315I_protein.pdb'), '3QRJ'),
}

BLUE, ORANGE, GREY = 'skyblue', 'orange', 'grey70'


def setup(cmd):
    cmd.set('ray_opaque_background', 1)
    cmd.bg_color('white')
    cmd.set('cartoon_transparency', 0.0)
    cmd.set('ray_shadows', 0)
    cmd.set('antialias', 2)
    cmd.set('cartoon_fancy_helices', 1)
    cmd.set('depth_cue', 0)
    cmd.set('stick_radius', 0.22)


def png(cmd, name, width=1500, height=1100):
    path = os.path.join(FIG, name)
    cmd.png(path, width=width, height=height, dpi=200, ray=1)
    print('  ->', os.path.relpath(path, LAB3).replace('\\', '/'))


def stage5(cmd, report):
    """Этап 5: модели WT и T315I, остаток 315 палочками."""
    for variant, colour in (('WT', BLUE), ('T315I', ORANGE)):
        cmd.reinitialize()
        setup(cmd)
        cmd.load(MODELS[variant], 'pred')
        cmd.hide('everything')
        cmd.show('cartoon', 'pred and chain A')
        cmd.color(colour, 'pred')
        sel = 'pred and chain A and resi %d' % MUT_POS_FRAGMENT
        cmd.show('sticks', sel)
        cmd.color('red', sel + ' and not name C+N+O')
        resn = cmd.get_model(sel + ' and name CA').atom[0].resn
        cmd.orient('pred')
        cmd.turn('y', 20)
        png(cmd, 'pml_res315_%s.png' % variant)
        report['stage5'][variant] = {'residue': resn,
                                     'resi_in_model': MUT_POS_FRAGMENT}
        print('  %s: остаток %d = %s' % (variant, MUT_POS_FRAGMENT, resn))


def align_pair(cmd, mobile, target, cycles=5, cutoff=2.0):
    """align с итеративным отбрасыванием; возвращает словарь с числами."""
    raw = cmd.align(mobile, target, cycles=cycles, cutoff=cutoff,
                    object='aln')
    # align возвращает: RMSD после отбрасывания, число пар атомов,
    # число циклов, RMSD до отбрасывания, число пар до, score, число остатков
    keys = ['rmsd_pruned', 'n_atoms_pruned', 'cycles', 'rmsd_all',
            'n_atoms_all', 'raw_score', 'n_residues_aligned']
    out = {k: (round(v, 3) if isinstance(v, float) else v)
           for k, v in zip(keys, raw)}
    return out


def stage6(cmd, report):
    """Этап 6: модель на экспериментальной структуре."""
    for variant, colour in (('WT', BLUE), ('T315I', ORANGE)):
        exp_path, pdb_id = EXPERIMENT[variant]
        cmd.reinitialize()
        setup(cmd)
        cmd.load(exp_path, 'exp')
        cmd.load(MODELS[variant], 'pred')
        cmd.hide('everything')
        cmd.show('cartoon', 'exp or pred')
        cmd.color(GREY, 'exp')
        cmd.color(colour, 'pred')

        res = align_pair(cmd, 'pred and chain A and name CA',
                         'exp and chain A and name CA')
        report['stage6'][variant] = dict(res, experiment=pdb_id)
        print('  %s vs %s: RMSD %.3f A по %d парам CA (было %.3f по %d)'
              % (variant, pdb_id, res['rmsd_pruned'], res['n_atoms_pruned'],
                 res['rmsd_all'], res['n_atoms_all']))

        cmd.delete('aln')
        cmd.orient('exp or pred')
        png(cmd, 'pml_sup_%s.png' % variant)


def stage7(cmd, report):
    """Этап 7: две предсказанные модели друг на друге."""
    cmd.reinitialize()
    setup(cmd)
    cmd.load(MODELS['WT'], 'wt')
    cmd.load(MODELS['T315I'], 'mut')
    cmd.hide('everything')
    cmd.show('cartoon', 'wt or mut')
    cmd.color(BLUE, 'wt')
    cmd.color(ORANGE, 'mut')
    # две модели одной длины и без выбросов -- отбрасывать нечего,
    # поэтому cycles=0: RMSD считается по всем 252 парам
    res = align_pair(cmd, 'mut and chain A and name CA',
                     'wt and chain A and name CA', cycles=0)
    report['stage7'] = res
    print('  WT vs T315I: RMSD %.3f A по %d парам CA'
          % (res['rmsd_pruned'], res['n_atoms_pruned']))
    cmd.delete('aln')
    cmd.orient('wt')
    png(cmd, 'pml_models_overlay.png')

    # крупно: остаток 315 в обеих моделях. Ленту вокруг оставляем тонкой и
    # полупрозрачной, иначе она закрывает сами боковые цепи
    i = MUT_POS_FRAGMENT
    sel_wt = 'wt and chain A and resi %d' % i
    sel_mut = 'mut and chain A and resi %d' % i
    near = 'resi %d-%d' % (i - 4, i + 4)
    cmd.hide('everything')
    cmd.show('cartoon', '(wt or mut) and chain A and ' + near)
    cmd.set('cartoon_transparency', 0.65)
    cmd.set('cartoon_tube_radius', 0.12)
    cmd.show('sticks', '(%s or %s) and not (name C+N+O)' % (sel_wt, sel_mut))
    cmd.color(BLUE, 'wt')
    cmd.color(ORANGE, 'mut')
    cmd.set('stick_radius', 0.16)
    cmd.orient(sel_wt + ' or ' + sel_mut)
    cmd.zoom(sel_wt + ' or ' + sel_mut, 3.5)
    png(cmd, 'pml_res315_overlay.png', width=1400, height=1000)


def main():
    os.makedirs(FIG, exist_ok=True)
    os.makedirs(DATA, exist_ok=True)
    report = {'tool': None, 'stage5': {}, 'stage6': {}, 'stage7': {}}

    with pymol2.PyMOL() as p:
        cmd = p.cmd
        report['tool'] = 'PyMOL %s (open-source)' % cmd.get_version()[0]
        print(report['tool'])
        print('Этап 5. Позиция мутации')
        stage5(cmd, report)
        print('Этап 6. Наложение на эксперимент')
        stage6(cmd, report)
        print('Этап 7. Сравнение предсказанных моделей')
        stage7(cmd, report)

    path = os.path.join(DATA, 'pymol_align.json')
    with open(path, 'w', encoding='utf-8') as fh:
        json.dump(report, fh, ensure_ascii=False, indent=2)
    print('\n-> data/pymol_align.json')


if __name__ == '__main__':
    sys.exit(main())
