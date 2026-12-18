# -*- coding: utf-8 -*-
"""
Лабораторная работа №3. Иллюстрации по реальным данным.

  fig_plddt.png         pLDDT по остаткам для обеих моделей и AlphaFold DB
  fig_pae.png           диаграмма PAE модели AlphaFold DB (вся цепь и домен)
  fig_res315.png        остаток 315 (Thr/Ile) в двух предсказанных моделях
  fig_sup_wt.png        модель WT на экспериментальной 2HYY
  fig_sup_t315i.png     модель T315I на экспериментальной 3QRJ
  fig_models_overlay.png наложение двух предсказанных моделей
  fig_deviation.png     отклонение CA: модель против эксперимента
  fig_dfg.png           мотив DFG: предсказание против эксперимента

Запуск:  python scripts/make_figures.py   (из папки lab3)
"""
import json
import os

import gemmi
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

import common as C

# категориальные слоты проверенной палитры
C1 = '#2a78d6'    # синий    — WT / предсказание
C2 = '#eb6834'    # оранжевый — T315I
C3 = '#1baf7a'    # бирюзовый — AlphaFold DB
INK, INK2, GRID = '#0b0b0b', '#52514e', '#d8d7d2'

ELEM = {'N': '#2f5fd0', 'O': '#d93025', 'S': '#e0a800'}
ACT_LOOP = (381, 405)

plt.rcParams.update({
    'figure.facecolor': 'white', 'axes.facecolor': 'white',
    'savefig.facecolor': 'white', 'font.size': 9,
    'text.color': INK, 'axes.labelcolor': INK,
    'xtick.color': INK2, 'ytick.color': INK2,
})


def tidy(ax):
    ax.grid(axis='y', color=GRID, lw=.7)
    ax.set_axisbelow(True)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    for s in ('left', 'bottom'):
        ax.spines[s].set_color(GRID)


# ---------------------------------------------------------------- pLDDT
def fig_plddt(pl):
    xs = np.arange(C.DOMAIN_START, C.DOMAIN_END + 1)
    fig, ax = plt.subplots(figsize=(7.6, 3.6))

    # полосы уровней достоверности — фоном
    ax.axhspan(90, 100, color='#eef5ec', zorder=0)
    ax.axhspan(70, 90, color='#f5f3e8', zorder=0)
    ax.axhspan(0, 70, color='#f7eeea', zorder=0)
    for y, name in ((90, 'очень высокая'), (70, 'высокая')):
        ax.axhline(y, color=GRID, lw=.8, zorder=1)
        ax.text(C.DOMAIN_END - 1, y + 1.2, name, ha='right', fontsize=7.5,
                color=INK2, zorder=4)

    series = [('WT (предсказание)', pl['models']['WT']['per_residue'], C1, 1.7),
              ('T315I (предсказание)', pl['models']['T315I']['per_residue'], C2, 1.3)]
    if 'alphafold_db' in pl:
        series.append(('AlphaFold DB', pl['alphafold_db']['per_residue'], C3, 1.2))
    for label, ys, col, lw in series:
        ax.plot(xs, ys, color=col, lw=lw, zorder=3, label=label)

    ax.axvline(C.MUT_POS_FULL, color=INK2, lw=1, ls='--', zorder=2)
    ax.annotate('остаток 315', xy=(C.MUT_POS_FULL, 30), fontsize=8, color=INK2,
                rotation=90, va='bottom', ha='right')

    ax.set_xlim(C.DOMAIN_START, C.DOMAIN_END)
    ax.set_ylim(0, 100)
    ax.set_xlabel('номер остатка (нумерация UniProt P00519)')
    ax.set_ylabel('pLDDT')
    ax.set_title('Достоверность предсказания по остаткам, киназный домен ABL1',
                 fontsize=10)
    ax.legend(loc='lower center', ncol=3, frameon=False, fontsize=8.5)
    tidy(ax)
    fig.tight_layout()
    fig.savefig(os.path.join(C.FIG, 'fig_plddt.png'), dpi=190)
    plt.close(fig)


# ------------------------------------------------------------------ PAE
def fig_pae():
    """
    PAE. Если есть собственные модели ColabFold -- рисуем их матрицы
    (WT и T315I, нумерация UniProt). Иначе -- матрицу AlphaFold DB.
    """
    own = [(v, C.colabfold_scores(v)) for v in ('WT', 'T315I')]
    own = [(v, d) for v, d in own if d and 'pae' in d]
    if len(own) == 2:
        fig, axes = plt.subplots(1, 2, figsize=(8.6, 4.0))
        for ax, (variant, d) in zip(axes, own):
            pae = np.array(d['pae'], dtype=float)
            lo, hi = C.DOMAIN_START, C.DOMAIN_END
            im = ax.imshow(pae, origin='upper', cmap='Greens_r', vmin=0,
                           vmax=31.75, extent=[lo, hi, hi, lo],
                           interpolation='nearest')
            ax.set_xlabel('остаток (выравнивание по)')
            ax.set_ylabel('остаток (ошибка у)')
            ax.set_title('Модель %s, ColabFold/AlphaFold2' % variant,
                         fontsize=9.5)
            for v in (381, 405):
                ax.axhline(v, color=C2, lw=.6)
                ax.axvline(v, color=C2, lw=.6)
            cb = fig.colorbar(im, ax=ax, fraction=.046, pad=.04)
            cb.set_label('ожидаемая ошибка, Å', fontsize=8)
        fig.suptitle('PAE предсказанных моделей (темнее — меньше ошибка); '
                     'линии — границы петли активации 381–405', fontsize=10)
        fig.tight_layout()
        fig.savefig(os.path.join(C.FIG, 'fig_pae.png'), dpi=190)
        plt.close(fig)
        return True

    if not os.path.exists(C.ALPHAFOLD_PAE):
        return False
    with open(C.ALPHAFOLD_PAE, encoding='utf-8') as fh:
        raw = json.load(fh)
    d = raw[0] if isinstance(raw, list) else raw
    key = next(k for k in ('predicted_aligned_error', 'pae', 'distance')
               if k in d)
    pae = np.array(d[key], dtype=float)

    fig, axes = plt.subplots(1, 2, figsize=(8.6, 4.0))
    for ax, (lo, hi, title) in zip(axes, [
            (1, pae.shape[0], 'Вся цепь, 1–1130'),
            (C.DOMAIN_START, C.DOMAIN_END, 'Киназный домен, 242–493')]):
        sub = pae[lo - 1:hi, lo - 1:hi]
        im = ax.imshow(sub, origin='upper', cmap='Greens_r', vmin=0, vmax=31.75,
                       extent=[lo, hi, hi, lo], interpolation='nearest')
        ax.set_xlabel('остаток (выравнивание по)')
        ax.set_ylabel('остаток (ошибка у)')
        ax.set_title(title, fontsize=9.5)
        if lo == 1:
            for v in (C.DOMAIN_START, C.DOMAIN_END):
                ax.axhline(v, color=C2, lw=.8)
                ax.axvline(v, color=C2, lw=.8)
        cb = fig.colorbar(im, ax=ax, fraction=.046, pad=.04)
        cb.set_label('ожидаемая ошибка, Å', fontsize=8)
    fig.suptitle('PAE модели AlphaFold DB AF-P00519-F1 '
                 '(темнее — меньше ожидаемая ошибка)', fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(C.FIG, 'fig_pae.png'), dpi=190)
    plt.close(fig)
    return True


# ------------------------------------------------------- молекулярные виды
def atoms_of(res):
    return [(a.name, a.element.name.upper(),
             np.array([a.pos.x, a.pos.y, a.pos.z]))
            for a in res if a.element.name.upper() != 'H']


def sticks(ax, atoms, carbon, lw=2.4, ms=0, maxb=1.95):
    for i in range(len(atoms)):
        for j in range(i + 1, len(atoms)):
            if np.linalg.norm(atoms[i][2] - atoms[j][2]) > maxb:
                continue
            mid = (atoms[i][2] + atoms[j][2]) / 2
            for k in (i, j):
                col = ELEM.get(atoms[k][1], carbon)
                seg = np.array([atoms[k][2], mid])
                ax.plot(seg[:, 0], seg[:, 1], seg[:, 2], color=col, lw=lw,
                        solid_capstyle='round', zorder=3)
    if ms:
        for _, el, p in atoms:
            ax.plot([p[0]], [p[1]], [p[2]], 'o', ms=ms,
                    color=ELEM.get(el, carbon), zorder=4)


def box(ax, pts, pad=1.2, zoom=1.5):
    pts = np.asarray(pts)
    c = pts.mean(axis=0)
    r = max(np.ptp(pts, axis=0).max() / 2, 1.0) + pad
    ax.set_xlim(c[0] - r, c[0] + r)
    ax.set_ylim(c[1] - r, c[1] + r)
    ax.set_zlim(c[2] - r, c[2] + r)
    ax.set_box_aspect((1, 1, 1), zoom=zoom)
    ax.set_axis_off()
    ax.set_position([0, 0, 1, 1])


def ca_trace(path, offset):
    _, _, residues = C.load_residues(path)
    nums, pts = [], []
    for r in residues:
        ca = r.find_atom('CA', '*')
        if ca is not None:
            nums.append(r.seqid.num + offset)
            pts.append([ca.pos.x, ca.pos.y, ca.pos.z])
    return np.array(nums), np.array(pts)


def draw_trace(ax, nums, pts, col, lw=1.7, alpha=.9):
    seg = [0]
    for i in range(1, len(nums)):
        if nums[i] != nums[i - 1] + 1:
            ax.plot(pts[seg, 0], pts[seg, 1], pts[seg, 2], color=col, lw=lw,
                    alpha=alpha)
            seg = []
        seg.append(i)
    ax.plot(pts[seg, 0], pts[seg, 1], pts[seg, 2], color=col, lw=lw, alpha=alpha)


def fig_res315():
    fig = plt.figure(figsize=(7.0, 4.4))
    ax = fig.add_subplot(111, projection='3d')
    pts = []
    sup = os.path.join(C.MODELS, 'model_T315I_superposed_on_model_WT.pdb')
    wt_path, _ = C.model_path('WT')
    for path, col, off in ((wt_path, C1, C.OFFSET), (sup, C2, C.OFFSET)):
        _, _, residues = C.load_residues(path)
        res = next(r for r in residues
                   if r.seqid.num + off == C.MUT_POS_FULL)
        at = atoms_of(res)
        sticks(ax, at, col, lw=3.4, ms=4)
        pts += [a[2] for a in at]
    box(ax, pts, pad=0.6, zoom=1.45)
    ax.view_init(elev=14, azim=-72)
    fig.legend(handles=[Line2D([], [], color=C1, lw=3, label='Thr315, модель WT'),
                        Line2D([], [], color=C2, lw=3, label='Ile315, модель T315I')],
               loc='upper left', frameon=False, fontsize=9,
               bbox_to_anchor=(0.02, 0.97))
    fig.suptitle('Остаток 315 в предсказанных моделях (после наложения)',
                 fontsize=10, y=0.99)
    fig.savefig(os.path.join(C.FIG, 'fig_res315.png'), dpi=190,
                bbox_inches='tight', pad_inches=0.05)
    plt.close(fig)


def fig_sup(variant, sup_key, out, title):
    exp = C.EXPERIMENTAL[variant]
    mod = os.path.join(C.MODELS, 'model_%s_superposed_on_%s.pdb'
                       % (variant, C.EXPERIMENTAL_PDBID[variant]))
    ne, pe = ca_trace(exp, 0)
    nm, pm = ca_trace(mod, C.OFFSET)
    fig = plt.figure(figsize=(7.2, 5.0))
    ax = fig.add_subplot(111, projection='3d')
    draw_trace(ax, ne, pe, '#7a7974')
    draw_trace(ax, nm, pm, C1 if variant == 'WT' else C2)
    box(ax, np.vstack([pe, pm]), zoom=1.45)
    ax.view_init(elev=16, azim=-62)
    fig.legend(handles=[
        Line2D([], [], color='#7a7974', lw=2.5,
               label='эксперимент %s' % C.EXPERIMENTAL_PDBID[variant]),
        Line2D([], [], color=C1 if variant == 'WT' else C2, lw=2.5,
               label='предсказание %s' % variant)],
        loc='lower left', frameon=False, fontsize=9, bbox_to_anchor=(0.03, 0.03))
    fig.suptitle(title, fontsize=10, y=0.995)
    fig.savefig(os.path.join(C.FIG, out), dpi=190,
                bbox_inches='tight', pad_inches=0.05)
    plt.close(fig)


def fig_models_overlay(sp):
    wt_path, _ = C.model_path('WT')
    sup = os.path.join(C.MODELS, 'model_T315I_superposed_on_model_WT.pdb')
    nw, pw = ca_trace(wt_path, C.OFFSET)
    nm, pm = ca_trace(sup, C.OFFSET)
    fig = plt.figure(figsize=(7.2, 5.0))
    ax = fig.add_subplot(111, projection='3d')
    draw_trace(ax, nw, pw, C1, lw=2.4)
    draw_trace(ax, nm, pm, C2, lw=1.4)
    box(ax, np.vstack([pw, pm]), zoom=1.45)
    ax.view_init(elev=16, azim=-62)
    r = sp['comparisons']['model_WT_vs_model_T315I']
    fig.legend(handles=[Line2D([], [], color=C1, lw=2.5, label='модель WT'),
                        Line2D([], [], color=C2, lw=2.5, label='модель T315I')],
               loc='lower left', frameon=False, fontsize=9,
               bbox_to_anchor=(0.03, 0.03))
    fig.suptitle('Наложение двух предсказанных моделей: RMSD %.3f Å по %d парам'
                 % (r['rmsd_pruned'], r['n_pairs_pruned']), fontsize=10, y=0.995)
    fig.savefig(os.path.join(C.FIG, 'fig_models_overlay.png'), dpi=190,
                bbox_inches='tight', pad_inches=0.05)
    plt.close(fig)


def fig_deviation(sp):
    fig, ax = plt.subplots(figsize=(7.6, 3.4))
    ax.axvspan(*ACT_LOOP, color='#f0efe9', zorder=0)
    for variant, col in (('WT', C1), ('T315I', C2)):
        d = sp['comparisons']['model_vs_experiment_%s' % variant]['per_residue_deviation']
        xs = np.array(sorted(int(k) for k in d))
        ys = np.array([d[str(x)] if str(x) in d else d[x] for x in xs])
        ax.plot(xs, ys, color=col, lw=1.5, zorder=3,
                label='%s: модель против эксперимента' % variant)
    ax.axhline(2.0, color=INK2, lw=1, ls='--', zorder=2)
    ax.axvline(C.MUT_POS_FULL, color=INK2, lw=1, zorder=2)
    ax.annotate('петля активации 381–405', xy=(np.mean(ACT_LOOP), 30),
                ha='center', fontsize=8, color=INK2)
    ax.annotate('порог 2 Å', xy=(C.DOMAIN_START + 3, 2.6), fontsize=8, color=INK2)
    ax.annotate('остаток 315', xy=(C.MUT_POS_FULL, 20), fontsize=8, color=INK2,
                rotation=90, va='bottom', ha='right')
    ax.set_xlabel('номер остатка (нумерация UniProt P00519)')
    ax.set_ylabel('отклонение C$\\alpha$, Å')
    ax.set_title('Где предсказание расходится с экспериментом', fontsize=10)
    ax.legend(loc='upper left', frameon=False, fontsize=8.5)
    tidy(ax)
    fig.tight_layout()
    fig.savefig(os.path.join(C.FIG, 'fig_deviation.png'), dpi=190)
    plt.close(fig)


def fig_dfg():
    """Мотив DFG и каталитический Lys271: предсказание против эксперимента."""
    show = [(C.EXPERIMENTAL['WT'], 0, '#7a7974', 'эксперимент 2HYY (DFG-out)'),
            (os.path.join(C.MODELS, 'model_WT_superposed_on_2HYY.pdb'),
             C.OFFSET, C1, 'предсказание WT (DFG-in)')]
    want = {271, 286, 315, 381, 382, 383}
    fig = plt.figure(figsize=(7.2, 4.8))
    ax = fig.add_subplot(111, projection='3d')
    pts = []
    for path, off, col, _ in show:
        _, _, residues = C.load_residues(path)
        for r in residues:
            if r.seqid.num + off in want:
                at = atoms_of(r)
                sticks(ax, at, col, lw=2.6, ms=2.5)
                pts += [a[2] for a in at]
    box(ax, pts, pad=0.8, zoom=1.4)
    ax.view_init(elev=14, azim=-70)
    fig.legend(handles=[Line2D([], [], color=c, lw=3, label=l)
                        for _, _, c, l in show],
               loc='upper left', frameon=False, fontsize=9,
               bbox_to_anchor=(0.02, 0.97))
    fig.suptitle('Мотив DFG (Asp381-Phe382-Gly383), Lys271, Glu286 и остаток 315',
                 fontsize=10, y=0.995)
    fig.savefig(os.path.join(C.FIG, 'fig_dfg.png'), dpi=190,
                bbox_inches='tight', pad_inches=0.05)
    plt.close(fig)


def main():
    os.makedirs(C.FIG, exist_ok=True)
    with open(os.path.join(C.DATA, 'plddt.json'), encoding='utf-8') as fh:
        pl = json.load(fh)
    with open(os.path.join(C.DATA, 'superposition.json'), encoding='utf-8') as fh:
        sp = json.load(fh)

    fig_plddt(pl);              print('fig_plddt.png')
    if fig_pae():               print('fig_pae.png')
    fig_res315();               print('fig_res315.png')
    fig_sup('WT', 'model_vs_experiment_WT', 'fig_sup_wt.png',
            'Предсказанная модель WT на экспериментальной 2HYY')
    print('fig_sup_wt.png')
    fig_sup('T315I', 'model_vs_experiment_T315I', 'fig_sup_t315i.png',
            'Предсказанная модель T315I на экспериментальной 3QRJ')
    print('fig_sup_t315i.png')
    fig_models_overlay(sp);     print('fig_models_overlay.png')
    fig_deviation(sp);          print('fig_deviation.png')
    fig_dfg();                  print('fig_dfg.png')


if __name__ == '__main__':
    main()
