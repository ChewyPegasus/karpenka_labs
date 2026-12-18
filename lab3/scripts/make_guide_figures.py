# -*- coding: utf-8 -*-
"""
Лабораторная работа №3. Иллюстрации к теоретической части гайда.

Это схемы и разобранные вручную числовые примеры, а не результаты лабы
(результаты строит make_figures.py). Файлы: figures/th_*.png

  th_fragment.png   нумерация: полная цепь, фрагмент, формула i = 315 - N + 1
  th_msa.png        что такое MSA и откуда берётся сигнал о контактах
  th_plddt.png      шкала pLDDT и четыре уровня достоверности
  th_pae.png        чем PAE отличается от pLDDT (два домена)
  th_rmsd.png       RMSD на примере из трёх точек, посчитанном вручную
  th_pruning.png    почему один выброс портит RMSD и зачем отбрасывание
  th_dfg.png        конформации DFG-in и DFG-out

Запуск:  python scripts/make_guide_figures.py   (из папки lab3)
"""
import os

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle, FancyArrowPatch, Rectangle

import common as C

C1, C2, C3 = '#2a78d6', '#eb6834', '#1baf7a'
INK, INK2, GRID = '#0b0b0b', '#52514e', '#d8d7d2'

plt.rcParams.update({
    'figure.facecolor': 'white', 'axes.facecolor': 'white',
    'savefig.facecolor': 'white', 'font.size': 9,
    'text.color': INK, 'axes.labelcolor': INK,
    'xtick.color': INK2, 'ytick.color': INK2,
})


def save(fig, name, suptitle=None):
    """tight_layout до suptitle, иначе общий заголовок наезжает на подграфики."""
    fig.tight_layout()
    if suptitle:
        fig.suptitle(suptitle, fontsize=10, y=1.045)
    fig.savefig(os.path.join(C.FIG, name), dpi=190, bbox_inches='tight',
                pad_inches=0.1)
    plt.close(fig)
    print(name)


def bare(ax):
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


def tidy(ax):
    ax.grid(axis='y', color=GRID, lw=.7)
    ax.set_axisbelow(True)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    for s in ('left', 'bottom'):
        ax.spines[s].set_color(GRID)


# --------------------------------------------------- 1. нумерация фрагмента
def th_fragment():
    fig, ax = plt.subplots(figsize=(7.6, 2.5))
    bare(ax)
    ax.set_xlim(0, 1130); ax.set_ylim(-1.4, 1.5)

    ax.add_patch(Rectangle((1, 0.1), 1129, .55, facecolor='#eeeeea',
                           edgecolor=GRID))
    ax.add_patch(Rectangle((242, 0.1), 252, .55, facecolor=C1, alpha=.85,
                           edgecolor='none'))
    ax.text(565, .95, 'полная последовательность P00519, 1130 а.о.',
            ha='center', fontsize=9, color=INK)
    ax.text(368, .37, 'киназный домен 242–493 (252 а.о.)', ha='center',
            va='center', fontsize=8.5, color='white', weight='bold')

    ax.plot([315, 315], [0.1, -0.45], color=C2, lw=1.4)
    ax.add_patch(Circle((315, .375), 9, facecolor=C2, edgecolor='none'))
    ax.text(315, -0.62, 'остаток 315 (Thr)', ha='center', fontsize=8.5, color=C2)

    ax.annotate('', xy=(242, -1.0), xytext=(315, -1.0),
                arrowprops=dict(arrowstyle='<->', color=INK2, lw=1))
    ax.text(278, -1.25, 'N = 242', ha='center', fontsize=8, color=INK2)
    ax.text(700, -0.9,
            'в модели нумерация начинается с 1, поэтому\n'
            r'$i = 315 - N + 1 = 315 - 242 + 1 = \bf{74}$',
            fontsize=9.5, color=INK, va='center')
    ax.set_title('Пересчёт позиции мутации при вырезании фрагмента', fontsize=10)
    save(fig, 'th_fragment.png')


# ------------------------------------------------------------------ 2. MSA
def th_msa():
    rng = np.random.default_rng(7)
    letters = list('ACDEFGHIKLMNPQRSTVWY')
    rows, cols = 7, 24
    base = rng.choice(letters, cols)
    grid = np.tile(base, (rows, 1))
    mask = rng.random((rows, cols)) < .35
    grid[mask] = rng.choice(letters, mask.sum())
    # две колонки меняются согласованно — сигнал о контакте
    ca, cb = 6, 18
    pair = rng.choice(['A', 'W'], rows)
    grid[:, ca] = pair
    grid[:, cb] = np.where(pair == 'A', 'W', 'A')

    fig, ax = plt.subplots(figsize=(7.6, 3.2))
    bare(ax)
    ax.set_xlim(-2.4, cols); ax.set_ylim(-3.3, rows + .4)
    ax.invert_yaxis()
    for r in range(rows):
        ax.text(-2.3, r + .5, 'белок %d' % (r + 1), fontsize=7, color=INK2,
                va='center')
        for c in range(cols):
            col = INK
            if c in (ca, cb):
                ax.add_patch(Rectangle((c, r), 1, 1, facecolor='#fdece4',
                                       edgecolor='none'))
                col = C2
            ax.text(c + .5, r + .5, grid[r, c], fontsize=7.5, ha='center',
                    va='center', color=col,
                    weight='bold' if c in (ca, cb) else 'normal')
    ax.add_patch(FancyArrowPatch((ca + .5, -0.3), (cb + .5, -0.3),
                                 connectionstyle='arc3,rad=-0.22',
                                 arrowstyle='<->', color=C2, lw=1.3))
    ax.text((ca + cb) / 2 + .5, -2.65,
            'две колонки меняются согласованно\n'
            'вывод: эти остатки рядом в пространстве',
            ha='center', va='center', fontsize=8.5, color=C2)
    ax.set_title('Выравнивание родственных последовательностей (MSA):\n'
                 'из совместных замен виден контакт', fontsize=10)
    save(fig, 'th_msa.png')


# ---------------------------------------------------------------- 3. pLDDT
def th_plddt():
    fig, ax = plt.subplots(figsize=(7.6, 2.3))
    bands = [(0, 50, '#e8a79a', 'очень низкая', 'не доверять'),
             (50, 70, '#f0cfa0', 'низкая', 'только общая форма'),
             (70, 90, '#d7e3a8', 'высокая', 'укладка верна'),
             (90, 100, '#a9d5a3', 'очень\nвысокая', 'верны и боковые цепи')]
    for lo, hi, col, short, long in bands:
        ax.add_patch(Rectangle((lo, 0), hi - lo, 1, facecolor=col,
                               edgecolor='white', lw=1.5))
        ax.text((lo + hi) / 2, .5, short, ha='center', va='center',
                fontsize=8, color=INK)
        ax.text((lo + hi) / 2, -0.52, long, ha='center', va='center',
                fontsize=7.2, color=INK2)
    # подписи разведены по высоте, иначе накладываются: 93.2 и 92.4 рядом
    # числа берём из реального прогона, а не из памяти
    import json
    with open(os.path.join(C.DATA, 'plddt.json'), encoding='utf-8') as fh:
        _d = json.load(fh)
    _wt = _d['models']['WT']
    _loop = min(_wt['per_residue'][381 - C.DOMAIN_START:406 - C.DOMAIN_START])
    _ours = _wt['mean']
    _afdb = _d['alphafold_db']['mean']

    for v, lab, col, y in ((_loop, 'петля активации, %.0f' % _loop, C2, 1.55),
                           (_ours, 'наши модели, %.1f' % _ours, C1, 2.15),
                           (_afdb, 'AlphaFold DB, %.1f' % _afdb, C3, 1.55)):
        ax.annotate(lab, xy=(v, 1.02), xytext=(v - 16, y), ha='left',
                    fontsize=8, color=col, va='center',
                    arrowprops=dict(arrowstyle='->', color=col, lw=1.1,
                                    shrinkA=2, shrinkB=2))
    ax.set_xlim(0, 100); ax.set_ylim(-1.0, 2.6)
    ax.set_yticks([])
    ax.set_xticks([0, 50, 70, 90, 100])
    for s in ('top', 'right', 'left'):
        ax.spines[s].set_visible(False)
    ax.spines['bottom'].set_color(GRID)
    ax.set_xlabel('pLDDT')
    ax.set_title('Шкала pLDDT: насколько модель уверена в каждом остатке',
                 fontsize=10)
    save(fig, 'th_plddt.png')


# ------------------------------------------------------------------ 4. PAE
def th_pae():
    n = 120
    a = slice(0, 55)
    b = slice(65, n)
    pae = np.full((n, n), 22.0)
    pae[a, a] = 2.5
    pae[b, b] = 3.0
    for i in range(n):
        for j in range(n):
            pae[i, j] = min(pae[i, j] + 0.03 * abs(i - j), 31.0)
    pae[a, a] = np.clip(pae[a, a], 0, 5)
    pae[b, b] = np.clip(pae[b, b], 0, 5)

    fig, axes = plt.subplots(1, 2, figsize=(7.8, 3.3),
                             gridspec_kw={'width_ratios': [1, 1.15]})
    ax = axes[0]
    bare(ax)
    ax.set_xlim(-1, 11); ax.set_ylim(-3, 6)
    for x0, col, lab in ((0.5, C1, 'домен A'), (6.5, C3, 'домен B')):
        ax.add_patch(Circle((x0 + 1.4, 2), 1.8, facecolor=col, alpha=.85,
                            edgecolor='none'))
        ax.text(x0 + 1.4, 2, lab, ha='center', va='center', color='white',
                fontsize=9, weight='bold')
    ax.plot([3.7, 7.1], [2, 2], color=GRID, lw=3)
    ax.annotate('', xy=(7.1, 3.4), xytext=(7.1, 0.6),
                arrowprops=dict(arrowstyle='<->', color=C2, lw=1.4))
    ax.text(5.4, -1.3, 'внутри каждого домена pLDDT высокий,\n'
                       'но их взаимное положение не определено',
            ha='center', fontsize=8.5, color=INK2)
    ax.set_title('Два уверенно свёрнутых домена', fontsize=9.5)

    ax = axes[1]
    im = ax.imshow(pae, cmap='Greens_r', vmin=0, vmax=31.75, origin='upper')
    ax.set_title('PAE: тёмное — ошибка мала', fontsize=9.5)
    ax.set_xlabel('остаток (выравнивание по)')
    ax.set_ylabel('остаток')
    fig.colorbar(im, ax=ax, fraction=.046, pad=.04).set_label('Å', fontsize=8)
    save(fig, 'th_pae.png',
         'pLDDT оценивает локальную точность, PAE — взаимное положение')


# ----------------------------------------------------------------- 5. RMSD
def th_rmsd():
    dev = np.array([1.0, 2.0, 2.0])
    rmsd = np.sqrt((dev ** 2).mean())

    fig, axes = plt.subplots(1, 2, figsize=(7.8, 3.1),
                            gridspec_kw={'width_ratios': [1.15, 1]})
    ax = axes[0]
    bare(ax)
    q = np.array([[0, 0], [2, 1.2], [4, 0.2]])
    p = q + np.array([[0, 1.0], [0, -2.0], [0, 2.0]])
    ax.plot(q[:, 0], q[:, 1], '-o', color=INK2, lw=2, ms=7, label='структура A')
    ax.plot(p[:, 0], p[:, 1], '-o', color=C1, lw=2, ms=7, label='структура B')
    for i in range(3):
        ax.plot([q[i, 0], p[i, 0]], [q[i, 1], p[i, 1]], ls='--', color=C2, lw=1.2)
        ax.text(q[i, 0] + .12, (q[i, 1] + p[i, 1]) / 2,
                '%.0f Å' % dev[i], fontsize=8.5, color=C2)
    ax.legend(frameon=False, fontsize=8.5, loc='lower center', ncol=2)
    ax.set_title('Три пары соответственных атомов', fontsize=9.5)
    ax.set_ylim(-2.6, 3.2)

    ax = axes[1]
    bare(ax)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.text(0.5, 0.92, 'Считаем вручную', ha='center', fontsize=9.5,
            weight='bold')
    ax.text(0.02, 0.70,
            r'$\mathrm{RMSD}=\sqrt{\dfrac{1}{N}\sum_i d_i^2}$', fontsize=12)
    ax.text(0.02, 0.44,
            r'$=\sqrt{\dfrac{1^2+2^2+2^2}{3}}=\sqrt{\dfrac{9}{3}}=\sqrt{3}$',
            fontsize=11)
    ax.text(0.02, 0.20, r'$\approx \bf{1{,}73}$ Å', fontsize=12, color=C2)
    ax.text(0.02, 0.04, 'не среднее отклонение (1,67 Å):\n'
                        'большие отклонения весят сильнее',
            fontsize=8.5, color=INK2)
    save(fig, 'th_rmsd.png',
         'RMSD: среднеквадратичное отклонение по парам атомов')


# -------------------------------------------------------------- 6. pruning
def th_pruning():
    dev_all = np.array([0.5, 0.5, 0.5, 10.0])
    r_all = np.sqrt((dev_all ** 2).mean())
    dev_keep = dev_all[:3]
    r_keep = np.sqrt((dev_keep ** 2).mean())

    fig, axes = plt.subplots(1, 2, figsize=(7.8, 3.0),
                            gridspec_kw={'width_ratios': [1.1, 1]})
    ax = axes[0]
    xs = np.arange(1, 5)
    cols = [C1, C1, C1, C2]
    ax.bar(xs, dev_all, color=cols, width=.55)
    ax.axhline(2.0, color=INK2, lw=1, ls='--')
    ax.text(4.42, 2.25, 'порог 2 Å', fontsize=8, color=INK2, ha='right')
    for x, d in zip(xs, dev_all):
        ax.text(x, d + .3, '%.1f' % d, ha='center', fontsize=8.5, color=INK)
    ax.set_xticks(xs)
    ax.set_xlabel('номер пары')
    ax.set_ylabel('отклонение, Å')
    ax.set_ylim(0, 12)
    ax.set_title('Один выброс среди четырёх пар', fontsize=9.5)
    tidy(ax)

    ax = axes[1]
    bare(ax)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1)
    ax.text(0.02, 0.86, 'По всем четырём парам:', fontsize=9, color=INK2)
    ax.text(0.02, 0.66,
            r'$\sqrt{\dfrac{0{,}25\cdot 3+100}{4}}\approx \bf{5{,}02}$ Å',
            fontsize=11, color=C2)
    ax.text(0.02, 0.44, 'Без выброса (три пары):', fontsize=9, color=INK2)
    ax.text(0.02, 0.24, r'$\sqrt{0{,}25}= \bf{0{,}50}$ Å', fontsize=11, color=C1)
    ax.text(0.02, 0.04, 'отсюда два числа в журнале Matchmaker:\n'
                        'до и после отбрасывания',
            fontsize=8.5, color=INK2)
    save(fig, 'th_pruning.png',
         'Зачем Matchmaker отбрасывает расходящиеся пары')


# ------------------------------------------------------------------ 7. DFG
def th_dfg():
    fig, axes = plt.subplots(1, 2, figsize=(7.8, 3.2))
    for ax, mode in zip(axes, ('in', 'out')):
        bare(ax)
        ax.set_xlim(-1, 10); ax.set_ylim(-1, 7)
        # доли киназы
        ax.add_patch(Circle((3.0, 4.9), 1.9, facecolor='#e8eef7',
                            edgecolor=GRID))
        ax.add_patch(Circle((4.6, 1.6), 2.2, facecolor='#eef2ea',
                            edgecolor=GRID))
        ax.text(3.0, 6.35, 'N-доля', fontsize=8, color=INK2, ha='center')
        ax.text(4.6, -0.55, 'C-доля', fontsize=8, color=INK2, ha='center')
        # ATP-карман
        ax.add_patch(Circle((4.0, 3.2), 1.05, facecolor='white',
                            edgecolor=C1, lw=1.4, ls='--'))
        ax.text(4.0, 3.2, 'ATP-\nкарман', fontsize=7.5, ha='center',
                va='center', color=C1)
        # задний карман
        ax.add_patch(Circle((6.6, 3.6), .85, facecolor='white',
                            edgecolor=INK2, lw=1, ls=':'))
        ax.text(6.6, 3.6, 'задний\nкарман', fontsize=7, ha='center',
                va='center', color=INK2)
        # gatekeeper
        ax.add_patch(Circle((5.35, 3.45), .3, facecolor=C3, edgecolor='none'))
        ax.text(5.35, 2.85, '315', fontsize=7.5, ha='center', color=C3)
        # Phe382
        pos = (6.6, 3.6) if mode == 'in' else (4.0, 3.2)
        ax.add_patch(Circle(pos, .42, facecolor=C2, edgecolor='none'))
        ax.text(pos[0], pos[1] + .62, 'Phe382', fontsize=7.5, ha='center',
                color=C2, weight='bold')
        title = ('DFG-in (активная):\nPhe382 в заднем кармане,\nATP-карман свободен'
                 if mode == 'in' else
                 'DFG-out (неактивная):\nPhe382 вошёл в ATP-карман,\n'
                 'освободив задний')
        ax.set_title(title, fontsize=9)
    save(fig, 'th_dfg.png',
         'Две конформации киназы: куда смотрит Phe382 из мотива DFG')


# --------------------------------------------------------------- 8. Кабш
def th_kabsch():
    """Треугольник, повёрнутый на 90 градусов и сдвинутый: разбор по шагам."""
    P = np.array([[0, 0], [2, 0], [0, 1]], dtype=float)
    Q = np.array([[1, 1], [1, 3], [0, 1]], dtype=float)
    Pc, Qc = P - P.mean(0), Q - Q.mean(0)
    R = np.array([[0., -1.], [1., 0.]])          # поворот на 90 градусов
    Pr = Pc @ R.T

    def tri(ax, pts, col, label, ls='-'):
        loop = np.vstack([pts, pts[0]])
        ax.plot(loop[:, 0], loop[:, 1], ls, color=col, lw=2, label=label)
        ax.plot(pts[:, 0], pts[:, 1], 'o', color=col, ms=6)

    fig, axes = plt.subplots(1, 3, figsize=(8.4, 3.0))
    for ax in axes:
        bare(ax)
        ax.axhline(0, color=GRID, lw=.8)
        ax.axvline(0, color=GRID, lw=.8)
        ax.set_aspect('equal')

    tri(axes[0], P, C1, 'набор P')
    tri(axes[0], Q, C2, 'набор Q')
    for i in range(3):
        axes[0].plot([P[i, 0], Q[i, 0]], [P[i, 1], Q[i, 1]], ls='--',
                     color=INK2, lw=1)
    axes[0].set_title('1. Как есть:\nRMSD = 2,000 Å', fontsize=9)
    axes[0].legend(frameon=False, fontsize=7.5, loc='lower right')

    tri(axes[1], Pc, C1, None)
    tri(axes[1], Qc, C2, None)
    axes[1].set_title('2. Центры совмещены\n(вычли средние)', fontsize=9)

    tri(axes[2], Pr, C1, None)
    tri(axes[2], Qc, C2, None, ls='--')
    axes[2].set_title('3. Поворот на 90°:\nRMSD = 0,000 Å', fontsize=9)

    save(fig, 'th_kabsch.png',
         'Наложение = сдвиг центров + поворот (пример считается вручную)')


def main():
    os.makedirs(C.FIG, exist_ok=True)
    th_fragment()
    th_msa()
    th_kabsch()
    th_plddt()
    th_pae()
    th_rmsd()
    th_pruning()
    th_dfg()


if __name__ == '__main__':
    main()
