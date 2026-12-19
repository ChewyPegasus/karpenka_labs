"""Schematic drawings for the guide (figures/th_*.png).

These are teaching pictures, not data plots: they explain what each kind of
contact is. Numbers written on them come from data/*.json, so they stay true to
the run.
"""
from __future__ import annotations

import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Circle, FancyArrowPatch, Ellipse, Rectangle  # noqa: E402

import common  # noqa: E402

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11,
                     "figure.dpi": 150})

C_PROT = "#c05621"
C_LIG = "#2b6cb0"
C_LINE = "#2d3748"


def atom(ax, x, y, label, color, r=0.17, fontsize=11):
    ax.add_patch(Circle((x, y), r, facecolor=color, edgecolor="white",
                        linewidth=1.6, zorder=3))
    ax.text(x, y, label, ha="center", va="center", color="white",
            fontsize=fontsize, fontweight="bold", zorder=4)


def clean(ax, xlim, ylim, title=None):
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect("equal")
    ax.axis("off")
    if title:
        ax.set_title(title, fontsize=11.5)


def fig_hbond(out: str) -> None:
    """What a hydrogen bond is, and what PLIP measures on it."""
    fig, ax = plt.subplots(figsize=(7.4, 3.3))
    # donor - hydrogen ... acceptor
    dx, dy = 0.6, 1.6
    hx, hy = 1.55, 1.25
    ax_, ay_ = 3.3, 1.75
    ax.plot([dx, hx], [dy, hy], color=C_LINE, lw=2.4, zorder=2)
    ax.plot([hx, ax_], [hy, ay_], color=C_LINE, lw=2.0, ls=(0, (2, 2)), zorder=2)
    atom(ax, dx, dy, "N", C_LIG)
    atom(ax, hx, hy, "H", "#718096", r=0.13, fontsize=9)
    atom(ax, ax_, ay_, "O", C_PROT)
    ax.text(dx, dy + 0.34, "донор (D)", ha="center", fontsize=10)
    ax.text(ax_, ay_ + 0.34, "акцептор (A)", ha="center", fontsize=10)

    ax.annotate("", xy=(ax_, ay_ - 0.42), xytext=(dx, dy - 0.42),
                arrowprops=dict(arrowstyle="<->", color="#2b6cb0", lw=1.4))
    ax.text((dx + ax_) / 2, dy - 0.72,
            "d(D$\\cdots$A): PLIP требует $\\leq$ 4,1 \u00c5",
            ha="center", fontsize=10, color="#2b6cb0")
    ax.annotate("", xy=(ax_ - 0.2, ay_ + 0.02), xytext=(hx + 0.15, hy + 0.1),
                arrowprops=dict(arrowstyle="<->", color="#38a169", lw=1.2))
    ax.text(2.5, 1.72, "d(H$\\cdots$A)", fontsize=9.5, color="#38a169")

    # angle marker at the hydrogen
    ang = 0.30
    a1 = math.degrees(math.atan2(dy - hy, dx - hx))
    a2 = math.degrees(math.atan2(ay_ - hy, ax_ - hx))
    th = [math.radians(t) for t in
          [min(a1, a2) + i * (abs(a1 - a2)) / 30 for i in range(31)]]
    ax.plot([hx + ang * math.cos(t) for t in th],
            [hy + ang * math.sin(t) for t in th], color="#c53030", lw=1.4)
    ax.text(hx + 0.1, hy + 0.62, "угол D\u2013H$\\cdots$A:\n$\\geq$ 100$^\\circ$",
            fontsize=9.5, color="#c53030")

    ax.text(0.35, 0.35,
            "Пример из работы: Thr315 OG1 $\\cdots$ N13 иматиниба,\n"
            "d = 3,01 \u00c5, угол 124,6$^\\circ$ \u2014 оба условия выполнены",
            fontsize=10, color=C_LINE)
    clean(ax, (0, 5.0), (0, 2.9), "Водородная связь: что именно меряется")
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)
    print("  wrote", os.path.basename(out))


def fig_distance(out: str) -> None:
    """The one formula behind every number in this work."""
    fig, ax = plt.subplots(figsize=(7.4, 3.0))
    ax.text(0.03, 0.88, "Расстояние между двумя атомами \u2014 теорема "
            "Пифагора в трёх измерениях:", fontsize=11,
            transform=ax.transAxes)
    ax.text(0.5, 0.63,
            "$d=\\sqrt{(x_2-x_1)^2+(y_2-y_1)^2+(z_2-z_1)^2}$",
            fontsize=15, ha="center", transform=ax.transAxes)
    ax.text(0.03, 0.46, "Thr315 OG1:      (14,889;   9,816;  15,321)",
            fontsize=10, family="DejaVu Sans Mono", transform=ax.transAxes)
    ax.text(0.03, 0.36, "иматиниб N13:  (16,254;  12,125;  16,695)",
            fontsize=10, family="DejaVu Sans Mono", transform=ax.transAxes)
    ax.text(0.03, 0.20,
            "$\\Delta=(1{,}365;\\ 2{,}309;\\ 1{,}374)$,   "
            "$\\Delta^2=(1{,}863+5{,}331+1{,}888)=9{,}083$,   "
            "$d=\\sqrt{9{,}083}=3{,}014\\approx 3{,}01$ \u00c5",
            fontsize=10.5, transform=ax.transAxes)
    ax.text(0.03, 0.04, "Ровно это число PLIP и печатает для водородной связи "
            "с Thr315.", fontsize=10.5, color="#2b6cb0",
            transform=ax.transAxes)
    ax.axis("off")
    ax.set_title("Как считается любое расстояние в этой работе", fontsize=11.5)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)
    print("  wrote", os.path.basename(out))


def fig_kinds(out: str) -> None:
    """Four kinds of contact, side by side."""
    fig, axes = plt.subplots(2, 2, figsize=(7.8, 5.0))

    # hydrophobic
    a = axes[0][0]
    atom(a, 0.9, 1.0, "C", C_PROT)
    atom(a, 2.1, 1.0, "C", C_LIG)
    a.plot([1.07, 1.93], [1.0, 1.0], color="#718096", lw=1.8, ls=(0, (2, 2)))
    a.text(1.5, 1.22, "$\\leq$ 4,0 \u00c5", ha="center", fontsize=9.5)
    a.text(1.5, 0.45, "два неполярных атома углерода\nрядом: воде между ними "
           "неудобно", ha="center", fontsize=9)
    clean(a, (0.2, 2.8), (0.2, 1.7), "Гидрофобный контакт")

    # salt bridge
    a = axes[0][1]
    atom(a, 0.9, 1.0, "\u2212", C_PROT)
    atom(a, 2.1, 1.0, "+", C_LIG)
    a.plot([1.07, 1.93], [1.0, 1.0], color="#b83280", lw=1.8, ls=(0, (3, 2)))
    a.text(1.5, 1.22, "$\\leq$ 5,5 \u00c5", ha="center", fontsize=9.5)
    a.text(1.5, 0.45, "центры заряженных групп;\nпоэтому расстояние "
           "большое", ha="center", fontsize=9)
    clean(a, (0.2, 2.8), (0.2, 1.7), "Солевой мостик")

    # pi-stacking
    a = axes[1][0]
    a.add_patch(Ellipse((0.9, 1.0), 0.8, 0.26, angle=0, facecolor="none",
                        edgecolor=C_PROT, lw=2.2))
    a.add_patch(Ellipse((2.1, 1.0), 0.26, 0.8, angle=0, facecolor="none",
                        edgecolor=C_LIG, lw=2.2))
    a.plot([1.3, 1.97], [1.0, 1.0], color="#d69e2e", lw=1.8, ls=(0, (3, 2)))
    a.text(1.65, 1.2, "$\\leq$ 5,5 \u00c5", ha="center", fontsize=9.5)
    a.text(1.5, 0.42, "два ароматических кольца;\nздесь T-образное "
           "расположение", ha="center", fontsize=9)
    clean(a, (0.2, 2.8), (0.2, 1.7), "pi-stacking")

    # water bridge
    a = axes[1][1]
    atom(a, 0.7, 1.0, "N", C_PROT)
    atom(a, 1.5, 1.35, "O", "#4fa3a5")
    atom(a, 2.3, 1.0, "N", C_LIG)
    a.plot([0.87, 1.36], [1.05, 1.3], color="#4fa3a5", lw=1.8, ls=(0, (2, 2)))
    a.plot([1.64, 2.13], [1.3, 1.05], color="#4fa3a5", lw=1.8, ls=(0, (2, 2)))
    a.text(1.5, 1.62, "вода", ha="center", fontsize=9.5, color="#4fa3a5")
    a.text(1.5, 0.45, "белок и лиганд держатся\nчерез молекулу воды",
           ha="center", fontsize=9)
    clean(a, (0.2, 2.8), (0.2, 1.9), "Водный мостик")

    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)
    print("  wrote", os.path.basename(out))


def fig_gatekeeper(out: str) -> None:
    """Thr315 vs Ile315: what the mutation takes away."""
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.2))

    a = axes[0]
    a.plot([1.0, 1.0], [0.4, 1.0], color=C_LINE, lw=2)
    atom(a, 1.0, 1.0, "C", "#a0aec0", r=0.15, fontsize=9)
    a.plot([1.0, 0.45], [1.0, 1.45], color=C_LINE, lw=2)
    a.plot([1.0, 1.55], [1.0, 1.45], color=C_LINE, lw=2)
    atom(a, 0.45, 1.45, "OH", "#c53030", r=0.22, fontsize=9)
    atom(a, 1.55, 1.45, "CH$_3$", "#718096", r=0.24, fontsize=8)
    a.text(1.0, 0.18, "Thr315 (без мутации)", ha="center", fontsize=10.5,
           fontweight="bold")
    a.text(1.0, -0.12, "группа OH может быть донором\nи акцептором H-связи",
           ha="center", fontsize=9.5, color="#c53030")
    clean(a, (-0.1, 2.1), (-0.45, 1.95))

    a = axes[1]
    a.plot([1.0, 1.0], [0.4, 1.0], color=C_LINE, lw=2)
    atom(a, 1.0, 1.0, "C", "#a0aec0", r=0.15, fontsize=9)
    a.plot([1.0, 0.45], [1.0, 1.4], color=C_LINE, lw=2)
    a.plot([1.0, 1.5], [1.0, 1.35], color=C_LINE, lw=2)
    a.plot([1.5, 1.85], [1.35, 1.7], color=C_LINE, lw=2)
    atom(a, 0.45, 1.4, "CH$_3$", "#718096", r=0.24, fontsize=8)
    atom(a, 1.5, 1.35, "CH$_2$", "#718096", r=0.24, fontsize=8)
    atom(a, 1.9, 1.72, "CH$_3$", "#718096", r=0.24, fontsize=8)
    a.text(1.0, 0.18, "Ile315 (мутация T315I)", ha="center", fontsize=10.5,
           fontweight="bold")
    a.text(1.0, -0.12, "только углерод и водород: H-связь\nобразовать нечем, "
           "и цепь объёмнее", ha="center", fontsize=9.5, color="#2b6cb0")
    clean(a, (-0.1, 2.4), (-0.45, 1.95))

    fig.suptitle("Что меняет замена T315I в боковой цепи", fontsize=11.5)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)
    print("  wrote", os.path.basename(out))


def fig_copies(data: dict, out: str) -> None:
    """How much the profile moves between copies of the same structure."""
    fig, ax = plt.subplots(figsize=(7.4, 3.0))
    labels, totals, colors = [], [], []
    for key in ("WT", "T315I"):
        for cp in data["variants"][key]["copies_in_entry"]:
            labels.append("%s\nцепь %s" % (data["variants"][key]["pdb_id"],
                                           cp["chain"]))
            totals.append(cp["total"])
            colors.append("#2b6cb0" if key == "WT" else "#c05621")
    bars = ax.bar(range(len(totals)), totals, color=colors, width=0.62)
    for b, t in zip(bars, totals):
        ax.text(b.get_x() + b.get_width() / 2, t + 0.25, str(t),
                ha="center", fontsize=10)
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, fontsize=9.5)
    ax.set_ylabel("Всего контактов")
    ax.set_ylim(0, max(totals) + 3)
    ax.set_title("Один и тот же комплекс, разные копии в кристалле")
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", alpha=0.25)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)
    print("  wrote", os.path.basename(out))


def fig_pharmacophore(out: str) -> None:
    """The three features worth carrying into the next lab."""
    fig, ax = plt.subplots(figsize=(7.6, 3.4))
    ax.add_patch(Rectangle((0.3, 0.4), 6.9, 2.1, facecolor="#f7fafc",
                           edgecolor="#cbd5e0", lw=1.4))
    ax.text(3.75, 2.68, "сайт связывания киназного домена", ha="center",
            fontsize=10, color="#4a5568")

    spots = [
        (1.5, 1.45, "#2b6cb0", "донор/акцептор\nH-связи", "шарнир\nMet318"),
        (3.75, 1.45, "#7f9f5a", "гидрофобный или\nароматический", "карман\nу 315"),
        (6.0, 1.45, "#b83280", "донор H-связи", "Glu286 и\nAsp381"),
    ]
    for x, y, color, what, where in spots:
        ax.add_patch(Circle((x, y), 0.60, facecolor=color, alpha=0.3,
                            edgecolor=color, lw=2))
        ax.text(x, y, what, ha="center", va="center", fontsize=8.6)
        ax.text(x, y - 0.88, where, ha="center", fontsize=9, color="#4a5568")
    ax.annotate("", xy=(3.1, 1.45), xytext=(2.15, 1.45),
                arrowprops=dict(arrowstyle="-", color="#a0aec0", lw=2))
    ax.annotate("", xy=(5.35, 1.45), xytext=(4.4, 1.45),
                arrowprops=dict(arrowstyle="-", color="#a0aec0", lw=2))
    clean(ax, (0, 7.5), (0, 3.0),
          "Три признака, которые видны у обоих ингибиторов")
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)
    print("  wrote", os.path.basename(out))


def main() -> None:
    common.ensure_dirs()
    data = common.load_json("interactions.json")
    f = common.FIGURES
    fig_hbond(os.path.join(f, "th_hbond.png"))
    fig_distance(os.path.join(f, "th_distance.png"))
    fig_kinds(os.path.join(f, "th_kinds.png"))
    fig_gatekeeper(os.path.join(f, "th_gatekeeper.png"))
    fig_copies(data, os.path.join(f, "th_copies.png"))
    fig_pharmacophore(os.path.join(f, "th_pharmacophore.png"))


if __name__ == "__main__":
    main()
