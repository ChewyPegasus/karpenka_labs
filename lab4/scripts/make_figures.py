"""Figures for the report: interaction profile and the per-residue map."""
from __future__ import annotations

import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

import common  # noqa: E402

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "axes.titlesize": 12,
    "figure.dpi": 150,
})

COLOR = {"WT": "#2b6cb0", "T315I": "#c05621"}
KIND_COLOR = {
    "hydrophobic": "#7f9f5a",
    "hbond": "#2b6cb0",
    "salt_bridge": "#b83280",
    "pi_stack": "#d69e2e",
    "water_bridge": "#4fa3a5",
    "pi_cation": "#805ad5",
    "halogen": "#718096",
    "metal": "#2d3748",
}


def fig_profile(data: dict, out: str) -> None:
    """Stage 7: how many contacts of each type each complex shows."""
    kinds = [k for _, _, k in common.INTERACTION_TYPES]
    labels = [common.RU_TYPE[k] for k in kinds]
    wt = [data["variants"]["WT"]["counts"][k] for k in kinds]
    mut = [data["variants"]["T315I"]["counts"][k] for k in kinds]

    keep = [i for i in range(len(kinds)) if wt[i] or mut[i]]
    labels = [labels[i] for i in keep]
    wt = [wt[i] for i in keep]
    mut = [mut[i] for i in keep]

    y = range(len(labels))
    h = 0.38
    fig, ax = plt.subplots(figsize=(7.6, 0.72 * len(labels) + 1.5))
    ax.barh([i + h / 2 for i in y], wt, height=h, color=COLOR["WT"],
            label="WT: 2HYY + иматиниб")
    ax.barh([i - h / 2 for i in y], mut, height=h, color=COLOR["T315I"],
            label="T315I: 3QRJ + ребастиниб")
    for i, (a, b) in enumerate(zip(wt, mut)):
        ax.text(a + 0.12, i + h / 2, str(a), va="center", fontsize=10)
        ax.text(b + 0.12, i - h / 2, str(b), va="center", fontsize=10)

    ax.set_yticks(list(y))
    ax.set_yticklabels(labels)
    ax.invert_yaxis()
    ax.set_xlabel("Число контактов, найденных PLIP")
    ax.set_xlim(0, max(wt + mut) + 1.4)
    ax.set_title("Профили взаимодействий двух комплексов")
    ax.legend(loc="lower right", frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="x", alpha=0.25)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)
    print("  wrote", os.path.basename(out))


def fig_residues(data: dict, out: str) -> None:
    """Which residue contacts which, and by what kind of interaction."""
    variants = ["WT", "T315I"]
    residues = sorted({r for v in variants
                       for r in data["variants"][v]["residues_involved"]})
    x = {r: i for i, r in enumerate(residues)}

    fig, ax = plt.subplots(figsize=(8.4, 3.2))
    used = []
    for row, key in enumerate(variants):
        var = data["variants"][key]
        per_cell = {}
        for inter in var["interactions"]:
            per_cell.setdefault(inter["resnr"], []).append(inter["kind"])
        for resnr, kinds in per_cell.items():
            for j, kind in enumerate(sorted(set(kinds))):
                n = kinds.count(kind)
                ax.scatter(x[resnr] + (j - (len(set(kinds)) - 1) / 2) * 0.22,
                           1 - row, s=70 + 55 * (n - 1),
                           color=KIND_COLOR[kind], edgecolor="white",
                           linewidth=0.8, zorder=3)
                if kind not in used:
                    used.append(kind)

    ax.axvline(x[common.GATEKEEPER], color="#c53030", lw=1.2, ls="--",
               alpha=0.8, zorder=1)
    ax.set_xticks(range(len(residues)))
    ax.set_xticklabels([str(r) for r in residues], rotation=45, fontsize=9)
    ax.set_yticks([1, 0])
    ax.set_yticklabels(["WT\n2HYY + иматиниб", "T315I\n3QRJ + ребастиниб"],
                       fontsize=10)
    ax.set_ylim(-0.6, 1.6)
    ax.set_xlim(-0.7, len(residues) - 0.3)
    ax.set_xlabel("Номер аминокислотного остатка (нумерация UniProt P00519)")
    ax.set_title("Остатки, участвующие во взаимодействиях с ингибитором")
    ax.grid(axis="x", alpha=0.2, zorder=0)
    ax.spines[["top", "right", "left"]].set_visible(False)
    handles = [Patch(facecolor=KIND_COLOR[k], label=common.RU_TYPE[k])
               for k in used]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.46),
              ncol=min(3, len(handles)), frameon=False, fontsize=9)
    fig.tight_layout()
    fig.savefig(out)
    plt.close(fig)
    print("  wrote", os.path.basename(out))


def trim_margins(path: str, pad: int = 12) -> None:
    """Cut the white border off a rendered PyMOL image.

    PyMOL writes the PNGs at 300 dpi, so cropping them in LaTeX with trim= is
    error-prone (trim counts big points, not pixels); it is done here instead.
    """
    from PIL import Image, ImageChops

    img = Image.open(path).convert("RGB")
    bg = Image.new("RGB", img.size, (255, 255, 255))
    box = ImageChops.difference(img, bg).getbbox()
    if not box:
        return
    left = max(box[0] - pad, 0)
    top = max(box[1] - pad, 0)
    right = min(box[2] + pad, img.width)
    bottom = min(box[3] + pad, img.height)
    img.crop((left, top, right, bottom)).save(path, dpi=(300, 300))
    print("  trimmed %-24s %dx%d -> %dx%d"
          % (os.path.basename(path), img.width, img.height,
             right - left, bottom - top))


def main() -> None:
    common.ensure_dirs()
    data = common.load_json("interactions.json")
    fig_profile(data, os.path.join(common.FIGURES, "fig_profile.png"))
    fig_residues(data, os.path.join(common.FIGURES, "fig_residues.png"))
    for name in sorted(os.listdir(common.FIGURES)):
        if name.startswith("pml_") and name.endswith(".png"):
            trim_margins(os.path.join(common.FIGURES, name))


if __name__ == "__main__":
    main()
