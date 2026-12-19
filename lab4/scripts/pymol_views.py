"""Stages 2 and 5 in PyMOL: overview of each complex and the binding site.

Run with the PyMOL interpreter:
    ..\\.venv-pymol\\Scripts\\python.exe scripts\\pymol_views.py

The assignment is written for UCSF ChimeraX; PyMOL is used instead (same
operations, different command names -- see the guide). Atom names of the
contacts come from data/geometry_check.json, so the dashed lines drawn here are
exactly the contacts PLIP reported.
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import common  # noqa: E402

import pymol2  # noqa: E402

# Residues shown as sticks in the binding-site view (stage 5).
HIGHLIGHT = {
    "WT": [286, 315, 318],
    "T315I": [286, 315, 318],
}
LIG_COLOR = {"WT": "yellow", "T315I": "cyan"}
# small camera turns after orient(), so that labels do not fall on each other
TURN = {"WT": (0, 0), "T315I": (35, 10)}
# overview: turn so that the inhibitor faces the camera instead of hiding behind
TURN_OVERVIEW = {"WT": (0, 0), "T315I": (0, 180)}


HETERO_COLORS = {"N": "skyblue", "O": "salmon", "S": "yellow",
                 "F": "palegreen", "CL": "green"}


def color_heteroatoms(cmd, sel: str) -> None:
    """Colour non-carbon atoms by element (pymol.util is unavailable here)."""
    for elem, color in HETERO_COLORS.items():
        cmd.color(color, "(%s) and elem %s" % (sel, elem))


def setup(cmd) -> None:
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("antialias", 2)
    cmd.set("ray_trace_mode", 0)
    cmd.set("orthoscopic", 1)
    cmd.set("valence", 0)
    cmd.set("label_size", 20)
    cmd.set("label_color", "black")
    cmd.set("label_outline_color", "white")
    cmd.set("label_position", (0, 1.6, 2.5))
    cmd.set("dash_color", "black")
    cmd.set("dash_width", 2.5)
    cmd.set("dash_gap", 0.25)
    cmd.set("label_distance_digits", 2)
    cmd.set("cartoon_transparency", 0.0)
    cmd.set("stick_radius", 0.14)
    cmd.set("sphere_scale", 0.22)


def overview(cmd, key: str, cfg: dict, out: str) -> None:
    """Stage 2: ribbon of the kinase domain with the inhibitor as sticks."""
    obj = "cx"
    cmd.delete("all")
    setup(cmd)
    cmd.load(cfg["structure"], obj)
    lig = "%s and resn %s" % (obj, cfg["ligand_code"])
    cmd.hide("everything")
    cmd.show("cartoon", "%s and polymer" % obj)
    cmd.set("cartoon_transparency", 0.35)
    cmd.color("grey80", "%s and polymer" % obj)
    cmd.show("sticks", lig)
    cmd.color(LIG_COLOR[key], "%s and elem C" % lig)
    color_heteroatoms(cmd, lig)
    # the gatekeeper position, as spheres, to make it findable
    gk = "%s and polymer and resi %d" % (obj, common.GATEKEEPER)
    cmd.show("spheres", "%s and not name N+C+O" % gk)
    cmd.color("red", "%s and elem C" % gk)
    cmd.set("label_size", 22, obj)
    cmd.label("%s and name CA" % gk, '"%s%s" % (resn, resi)')
    cmd.orient("%s and polymer" % obj)
    cmd.turn("x", TURN_OVERVIEW[key][0])
    cmd.turn("y", TURN_OVERVIEW[key][1])
    cmd.zoom("%s and polymer" % obj, 1.0)
    cmd.ray(1400, 1050)
    cmd.png(out, dpi=300)
    print("  wrote", os.path.basename(out))


def site_view(cmd, key: str, cfg: dict, contacts: list, out: str) -> None:
    """Stage 5: the inhibitor with a few interacting residues and the contacts."""
    obj = "cx"
    cmd.delete("all")
    setup(cmd)
    cmd.load(cfg["structure"], obj)
    lig = "%s and resn %s" % (obj, cfg["ligand_code"])
    resi = "+".join(str(r) for r in HIGHLIGHT[key])
    sel_res = "%s and polymer and resi %s" % (obj, resi)

    cmd.hide("everything")
    cmd.show("cartoon", "%s and polymer" % obj)
    cmd.set("cartoon_transparency", 0.75)
    cmd.color("grey70", "%s and polymer" % obj)
    cmd.show("sticks", lig)
    cmd.color(LIG_COLOR[key], "%s and elem C" % lig)
    color_heteroatoms(cmd, lig)
    cmd.show("sticks", sel_res)
    cmd.color("salmon", "%s and elem C" % sel_res)
    color_heteroatoms(cmd, sel_res)

    # one contact per residue, so that the labels stay readable: a hydrogen
    # bond if the residue makes one, otherwise its shortest hydrophobic contact
    chosen = {}
    for c in contacts:
        if c["resnr"] not in HIGHLIGHT[key] or not c.get("atom_level"):
            continue
        rank = (0 if c["kind"] == "hbond" else 1, c["remeasured_atom_atom"])
        if c["resnr"] not in chosen or rank < chosen[c["resnr"]][0]:
            chosen[c["resnr"]] = (rank, c)

    for i, resnr in enumerate(sorted(chosen)):
        c = chosen[resnr][1]
        a = "%s and polymer and resi %d and name %s" % (obj, resnr,
                                                        c["protein_atom"])
        b = "%s and name %s" % (lig, c["ligand_atom"])
        name = "c%d" % i
        cmd.distance(name, a, b)
        cmd.color("black", name)
        cmd.set("label_size", 17, name)
        print("    %s%d %s %s...%s %.2f A"
              % (c["restype"], resnr, c["kind"], c["protein_atom"],
                 c["ligand_atom"], c["remeasured_atom_atom"]))

    for r in HIGHLIGHT[key]:
        cmd.label("%s and polymer and resi %d and name CA" % (obj, r),
                  '"%s%s" % (resn, resi)')

    cmd.orient("(%s) or (%s)" % (lig, sel_res))
    cmd.turn("x", TURN[key][0])
    cmd.turn("y", TURN[key][1])
    cmd.zoom("(%s) or (%s)" % (lig, sel_res), 2.6)
    cmd.ray(1500, 1125)
    cmd.png(out, dpi=300)
    print("  wrote", os.path.basename(out))


def main() -> None:
    common.ensure_dirs()
    geom = common.load_json("geometry_check.json")
    with pymol2.PyMOL() as p:
        cmd = p.cmd
        for key, cfg in common.VARIANTS.items():
            print("%s (%s)" % (key, cfg["pdb_id"]))
            overview(cmd, key, cfg,
                     os.path.join(common.FIGURES, "pml_overview_%s.png" % key))
            site_view(cmd, key, cfg, geom["variants"][key]["contacts"],
                      os.path.join(common.FIGURES, "pml_site_%s.png" % key))


if __name__ == "__main__":
    main()
