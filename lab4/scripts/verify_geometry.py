"""Stage 5: re-measure the contacts PLIP reported, directly in the coordinates.

PLIP prints atom indices of its own processed file, not atom names, so the
contacts are matched back by the coordinates it reports (ligcoo / protcoo):
for every contact we look up the nearest atom of the protein and of the ligand
in the lab 2 coordinate file, name them, and measure the distance again.

For hydrogen bonds, hydrophobic contacts and halogen bonds the two points are
real atoms, so the look-up must land exactly on an atom (<=0.05 A) and the
re-measured distance must reproduce PLIP's. For salt bridges and pi-stacking the
points are centroids of charged groups or aromatic rings, so only the distance
between the points is checked. A water bridge is measured through a water
molecule, which the lab 2 files do not keep, so it is checked separately against
the waters of the original crystallographic entry.
"""
from __future__ import annotations

import math
import os

import common

ATOMIC = {"hbond", "hydrophobic", "halogen"}
TOLERANCE_ATOM = 0.05   # A, how far the reported point may sit from an atom
TOLERANCE_DIST = 0.02   # A, agreement of the re-measured distance


def read_atoms(path: str, chain: str, ligand_code: str):
    """(protein atoms, ligand atoms) as (name, resname, resnr, xyz) tuples."""
    protein, ligand = [], []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            if line[21] != chain:
                continue
            if line[76:78].strip() == "H":
                continue
            name = line[12:16].strip()
            resname = line[17:20].strip()
            resnr = int(line[22:26])
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            rec = (name, resname, resnr, xyz)
            if line.startswith("HETATM") and resname == ligand_code:
                ligand.append(rec)
            elif line.startswith("ATOM"):
                protein.append(rec)
    return protein, ligand


def dist(a, b) -> float:
    return math.sqrt(sum((x - y) ** 2 for x, y in zip(a, b)))


def nearest(atoms, point):
    best, best_d = None, 1e9
    for rec in atoms:
        d = dist(rec[3], point)
        if d < best_d:
            best, best_d = rec, d
    return best, best_d


def read_waters(cif_path: str, chain: str):
    """Oxygen atoms of the waters of one chain of the original entry."""
    import gemmi

    st = gemmi.read_structure(cif_path)
    st.setup_entities()
    out = []
    for ch in st[0]:
        for res in ch:
            if res.name != "HOH":
                continue
            for at in res:
                if at.element.name != "O":
                    continue
                if res.subchain and chain not in (ch.name, res.subchain):
                    pass
                out.append((res.seqid.num, ch.name,
                            (at.pos.x, at.pos.y, at.pos.z)))
    return out


def check_water_bridge(rec, p_atom, l_atom, cif_path, chain):
    """Find the water that reproduces both distances PLIP reported."""
    waters = read_waters(cif_path, chain)
    want_d = float(rec["dist_d-w"])
    want_a = float(rec["dist_a-w"])
    protein_is_donor = rec.get("protisdon") == "True"
    donor = p_atom if protein_is_donor else l_atom
    acceptor = l_atom if protein_is_donor else p_atom
    best, best_err = None, 1e9
    for num, ch, xyz in waters:
        err = (abs(dist(donor[3], xyz) - want_d)
               + abs(dist(acceptor[3], xyz) - want_a))
        if err < best_err:
            best, best_err = (num, ch, xyz), err
    return {
        "water_seqid": best[0],
        "water_chain": best[1],
        "plip_dist_donor_water": want_d,
        "plip_dist_acceptor_water": want_a,
        "remeasured_donor_water": round(dist(donor[3], best[2]), 3),
        "remeasured_acceptor_water": round(dist(acceptor[3], best[2]), 3),
        "donor_atom": donor[0],
        "acceptor_atom": acceptor[0],
        "protein_is_donor": protein_is_donor,
        "total_abs_error": round(best_err, 3),
    }


def main() -> None:
    data = common.load_json("interactions.json")
    out = {"tolerance_atom_A": TOLERANCE_ATOM, "tolerance_dist_A": TOLERANCE_DIST,
           "variants": {}}
    all_ok = True

    for key, cfg in common.VARIANTS.items():
        var = data["variants"][key]
        protein, ligand = read_atoms(cfg["structure"], cfg["chain"],
                                     cfg["ligand_code"])
        checked, atomic_ok, atomic_n = [], 0, 0
        print("=" * 72)
        print("%s  %s  %s (%d protein atoms, %d ligand atoms)"
              % (key, cfg["pdb_id"], cfg["structure"].split("\\")[-1],
                 len(protein), len(ligand)))

        for rec in var["interactions"]:
            if "protcoo" not in rec or "ligcoo" not in rec:
                continue
            p_atom, p_off = nearest(protein, rec["protcoo"])
            l_atom, l_off = nearest(ligand, rec["ligcoo"])
            measured = dist(rec["protcoo"], rec["ligcoo"])
            item = {
                "kind": rec["kind"],
                "resnr": rec["resnr"],
                "restype": rec["restype"],
                "plip_dist": rec["main_dist"],
                "plip_dist_field": rec["main_dist_field"],
                "distance_between_reported_points": round(measured, 3),
                "protein_atom": p_atom[0],
                "protein_atom_residue": "%s%d" % (p_atom[1], p_atom[2]),
                "protein_point_offset": round(p_off, 3),
                "ligand_atom": l_atom[0],
                "ligand_point_offset": round(l_off, 3),
                "atom_level": rec["kind"] in ATOMIC,
            }
            if rec["kind"] in ATOMIC:
                atomic_n += 1
                remeasured = dist(p_atom[3], l_atom[3])
                item["remeasured_atom_atom"] = round(remeasured, 3)
                ok = (p_off <= TOLERANCE_ATOM and l_off <= TOLERANCE_ATOM
                      and abs(remeasured - rec["main_dist"]) <= TOLERANCE_DIST)
                item["agrees"] = ok
                atomic_ok += ok
                all_ok &= ok
                print("  %-12s %s%-4d  PLIP %5.2f A  ours %5.2f A  %s...%s  %s"
                      % (rec["kind"], rec["restype"], rec["resnr"],
                         rec["main_dist"], remeasured, p_atom[0], l_atom[0],
                         "ok" if ok else "MISMATCH"))
            elif rec["kind"] == "water_bridge":
                cif = os.path.join(common.STRUCTURES,
                                   cfg["pdb_id"].lower() + ".cif")
                wb = check_water_bridge(rec, p_atom, l_atom, cif, cfg["chain"])
                item.update(wb)
                item["agrees"] = wb["total_abs_error"] <= 2 * TOLERANCE_DIST
                all_ok &= item["agrees"]
                print("  %-12s %s%-4d  via water %s%d: donor-water %.2f/%.2f A, "
                      "acceptor-water %.2f/%.2f A (PLIP/ours)  %s"
                      % (rec["kind"], rec["restype"], rec["resnr"],
                         wb["water_chain"], wb["water_seqid"],
                         wb["plip_dist_donor_water"], wb["remeasured_donor_water"],
                         wb["plip_dist_acceptor_water"],
                         wb["remeasured_acceptor_water"],
                         "ok" if item["agrees"] else "MISMATCH"))
            else:
                item["agrees"] = abs(measured - rec["main_dist"]) <= TOLERANCE_DIST
                print("  %-12s %s%-4d  PLIP %5.2f A  between centres %5.2f A "
                      "(centroid, nearest atoms %s/%s)"
                      % (rec["kind"], rec["restype"], rec["resnr"],
                         rec["main_dist"], measured, p_atom[0], l_atom[0]))
            checked.append(item)

        out["variants"][key] = {
            "pdb_id": cfg["pdb_id"],
            "structure_file": cfg["structure"].replace("\\", "/").split("karpenka_labs/")[-1],
            "n_checked": len(checked),
            "n_atom_level": atomic_n,
            "n_atom_level_agree": atomic_ok,
            "contacts": checked,
        }
        print("  atom-level checks: %d of %d reproduced" % (atomic_ok, atomic_n))

    out["all_atom_level_agree"] = bool(all_ok)
    common.save_json("geometry_check.json", out)
    print("\nwritten data/geometry_check.json")


if __name__ == "__main__":
    main()
