"""Stage 4, 6 and 7: read the PLIP XML reports and build data/interactions.json.

The raw reports come from the PLIP web service (plip-tool.biotec.tu-dresden.de)
and are stored unchanged in lab4/plip/<PDB>/report.xml.
"""
from __future__ import annotations

import os
import xml.etree.ElementTree as ET

import common

# Field of each interaction type that the report quotes as "the" distance.
MAIN_DIST = {
    "hydrophobic": "dist",
    "hbond": "dist_d-a",
    "water_bridge": "dist_a-w",
    "salt_bridge": "dist",
    "pi_stack": "centdist",
    "pi_cation": "centdist",
    "halogen": "dist",
    "metal": "dist",
}


def text_fields(node) -> dict:
    """Every direct child of node that holds a plain scalar, plus the two points.

    ligcoo/protcoo are the atoms (or ring centres) PLIP measured between; they
    let us re-measure the same contact in the coordinate file independently.
    """
    out = {}
    for child in node:
        if child.tag in ("ligcoo", "protcoo"):
            xyz = {g.tag: g.text for g in child}
            if {"x", "y", "z"} <= set(xyz):
                out[child.tag] = [float(xyz["x"]), float(xyz["y"]),
                                  float(xyz["z"])]
            continue
        if len(child):  # nested index lists are skipped
            continue
        value = (child.text or "").strip()
        if value:
            out[child.tag] = value
    return out


def pick_site(root, hetid: str, chain: str):
    """The binding site of the studied inhibitor in the studied chain."""
    for site in root.findall("bindingsite"):
        ident = site.find("identifiers")
        if ident.findtext("hetid") == hetid and ident.findtext("chain") == chain:
            return site
    raise SystemExit("binding site %s:%s not found" % (hetid, chain))


def parse_variant(key: str, cfg: dict) -> dict:
    xml_path = os.path.join(common.PLIP, cfg["pdb_id"], "report.xml")
    root = ET.parse(xml_path).getroot()
    site = pick_site(root, cfg["ligand_code"], cfg["chain"])
    ident = text_fields(site.find("identifiers"))
    props = text_fields(site.find("lig_properties"))

    interactions = []
    counts = {}
    for group_tag, item_tag, kind in common.INTERACTION_TYPES:
        group = site.find("interactions/%s" % group_tag)
        items = list(group) if group is not None else []
        counts[kind] = len(items)
        for item in items:
            rec = text_fields(item)
            rec["kind"] = kind
            rec["resnr"] = int(rec["resnr"])
            dist_field = MAIN_DIST[kind]
            rec["main_dist"] = float(rec[dist_field]) if dist_field in rec else None
            rec["main_dist_field"] = dist_field
            interactions.append(rec)
    interactions.sort(key=lambda r: (r["resnr"], r["kind"]))

    residues = sorted({r["resnr"] for r in interactions})
    at_gatekeeper = [r for r in interactions if r["resnr"] == common.GATEKEEPER]

    bs_residues = []
    for res in site.findall("bs_residues/bs_residue"):
        label = (res.text or "").strip()  # e.g. "381A" = residue 381, chain A
        bs_residues.append({
            "resnr": int(label[:-1]) if label[:-1].isdigit() else None,
            "chain": label[-1:] if label else None,
            "contact": res.get("contact") == "True",
            "min_dist": float(res.get("min_dist")) if res.get("min_dist") else None,
            "aa": res.get("aa"),
        })

    return {
        "variant": key,
        "pdb_id": root.findtext("pdbid"),
        "plip_version": root.findtext("plipversion"),
        "plip_date": root.findtext("date_of_creation"),
        "ligand": {
            "hetid": ident.get("hetid"),
            "chain": ident.get("chain"),
            "position": ident.get("position"),
            "type": ident.get("ligtype"),
            "smiles": ident.get("smiles"),
            "name": cfg["ligand_name"],
            **{k: props[k] for k in (
                "num_heavy_atoms", "num_hbd", "num_hba", "num_aromatic_rings",
                "num_rotatable_bonds", "molweight", "logp") if k in props},
        },
        "counts": counts,
        "total": sum(counts.values()),
        "residues_involved": residues,
        "n_residues_involved": len(residues),
        "contacts_at_315": [
            {"kind": r["kind"], "restype": r["restype"], "dist": r["main_dist"]}
            for r in at_gatekeeper
        ],
        "interactions": interactions,
        "bs_residues_in_contact": sum(1 for r in bs_residues if r["contact"]),
    }


def copies_profile(key: str, cfg: dict) -> list:
    """Same ligand in the other chains of the entry: how stable is the profile?"""
    xml_path = os.path.join(common.PLIP, cfg["pdb_id"], "report.xml")
    root = ET.parse(xml_path).getroot()
    out = []
    for site in root.findall("bindingsite"):
        ident = site.find("identifiers")
        if ident.findtext("hetid") != cfg["ligand_code"]:
            continue
        counts, residues, at_315 = {}, set(), 0
        for group_tag, _item_tag, kind in common.INTERACTION_TYPES:
            group = site.find("interactions/%s" % group_tag)
            items = list(group) if group is not None else []
            counts[kind] = len(items)
            for item in items:
                resnr = int(item.findtext("resnr"))
                residues.add(resnr)
                if resnr == common.GATEKEEPER:
                    at_315 += 1
        out.append({
            "chain": ident.findtext("chain"),
            "position": ident.findtext("position"),
            "counts": {k: v for k, v in counts.items() if v},
            "total": sum(counts.values()),
            "n_residues": len(residues),
            "contacts_at_315": at_315,
        })
    return out


def main() -> None:
    out = {"source": "PLIP web service, plip-tool.biotec.tu-dresden.de",
           "variants": {}}
    for key, cfg in common.VARIANTS.items():
        res = parse_variant(key, cfg)
        res["copies_in_entry"] = copies_profile(key, cfg)
        out["variants"][key] = res
        print("%-6s %s %s:%s  %d interactions in %d residues"
              % (key, res["pdb_id"], res["ligand"]["hetid"],
                 res["ligand"]["position"], res["total"],
                 res["n_residues_involved"]))
        for kind, n in res["counts"].items():
            if n:
                print("        %-14s %d" % (kind, n))
        print("        at residue 315: %s"
              % (", ".join("%s %.2f A" % (c["kind"], c["dist"])
                           for c in res["contacts_at_315"]) or "none"))
        for cp in res["copies_in_entry"]:
            print("        copy %s:%-4s total %2d in %2d residues, %d at 315  %s"
                  % (cp["chain"], cp["position"], cp["total"], cp["n_residues"],
                     cp["contacts_at_315"],
                     " ".join("%s=%d" % (k, v) for k, v in cp["counts"].items())))

    wt = set(out["variants"]["WT"]["residues_involved"])
    mut = set(out["variants"]["T315I"]["residues_involved"])
    out["shared_residues"] = sorted(wt & mut)
    out["only_wt"] = sorted(wt - mut)
    out["only_t315i"] = sorted(mut - wt)
    print("\nshared residues (%d): %s" % (len(out["shared_residues"]),
                                          out["shared_residues"]))
    print("only WT (%d): %s" % (len(out["only_wt"]), out["only_wt"]))
    print("only T315I (%d): %s" % (len(out["only_t315i"]), out["only_t315i"]))

    path = common.save_json("interactions.json", out)
    print("\nwritten", path)


if __name__ == "__main__":
    main()
