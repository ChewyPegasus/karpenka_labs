"""Stage 1: confirm that both complexes really contain the inhibitor.

Asks the RCSB data API for the entry and for its non-polymer entities, then
checks the same thing locally in the coordinate files prepared in lab 2.
"""
from __future__ import annotations

import requests

import common

API = "https://data.rcsb.org/rest/v1/core"


def session() -> requests.Session:
    s = requests.Session()
    s.trust_env = False  # the machine-wide proxy blocks part of the web
    s.headers["User-Agent"] = "Mozilla/5.0 (Windows NT 10.0; Win64; x64)"
    return s


def get(s: requests.Session, url: str):
    r = s.get(url, timeout=120)
    r.raise_for_status()
    return r.json()


def count_ligand_atoms(path: str, code: str, chain: str) -> int:
    n = 0
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("HETATM") and line[17:20].strip() == code \
                    and line[21] == chain:
                n += 1
    return n


def main() -> None:
    s = session()
    out = {"api": API, "entries": {}}

    for key, cfg in common.VARIANTS.items():
        pdb_id = cfg["pdb_id"]
        entry = get(s, "%s/entry/%s" % (API, pdb_id))
        struct = entry.get("struct", {})
        ids = entry.get("rcsb_entry_container_identifiers", {})

        ligands = []
        for ent_id in ids.get("non_polymer_entity_ids", []):
            ent = get(s, "%s/nonpolymer_entity/%s/%s" % (API, pdb_id, ent_id))
            comp = ent.get("pdbx_entity_nonpoly", {})
            cont = ent.get("rcsb_nonpolymer_entity_container_identifiers", {})
            ligands.append({
                "entity_id": ent_id,
                "comp_id": comp.get("comp_id"),
                "name": comp.get("name"),
                "auth_asym_ids": cont.get("auth_asym_ids", []),
                "copies": len(cont.get("auth_asym_ids", [])),
            })

        chem = get(s, "%s/chemcomp/%s" % (API, cfg["ligand_code"]))
        cc = chem.get("chem_comp", {})
        syns = [x.get("name") for x in chem.get("rcsb_chem_comp_synonyms", [])]
        drug = chem.get("rcsb_chem_comp_related", [])

        n_atoms = count_ligand_atoms(cfg["structure"], cfg["ligand_code"],
                                     cfg["chain"])

        rec = {
            "pdb_id": pdb_id,
            "title": struct.get("title"),
            "method": entry.get("exptl", [{}])[0].get("method"),
            "resolution": (entry.get("rcsb_entry_info", {})
                           .get("resolution_combined", [None])[0]),
            "ligand_code": cfg["ligand_code"],
            "ligand_name": cfg["ligand_name"],
            "ligand_systematic_name": cc.get("name"),
            "ligand_formula": cc.get("formula"),
            "ligand_weight": cc.get("formula_weight"),
            "ligand_synonyms": syns,
            "related_db": [{"db": d.get("resource_name"),
                            "id": d.get("resource_accession_code")}
                           for d in drug],
            "chain_used": cfg["chain"],
            "ligand_entities_in_entry": ligands,
            "ligand_atoms_in_chain_file": n_atoms,
            "local_file": cfg["structure"],
        }
        out["entries"][key] = rec

        target = [l for l in ligands if l["comp_id"] == cfg["ligand_code"]]
        print("%-6s %s  %s" % (key, pdb_id, struct.get("title", "")[:60]))
        print("        ligand %s (%s), chains in entry: %s, %d copies"
              % (cfg["ligand_code"], cfg["ligand_name"],
                 ",".join(target[0]["auth_asym_ids"]) if target else "-",
                 target[0]["copies"] if target else 0))
        print("        %s, MW %s; %d atoms of the ligand in chain %s of %s"
              % (cc.get("formula"), cc.get("formula_weight"), n_atoms,
                 cfg["chain"], cfg["structure"].split("\\")[-1]))
        others = [l["comp_id"] for l in ligands if l["comp_id"] != cfg["ligand_code"]]
        print("        other non-polymer entities: %s" % (others or "none"))

    common.save_json("ligands.json", out)
    print("\nwritten data/ligands.json")


if __name__ == "__main__":
    main()
