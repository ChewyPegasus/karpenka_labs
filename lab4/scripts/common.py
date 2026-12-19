"""Shared paths and constants for lab 4 (protein-ligand interaction analysis)."""
from __future__ import annotations

import json
import os

LAB = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(LAB)

DATA = os.path.join(LAB, "data")
FIGURES = os.path.join(LAB, "figures")
PLIP = os.path.join(LAB, "plip")

LAB1 = os.path.join(ROOT, "lab1")
LAB2 = os.path.join(ROOT, "lab2")
STRUCTURES = os.path.join(LAB2, "structures")

# The two experimental complexes picked in lab 2.
VARIANTS = {
    "WT": {
        "label": "WT",
        "pdb_id": "2HYY",
        "ligand_code": "STI",
        "ligand_name": "imatinib",
        "chain": "A",
        "structure": os.path.join(STRUCTURES, "WT_complex.pdb"),
        "compound_in_lab1": "Imatinib",
    },
    "T315I": {
        "label": "T315I",
        "pdb_id": "3QRJ",
        "ligand_code": "919",
        "ligand_name": "rebastinib",
        "chain": "A",
        "structure": os.path.join(STRUCTURES, "T315I_complex.pdb"),
        "compound_in_lab1": "Rebastinib",
    },
}

GATEKEEPER = 315

# PLIP interaction groups, in the order used in the report.
INTERACTION_TYPES = [
    ("hydrophobic_interactions", "hydrophobic_interaction", "hydrophobic"),
    ("hydrogen_bonds", "hydrogen_bond", "hbond"),
    ("water_bridges", "water_bridge", "water_bridge"),
    ("salt_bridges", "salt_bridge", "salt_bridge"),
    ("pi_stacks", "pi_stack", "pi_stack"),
    ("pi_cation_interactions", "pi_cation_interaction", "pi_cation"),
    ("halogen_bonds", "halogen_bond", "halogen"),
    ("metal_complexes", "metal_complex", "metal"),
]

RU_TYPE = {
    "hydrophobic": "Гидрофобный контакт",
    "hbond": "Водородная связь",
    "water_bridge": "Водный мостик",
    "salt_bridge": "Солевой мостик",
    "pi_stack": "pi-stacking",
    "pi_cation": "Катион-pi",
    "halogen": "Галогенная связь",
    "metal": "Комплекс с металлом",
}


def ensure_dirs() -> None:
    for d in (DATA, FIGURES):
        os.makedirs(d, exist_ok=True)


def save_json(name: str, obj) -> str:
    ensure_dirs()
    path = os.path.join(DATA, name)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh, ensure_ascii=False, indent=2)
    return path


def load_json(name: str):
    path = name if os.path.isabs(name) else os.path.join(DATA, name)
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)
