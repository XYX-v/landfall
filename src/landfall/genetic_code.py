"""Standard genetic code. Not data from a download."""

from __future__ import annotations

AA3_TO_1 = {
    "Ala": "A",
    "Arg": "R",
    "Asn": "N",
    "Asp": "D",
    "Cys": "C",
    "Gln": "Q",
    "Glu": "E",
    "Gly": "G",
    "His": "H",
    "Ile": "I",
    "Leu": "L",
    "Lys": "K",
    "Met": "M",
    "Phe": "F",
    "Pro": "P",
    "Ser": "S",
    "Thr": "T",
    "Trp": "W",
    "Tyr": "Y",
    "Val": "V",
    "Ter": "*",
    "Stop": "*",
}

AA1_TO_3 = {v: k for k, v in AA3_TO_1.items() if k not in {"Stop"}}
AA1_TO_3["*"] = "Ter"

# PDB/mmCIF residue names. Modified residues map to the parent amino acid.
PDB_COMP_TO_1 = {
    "ALA": "A",
    "ARG": "R",
    "ASN": "N",
    "ASP": "D",
    "CYS": "C",
    "GLN": "Q",
    "GLU": "E",
    "GLY": "G",
    "HIS": "H",
    "ILE": "I",
    "LEU": "L",
    "LYS": "K",
    "MET": "M",
    "PHE": "F",
    "PRO": "P",
    "SER": "S",
    "THR": "T",
    "TRP": "W",
    "TYR": "Y",
    "VAL": "V",
    "SEC": "U",
    "PYL": "O",
    "ASX": "B",
    "GLX": "Z",
    "UNK": "X",
    "MSE": "M",
    "CSO": "C",
    "CSD": "C",
    "CME": "C",
    "CSS": "C",
    "CSX": "C",
    "YCM": "C",
    "SEP": "S",
    "TPO": "T",
    "PTR": "Y",
    "TYS": "Y",
    "MLY": "K",
    "M3L": "K",
    "KCX": "K",
    "ALY": "K",
    "HYP": "P",
    "PCA": "E",
    "CGU": "E",
    "FME": "M",
    "HIC": "H",
    "MHO": "M",
}
STANDARD_PDB_COMP = {
    "ALA",
    "ARG",
    "ASN",
    "ASP",
    "CYS",
    "GLN",
    "GLU",
    "GLY",
    "HIS",
    "ILE",
    "LEU",
    "LYS",
    "MET",
    "PHE",
    "PRO",
    "SER",
    "THR",
    "TRP",
    "TYR",
    "VAL",
}

CODON_TABLE = {
    "TTT": "F",
    "TTC": "F",
    "TTA": "L",
    "TTG": "L",
    "TCT": "S",
    "TCC": "S",
    "TCA": "S",
    "TCG": "S",
    "TAT": "Y",
    "TAC": "Y",
    "TAA": "*",
    "TAG": "*",
    "TGT": "C",
    "TGC": "C",
    "TGA": "*",
    "TGG": "W",
    "CTT": "L",
    "CTC": "L",
    "CTA": "L",
    "CTG": "L",
    "CCT": "P",
    "CCC": "P",
    "CCA": "P",
    "CCG": "P",
    "CAT": "H",
    "CAC": "H",
    "CAA": "Q",
    "CAG": "Q",
    "CGT": "R",
    "CGC": "R",
    "CGA": "R",
    "CGG": "R",
    "ATT": "I",
    "ATC": "I",
    "ATA": "I",
    "ATG": "M",
    "ACT": "T",
    "ACC": "T",
    "ACA": "T",
    "ACG": "T",
    "AAT": "N",
    "AAC": "N",
    "AAA": "K",
    "AAG": "K",
    "AGT": "S",
    "AGC": "S",
    "AGA": "R",
    "AGG": "R",
    "GTT": "V",
    "GTC": "V",
    "GTA": "V",
    "GTG": "V",
    "GCT": "A",
    "GCC": "A",
    "GCA": "A",
    "GCG": "A",
    "GAT": "D",
    "GAC": "D",
    "GAA": "E",
    "GAG": "E",
    "GGT": "G",
    "GGC": "G",
    "GGA": "G",
    "GGG": "G",
}

COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def translate(cds: str) -> str:
    seq = cds.upper().replace("U", "T")
    aa = []
    for i in range(0, len(seq) - len(seq) % 3, 3):
        aa.append(CODON_TABLE.get(seq[i : i + 3], "X"))
    return "".join(aa)


def reverse_complement(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def normalize_aa(token: str) -> str:
    token = token.strip()
    if len(token) == 1:
        return token.upper().replace("X", "*") if token != "X" else "X"
    titled = token[:1].upper() + token[1:].lower()
    if titled in AA3_TO_1:
        return AA3_TO_1[titled]
    raise ValueError(f"unknown amino acid token: {token}")
