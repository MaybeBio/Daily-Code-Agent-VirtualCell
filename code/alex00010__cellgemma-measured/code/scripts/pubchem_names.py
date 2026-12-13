"""Does this compound have its own NAME in PubChem, or only registry codes?

Proxy of functional textual presence: a drug that somebody has written about has a name, brands
and translations; a screening library compound only has supplier codes and its CAS.
It is used to choose compounds that the model cannot remember (`preregistrations/
chemistry-without-literature.md`) and `control_textual_presence.py` also uses it.

The filter was tightened TWICE looking at what it let through, before using the number for anything:
first REGID/ST/TCMDC/KUC/BRD/PD/SW/cid_/CHEBI, then AN-/AF-/AK-/AE-/ChemDiv/KSC/ISUPSL/
Opera_ID/MixCom and the InChI keys (27 characters with two hyphens).

  from pubchem_names import nombres_de_verdad
"""
import json, os, re

REGISTRO = re.compile(r'^('
    r'CHEMBL|SMR|ZINC|AKOS|MLS|MFCD|SCHEMBL|DTXSID|DTXCID|NSC|BRN|EINECS|UNII|CAS|HMS|CCG|'
    r'BDBM|SR-|STK|BBL|STL|NCGC|NCI|OPREA|SPECTRUM|Tox21|REGID|TCMDC|KUC|BRD-|PD\d|SW\d|'
    r'cid_|CHEBI|ST\d|CID\d|EN\d|HY-|CS-|DB\d|DA-\d|AB\d|AC-|AM\d|AS-|BCP\d|J-\d|KB-|KS-|'
    r'PS-|SB\d|TNP\d|W-\d|GTPL|LMFA|FDB|BIDD|InChI|SID|'
    r'A[A-Z]-\d|AN-\d|AF-\d|AK-\d|AE-\d|ChemDiv|MixCom|Opera_ID|KSC-|ISUPSL|Oprea|'
    r'SPECTRUM|MolPort|Enamine|ASN-|BAS |CBMicro|Life Chemicals|UPCMLD|NCI60'
    r')', re.I)
SOLO_NUM = re.compile(r'^[\d\-\.]+$')
CODIGO = re.compile(r'^[A-Z]{1,6}[\-_/]?\d{3,}([\-_/]\d+)*$', re.I)
INCHIKEY = re.compile(r'^[A-Z]{14}-[A-Z]{10}-[A-Z]$')
SISTEMATICO = re.compile(r'[\[\]\(\)]|\d-\(|yl\b|oxo|amino|methyl|phenyl|chloro', re.I)


def nombres_de_verdad(syns):
    """From a list of PubChem synonyms, the ones that are NAMES and not codes."""
    out = []
    for s in syns or []:
        s = s.strip()
        if (REGISTRO.match(s) or SOLO_NUM.match(s) or CODIGO.match(s) or INCHIKEY.match(s)
                or len(s) > 60 or '/' in s and re.search(r'\d', s)):
            continue
        if SISTEMATICO.search(s) and ' ' not in s:
            continue
        out.append(s)
    return out


def desde_carpeta(carpeta):
    """-> {cid: [names]} reading the PubChem API JSON files found in the folder."""
    fuera = {}
    for f in sorted(os.listdir(carpeta)):
        if not f.endswith('.json'):
            continue
        d = json.load(open(os.path.join(carpeta, f), encoding='utf-8'))
        for info in d.get('InformationList', {}).get('Information', []):
            fuera[str(info['CID'])] = nombres_de_verdad(info.get('Synonym'))
    return fuera
