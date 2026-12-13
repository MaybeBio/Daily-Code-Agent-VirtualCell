"""DiffSpectra molecular equivalence, similarities and MCES distance."""

from collections import Counter
from collections.abc import Mapping, Sequence
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache, partial
import re
from typing import Any

FUNCTIONAL_GROUPS = {
    "alkane": "[CX4]", "alkene": "[CX3]=[CX3]", "alkyne": "[CX2]#C",
    "arene": "[$([cX3](:*):*),$([cX2+](:*):*)]", "alcohol": "[#6][OX2H]",
    "ether": "[OD2]([#6])[#6]", "aldehyde": "[CX3H1](=O)[#6]", "ketone": "[#6][CX3](=O)[#6]",
    "carboxylic acid": "[CX3](=O)[OX2H1]", "ester": "[#6][CX3](=O)[OX2H0][#6]",
    "haloalkane": "[#6][F,Cl,Br,I]", "acyl halide": "[CX3](=[OX1])[F,Cl,Br,I]",
    "amine": "[NX3;!$(NC=O)]", "amide": "[NX3][CX3](=[OX1])[#6]", "nitrile": "[NX1]#[CX2]",
    "sulfide": "[#16X2H0]", "thiol": "[#16X2H]",
}
SIMILARITIES = ("tanimoto_morgan", "cosine_morgan", "tanimoto_maccs", "fraggle", "fgsim")
INVALID_RESPONSE_STATUSES = frozenset({"truncated", "api_error", "empty", "missing"})


def extract_smiles(content: str | None) -> str | None:
    """Read the first tagged answer after any thinking block, or the untagged reply."""
    body = (content or "").rsplit("</think>", 1)[-1]
    match = re.search(r"<answer>(.*?)</answer>", body, re.S)
    return (match.group(1) if match else body).strip() or None


def canonical(smiles: str | None) -> tuple[Any, str | None]:
    from rdkit import Chem
    from rdkit.Chem.MolStandardize.rdMolStandardize import TautomerEnumerator

    if not smiles:
        return None, None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, None
    mol = TautomerEnumerator().Canonicalize(mol)
    try:
        Chem.SanitizeMol(mol)
    except ValueError:
        return None, None
    if len(Chem.rdmolops.GetMolFrags(mol, asMols=True, sanitizeFrags=True)) > 1:
        return None, None
    return mol, str(Chem.MolToSmiles(mol, canonical=True))


@lru_cache(maxsize=1)
def _patterns() -> dict[str, Any]:
    from rdkit import Chem

    return {name: Chem.MolFromSmarts(smarts) for name, smarts in FUNCTIONAL_GROUPS.items()}


def select_solver() -> str:
    import pulp

    solvers = pulp.listSolvers(onlyAvailable=True)
    if not solvers:
        raise RuntimeError("QM9S MCES scoring requires an available PuLP solver")
    return str(solvers[0])


def grade(reference: str, content: str, *, solver: str) -> dict[str, Any]:
    """Score one response with the historical DiffSpectra metric definitions."""
    from myopic_mces import MCES
    from rdkit import DataStructs, rdBase
    from rdkit.Chem import AllChem, MACCSkeys
    from rdkit.Chem.Fraggle import FraggleSim

    smiles = extract_smiles(content)
    with rdBase.BlockLogs():
        true_mol, true = canonical(reference)
        if true_mol is None:
            raise ValueError(f"QM9S reference SMILES does not parse: {reference!r}")
        predicted_mol, predicted = canonical(smiles)
        result = {"smiles": smiles, "predicted": predicted, "true": true,
                  "valid": predicted_mol is not None, "exact": False, **dict.fromkeys(SIMILARITIES, 0.0)}
        if predicted_mol is None:
            # With no predicted molecule, there are no common edges.
            return {**result, "mces": float(true_mol.GetNumBonds())}
        true_morgan, predicted_morgan = (AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)
                                          for mol in (true_mol, predicted_mol))
        result["tanimoto_morgan"] = DataStructs.TanimotoSimilarity(true_morgan, predicted_morgan)
        result["cosine_morgan"] = DataStructs.CosineSimilarity(true_morgan, predicted_morgan)
        result["tanimoto_maccs"] = DataStructs.TanimotoSimilarity(
            MACCSkeys.GenMACCSKeys(true_mol), MACCSkeys.GenMACCSKeys(predicted_mol))
        try:
            result["fraggle"] = FraggleSim.GetFraggleSimilarity(true_mol, predicted_mol)[0]
        except Exception:
            result["fraggle"] = 0.0
        left, right = ({name for name, pattern in _patterns().items() if mol.HasSubstructMatch(pattern)}
                       for mol in (true_mol, predicted_mol))
        union = left | right
        result["fgsim"] = len(left & right) / len(union) if union else 1.0
        result["mces"] = MCES(true, predicted, solver=solver, threshold=100,
                              always_stronger_bound=False, solver_options={"msg": 0})[1]
    result["exact"] = predicted == true
    return result


def _aggregate(rows: Sequence[dict[str, Any]]) -> dict[str, Any]:
    n = len(rows)
    if not n:
        return {"n": 0, "parsed": 0}
    parsed = [row for row in rows if row["valid"]]
    return {
        "n": n,
        "parsed": len(parsed),
        "acc@1": sum(row["exact"] for row in rows) / n * 100,
        **{name: sum(row[name] for row in rows) / n for name in SIMILARITIES},
        "mces": sum(row["mces"] for row in rows) / n,
        "mces_parsed_only": sum(row["mces"] for row in parsed) / len(parsed) if parsed else None,
    }


def _response_content(response: Mapping[str, Any]) -> tuple[str, str]:
    status = str(response.get("status", "ok"))
    return status, "" if status in INVALID_RESPONSE_STATUSES else str(response.get("content") or "")


def _usage(responses: Sequence[Mapping[str, Any]]) -> dict[str, int]:
    usage: Counter[str] = Counter()
    for response in responses:
        totals = response.get("usage") or (response.get("raw") or {}).get("usage") or {}
        for key, value in totals.items():
            if isinstance(value, int):
                usage[key] += value
    return dict(usage)


def _grade_all(references: list[str], contents: list[str], workers: int) -> list[dict[str, Any]]:
    if not references:
        return []
    grade_one = partial(grade, solver=select_solver())
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            return list(pool.map(grade_one, references, contents, chunksize=16))
    return list(map(grade_one, references, contents))


def score_rows(
    items: Sequence[tuple[str, str, Mapping[str, Any] | None]], workers: int,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    from rdkit import rdBase

    responses = [response if response is not None else {"status": "missing"} for _, _, response in items]
    answers = [_response_content(response) for response in responses]
    statuses = [status for status, _ in answers]
    references = [reference for _, reference, _ in items]
    graded = _grade_all(references, [content for _, content in answers], workers)
    rows = [dict(result, eval_id=item[0], sample=0, status=status, task_type="allspectra")
            for item, status, result in zip(items, statuses, graded, strict=True)]
    counts = Counter(statuses)
    overall = _aggregate(rows)
    return {
        "overall": overall,
        "by_task": {"allspectra": overall} if rows else {},
        "statuses": dict(counts),
        "complete": counts["missing"] == counts["api_error"] == 0,
        "all_rows_attempted": counts["missing"] == 0,
        "extraction_failures": sum(row["smiles"] is None for row in rows),
        "usage": _usage(responses),
        "rdkit_version": rdBase.rdkitVersion,
    }, rows
