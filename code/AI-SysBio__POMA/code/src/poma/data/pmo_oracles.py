"""Self-contained Practical Molecular Optimization (PMO) 23-oracle evaluator and budget tracker.

Implements the exact NeurIPS 2022 PMO benchmark protocol (Gao et al. 2022):
- Budget: 10,000 unique molecule oracle calls per task
- Primary metric: AUC Top-10 (area under top-10 mean score curve vs oracle calls, normalized to [0, 1])
- Secondary metrics: Final Top-10, Final Top-1, Validity, Uniqueness, Calls to threshold
"""

from __future__ import annotations

import math
import pickle
import warnings
from collections import Counter
from pathlib import Path
from typing import Callable

import numpy as np
from rdkit import Chem, DataStructs, RDLogger
from rdkit.Chem import AllChem, Crippen, Descriptors, QED, rdMolDescriptors
from sklearn.tree._tree import Tree

from poma.config import RAW_DATA_DIR

RDLogger.DisableLog("rdApp.*")

_SKLEARN_NEW_NODE_DTYPE = np.dtype(
    {
        "names": [
            "left_child",
            "right_child",
            "feature",
            "threshold",
            "impurity",
            "n_node_samples",
            "weighted_n_node_samples",
            "missing_go_to_left",
        ],
        "formats": ["<i8", "<i8", "<i8", "<f8", "<f8", "<i8", "<f8", "u1"],
        "offsets": [0, 8, 16, 24, 32, 40, 48, 56],
        "itemsize": 64,
    }
)


class _UpgradedLegacyTree(Tree):
    """Compatibly loads scikit-learn 0.23/0.24 TDC/PMO decision-tree pickles on scikit-learn >= 1.3."""

    def __setstate__(self, state: dict) -> None:
        nodes = state["nodes"]
        if nodes.dtype.names is not None and "missing_go_to_left" not in nodes.dtype.names:
            upgraded = np.zeros(nodes.shape, dtype=_SKLEARN_NEW_NODE_DTYPE)
            for col in nodes.dtype.names:
                upgraded[col] = nodes[col]
            state = dict(state)
            state["nodes"] = upgraded
        super().__setstate__(state)


class _LegacySklearnUnpickler(pickle.Unpickler):
    def find_class(self, module: str, name: str):
        if module == "sklearn.tree._tree" and name == "Tree":
            return _UpgradedLegacyTree
        return super().find_class(module, name)


def _ecfp4_bitvect(mol: Chem.Mol, n_bits: int = 2048):
    return AllChem.GetMorganFingerprintAsBitVect(mol, radius=2, nBits=n_bits)


def _ecfp_counts_fp(mol: Chem.Mol, radius: int = 3):
    return AllChem.GetMorganFingerprint(mol, radius)


def _tanimoto(mol: Chem.Mol, ref_fp, use_counts: bool = False) -> float:
    fp = _ecfp_counts_fp(mol, 2) if use_counts else _ecfp4_bitvect(mol)
    return float(DataStructs.TanimotoSimilarity(fp, ref_fp))


def _gaussian_mod(x: float, mu: float, sigma: float) -> float:
    return math.exp(-0.5 * ((x - mu) / sigma) ** 2)


def _thresholded_linear(x: float, low: float, high: float) -> float:
    if x <= low:
        return 0.0
    if x >= high:
        return 1.0
    return (x - low) / (high - low)


def _geometric_mean(vals: list[float]) -> float:
    if any(v <= 0.0 for v in vals):
        return 0.0
    return float(math.exp(sum(math.log(v) for v in vals) / len(vals)))


def _isomer_formula_score(mol: Chem.Mol, target_counts: dict[str, int]) -> float:
    atom_counts = Counter(atom.GetSymbol() for atom in mol.GetAtoms())
    # Include implicit hydrogens in formula
    mol_h = Chem.AddHs(mol)
    atom_counts["H"] = sum(1 for a in mol_h.GetAtoms() if a.GetSymbol() == "H")
    scores: list[float] = []
    for elem, target_n in target_counts.items():
        scores.append(_gaussian_mod(float(atom_counts.get(elem, 0)), float(target_n), 1.0))
    total_atoms = sum(atom_counts.values())
    expected_total = sum(target_counts.values())
    scores.append(_gaussian_mod(float(total_atoms), float(expected_total), 2.0))
    return _geometric_mean(scores)


class PMOOracleSuite:
    """Lazy-loaded 23-oracle PMO molecular optimization suite."""

    REFERENCE_SMILES = {
        "albuterol": "CC(C)(C)NCC(O)c1ccc(O)c(CO)c1",
        "amlodipine": "CCOC(=O)C1=C(COCCN)NC(C)=C(C(=O)OC)C1c1ccccc1Cl",
        "celecoxib": "Cc1ccc(-c2cc(C(F)(F)F)nn2-c2ccc(S(N)(=O)=O)cc2)cc1",
        "fexofenadine": "CC(C)(C(=O)O)c1ccc(C(O)CCCN2CCC(C(O)(c3ccccc3)c3ccccc3)CC2)cc1",
        "mestranol": "COc1ccc2c(c1)CCC1C2CCC2(C)C(O)(C#C)CCC12",
        "osimertinib": "COc1cc(N(C)CCN(C)C)c(NC(=O)C=C)cc1Nc1nccc(-c2cn(C)c3ccccc23)n1",
        "perindopril": "CCCC(NC(C)C(=O)OCC)C(=O)N1C(C(=O)O)CC2CCCCC21",
        "ranolazine": "COc1ccccc1OCC(O)CN1CCN(CC(=O)Nc2c(C)cccc2C)CC1",
        "sitagliptin": "N[C@@H](CC(=O)N1CCn2c(nnc2C(F)(F)F)C1)Cc1cc(F)c(F)cc1F",
        "thiothixene": "CN(C)S(=O)(=O)c1ccc2c(c1)Sc1ccccc1C2=CCCN1CCN(C)CC1",
        "troglitazone": "Cc1c(C)c2c(c(C)c1O)CCC(C)(COc1ccc(CC3SC(=O)NC3=O)cc1)O2",
        "zaleplon": "CCN(C(C)=O)c1cccc(-c2ccnc3c(C#N)cnn23)c1",
        "camphor": "CC1(C)C2CCC1(C)C(=O)C2",
        "menthol": "CC1CCC(C(C)C)C(O)C1",
        "tadalafil": "CN1CC(=O)N2[C@H](Cc3c([nH]c4ccccc34)[C@H]2c2ccc3c(c2)OCO3)C1=O",
        "sildenafil": "CCCC1=NN(C)C2=C1NC(=NC2=O)c1cc(S(=O)(=O)N2CCN(C)CC2)ccc1OCC",
        "erlotinib_deco_core": "COc1cc2ncnc(Nc3cccc(C#C)c3)c2cc1OCCOC",
    }

    def __init__(self, pmo_raw_dir: Path = RAW_DATA_DIR / "pmo") -> None:
        self.pmo_raw_dir = pmo_raw_dir
        self._ml_models: dict[str, object] = {}
        self._ref_fps: dict[str, object] = {
            k: _ecfp4_bitvect(Chem.MolFromSmiles(v))
            for k, v in self.REFERENCE_SMILES.items()
        }
        self._valsartan_pat = Chem.MolFromSmarts("CN(C=O)Cc1ccc(c2ccccc2)cc1")
        self._hop_core_pat = Chem.MolFromSmarts("[#7]-c1n[c;h1]nc2[c;h1]c(-[#8])[c;h0][c;h1]c12")

    def _get_ml_model(self, key: str):
        if key not in self._ml_models:
            fname = f"{key}_current.pkl"
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                with (self.pmo_raw_dir / fname).open("rb") as fh:
                    mdl = _LegacySklearnUnpickler(fh).load()
            if hasattr(mdl, "n_jobs"):
                mdl.n_jobs = 1
            self._ml_models[key] = mdl
        return self._ml_models[key]

    def _ml_probs_batch(self, key: str, mols: list[Chem.Mol]) -> np.ndarray:
        if not mols:
            return np.zeros((0,), dtype=np.float64)
        clf = self._get_ml_model(key)
        if key == "drd2":
            # TDC / Olivecrona 2017 DRD2 SVC uses modulo-2048 folded FCFP6 count fingerprints
            arr = np.zeros((len(mols), 2048), dtype=np.float64)
            for i, mol in enumerate(mols):
                fp = AllChem.GetMorganFingerprint(mol, 3, useCounts=True, useFeatures=True)
                for bit_id, count in fp.GetNonzeroElements().items():
                    arr[i, bit_id % 2048] += count
        else:
            arr = np.zeros((len(mols), 2048), dtype=np.float32)
            for i, mol in enumerate(mols):
                DataStructs.ConvertToNumpyArray(_ecfp4_bitvect(mol, 2048), arr[i])
        if hasattr(clf, "estimators_"):
            tree_probs = []
            for est in clf.estimators_:
                raw_v = est.tree_.predict(arr)
                if raw_v.ndim == 3:
                    raw_v = raw_v[:, 0, :]
                denom = np.maximum(raw_v.sum(axis=-1), 1e-12)
                tree_probs.append(raw_v[:, 1] / denom)
            probs = np.mean(tree_probs, axis=0)
        else:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                probs = clf.predict_proba(arr)[:, 1]
        return np.clip(probs, 0.0, 1.0).astype(np.float64)

    def _ml_prob(self, key: str, mol: Chem.Mol) -> float:
        return float(self._ml_probs_batch(key, [mol])[0])

    def score_mol(self, oracle_name: str, smiles: str) -> tuple[float, bool]:
        """Score a single SMILES string; returns `(score in [0, 1], is_valid)`."""
        mol = Chem.MolFromSmiles(smiles) if isinstance(smiles, str) and smiles else None
        if mol is None:
            return 0.0, False

        name = oracle_name.lower()
        if name == "qed":
            return float(QED.qed(mol)), True
        if name in ("drd2", "gsk3b", "jnk3"):
            return self._ml_prob(name, mol), True
        if name == "albuterol_similarity":
            return _tanimoto(mol, self._ref_fps["albuterol"]), True
        if name == "mestranol_similarity":
            return _tanimoto(mol, self._ref_fps["mestranol"]), True
        if name == "celecoxib_rediscovery":
            return _tanimoto(mol, self._ref_fps["celecoxib"]), True
        if name == "thiothixene_rediscovery":
            return _tanimoto(mol, self._ref_fps["thiothixene"]), True
        if name == "troglitazone_rediscovery":
            return _tanimoto(mol, self._ref_fps["troglitazone"]), True
        if name == "median1":
            return _geometric_mean([
                _tanimoto(mol, self._ref_fps["camphor"]),
                _tanimoto(mol, self._ref_fps["menthol"]),
            ]), True
        if name == "median2":
            return _geometric_mean([
                _tanimoto(mol, self._ref_fps["tadalafil"]),
                _tanimoto(mol, self._ref_fps["sildenafil"]),
            ]), True
        if name == "isomers_c7h8n2o2":
            return _isomer_formula_score(mol, {"C": 7, "H": 8, "N": 2, "O": 2}), True
        if name == "isomers_c9h10n2o2pf2cl":
            return _isomer_formula_score(
                mol, {"C": 9, "H": 10, "N": 2, "O": 2, "P": 1, "F": 2, "Cl": 1}
            ), True
        if name == "amlodipine_mpo":
            sim = _tanimoto(mol, self._ref_fps["amlodipine"])
            n_rings = _gaussian_mod(float(rdMolDescriptors.CalcNumRings(mol)), 3.0, 0.5)
            return _geometric_mean([sim, n_rings]), True
        if name == "fexofenadine_mpo":
            sim = min(_tanimoto(mol, self._ref_fps["fexofenadine"]) / 0.8, 1.0)
            tpsa = _thresholded_linear(float(rdMolDescriptors.CalcTPSA(mol)), 90.0, 120.0)
            logp = _gaussian_mod(float(Crippen.MolLogP(mol)), 4.0, 1.0)
            return _geometric_mean([sim, tpsa, logp]), True
        if name == "osimertinib_mpo":
            sim1 = min(_tanimoto(mol, self._ref_fps["osimertinib"]) / 0.8, 1.0)
            tpsa = _gaussian_mod(float(rdMolDescriptors.CalcTPSA(mol)), 100.0, 10.0)
            logp = _gaussian_mod(float(Crippen.MolLogP(mol)), 1.0, 2.0)
            return _geometric_mean([sim1, tpsa, logp]), True
        if name == "perindopril_mpo":
            sim = _tanimoto(mol, self._ref_fps["perindopril"])
            arom = _gaussian_mod(float(rdMolDescriptors.CalcNumAromaticRings(mol)), 2.0, 0.5)
            return _geometric_mean([sim, arom]), True
        if name == "ranolazine_mpo":
            sim = min(_tanimoto(mol, self._ref_fps["ranolazine"]) / 0.7, 1.0)
            logp = _gaussian_mod(float(Crippen.MolLogP(mol)), 7.0, 1.0)
            tpsa = _gaussian_mod(float(rdMolDescriptors.CalcTPSA(mol)), 95.0, 20.0)
            f_cnt = sum(1 for a in mol.GetAtoms() if a.GetSymbol() == "F")
            f_sc = _gaussian_mod(float(f_cnt), 1.0, 1.0)
            return _geometric_mean([sim, logp, tpsa, f_sc]), True
        if name == "sitagliptin_mpo":
            sim = _gaussian_mod(_tanimoto(mol, self._ref_fps["sitagliptin"]), 0.0, 0.1)
            logp = _gaussian_mod(float(Crippen.MolLogP(mol)), 2.0165, 0.2)
            tpsa = _gaussian_mod(float(rdMolDescriptors.CalcTPSA(mol)), 77.04, 5.0)
            iso = _isomer_formula_score(mol, {"C": 16, "H": 15, "F": 6, "N": 5, "O": 1})
            return _geometric_mean([sim, logp, tpsa, iso]), True
        if name == "zaleplon_mpo":
            sim = _tanimoto(mol, self._ref_fps["zaleplon"])
            iso = _isomer_formula_score(mol, {"C": 19, "H": 17, "N": 3, "O": 2})
            return _geometric_mean([sim, iso]), True
        if name == "valsartan_smarts":
            pat = self._valsartan_pat
            has_smarts = 1.0 if (pat is not None and mol.HasSubstructMatch(pat)) else 0.0
            logp = _gaussian_mod(float(Crippen.MolLogP(mol)), 2.0165, 1.5)
            tpsa = _gaussian_mod(float(rdMolDescriptors.CalcTPSA(mol)), 95.0, 20.0)
            bertz = _gaussian_mod(float(Descriptors.BertzCT(mol)), 800.0, 150.0)
            return _geometric_mean([has_smarts, logp, tpsa, bertz]), True
        if name in ("deco_hop", "scaffold_hop"):
            core = self._hop_core_pat
            has_core = 1.0 if (core is not None and mol.HasSubstructMatch(core)) else 0.0
            sim = _tanimoto(mol, self._ref_fps["erlotinib_deco_core"])
            if name == "deco_hop":
                return 0.5 * has_core + 0.5 * min(sim / 0.85, 1.0), True
            return 0.5 * (1.0 - has_core) + 0.5 * min(sim / 0.75, 1.0), True

        raise ValueError(f"Unknown PMO oracle: {oracle_name}")


class PMOBudgetEvaluator:
    """Tracks unique oracle calls up to `budget=10_000` and computes exact `AUC Top-10`."""

    def __init__(self, suite: PMOOracleSuite, oracle_name: str, budget: int = 10_000, top_k: int = 10) -> None:
        self.suite = suite
        self.oracle_name = oracle_name
        self.budget = budget
        self.top_k = top_k
        self.mol_buffer: dict[str, tuple[float, int]] = {}  # canonical_smiles -> (score, call_index)
        self.n_proposed: int = 0
        self.n_valid_proposed: int = 0

    @property
    def calls_used(self) -> int:
        return len(self.mol_buffer)

    def evaluate_batch(self, smiles_batch: list[str]) -> list[float]:
        scores: list[float] = [0.0] * len(smiles_batch)
        is_ml = self.oracle_name.lower() in ("drd2", "gsk3b", "jnk3")
        pending_mols: list[Chem.Mol] = []
        pending_cans: list[str] = []
        pending_slots: dict[str, list[int]] = {}

        for idx, smi in enumerate(smiles_batch):
            self.n_proposed += 1
            mol = Chem.MolFromSmiles(smi) if isinstance(smi, str) and smi else None
            if mol is None:
                continue
            self.n_valid_proposed += 1
            can_smi = Chem.MolToSmiles(mol, canonical=True)
            if can_smi in self.mol_buffer:
                scores[idx] = self.mol_buffer[can_smi][0]
                continue
            if can_smi in pending_slots:
                pending_slots[can_smi].append(idx)
                continue
            if len(self.mol_buffer) + len(pending_cans) >= self.budget:
                continue
            if is_ml:
                pending_mols.append(mol)
                pending_cans.append(can_smi)
                pending_slots[can_smi] = [idx]
            else:
                sc, _ = self.suite.score_mol(self.oracle_name, can_smi)
                self.mol_buffer[can_smi] = (sc, len(self.mol_buffer) + 1)
                scores[idx] = sc

        if is_ml and pending_mols:
            ml_sc = self.suite._ml_probs_batch(self.oracle_name.lower(), pending_mols)
            for can_smi, sc_val in zip(pending_cans, ml_sc):
                f_sc = float(sc_val)
                self.mol_buffer[can_smi] = (f_sc, len(self.mol_buffer) + 1)
                for slot_i in pending_slots[can_smi]:
                    scores[slot_i] = f_sc

        return scores

    def summary(self, threshold: float = 0.80) -> dict[str, float]:
        """Compute official PMO `auc_top10`, `final_top10`, `final_top1`, `validity`, and `calls_to_threshold`."""
        if not self.mol_buffer:
            return {
                "auc_top10": 0.0,
                "final_top10": 0.0,
                "final_top1": 0.0,
                "validity": 0.0,
                "uniqueness": 0.0,
                "calls_to_threshold": float("nan"),
            }

        ordered = sorted(self.mol_buffer.values(), key=lambda x: x[1])
        top_heap: list[float] = []
        curve_sum = 0.0
        calls_to_thresh = float("nan")

        for sc, call_idx in ordered:
            top_heap.append(sc)
            top_heap.sort(reverse=True)
            if len(top_heap) > self.top_k:
                top_heap.pop()
            curr_top_mean = sum(top_heap) / len(top_heap)
            curve_sum += curr_top_mean
            if math.isnan(calls_to_thresh) and top_heap[0] >= threshold:
                calls_to_thresh = float(call_idx)

        # Pad remaining unused budget steps with final top-k mean per PMO definition
        last_mean = sum(top_heap) / len(top_heap)
        if len(ordered) < self.budget:
            curve_sum += last_mean * (self.budget - len(ordered))

        return {
            "auc_top10": float(curve_sum / self.budget),
            "final_top10": float(last_mean),
            "final_top1": float(top_heap[0]),
            "validity": float(self.n_valid_proposed / max(self.n_proposed, 1)),
            "uniqueness": float(len(self.mol_buffer) / max(self.n_valid_proposed, 1)),
            "calls_to_threshold": calls_to_thresh,
        }
