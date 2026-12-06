"""OpenFDA FAERS real-world pharmacovigilance disproportionality engine.

Evaluates whether co-administration of Candidate Drug X with Cisplatin is associated with
reduced (protective, ROR < 1) or increased (nephrotoxic, ROR > 1) AKI reporting odds
across all real-world human cisplatin cancer patient reports in FDA FAERS.
"""

from __future__ import annotations

import math
import time
from typing import Any, Sequence

import numpy as np
import pandas as pd
import requests
from scipy import stats
from statsmodels.stats.multitest import multipletests


def compute_ror_stats(a: int, b: int, c: int, d: int) -> dict[str, float]:
    """Compute Reporting Odds Ratio (ROR), 95% CI, PRR, and Fisher exact p-value from a 2x2 table.

    Table layout inside the index-drug (Cisplatin) cohort:
                  AKI+    AKI-
    Co-drug +      a       b
    Co-drug -      c       d
    """
    # Haldane-Anscombe 0.5 continuity correction if any cell is 0
    if min(a, b, c, d) == 0:
        a_c, b_c, c_c, d_c = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        a_c, b_c, c_c, d_c = float(a), float(b), float(c), float(d)

    ror = (a_c * d_c) / (b_c * c_c)
    se_log_ror = math.sqrt(1.0 / a_c + 1.0 / b_c + 1.0 / c_c + 1.0 / d_c)
    ci_low = math.exp(math.log(ror) - 1.96 * se_log_ror)
    ci_high = math.exp(math.log(ror) + 1.96 * se_log_ror)

    rate_exposed = a_c / (a_c + b_c)
    rate_unexposed = c_c / (c_c + d_c)
    prr = rate_exposed / max(rate_unexposed, 1e-12)

    _, fisher_p = stats.fisher_exact([[a, b], [c, d]], alternative="two-sided")

    return {
        "aki_with_drug_a": int(a),
        "no_aki_with_drug_b": int(b),
        "aki_without_drug_c": int(c),
        "no_aki_without_drug_d": int(d),
        "coexposure_total": int(a + b),
        "aki_rate_with_drug": float(a / max(a + b, 1)),
        "aki_rate_without_drug": float(c / max(c + d, 1)),
        "ror": float(ror),
        "ror_ci_low": float(ci_low),
        "ror_ci_high": float(ci_high),
        "prr": float(prr),
        "fisher_p": float(fisher_p),
    }


class OpenFdaFaersClient:
    """Rate-limited client for querying OpenFDA FAERS cisplatin-AKI 2x2 contingency counts."""

    def __init__(
        self,
        api_url: str = "https://api.fda.gov/drug/event.json",
        index_drug: str = "CISPLATIN",
        aki_smq_terms: Sequence[str] | None = None,
        request_delay_sec: float = 0.25,
        api_key: str | None = None,
    ) -> None:
        self.api_url = api_url
        self.index_drug = index_drug.upper()
        self.aki_smq_terms = [t.upper() for t in (aki_smq_terms or ["ACUTE KIDNEY INJURY"])]
        self.request_delay_sec = request_delay_sec
        self.api_key = api_key
        self.session = requests.Session()
        self._aki_clause = "(" + "+OR+".join(
            f'patient.reaction.reactionmeddrapt.exact:"{t}"' for t in self.aki_smq_terms
        ) + ")"
        self._index_clause = f'patient.drug.openfda.generic_name.exact:"{self.index_drug}"'

    def _query_total(self, search_expr: str) -> int:
        """Query OpenFDA for total matching report count (0 if OpenFDA returns 404 No matches)."""
        url = f"{self.api_url}?search={search_expr.replace(' ', '+')}&limit=1"
        if self.api_key:
            url += f"&api_key={self.api_key}"
        resp = self.session.get(url, timeout=30)
        time.sleep(self.request_delay_sec)
        if resp.status_code == 404:
            return 0
        resp.raise_for_status()
        payload = resp.json()
        return int(payload.get("meta", {}).get("results", {}).get("total", 0))

    def get_index_cohort_totals(self) -> tuple[int, int]:
        """Return (total_index_reports, total_index_aki_reports)."""
        total_n = self._query_total(self._index_clause)
        aki_n = self._query_total(f"{self._index_clause}+AND+{self._aki_clause}")
        return total_n, aki_n

    def evaluate_candidate_drugs(
        self,
        drug_names: Sequence[str],
        role_map: dict[str, str] | None = None,
        min_coexposure: int = 30,
    ) -> pd.DataFrame:
        """Run 2x2 disproportionality analysis for a list of concomitant drugs in the cisplatin cohort."""
        total_n, total_aki = self.get_index_cohort_totals()
        rows: list[dict[str, Any]] = []

        for raw_name in drug_names:
            drug_upper = raw_name.strip().upper()
            if not drug_upper or drug_upper == self.index_drug:
                continue
            drug_clause = f'patient.drug.openfda.generic_name.exact:"{drug_upper}"'
            try:
                n_coexp = self._query_total(f"{self._index_clause}+AND+{drug_clause}")
                if n_coexp == 0:
                    # Fallback to medicinalproduct exact match for drugs lacking openfda generic tag
                    drug_clause = f'patient.drug.medicinalproduct.exact:"{drug_upper}"'
                    n_coexp = self._query_total(f"{self._index_clause}+AND+{drug_clause}")
                n_coexp_aki = (
                    self._query_total(
                        f"{self._index_clause}+AND+{drug_clause}+AND+{self._aki_clause}"
                    )
                    if n_coexp > 0
                    else 0
                )
            except requests.RequestException as exc:
                rows.append(
                    {
                        "drug_name": drug_upper,
                        "role": (role_map or {}).get(drug_upper, "candidate"),
                        "error": str(exc),
                    }
                )
                continue

            a = n_coexp_aki
            b = max(n_coexp - n_coexp_aki, 0)
            c = max(total_aki - a, 0)
            d = max((total_n - total_aki) - b, 0)
            stats_dict = compute_ror_stats(a, b, c, d)
            stats_dict["drug_name"] = drug_upper
            stats_dict["role"] = (role_map or {}).get(drug_upper, "candidate")
            stats_dict["cohort_total_n"] = total_n
            stats_dict["cohort_total_aki"] = total_aki
            stats_dict["meets_min_n"] = n_coexp >= min_coexposure
            rows.append(stats_dict)

        df = pd.DataFrame(rows)
        if not df.empty and "fisher_p" in df.columns:
            valid = df["fisher_p"].notna() & df["meets_min_n"].fillna(False)
            df["fdr_bh"] = np.nan
            if valid.sum() > 0:
                _, qvals, _, _ = multipletests(df.loc[valid, "fisher_p"].to_numpy(), method="fdr_bh")
                df.loc[valid, "fdr_bh"] = qvals

            def _classify(r: pd.Series) -> str:
                if not r.get("meets_min_n", False):
                    return "INSUFFICIENT_N"
                if pd.notna(r.get("fdr_bh")) and r["fdr_bh"] < 0.05:
                    if r["ror_ci_high"] < 1.0:
                        return "PROTECTIVE_SIGNAL"
                    if r["ror_ci_low"] > 1.0:
                        return "NEPHROTOXIC_SIGNAL"
                return "NEUTRAL_OR_NS"

            df["signal_class"] = df.apply(_classify, axis=1)
            df = df.sort_values(by=["meets_min_n", "ror"], ascending=[False, True]).reset_index(drop=True)
        return df
