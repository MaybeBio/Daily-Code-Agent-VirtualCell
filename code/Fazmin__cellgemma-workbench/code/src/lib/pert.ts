import type { DatasetInfo, PertKind, PertSpec } from "./api";

export function blank(kind: PertKind): PertSpec {
  switch (kind) {
    case "drug":
      return { kind, name: "", smiles: "", concentration: "1", unit: "uM" };
    case "knockdown":
    case "cytokine":
      return { kind, gene: "" };
    case "clinical":
      return { kind, name: "" };
    case "combo":
      return { kind, items: [{ kind: "knockdown", gene: "" }, { kind: "knockdown", gene: "" }] };
    case "custom":
      return { kind, label: "", text: "" };
  }
}

/** The perturbation type each dataset was trained on. */
export function naturalKind(category: DatasetInfo["category"] | undefined): PertKind {
  switch (category) {
    case "genetic":
      return "knockdown";
    case "cytokine":
      return "cytokine";
    case "clinical":
      return "clinical";
    default:
      return "drug";
  }
}

export function isComplete(s: PertSpec): boolean {
  switch (s.kind) {
    case "drug":
      return !!s.name.trim() && !!s.smiles.trim();
    case "knockdown":
    case "cytokine":
      return !!s.gene.trim();
    case "clinical":
      return !!s.name.trim();
    case "combo":
      return s.items.length > 0 && s.items.every(isComplete);
    case "custom":
      return !!s.text.trim() && !!s.label.trim();
  }
}

export const EXAMPLE_DRUG: PertSpec = {
  kind: "drug",
  name: "Panobinostat",
  smiles: "Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1",
  concentration: "0.5",
  unit: "uM",
};
