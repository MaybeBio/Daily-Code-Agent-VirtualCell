# Reactome — human pathways

Downloaded from `https://reactome.org/download/current/`. **CC BY 4.0.**

    curl -sLO https://reactome.org/download/current/ReactomePathways.gmt
    curl -sLO https://reactome.org/download/current/ReactomePathwaysRelation.txt
    curl -sLO https://reactome.org/download/current/ReactomePathways.txt

| file | sha256 (16) | what it is |
|---|---|---|
| `ReactomePathways.gmt` | `a9feaa3ae9bbb746` | one pathway per line: name, id and its genes (symbols) |
| `ReactomePathwaysRelation.txt` | `aa3609ee85244289` | parent-child hierarchy, all species (`R-HSA` is filtered out of it) |
| `ReactomePathways.txt` | `b8103a50d625ffb6` | id, name and species of each pathway |

Used by `scripts/pathway_map.py`, which measures which pathways are written into CellGemma's gene
vocabulary. The finding is `findings/pathway-map.md`.

    python -I scripts/pathway_map.py third_party_data/reactome/ReactomePathways.gmt emb.npy genes.json \
      model third_party_data/reactome/ReactomePathwaysRelation.txt \
      third_party_data/reactome/ReactomePathways.txt

**Why the checksums matter:** `current` changes with every Reactome release, and the 29 roots and
the pathway sizes change with it. Those four values above are the version the finding was measured
on. If yours differ, the numbers will too — say which release you used.
