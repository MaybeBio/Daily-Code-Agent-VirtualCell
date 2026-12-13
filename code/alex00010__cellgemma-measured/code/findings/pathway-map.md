# The map: which biology is written into CellGemma's vocabulary

Measured on 6 Dec 2026, CPU, 14 seconds. `pathway_map.py`. Full output in
`findings/pathway-map-output.txt`, per-pathway data in `results/pathway_map.json`.

Pathways: **Reactome** (`ReactomePathways.gmt` plus the hierarchy, CC-BY), downloaded on 6 Dec and
kept in `third_party_data/reactome/` with its README, because `current` changes with every release
and without the copy these numbers could not be reproduced. sha256 of the three files, as used:
`ReactomePathways.gmt` a9feaa3ae9bbb746 · `ReactomePathwaysRelation.txt` aa3609ee85244289 ·
`ReactomePathways.txt` b8103a50d625ffb6. 2,069 pathways of 5 to 200 genes over the 19,720 genes
CellGemma has as a token of its own.

## The measurement

Per pathway: mean cosine between its genes' embeddings, against a null of **1,000 random groups of
the same size** drawn from the universe. The z against that null is reported. It is measured twice,
with the embedding as is and with the prior residualised (all linear information about how much each
gene moves removed), to check that the ordering is not the prior.

## 1. The vocabulary is a broad map of human biology

**1,671 of 2,069 pathways (81 %) sit above the 99th percentile of their null.** Median z 7.6. And
the ordering is not set by the prior: in the top 15, z with and without the prior are nearly equal
(Eukaryotic Translation Elongation 195.5 and 198.1; Peptide chain elongation 195.3 and 197.8).

The best-written are all translation and ribosome (z ~190). The worst, isolated enzymatic reactions
of 5 to 9 genes (thiamine metabolism z −1.5).

## 2. The ordering by domain

| Reactome domain | pathways | median z | above the p99 |
|---|---|---|---|
| Metabolism of RNA | 48 | **24.6** | 96 % |
| Cell Cycle | 112 | 23.9 | 99 % |
| DNA Replication | 19 | 22.0 | 100 % |
| Extracellular matrix organization | 18 | 19.7 | 100 % |
| DNA Repair | 55 | 18.0 | 95 % |
| Cellular responses to stimuli | 52 | 14.8 | 98 % |
| Immune System | 202 | 10.3 | 90 % |
| Gene expression (Transcription) | 125 | 9.9 | 82 % |
| Disease | 298 | 8.2 | 87 % |
| Developmental Biology | 101 | 6.7 | 80 % |
| Signal Transduction | 357 | 6.1 | 80 % |
| **Neuronal System** | **53** | **4.5** | **66 %** |
| Metabolism | 247 | 3.3 | 55 % |
| Transport of small molecules | 60 | 3.3 | 53 % |
| Drug ADME | 10 | 2.8 | 30 % |

**At the top is exactly the biology of a cell line proliferating in a dish**: RNA, cell cycle, DNA
replication and repair, extracellular matrix. **"Neuronal System" is third from the bottom of the 29
domains.** The criterion written before looking — that the training tissues' pathways should come
out on top and the brain ones at the bottom — is met.

## 3. Two controls, because without them the table is worthless

**Classifying by words in the name was wrong, and it showed.** The first attempt marked as "nervous
system" any pathway whose name contained *synap*, *glut*, *neuro*… and swept in "Presynaptic phase
of homologous DNA pairing" (DNA recombination), "Translocation of ZAP-70 to Immunological synapse"
(immunity), "Meiotic synapsis" (chromosomes) and GLUT4. Fixed by using Reactome's **hierarchy**:
each pathway is assigned to its top-level domains.

**The z grows with the pathway's size** (the null narrows), so comparing domains by z favours those
with large pathways. Control: each brain pathway against pathways of **similar size (±25 %)** from
the rest.

| | |
|---|---|
| median percentile of the brain pathways among those of their size | **16** (50 would be indistinguishable) |
| brain pathways below the 25th percentile of the rest | **38 of 53** |
| above the 75th percentile | 5 of 53 |

**It is not a size artefact.** If anything size was in their favour, because the synaptic pathways
are large.

## 4. Within the brain, what is there and what is not

| "Neuronal System" pathway | n | z |
|---|---|---|
| Potassium Channels | 103 | **19.7** |
| Protein-protein interactions at synapses | 88 | 14.3 |
| Voltage gated Potassium channels | 43 | 14.2 |
| Neurexins and neuroligins | 57 | 10.8 |
| GABA receptor activation | 60 | 8.6 |
| Activation of NMDA receptors and postsynaptic events | 94 | 7.9 |
| … | | |
| Transmission across Electrical Synapses | | **0.1** |

Potassium channels are the best-represented part of the brain, and that makes sense: they are large
gene families that are also expressed outside the nervous system. What is exclusively neural — the
electrical synapses, myelin (0.0146 in `findings/gene-embeddings.md`) — is what is missing.

## 5. What this is for

It is the map of what the model knows, by domain and by pathway, and **nobody has it**. Two direct
uses:

1. **Before using CellGemma for a question, look at where your biology falls on this map.** If your
   pathway is at the 16th percentile like the brain ones, the model will answer you with its prior.
   Together with `preflight.py` (does it see your gene in your cell?) they make the complete
   pre-flight check.
2. **It explains the model's ceiling without having to run it.** What the vocabulary has written
   into it is the biology of cells proliferating in a dish. For the rest, what it returns is the
   mean change.

Reproduce:

    python -I scripts/extract_embeddings.py emb.npy genes.json
    python -I scripts/pathway_map.py third_party_data/reactome/ReactomePathways.gmt emb.npy genes.json \
        model third_party_data/reactome/ReactomePathwaysRelation.txt \
        third_party_data/reactome/ReactomePathways.txt
