# Local backbone annotations

Derived from chain A of eleven Protein Data Bank entries. The PDB archive distributes its data under [CC0 1.0](https://www.rcsb.org/pages/policies). Each entry below credits the original depositors and links its primary citation.

Training entries comprise [1OVA](https://www.rcsb.org/structure/1OVA), [1LYZ](https://www.rcsb.org/structure/1LYZ), [1MBN](https://www.rcsb.org/structure/1MBN), [1TIM](https://www.rcsb.org/structure/1TIM), [1CRN](https://www.rcsb.org/structure/1CRN), [1AKE](https://www.rcsb.org/structure/1AKE), [1A3N](https://www.rcsb.org/structure/1A3N) and [2CTS](https://www.rcsb.org/structure/2CTS). Held-out entries are [1GFL](https://www.rcsb.org/structure/1GFL), [1RBL](https://www.rcsb.org/structure/1RBL) and [1UBQ](https://www.rcsb.org/structure/1UBQ).

The adaptation contains centered alpha-carbon coordinates, originating entry and a binary annotation for the center of each window. It retains windows of five consecutive integer-numbered residues with adjacent alpha carbons at most 4.5 Å apart, blank insertion codes and blank or A alternate locations. Helix and sheet annotations come from HELIX and SHEET records. Raw amino acid strings and unannotated centers are excluded. The evaluation is held out by entry. No structural-family deduplication was applied.

To rebuild, save the eleven legacy PDB files as UPPERCASE_ID.pdb in a directory and run `python tools/prepare_structures.py <directory>`. A file is available from https://files.rcsb.org/download/1OVA.pdb with the accession substituted as needed.
