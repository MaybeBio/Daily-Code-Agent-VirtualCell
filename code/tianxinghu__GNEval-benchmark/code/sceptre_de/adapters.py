"""Per-dataset adapters that read raw gRNA + RNA files into a common AdapterOutput."""

import os
import re
import glob
import gzip
import csv as csvmod

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.io import mmread
from scipy.sparse import csr_matrix, issparse, vstack

from export import AdapterOutput, DATA_DIR, NON_TARGETING


def _read_mtx(path):
    """Read a (possibly .gz) MatrixMarket file -> csr. genes x cells as stored."""
    return mmread(path).tocsr()


def _read_lines_gz(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as f:
        return [ln.rstrip("\n") for ln in f]


def _build_from_10x(matrix_path, genes_path, barcodes_path, cell_assign,
                    moi, gene_col=1):
    """Build an AdapterOutput from a 10x-style (genes x cells) matrix plus an assignment dict."""
    feat = [ln.split("\t") for ln in _read_lines_gz(genes_path)]
    gene_rows = [i for i, p in enumerate(feat)
                 if len(p) < 3 or p[2] == "Gene Expression"]
    syms = [feat[i][gene_col] for i in gene_rows]
    barcodes = _read_lines_gz(barcodes_path)
    bc_index = {b: i for i, b in enumerate(barcodes)}

    cell_ids = [bc for bc in barcodes if bc in cell_assign]
    kept_cols = [bc_index[c] for c in cell_ids]

    mat = _read_mtx(matrix_path).tocsr()              # features x cells
    response_counts = mat[gene_rows][:, kept_cols].T.tocsr()   # cells x genes
    del mat

    # grna matrix
    grna_target = {}
    rows, cols, vals = [], [], []
    grna_col = {}
    for ci, bc in enumerate(cell_ids):
        for grna_id, target, umi in cell_assign[bc]:
            if grna_id not in grna_col:
                grna_col[grna_id] = len(grna_col)
                grna_target[grna_id] = target
            rows.append(ci)
            cols.append(grna_col[grna_id])
            vals.append(int(umi))
    grna_ids = [g for g, _ in sorted(grna_col.items(), key=lambda kv: kv[1])]
    grna_counts = csr_matrix(
        (vals, (rows, cols)), shape=(len(cell_ids), len(grna_ids)))

    return AdapterOutput(
        response_counts=response_counts,
        gene_symbols=syms,
        cell_ids=cell_ids,
        grna_counts=grna_counts,
        grna_ids=grna_ids,
        grna_target=[grna_target[g] for g in grna_ids],
        moi=moi,
    )


def _align_gene_blocks(blocks, syms_list):
    """Align per-sample (cells x genes_i) blocks to the common gene-symbol set."""
    common = set(syms_list[0])
    for s in syms_list[1:]:
        common &= set(s)
    master = sorted(common)
    master_idx = {g: i for i, g in enumerate(master)}
    aligned = []
    for block, syms in zip(blocks, syms_list):
        sym_first = {}
        for j, g in enumerate(syms):           # first occurrence per symbol
            if g not in sym_first:
                sym_first[g] = j
        selector = [sym_first[g] for g in master]
        aligned.append(block.tocsc()[:, selector].tocsr())
    return master, aligned


def _assemble(counts_blocks, cell_ids, cell_grna, cell_target, cell_umi,
              gene_symbols, moi):
    """Stack per-sample count blocks + per-cell gRNA assignments into AdapterOutput."""
    response_counts = vstack(counts_blocks).tocsr()
    grna_ids = sorted(set(cell_grna))
    grna_col = {g: i for i, g in enumerate(grna_ids)}
    target_of = {}
    for g, t in zip(cell_grna, cell_target):
        target_of[g] = t
    rows = np.arange(len(cell_grna))
    cols = np.array([grna_col[g] for g in cell_grna])
    grna_counts = csr_matrix(
        (np.array(cell_umi, dtype=int), (rows, cols)),
        shape=(len(cell_ids), len(grna_ids)))
    return AdapterOutput(
        response_counts=response_counts,
        gene_symbols=gene_symbols,
        cell_ids=cell_ids,
        grna_counts=grna_counts,
        grna_ids=grna_ids,
        grna_target=[target_of[g] for g in grna_ids],
        moi=moi,
    )


import re
_ADAMSON_MOD = re.compile(r"^\d+\(mod\)$")


def _adamson_parse(guide_identity):
    """-> (grna_id, target) or None to drop. Controls -> NON_TARGETING."""
    g = guide_identity
    prefix = g.split("_p")[0] if "_p" in g else g
    if "neg_ctrl" in g or "Gal4" in g or _ADAMSON_MOD.match(prefix):
        return prefix, NON_TARGETING
    if "_p" in g and "_" not in prefix:          # clean GENE_pXXX single gene
        return prefix, prefix
    return None                                   # UPR multi-gene construct -> drop


_ADAMSON_SAMPLE = "10X010"


def adapter_adamson() -> AdapterOutput:
    base = os.path.join(DATA_DIR, "adamson", "GSM240")
    rna_files = sorted(glob.glob(
        os.path.join(base, f"GSM*_{_ADAMSON_SAMPLE}_matrix.mtx.txt.gz")))

    raw_blocks, raw_syms, cell_ids = [], [], []
    cell_grna, cell_target, cell_umi = [], [], []

    for rna_path in rna_files:
        stem = rna_path.replace("_matrix.mtx.txt.gz", "")
        tag = os.path.basename(stem)                # e.g. GSM2406675_10X001
        genes_path = stem + "_genes.tsv.gz"
        barcodes_path = stem + "_barcodes.tsv.gz"
        ci_path = stem + "_cell_identities.csv.gz"

        syms = [ln.split("\t")[1] for ln in _read_lines_gz(genes_path)]
        barcodes = _read_lines_gz(barcodes_path)
        bc_index = {b: i for i, b in enumerate(barcodes)}

        keep_idx = []
        with gzip.open(ci_path, "rt") as f:
            for r in csvmod.DictReader(f):
                parsed = _adamson_parse(r["guide identity"])
                if parsed is None:
                    continue
                bc = r["cell BC"]
                if bc not in bc_index:
                    continue
                gid, target = parsed
                keep_idx.append(bc_index[bc])
                cell_ids.append(f"{tag}:{bc}")
                cell_grna.append(gid)
                cell_target.append(target)
                cell_umi.append(1)

        if not keep_idx:
            continue
        mat = _read_mtx(rna_path)                   # genes x cells
        raw_blocks.append(mat[:, keep_idx].T.tocsr())  # cells x genes_i
        raw_syms.append(syms)
        del mat
        print(f"    {tag}: kept {len(keep_idx)} cells")

    # align all samples to a common gene set (gene order/set differs per sample)
    gene_symbols, counts_blocks = _align_gene_blocks(raw_blocks, raw_syms)

    return _assemble(counts_blocks, cell_ids, cell_grna, cell_target, cell_umi,
                     gene_symbols, moi="low")


def _norman_targets(guide_identity):
    """'ARID1A_NegCtrl0__...' -> (['ARID1A'], grna_id). NegCtrl* tokens are controls."""
    left = guide_identity.split("__")[0]
    toks = left.split("_")
    genes = [t for t in toks if not t.startswith("NegCtrl")]
    return genes, left


def adapter_norman() -> AdapterOutput:
    base = os.path.join(DATA_DIR, "norman", "GSE133344")
    matrix_path = os.path.join(base, "GSE133344_filtered_matrix.mtx.gz")
    genes_path = os.path.join(base, "GSE133344_filtered_genes.tsv.gz")
    barcodes_path = os.path.join(base, "GSE133344_filtered_barcodes.tsv.gz")
    ci_path = os.path.join(base, "GSE133344_filtered_cell_identities.csv.gz")

    cell_assign = {}
    with gzip.open(ci_path, "rt") as f:
        for r in csvmod.DictReader(f):
            genes, gid = _norman_targets(r["guide_identity"])
            bc = r["cell_barcode"]
            if len(genes) == 0:                       # pure non-targeting control
                cell_assign[bc] = [(gid, NON_TARGETING, 1)]
            elif len(genes) == 1:                     # single-gene perturbation
                cell_assign[bc] = [(gid, genes[0], 1)]
            # len == 2 -> combination perturbation, dropped (glasso uses single-gene)

    return _build_from_10x(matrix_path, genes_path, barcodes_path,
                           cell_assign, moi="low")


def adapter_molm13() -> AdapterOutput:
    base = os.path.join(DATA_DIR, "MOLM-13", "GSE200201")

    # 15 single-perturbation samples (skip combo: glasso uses single-gene only)
    rna_files = sorted(glob.glob(os.path.join(base, "GSM*_MOLM13_RNAseq_single_*.matrix.mtx.gz")))

    counts_blocks = []     # each: cells x genes
    cell_ids = []
    cell_grna = []         # grna_id per kept cell
    cell_umi = []          # umi count per kept cell
    gene_symbols = None

    for rna_path in rna_files:
        # sample tag e.g. "single_1"
        fname = os.path.basename(rna_path)
        tag = fname.split("_RNAseq_")[1].split(".matrix")[0]  # "single_1"

        genes_path = rna_path.replace(".matrix.mtx.gz", ".genes.tsv.gz")
        cells_path = rna_path.replace(".matrix.mtx.gz", ".cells.tsv.gz")
        proto_path = glob.glob(os.path.join(base, f"GSM*_MOLM13_RNAseq_{tag}.protospacer_calls.csv.gz"))
        if not proto_path:
            continue
        proto_path = proto_path[0]

        grows = [ln.split("\t") for ln in _read_lines_gz(genes_path)]
        gene_keep = np.array([len(r) < 3 or r[2] == "Gene Expression" for r in grows])
        syms = [r[1] for r, k in zip(grows, gene_keep) if k]
        if gene_symbols is None:
            gene_symbols = syms
        elif syms != gene_symbols:
            raise ValueError(f"{tag}: gene order differs across samples")

        barcodes = _read_lines_gz(cells_path)
        bc_index = {b: i for i, b in enumerate(barcodes)}

        # protospacer: keep single-feature cells
        keep_idx, kept_grna, kept_umi, kept_cellid = [], [], [], []
        with gzip.open(proto_path, "rt") as f:
            for r in csvmod.DictReader(f):
                if r["num_features"] != "1":
                    continue
                bc = r["cell_barcode"]
                if bc not in bc_index:
                    continue
                feat = r["feature_call"]               # e.g. ACTL6A_1 or NTC1_IG345439
                umi = int(r["num_umis"])
                keep_idx.append(bc_index[bc])
                kept_grna.append(feat)
                kept_umi.append(umi)
                kept_cellid.append(f"{tag}:{bc}")

        if not keep_idx:
            continue

        mat = _read_mtx(rna_path)                       # all_features x all_barcodes
        mat = mat[gene_keep]                            # drop guide-capture rows
        block = mat[:, keep_idx].T.tocsr()              # kept_cells x genes
        counts_blocks.append(block)
        cell_ids.extend(kept_cellid)
        cell_grna.extend(kept_grna)
        cell_umi.extend(kept_umi)
        print(f"    {tag}: kept {len(keep_idx)} single-gRNA cells")

    response_counts = vstack(counts_blocks).tocsr()     # cells x genes

    # build grna matrix (cells x grnas)
    grna_ids = sorted(set(cell_grna))
    grna_col = {g: i for i, g in enumerate(grna_ids)}
    rows = np.arange(len(cell_grna))
    cols = np.array([grna_col[g] for g in cell_grna])
    grna_counts = csr_matrix(
        (np.array(cell_umi, dtype=int), (rows, cols)),
        shape=(len(cell_ids), len(grna_ids)),
    )

    def target_of(grna_id):
        return NON_TARGETING if grna_id.startswith("NTC") else grna_id.rsplit("_", 1)[0]

    grna_target = [target_of(g) for g in grna_ids]

    return AdapterOutput(
        response_counts=response_counts,
        gene_symbols=gene_symbols,
        cell_ids=cell_ids,
        grna_counts=grna_counts,
        grna_ids=grna_ids,
        grna_target=grna_target,
        moi="low",
    )


def adapter_schmidt2022():
    base = os.path.join(DATA_DIR, "Schmidt2022_CRISPRa_Perturbseq")
    matrix_path = os.path.join(base, "GSE190604_matrix.mtx.gz")
    genes_path = os.path.join(base, "GSE190604_features.tsv.gz")
    barcodes_path = os.path.join(base, "GSE190604_barcodes.tsv.gz")
    gc_path = os.path.join(base, "GSE190604_cellranger-guidecalls-aggregated-unfiltered.txt.gz")

    cell_assign = {}
    with gzip.open(gc_path, "rt") as f:
        for r in csvmod.DictReader(f, delimiter="\t"):
            if r["num_features"] != "1":              # single-guide cells only
                continue
            feat = r["feature_call"]                   # e.g. ABCB10-1 or NO-TARGET-4
            if feat.startswith("NO-TARGET"):
                target = NON_TARGETING
            else:
                target = feat.rsplit("-", 1)[0]
            try:
                umi = int(r["num_umis"])
            except ValueError:
                umi = 1
            cell_assign[r["cell_barcode"]] = [(feat, target, max(umi, 1))]

    return _build_from_10x(matrix_path, genes_path, barcodes_path,
                           cell_assign, moi="low")


def _sars_target(guide):
    if guide.startswith("non-targeting"):
        return NON_TARGETING
    for sep in ("_+_", "_-_"):
        if sep in guide:
            return guide.split(sep)[0]
    return None


def adapter_sars():
    base = os.path.join(
        DATA_DIR, "SARS-CoV-2", "data", "sunshine", "perturb_seq",
        "sars_cov_2_geo_upload", "CRISPRi_perturbseq_sarscov2_filtered")
    matrix_path = os.path.join(base, "matrix.mtx.gz")
    genes_path = os.path.join(base, "features.tsv.gz")
    barcodes_path = os.path.join(base, "barcodes.tsv.gz")
    ci_path = os.path.join(base, "cell_identities.csv")

    cell_assign = {}
    n_single, n_ctrl, n_multi = 0, 0, 0
    with open(ci_path) as f:
        for r in csvmod.DictReader(f):
            gid_str = r["guide_identity"]
            if gid_str == "n/a":
                continue
            guides = gid_str.split(";")
            umis = r["UMI_count"].split(";")
            entries = []
            for g, u in zip(guides, umis):
                t = _sars_target(g)
                if t is None:
                    continue
                try:
                    umi = int(u)
                except ValueError:
                    umi = 1
                entries.append((g, t, max(umi, 1)))
            if not entries:
                continue

            target_genes = {t for (_, t, _) in entries if t != NON_TARGETING}
            if len(target_genes) == 0:
                guides = sorted((g, u) for (g, _, u) in entries)
                cell_assign[r["cell_barcode"]] = [
                    ("|".join(g for g, _ in guides), NON_TARGETING,
                     sum(u for _, u in guides))]
                n_ctrl += 1
            elif len(target_genes) == 1:
                # single-gene perturbation -> one construct from its targeting guides
                gene = next(iter(target_genes))
                guides = sorted((g, u) for (g, t, u) in entries if t != NON_TARGETING)
                cell_assign[r["cell_barcode"]] = [
                    ("|".join(g for g, _ in guides), gene, sum(u for _, u in guides))]
                n_single += 1
            else:
                # multi-gene combination -> drop (keep single-perturbation only)
                n_multi += 1

    n_constructs = len({e[0] for v in cell_assign.values() for e in v})
    print(f"[SARS-CoV-2] single-gene cells={n_single}  NT-control cells={n_ctrl}  "
          f"dropped multi-gene cells={n_multi}  constructs={n_constructs} "
          f"(guides merged per construct -> 1 grna_id/cell for low-MOI sceptre)")

    return _build_from_10x(matrix_path, genes_path, barcodes_path,
                           cell_assign, moi="low")


def adapter_thp1():
    base = os.path.join(DATA_DIR, "THP1", "GSE213957")
    matrix_path = os.path.join(base, "Perturb-seq.GEXGDO.matrix.mtx.gz")
    features_path = os.path.join(base, "Perturb-seq.GEXGDO.features.tsv.gz")
    barcodes_path = os.path.join(base, "Perturb-seq.GEXGDO.barcodes.tsv.gz")
    ref_path = os.path.join(base, "Perturb-seq.GDO.feature_ref.csv.gz")

    # guide id -> target gene
    id2target = {}
    with gzip.open(ref_path, "rt") as f:
        for r in csvmod.DictReader(f):
            tg = r["target_gene_name"]
            id2target[r["id"]] = NON_TARGETING if tg.lower().startswith("non") else tg

    feat = [ln.split("\t") for ln in _read_lines_gz(features_path)]
    gene_rows = [i for i, p in enumerate(feat) if p[2] == "Gene Expression"]
    guide_rows = [i for i, p in enumerate(feat) if p[2] == "CRISPR Guide Capture"]
    gene_symbols = [feat[i][1] for i in gene_rows]
    grna_ids = [feat[i][0] for i in guide_rows]
    grna_target = [id2target.get(g, NON_TARGETING) for g in grna_ids]

    cell_ids = _read_lines_gz(barcodes_path)
    mat = _read_mtx(matrix_path).tocsr()              # features x cells
    response_counts = mat[gene_rows].T.tocsr()        # cells x genes
    grna_counts = mat[guide_rows].T.tocsr()           # cells x guides
    del mat

    return AdapterOutput(
        response_counts=response_counts,
        gene_symbols=gene_symbols,
        cell_ids=cell_ids,
        grna_counts=grna_counts,
        grna_ids=grna_ids,
        grna_target=grna_target,
        moi="low",
    )


def _adapter_replogle(dataset, h5ad_name):
    path = os.path.join(DATA_DIR, dataset, h5ad_name)
    adata = sc.read_h5ad(path)
    gene_symbols = adata.var["gene_name"].astype(str).tolist()
    response_counts = adata.X.tocsr() if issparse(adata.X) else csr_matrix(adata.X)
    cell_ids = adata.obs_names.astype(str).tolist()

    target = adata.obs["gene"].astype(str).values
    sgid = adata.obs["sgID_AB"].astype(str).values

    grna_ids = sorted(set(sgid))
    grna_col = {g: i for i, g in enumerate(grna_ids)}
    grna_target_map = {}
    rows = np.arange(len(cell_ids))
    cols = np.array([grna_col[g] for g in sgid])
    for g, t in zip(sgid, target):
        if g not in grna_target_map:
            grna_target_map[g] = NON_TARGETING if t == "non-targeting" else t
    grna_counts = csr_matrix(
        (np.ones(len(cell_ids), dtype=int), (rows, cols)),
        shape=(len(cell_ids), len(grna_ids)))

    return AdapterOutput(
        response_counts=response_counts,
        gene_symbols=gene_symbols,
        cell_ids=cell_ids,
        grna_counts=grna_counts,
        grna_ids=grna_ids,
        grna_target=[grna_target_map[g] for g in grna_ids],
        moi="low",
    )


def adapter_replogle_k562():
    return _adapter_replogle("replogle_k562_essential",
                             "K562_essential_raw_singlecell_01.h5ad")


def adapter_replogle_rpe1():
    return _adapter_replogle("replogle_rpe1_essential",
                             "rpe1_raw_singlecell_01.h5ad")


_TK_RAW = os.path.join(DATA_DIR, "TianKampmann2019_day7neuron", "GSM354")
_TK_LIB = os.path.join(DATA_DIR, "TianKampmann2019_iPSC", "mmc3.xlsx")
_TK_MIN_GUIDE_UMI = 3


def _tk_seq_maps():
    """protospacer sequence -> (grna_short_name, target_gene)."""
    import pandas as pd
    xl = pd.read_excel(_TK_LIB)
    xl.columns = [c.strip() for c in xl.columns]
    seq2name, seq2gene = {}, {}
    for _, r in xl.iterrows():
        seq = str(r["protospacer sequence"])
        name = str(r["sgRNA_short name"])
        gene = name.rsplit("_sgRNA", 1)[0] if "_sgRNA" in name else name.rsplit("_", 1)[0]
        seq2name[seq] = name
        seq2gene[seq] = NON_TARGETING if gene == "non-targeting" else gene
    return seq2name, seq2gene


def _adapter_tiankampmann(sample_tag):
    """TianKampmann2019 adapter; sample_tag is 'iPSC' or 'neuron'."""
    seq2name, seq2gene = _tk_seq_maps()
    rna_files = sorted(glob.glob(os.path.join(_TK_RAW, f"GSM*_{sample_tag}_*_matrix.mtx.gz")))

    raw_blocks, raw_syms, cell_ids = [], [], []
    cell_grna, cell_target, cell_umi = [], [], []

    for rna_path in rna_files:
        stem = rna_path.replace("_matrix.mtx.gz", "")
        tag = os.path.basename(stem)                  # GSM3543618_iPSC_1
        smp = tag.split("_", 1)[1]                     # iPSC_1
        genes_path = stem + "_genes.tsv.gz"
        barcodes_path = stem + "_barcodes.tsv.gz"
        map_path = glob.glob(os.path.join(_TK_RAW, f"GSM*_{smp}_sgRNA_mapping.txt.gz"))[0]

        # keep only cells with exactly one unique mapped spacer
        cell_spacers = {}  # barcode -> {spacer: umi}
        
        with gzip.open(map_path, "rt") as f:
            next(f)
            for ln in f:
                cell, spacer, _rc, umi = ln.rstrip("\n").split("\t")
                umi = int(umi)
        
                if umi < _TK_MIN_GUIDE_UMI or spacer not in seq2gene:
                    continue
        
                if cell not in cell_spacers:
                    cell_spacers[cell] = {}
        
                # keep the largest UMI when a spacer appears several times in a cell
                cell_spacers[cell][spacer] = max(
                    umi,
                    cell_spacers[cell].get(spacer, 0)
                )
        
        # only keep cells with one unique spacer
        best = {}
        for cell, spacer2umi in cell_spacers.items():
            if len(spacer2umi) != 1:
                continue
        
            spacer, umi = next(iter(spacer2umi.items()))
            best[cell] = (umi, spacer)

        barcodes = _read_lines_gz(barcodes_path)
        bc_index = {b: i for i, b in enumerate(barcodes)}
        syms_all = [ln.split("\t")[1] for ln in _read_lines_gz(genes_path)]
        gene_keep = np.array([
            re.search(r"_i\d+$", s) is None and not s.startswith("non-targeting")
            for s in syms_all
        ])
        syms = [s for s, k in zip(syms_all, gene_keep) if k]

        keep_idx = []
        for bc, (umi, spacer) in best.items():
            if bc not in bc_index:
                continue
            keep_idx.append(bc_index[bc])
            cell_ids.append(f"{smp}:{bc}")
            cell_grna.append(seq2name[spacer])
            cell_target.append(seq2gene[spacer])
            cell_umi.append(umi)

        if not keep_idx:
            continue
        mat = _read_mtx(rna_path)
        raw_blocks.append(mat[gene_keep][:, keep_idx].T.tocsr())
        raw_syms.append(syms)
        del mat
        print(f"    {smp}: kept {len(keep_idx)} cells")

    gene_symbols, counts_blocks = _align_gene_blocks(raw_blocks, raw_syms)
    return _assemble(counts_blocks, cell_ids, cell_grna, cell_target, cell_umi,
                     gene_symbols, moi="low")


def adapter_tiankampmann_ipsc():
    return _adapter_tiankampmann("iPSC")


def adapter_tiankampmann_neuron():
    return _adapter_tiankampmann("neuron")


_ENDO_CONTROLS = {"negative-control", "safe-targeting"}


def adapter_endothelial() -> AdapterOutput:
    base = os.path.join(DATA_DIR, "endothelial", "GSM643")
    rna_files = sorted(glob.glob(os.path.join(base, "GSM*_matrix.mtx.gz")))

    counts_blocks = []     # each: cells x genes
    cell_ids = []
    cell_grna = []         # guide seq per kept cell
    cell_target = []       # target gene (NON_TARGETING for controls)
    cell_umi = []
    gene_symbols = None

    for rna_path in rna_files:
        tag = os.path.basename(rna_path).split("_scRNAseq_2kG_")[1].replace("_matrix.mtx.gz", "")
        genes_path = rna_path.replace("_matrix.mtx.gz", "_features.tsv.gz")
        barcodes_path = rna_path.replace("_matrix.mtx.gz", "_barcodes.tsv.gz")
        calls_path = rna_path.replace("_matrix.mtx.gz", "_noguidemut_calls.tsv.gz")

        syms = [ln.split("\t")[1] for ln in _read_lines_gz(genes_path)]
        if gene_symbols is None:
            gene_symbols = syms
        elif syms != gene_symbols:
            raise ValueError(f"{tag}: gene order differs across samples")

        barcodes = _read_lines_gz(barcodes_path)          # carry the -1 suffix
        bc_index = {b: i for i, b in enumerate(barcodes)}

        keep_idx, kept_grna, kept_target, kept_umi, kept_cellid = [], [], [], [], []
        with gzip.open(calls_path, "rt") as f:
            for r in csvmod.DictReader(f, delimiter="\t"):
                if r["Good_singlet"] != "1":              # clean single-guide cells only
                    continue
                gene = r["Gene"]
                if gene in ("NA", ""):
                    continue
                bc = r["CBC_10x"] + "-1"                   # calls drop the 10x -1 suffix
                if bc not in bc_index:
                    continue
                # collapse TSS-specific labels (e.g. CBX5-TSS2 -> CBX5) to gene level
                target = NON_TARGETING if gene in _ENDO_CONTROLS else re.sub(r"-TSS\d+$", "", gene)
                keep_idx.append(bc_index[bc])
                kept_grna.append(r["Guide"])
                kept_target.append(target)
                kept_umi.append(int(r["UMI_count"]))
                kept_cellid.append(f"{tag}:{bc}")

        if not keep_idx:
            continue

        mat = _read_mtx(rna_path)                          # genes x all_barcodes
        counts_blocks.append(mat[:, keep_idx].T.tocsr())   # kept_cells x genes
        del mat
        cell_ids.extend(kept_cellid)
        cell_grna.extend(kept_grna)
        cell_target.extend(kept_target)
        cell_umi.extend(kept_umi)
        print(f"    {tag}: kept {len(keep_idx)} single-guide cells")

    return _assemble(counts_blocks, cell_ids, cell_grna, cell_target, cell_umi,
                     gene_symbols, moi="low")


_LI2025_BASE = os.path.join(DATA_DIR, "Li2025_neuron_iAssembloid", "GSE272093")
_LI2025_MATRICES = [
    "GSM8392917_EL1_Day14",
    "GSM8392923_EL7_Lane1_2D_CROP",
    "GSM8392925_EL8_Lane2_2D_CROP",
]
_LI2025_MIN_GUIDE_UMI = 3


def _li2025_target(guide):
    """'guide_AAK1_+_69870290.23-P1P2' -> 'AAK1'; NonTargeting -> NON_TARGETING."""
    g = guide[6:] if guide.startswith("guide_") else guide
    for sep in ("_+_", "_-_"):
        if sep in g:
            g = g.split(sep)[0]
            break
    return NON_TARGETING if g == "NonTargeting" else g


def adapter_li2025_neuron() -> AdapterOutput:
    base = _LI2025_BASE

    counts_blocks = []     # each: cells x genes
    cell_ids = []
    cell_grna = []         # guide name per kept cell
    cell_target = []       # target gene (NON_TARGETING for controls)
    cell_umi = []
    gene_symbols = None

    for stem in _LI2025_MATRICES:
        rna_path = os.path.join(base, stem + "_matrix.mtx.gz")
        genes_path = os.path.join(base, stem + "_features.tsv.gz")
        barcodes_path = os.path.join(base, stem + "_barcodes.tsv.gz")
        el = re.search(r"_(EL\d+)_", stem).group(1)       # EL1 / EL7 / EL8
        mapped_path = glob.glob(os.path.join(base, f"GSM*_{el}_*_mapped.csv.gz"))[0]

        grows = [ln.split("\t") for ln in _read_lines_gz(genes_path)]
        gene_keep = np.array([len(r) < 3 or r[2] == "Gene Expression" for r in grows])
        syms = [r[1] for r, k in zip(grows, gene_keep) if k]
        if gene_symbols is None:
            gene_symbols = syms
        elif syms != gene_symbols:
            raise ValueError(f"{el}: gene order differs across samples")

        barcodes = _read_lines_gz(barcodes_path)          # carry the -1 suffix
        bc_index = {b: i for i, b in enumerate(barcodes)}

        # per-cell guide calling: collect guides clearing the UMI floor, one entry each
        cell_present = {}     # cell barcode -> {guide: max umi (>= threshold)}
        with gzip.open(mapped_path, "rt") as f:
            for r in csvmod.DictReader(f):
                umi = int(r["umi_count"])
                if umi < _LI2025_MIN_GUIDE_UMI:
                    continue
                d = cell_present.setdefault(r["cell"], {})
                g = r["gRNA"]
                if umi > d.get(g, 0):
                    d[g] = umi

        keep_idx, kept_cellid = [], []
        for cell, guides in cell_present.items():
            if len(guides) != 1:                          # single-guide cells only
                continue
            if cell not in bc_index:
                continue
            guide, umi = next(iter(guides.items()))
            keep_idx.append(bc_index[cell])
            kept_cellid.append(f"{el}:{cell}")
            cell_grna.append(guide)
            cell_target.append(_li2025_target(guide))
            cell_umi.append(umi)

        if not keep_idx:
            continue

        mat = _read_mtx(rna_path)                          # genes x all_barcodes
        counts_blocks.append(mat[gene_keep][:, keep_idx].T.tocsr())   # kept_cells x genes
        del mat
        cell_ids.extend(kept_cellid)
        print(f"    {el}: kept {len(keep_idx)} single-guide cells")

    return _assemble(counts_blocks, cell_ids, cell_grna, cell_target, cell_umi,
                     gene_symbols, moi="low")


_LENG_BASE = os.path.join(DATA_DIR, "Leng2021_neuron")
# Veh lanes only: (matrix/csv stem, lane tag used for the batch covariate).
_LENG_LANES = [
    ("GSM5526487_10xRNA_Veh_GEMwell1", "GW1"),
    ("GSM5526488_10xRNA_Veh_GEMwell2", "GW2"),
]
_LENG_MIN_GUIDE_UMI = 3


def _leng_target(guide):
    """Guide name is the target gene symbol directly; 'NTC_*' -> NON_TARGETING."""
    return NON_TARGETING if guide.startswith("NTC") else guide


def adapter_leng2021_neuron() -> AdapterOutput:
    raw_blocks, raw_syms, cell_ids = [], [], []
    cell_grna, cell_target, cell_umi = [], [], []

    for stem, lane in _LENG_LANES:
        h5_path = os.path.join(_LENG_BASE, stem + "_filtered_feature_bc_matrix.h5")
        sg_path = os.path.join(_LENG_BASE, stem + "_sgRNAcounts.csv.gz")

        adata = sc.read_10x_h5(h5_path)                # cells x genes, filtered barcodes
        syms = adata.var_names.astype(str).tolist()    # feature 'name' (gene symbol)
        mat = adata.X.tocsr() if issparse(adata.X) else csr_matrix(adata.X)
        # h5 barcodes carry the "-1" suffix; the sgRNA csv columns don't -> strip to join
        bc_index = {b.split("-")[0]: i for i, b in enumerate(adata.obs_names.astype(str))}

        cell_present = {}     # csv column index -> {guide: max umi (>= threshold)}
        with gzip.open(sg_path, "rt") as f:
            rd = csvmod.reader(f)
            sg_barcodes = next(rd)[1:]                  # header: cell barcodes (no -1)
            for row in rd:
                guide = row[0]
                if guide == "unknown":                 # ambiguous demux -> drop
                    continue
                for j, v in enumerate(row[1:]):
                    if v in ("0", ""):
                        continue
                    umi = int(v)
                    if umi < _LENG_MIN_GUIDE_UMI:
                        continue
                    d = cell_present.setdefault(j, {})
                    if umi > d.get(guide, 0):
                        d[guide] = umi

        keep_idx = []
        for j, guides in cell_present.items():
            if len(guides) != 1:                       # single-guide cells only
                continue
            bc = sg_barcodes[j]
            if bc not in bc_index:                     # keep only filtered (real) cells
                continue
            guide, umi = next(iter(guides.items()))
            keep_idx.append(bc_index[bc])
            cell_ids.append(f"{lane}:{bc}")
            cell_grna.append(guide)
            cell_target.append(_leng_target(guide))
            cell_umi.append(umi)

        if not keep_idx:
            continue
        raw_blocks.append(mat[keep_idx])               # kept_cells x genes
        raw_syms.append(syms)
        del adata, mat
        print(f"    {lane}: kept {len(keep_idx)} single-guide cells")

    gene_symbols, counts_blocks = _align_gene_blocks(raw_blocks, raw_syms)
    return _assemble(counts_blocks, cell_ids, cell_grna, cell_target, cell_umi,
                     gene_symbols, moi="low")


_DRAGER_BASE = os.path.join(DATA_DIR, "Drager2021_neuron")
_DRAGER_H5 = os.path.join(_DRAGER_BASE, "GSE178317_RAW")
_DRAGER_CALLS = os.path.join(_DRAGER_BASE, "guide_calls.tsv")
# per-lane RNA h5 (lane 1..4 -> GSM5387652..655)
_DRAGER_LANES = {
    "1": "GSM5387652_iTF_Microglia_10X_Lane1_filtered_feature_bc_matrix.h5",
    "2": "GSM5387653_iTF_Microglia_10X_Lane2_filtered_feature_bc_matrix.h5",
    "3": "GSM5387654_iTF_Microglia_10X_Lane3_filtered_feature_bc_matrix.h5",
    "4": "GSM5387655_iTF_Microglia_10X_Lane4_filtered_feature_bc_matrix.h5",
}


def adapter_drager2021_neuron() -> AdapterOutput:
    calls = pd.read_csv(_DRAGER_CALLS, sep="\t", dtype=str)
    calls = calls[calls["demuxType"] == "singlet"]      # single-guide cells only

    raw_blocks, raw_syms, cell_ids = [], [], []
    cell_grna, cell_target, cell_umi = [], [], []

    for lane, h5_name in _DRAGER_LANES.items():
        adata = sc.read_10x_h5(os.path.join(_DRAGER_H5, h5_name))  # cells x genes
        syms = adata.var_names.astype(str).tolist()
        mat = adata.X.tocsr() if issparse(adata.X) else csr_matrix(adata.X)
        # h5 barcodes are "<bc16>-1"; strip to match the RDS 16bp barcode
        bc_index = {b.split("-")[0]: i for i, b in enumerate(adata.obs_names.astype(str))}

        sub = calls[calls["lane"] == lane]
        keep_idx = []
        for bc16, guide, gene in zip(sub["barcode16"], sub["guide"], sub["gene"]):
            if bc16 not in bc_index:                    # not a filtered (real) cell
                continue
            keep_idx.append(bc_index[bc16])
            cell_ids.append(f"L{lane}:{bc16}")
            cell_grna.append(guide)
            cell_target.append(NON_TARGETING if gene == "NTC" else gene)
            cell_umi.append(1)                          # RDS call is binary

        if not keep_idx:
            continue
        raw_blocks.append(mat[keep_idx])               # kept_cells x genes
        raw_syms.append(syms)
        del adata, mat
        print(f"    L{lane}: kept {len(keep_idx)} single-guide cells")

    gene_symbols, counts_blocks = _align_gene_blocks(raw_blocks, raw_syms)
    return _assemble(counts_blocks, cell_ids, cell_grna, cell_target, cell_umi,
                     gene_symbols, moi="low")


_TIAN2020_BASE = os.path.join(DATA_DIR, "Tian2020")
_TIAN2020_MAPS = os.path.join(_TIAN2020_BASE, "maps", "maps")
# (h5 filename, map filename, lib tag used for the batch covariate) per lib.
_TIAN2020_CRISPRI = [
    ("GSM4632022_CRISPRi_filtered_feature_bc_matrix_lib1.h5", "mapped_single_sgRNA_to_cell_lib1.txt", "i_lib1"),
    ("GSM4632023_CRISPRi_filtered_feature_bc_matrix_lib2.h5", "mapped_single_sgRNA_to_cell_lib2.txt", "i_lib2"),
    ("GSM4632025_CRISPRi_filtered_feature_bc_matrix_lib3.h5", "mapped_single_sgRNA_to_cell_lib3.txt", "i_lib3"),
    ("GSM4632026_CRISPRi_filtered_feature_bc_matrix_lib4.h5", "mapped_single_sgRNA_to_cell_lib4.txt", "i_lib4"),
]
_TIAN2020_CRISPRA = [
    ("GSM4632027_CRISPRa_filtered_feature_bc_matrix_lib1.h5", "mapped_single_sgRNA_to_cell_CRISPRa_lib1.txt", "a_lib1"),
    ("GSM4632028_CRISPRa_filtered_feature_bc_matrix_lib2.h5", "mapped_single_sgRNA_to_cell_CRISPRa_lib2.txt", "a_lib2"),
]


def _tian2020_target(guide):
    """'VAPB_i6'->'VAPB', 'KSR2_a1'->'KSR2'; 'non-targeting_00110_i1'/'non-targeting_a1' -> NON_TARGETING."""
    if guide.startswith("non-targeting"):
        return NON_TARGETING
    return re.sub(r"_[ia]\d+$", "", guide)


def _adapter_tian2020(libs) -> AdapterOutput:
    raw_blocks, raw_syms, cell_ids = [], [], []
    cell_grna, cell_target, cell_umi = [], [], []

    for h5_name, map_name, lib in libs:
        adata = sc.read_10x_h5(os.path.join(_TIAN2020_BASE, h5_name))  # cells x genes
        syms = adata.var_names.astype(str).tolist()
        mat = adata.X.tocsr() if issparse(adata.X) else csr_matrix(adata.X)
        # both the h5 barcodes and the map barcodes carry the "-1" suffix -> join as-is
        bc_index = {b: i for i, b in enumerate(adata.obs_names.astype(str))}

        keep_idx = []
        with open(os.path.join(_TIAN2020_MAPS, map_name)) as f:
            for ln in f:
                parts = ln.rstrip("\n").split("\t")
                if len(parts) < 2:
                    continue
                bc, guide = parts[0], parts[1]
                if bc not in bc_index:                 # keep only filtered (real) cells
                    continue
                keep_idx.append(bc_index[bc])
                cell_ids.append(f"{lib}:{bc}")
                cell_grna.append(guide)
                cell_target.append(_tian2020_target(guide))
                cell_umi.append(1)                     # map is a binary call, not a umi count

        if not keep_idx:
            continue
        raw_blocks.append(mat[keep_idx])               # kept_cells x genes
        raw_syms.append(syms)
        del adata, mat
        print(f"    {lib}: kept {len(keep_idx)} single-guide cells")

    gene_symbols, counts_blocks = _align_gene_blocks(raw_blocks, raw_syms)
    return _assemble(counts_blocks, cell_ids, cell_grna, cell_target, cell_umi,
                     gene_symbols, moi="low")


def adapter_tian2020_crispri() -> AdapterOutput:
    return _adapter_tian2020(_TIAN2020_CRISPRI)


def adapter_tian2020_crispra() -> AdapterOutput:
    return _adapter_tian2020(_TIAN2020_CRISPRA)


_WB_BASE = os.path.join(DATA_DIR, "wholebrain_crispr_atlas")
_WB_H5AD_DIR = os.path.join(_WB_BASE, "h5ads")
_WB_HOMOLOG_CSV = os.path.join(
    _WB_BASE, "analysis", "2603_shi_manuscript", "ndd_perturbation",
    "BioMart_homolog_conversion.csv")
_WB_SHARDS = [
    "WB8588_1_1", "WB8588_1_2", "WB8588_1_3",
    "WB8588_2_1", "WB8588_2_2", "WB8588_2_3",
    "WB8588_3_1", "WB8588_3_2", "WB8588_3_3", "WB8588_3_4",
    "WB8588_4_1", "WB8588_4_2", "WB8588_4_3", "WB8588_4_4",
]
_WB_MAX_PER_TARGET = os.environ.get("WHOLEBRAIN_MAX_PER_TARGET")
_WB_MAX_PER_TARGET = int(_WB_MAX_PER_TARGET) if _WB_MAX_PER_TARGET else None


def _wb_is_nt(guide_call):
    """True if a single-guide cell's guide_call is a non-targeting control."""
    return guide_call.startswith("Non_target") or guide_call.startswith("Safe_target")


_wb_homolog_cache = None


def _wb_homolog_resolver():
    """(ens -> {human symbols}, human-symbol universe) from the BioMart ortholog table."""
    global _wb_homolog_cache
    if _wb_homolog_cache is None:
        h = pd.read_csv(_WB_HOMOLOG_CSV,
                        usecols=["Human.gene.name", "Mouse.gene.stable.ID"])
        h = h.dropna(subset=["Human.gene.name"])
        universe = set(h["Human.gene.name"])
        ens2humans = {}
        sub = h.dropna(subset=["Mouse.gene.stable.ID"])
        for ens, hn in zip(sub["Mouse.gene.stable.ID"], sub["Human.gene.name"]):
            ens2humans.setdefault(ens, set()).add(hn)
        _wb_homolog_cache = (ens2humans, universe)
    return _wb_homolog_cache


def _wb_resolve_human(ens, sym, ens2humans, universe):
    """Mouse (ensembl, symbol) -> single human symbol, or None if no homolog."""
    up = sym.upper()
    cands = ens2humans.get(ens)
    if cands:                                   # ensembl ortholog (primary)
        return up if up in cands else min(cands)
    if up in universe:                          # symbol-uppercase fallback
        return up
    return None


def _wb_gene_map(mouse_ens, mouse_sym):
    """Build the mouse->human collapse for the atlas var."""
    ens2humans, universe = _wb_homolog_resolver()
    per_gene = [_wb_resolve_human(e, s, ens2humans, universe)
                for e, s in zip(mouse_ens, mouse_sym)]
    human_symbols = sorted({h for h in per_gene if h})
    hidx = {h: i for i, h in enumerate(human_symbols)}
    rows = [i for i, h in enumerate(per_gene) if h]
    cols = [hidx[per_gene[i]] for i in rows]
    M = csr_matrix((np.ones(len(rows), dtype=np.float32), (rows, cols)),
                   shape=(len(mouse_ens), len(human_symbols)))
    sym2human = {}
    for s, h in zip(mouse_sym, per_gene):
        if h and s not in sym2human:
            sym2human[s] = h
    return human_symbols, M, sym2human


def _load_wholebrain(cell_mask_col, cell_mask_val):
    """Shared loader for the whole-brain atlas cell-type slices."""
    ens2humans, universe = _wb_homolog_resolver()
    M = sym2human = human_symbols = None
    master_ens = None

    counts_blocks, cell_ids = [], []
    cell_grna, cell_target, cell_umi = [], [], []
    per_target_kept = {}                        # for the optional per-target cap

    for stem in _WB_SHARDS:
        path = os.path.join(_WB_H5AD_DIR, stem + ".h5ad")
        adata = sc.read_h5ad(path)
        obs = adata.obs

        # gene map from the first shard; assert identical var order across shards
        ens = np.asarray(adata.var["gene_ids"], dtype=str)
        if master_ens is None:
            master_ens = ens
            syms = np.asarray(adata.var_names, dtype=str)
            human_symbols, M, sym2human = _wb_gene_map(master_ens, syms)
        elif not np.array_equal(ens, master_ens):
            raise ValueError(f"{stem}: var gene order differs from first shard")

        keep = (
            (obs[cell_mask_col].astype(str).values == cell_mask_val)
            & (obs["num_guides"].values == 1)
            & (obs["scDblFinder.class"].astype(str).values == "singlet")
        )
        if not keep.any():
            del adata
            continue

        sub = obs.loc[keep]
        gcall = sub["guide_call"].astype(str).values
        gtarget = sub["gene_target"].astype(str).values
        names = np.asarray(sub.index, dtype=str)
        rows_local = np.where(keep)[0]

        take_rows, take_gr, take_tg, take_id = [], [], [], []
        for j, gc, gt, nm in zip(rows_local, gcall, gtarget, names):
            if _wb_is_nt(gc):
                target = NON_TARGETING
            else:
                target = sym2human.get(gt)
                if target is None:              # target has no human homolog -> drop
                    continue
                if _WB_MAX_PER_TARGET is not None:
                    n = per_target_kept.get(target, 0)
                    if n >= _WB_MAX_PER_TARGET:
                        continue
                    per_target_kept[target] = n + 1
            take_rows.append(j)
            take_gr.append(gc)
            take_tg.append(target)
            take_id.append(f"{stem}:{nm}")

        if not take_rows:
            del adata
            continue

        Xh = adata.X[take_rows].dot(M).tocsr()   # cells x human genes (ortholog-collapsed)
        counts_blocks.append(Xh)
        cell_ids.extend(take_id)
        cell_grna.extend(take_gr)
        cell_target.extend(take_tg)
        cell_umi.extend([1] * len(take_rows))
        print(f"    {stem}: kept {len(take_rows)} single-guide cells")
        del adata

    return _assemble(counts_blocks, cell_ids, cell_grna, cell_target, cell_umi,
                     human_symbols, moi="low")


def adapter_wholebrain_excitatory() -> AdapterOutput:
    return _load_wholebrain("neuron_type", "Glut")


def adapter_wholebrain_oligodendrocyte() -> AdapterOutput:
    return _load_wholebrain("predicted_class", "31 OPC-Oligo")


def adapter_wholebrain_astrocyte() -> AdapterOutput:
    return _load_wholebrain("predicted_class", "30 Astro-Epen")


# ─────────────────────────────────────────────────────────────────────────────
REGISTRY = {
    "WholeBrain_ExcitatoryNeuron": adapter_wholebrain_excitatory,
    "WholeBrain_Oligodendrocyte": adapter_wholebrain_oligodendrocyte,
    "WholeBrain_Astrocyte": adapter_wholebrain_astrocyte,
    "Drager2021_neuron": adapter_drager2021_neuron,
    "endothelial": adapter_endothelial,
    "Leng2021_neuron": adapter_leng2021_neuron,
    "Li2025_neuron_iAssembloid": adapter_li2025_neuron,
    "MOLM-13": adapter_molm13,
    "norman": adapter_norman,
    "adamson": adapter_adamson,
    "replogle_k562_essential": adapter_replogle_k562,
    "replogle_rpe1_essential": adapter_replogle_rpe1,
    "SARS-CoV-2": adapter_sars,
    "Schmidt2022_CRISPRa_Perturbseq": adapter_schmidt2022,
    "Tian2020": adapter_tian2020_crispri,
    "Tian2020_CRISPRa": adapter_tian2020_crispra,
    "TianKampmann2019_iPSC": adapter_tiankampmann_ipsc,
    "TianKampmann2019_day7neuron": adapter_tiankampmann_neuron,
}

