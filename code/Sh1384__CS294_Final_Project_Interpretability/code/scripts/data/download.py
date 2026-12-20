"""Fetch named public inputs. Run without arguments to list sources."""
import argparse
from pathlib import Path
import shutil
import tempfile
from urllib.request import Request, urlopen
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data/raw"
FILES = {}


def add(group, url, folder, name=None):
    path = RAW / folder / (name or url.split("/")[-1])
    FILES.setdefault(group, []).append((url, path))


add("cano", "https://ftp.ebi.ac.uk/biostudies/fire/S-BSST/978/S-BSST2978/Files/scRNAseq.zip", "cano_gamez_2020")
for suffix in (".mtx.gz", "_cellMetadata.csv.gz", "_geneMetadata.csv.gz"):
    add("soskic", "https://trynkalab.cog.sanger.ac.uk/3obj/phase2_data_qced_cells_cellCycleScored" + suffix, "soskic_2022")
add("szabo", "https://datasets.cellxgene.cziscience.com/75a4447d-e6f4-49a4-98d9-1ccd36a0b622.h5ad",
    "szabo_2019", "szabo_2019_cellxgene.h5ad")
add("kang", "https://ndownloader.figshare.com/files/34464122", "kang_2018", "kang.h5ad")
for collection in ("h.all", "c2.cp.kegg_legacy", "c2.cp.reactome", "c5.go.bp"):
    add("msigdb", f"https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/{collection}.v2024.1.Hs.symbols.gmt", "msigdb")
for time in ("rest", "act_2.5", "act_5", "act_15"):
    for donor in range(1, 5):
        for part in ("features.tsv.gz", "barcodes.tsv.gz", "matrix.mtx.gz"):
            add("katko", f"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE282nnn/GSE282266/suppl/GSE282266_{time}_set_{donor}_{part}", "katko_2026")
add("katko", "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.basic.annotation.gtf.gz", "gencode")
ref = ROOT / "results/multiome/ref"
add("motifs", "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.2bit", ref / "hg38")
add("motifs", "https://jaspar.elixir.no/download/data/2024/CORE/JASPAR2024_CORE_vertebrates_non-redundant_pfms_jaspar.txt",
    ref / "jaspar", "jaspar2024_core_vert_nr.txt")
add("atlas", "https://storage.googleapis.com/arc-institute-virtual-cell-atlas/scbasecount/2025-02-25/metadata/GeneFull_Ex50pAS/Homo_sapiens/sample_metadata.parquet",
    "scbasecount/metadata", "sample_metadata_2025-02-25.parquet")
for tf in "RELA NFKB1 JUN FOS JUNB BATF NFATC1 NFATC2 MYC STAT5A STAT5B IRF4 FOXO1 TCF7 LEF1 CTCF REST GATA1 HNF4A".split():
    add("chip", f"https://chip-atlas.dbcls.jp/data/hg38/target/{tf}.1.tsv", "chipseq")
add("chip", "https://chip-atlas.dbcls.jp/data/metadata/experimentList.tab", "chipseq", "experimentList_hg38_TFs.tsv")


def save(stream, path, size=None):
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        staged = Path(tmp) / path.name
        with staged.open("wb") as out:
            if path.name == "experimentList_hg38_TFs.tsv":
                for line in stream:
                    fields = line.rstrip(b"\r\n").split(b"\t", 6)
                    if fields[1:3] == [b"hg38", b"TFs and others"]:
                        out.write(b"\t".join(fields[:6]) + b"\n")
                size = None
            else:
                shutil.copyfileobj(stream, out)
        n = staged.stat().st_size
        if not n or (size is not None and n != int(size)):
            raise ValueError(f"Unexpected file size {n} for {path}")
        staged.replace(path)


def fetch(url, path, check):
    if not check and path.exists():
        return
    headers = {"Range": "bytes=0-1023"} if check else {}
    with urlopen(Request(url, headers=headers), timeout=90) as response:
        if "html" in response.headers.get_content_type():
            raise ValueError("Got HTML instead of data")
        if check:
            head = response.read(1024)
            magic = {".zip": b"PK", ".gz": b"\x1f\x8b", ".h5ad": b"\x89HDF", ".parquet": b"PAR1"}
            if not head or not head.startswith(magic.get(path.suffix, b"")):
                raise ValueError("Unexpected file header")
            return
        if response.status != 200:
            raise ValueError("Incomplete response")
        path.parent.mkdir(parents=True, exist_ok=True)
        save(response, path, response.headers.get("Content-Length"))


def unpack(path):
    with ZipFile(path) as archive:
        for suffix in ("scRNAseq_raw_UMIs.mtx", "scRNAseq_genes.tsv", "scRNAseq_barcodes.tsv", "metadata.txt"):
            dest = path.with_name("NCOMMS-19-7936188_" + suffix)
            if not dest.exists():
                member, = [m for m in archive.infolist() if Path(m.filename).name == dest.name]
                with archive.open(member) as src:
                    save(src, dest, member.file_size)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("groups", nargs="*", metavar="GROUP")
    parser.add_argument("--check", action="store_true", help="probe remote file headers only")
    parser.add_argument("--list", action="store_true", help="print source URLs and destinations")
    args = parser.parse_args()
    errors = 0
    for group in args.groups or FILES:
        if group not in FILES:
            parser.error("Choose from " + ", ".join(FILES))
        for url, path in FILES[group]:
            if args.list or not args.groups:
                print(group, url, path.relative_to(ROOT))
                continue
            try:
                fetch(url, path, args.check)
                if not args.check:
                    (ROOT / "data/processed/independent").mkdir(parents=True, exist_ok=True)
                    if group == "cano":
                        unpack(path)
                print("OK", path.name, flush=True)
            except Exception as exc:
                print("FAILED", url, exc, flush=True)
                errors += 1
    raise SystemExit(bool(errors))
