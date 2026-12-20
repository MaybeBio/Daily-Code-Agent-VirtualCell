"""Rebuild the teaching table from the original UCI download."""
import csv
import gzip
import io
from pathlib import Path
import sys
import zipfile

import xlrd

with zipfile.ZipFile(sys.argv[1]) as archive:
    sheet = xlrd.open_workbook(file_contents=archive.read("Data_Cortex_Nuclear.xls")).sheet_by_index(0)
target = Path(__file__).resolve().parents[1] / "data" / "mice.csv.gz"
with target.open("wb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as gz:
    with io.TextIOWrapper(gz, encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerows(sheet.row_values(i) for i in range(sheet.nrows))
