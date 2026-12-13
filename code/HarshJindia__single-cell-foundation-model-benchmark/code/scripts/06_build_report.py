"""Build the report from the released aggregate metrics and figures."""
from pathlib import Path
from tempfile import TemporaryDirectory
import os

import fitz
import pandas as pd
from reportlab.lib.colors import black
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas
from reportlab.platypus import Paragraph

ROOT = Path(__file__).resolve().parents[1]
REPORTS = ROOT / "reports"
W, H = 612, 792
M = 54
CW = W - 2 * M


def build():
    font_dir = Path(os.environ.get("FOUNDATION_FONT_DIR", "/usr/share/fonts/truetype/dejavu"))
    pdfmetrics.registerFont(TTFont("Serif", str(font_dir / "DejaVuSerif.ttf")))
    pdfmetrics.registerFont(TTFont("Serif-Bold", str(font_dir / "DejaVuSerif-Bold.ttf")))
    folds = pd.read_csv(REPORTS / "fold_metrics.csv")
    scores = ["Accuracy", "Balanced_accuracy", "Macro_F1", "Weighted_F1"]
    summary = folds.groupby("Model")[scores + ["Runtime_seconds"]].mean()
    summary = summary.sort_values("Accuracy", ascending=False)
    with TemporaryDirectory() as temp:
        base = Path(temp) / "base.pdf"
        c = canvas.Canvas(str(base), pagesize=(W, H))
        c.setTitle("Single-cell foundation model benchmark")
        c.setAuthor("Harshit Jindia")

        def para(y, text, size=10.5, leading=14):
            style = ParagraphStyle(
                "body", fontName="Serif", fontSize=size, leading=leading,
                textColor=black
            )
            p = Paragraph(text, style)
            _, height = p.wrap(CW, 1000)
            p.drawOn(c, M, y - height)
            return y - height

        def heading(y, title):
            c.setFont("Serif-Bold", 12)
            c.drawString(M, y, title)
            return y - 12

        def footer(page, width=W):
            c.setFont("Serif", 9)
            c.drawCentredString(width / 2, 25, str(page))

        c.setFont("Serif-Bold", 18)
        c.drawString(M, 735, "Single-cell foundation model benchmark")
        c.setFont("Serif", 11)
        c.drawString(M, 710, "Donor-held-out evaluation of public lung atlas representations")
        c.setFont("Serif", 11)
        c.drawString(M, 689, "Harshit Jindia")

        y = heading(653, "Abstract")
        y = para(y, "Five representations were compared for descriptive cell-type annotation in a public healthy human lung atlas. The benchmark included 62,160 cells from three donors and eight model configurations. A 50-dimensional scGPT representation achieved the highest mean accuracy (88.68%), with PCA close behind (88.24%). These results provide a task-specific comparison of local and hosted representations; they do not establish independent foundation-model generalization.") - 22
        y = heading(y, "1. Data and benchmark cohort")
        y = para(y, "The public Krasnow Lab Human Lung Cell Atlas, 10X, includes 65,662 cells and 24,769 genes. The benchmark retained 28 cell types with at least 20 observations in every donor and nonzero counts. Donors 1, 2 and 3 contributed 9,554, 27,738 and 24,868 benchmark cells, respectively. The three folds held out one donor at a time.") - 18
        y = heading(y, "2. Local representations and hosted embeddings")
        y = para(y, "For PCA, raw counts were normalized per cell to 10,000, log-transformed and restricted to 2,000 genes selected by variance on the training donors. PCA was fitted on training observations and applied to the test donor. scVI used the same selected genes and a 50-dimensional latent space. It was trained for 50 epochs on the two training donors with a negative binomial likelihood, using a frozen encoder for the held-out donor.") - 10
        y = para(y, "The scGPT, fine-tuned Geneformer and UCE embeddings were retrieved from the CELLxGENE Census release 2023-12-15. Nine features were absent compared with the local asset. Matching combined donor identifiers with unique count fingerprints across 24,760 shared genes. All 62,160 observations matched uniquely and had finite hosted embeddings for the three models.") - 10
        y = para(y, "Each hosted representation was evaluated at its native dimensionality and after PCA to 50 dimensions fitted on training donors only. Standardization and class-weighted logistic regression used training labels exclusively. Accuracy, balanced accuracy, macro F1 and weighted F1 were calculated for each held-out donor; mean and sample standard deviation describe variation over the three folds.")
        footer(1)
        c.showPage()

        y = heading(739, "3. Quantitative results")
        y = para(y, "Table 1 reports unweighted means across the three held-out donors. All scores are expressed as percentages.") - 12
        widths = [151, 83, 96, 82, 92]
        cols = ["Model", "Accuracy", "Balanced acc.", "Macro F1", "Weighted F1"]
        c.setLineWidth(.6)
        c.line(M, y, M + CW, y)
        y -= 19
        c.setFont("Serif-Bold", 9)
        x = M
        for label, width in zip(cols, widths):
            c.drawString(x + 4, y + 5, label)
            x += width
        c.line(M, y, M + CW, y)
        for model, row in summary.iterrows():
            y -= 19
            x = M
            c.setFont("Serif-Bold" if model == "scGPT (50D)" else "Serif", 9)
            for value, width in zip([model] + [f"{row[s] * 100:.2f}" for s in scores], widths):
                c.drawString(x + 4, y + 5, value)
                x += width
        c.line(M, y, M + CW, y)
        y -= 22
        y = para(y, "The reduced scGPT embedding gave the highest mean performance on all four measures. Its advantage over PCA was 0.45 percentage points in accuracy and 0.37 percentage points in macro F1. PCA remained competitive, and performance varied across donors. These differences are descriptive given the sample size.") - 13
        y = heading(y, "4. Computational efficiency")
        y = para(y, "For the hosted representations, mean downstream runtime per fold decreased from 164.64 to 12.63 seconds for scGPT, 289.43 to 22.39 seconds for Geneformer and 288.90 to 15.46 seconds for UCE after 50-dimensional reduction. These timings omit original model training and embedding retrieval. They should not be compared directly with the local PCA and scVI training timings.") - 14
        y = heading(y, "5. Limitations and reproducibility")
        y = para(y, "This closed-set benchmark uses one study and three normal-status donors. The shared-class filter excludes rare or donor-specific types. Reference labels are author annotations, not independently adjudicated ground truth. Held-out downstream donors may have appeared in the hosted models' training corpora; the Census Geneformer embedding is fine-tuned and is not designated V2. The results do not establish clinical utility or model superiority across cohorts.") - 10
        y = para(y, "The repository provides original scripts, aggregate metrics, environment specifications and an interactive dashboard. The scVI run used a CUDA-enabled NVIDIA A100 GPU. Unit tests validate the released aggregate results; they do not rerun the full scientific pipeline.") - 16
        y = heading(y, "References")
        y = para(y, "1. Travaglini et al. Nature (2020). doi:10.1038/s41586-020-2922-4.<br/>2. Lopez et al. Nature Methods (2018). doi:10.1038/s41592-018-0229-2.<br/>3. CELLxGENE Census. Benchmarks of single-cell Census models (2024), release 2023-12-15.", size=10, leading=13)
        footer(2)
        c.showPage()

        pages = [
            ("Figure 1. Overall benchmark performance",
             "Bars show donor means; dots show individual donor scores; error bars indicate sample SD (n = 3 donors)."),
            ("Figure 2. Held-out donor performance",
             "Macro F1 for each of the three donors and eight configurations, expressed as percent."),
            ("Figure 3. Runtime for hosted representations",
             "Mean downstream time per fold; hosted embedding retrieval and pretraining are excluded."),
        ]
        for i, (title, caption) in enumerate(pages, 3):
            c.setPageSize((792, 612))
            c.setFont("Serif-Bold", 16)
            c.drawString(34, 575, title)
            c.setFont("Serif", 10)
            c.drawString(34, 44, caption)
            footer(i, 792)
            c.showPage()
        c.save()
        doc = fitz.open(base)
        with fitz.open(REPORTS / "benchmark_figures.pdf") as figures:
            for i in range(3):
                doc[i+2].show_pdf_page(fitz.Rect(34, 53, 758, 548), figures, i)
        doc.save(REPORTS / "foundation_model_report.pdf", garbage=4, deflate=True)
        doc.close()


if __name__ == "__main__":
    build()
