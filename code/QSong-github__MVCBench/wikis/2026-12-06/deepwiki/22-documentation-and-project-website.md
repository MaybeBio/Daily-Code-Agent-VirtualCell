# Documentation and Project Website

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [docs/index.html](docs/index.html)
- [docs/static/images/Fig1.png](docs/static/images/Fig1.png)
- [docs/static/images/Fig2.png](docs/static/images/Fig2.png)
- [docs/static/images/Fig3.png](docs/static/images/Fig3.png)
- [docs/static/images/Fig4.png](docs/static/images/Fig4.png)
- [docs/static/images/Fig5.png](docs/static/images/Fig5.png)
- [docs/static/images/Fig6.png](docs/static/images/Fig6.png)

</details>



The `docs/` directory contains the technical communication layer of the MVCBench repository. It serves as the primary interface for users to understand the benchmark's scientific rationale, methodology, and performance results. This section covers the static project website and the visual assets used to illustrate the framework's capabilities.

## High-Level Documentation Structure

The documentation is organized into two main components:
1.  **Project Website**: A single-page HTML document (`docs/index.html`) providing a comprehensive overview of the research.
2.  **Visual Assets**: A collection of figures in `docs/static/images/` that visualize the dataset statistics, model architectures, and benchmark leaderboards.

### Documentation Workflow
The following diagram illustrates how documentation assets relate to the underlying benchmark data and results:

**Documentation Entity Relationship**
```mermaid
graph TD
    subgraph "Natural Language Space (Documentation)"
        DOC["docs/index.html (Project Website)"]
        FIGS["docs/static/images/ (Visual Assets)"]
    end

    subgraph "Code Entity Space (Data & Metrics)"
        DATA["Hugging Face Dataset (MVCBench)"]
        RES["Benchmark Results (CSV/HDF5)"]
        METRICS["src/metrics.py (CPS Metric)"]
    end

    DOC -->|Embeds| FIGS
    DOC -->|Links to| DATA
    FIGS -->|Visualizes| RES
    DOC -->|Explains| METRICS
```
Sources: [docs/index.html:100-112](), [docs/index.html:142-150]()

---

## [Project Website (docs/index.html)](#7.1)

The project website is a static HTML page built using the Bulma CSS framework and Google Sans typography [docs/index.html:10-11](). It serves as the landing page for the MVCBench project, hosting the abstract, framework overview, and key experimental findings.

### Key Content Sections
*   **Abstract**: Summarizes the evaluation of 24 representation models across 1.1 million paired profiles [docs/index.html:122-137]().
*   **Progressive Evaluation Protocol**: Details the three-stage logic: (A) Chemical Focus, (B) Biological Focus, and (C) Multimodal Virtual Cell [docs/index.html:141-145]().
*   **Leaderboard**: Displays the benchmark results, highlighting the performance of various molecular and gene encoders.
*   **CPS Metric**: Explains the "Cross-modality Phenotype Similarity" (CPS) metric used to evaluate the alignment between predicted and ground-truth cellular states.

For a detailed breakdown of the website structure and metric reporting, see the child page: **[Project Website (docs/index.html)](#7.1)**.

Sources: [docs/index.html:1-150]()

---

## [Figures and Visual Assets](#7.2)

The `docs/static/images/` directory contains six primary figures (`Fig1.png` through `Fig6.png`) that are embedded within the project website to provide visual context for the technical implementation.

### Figure Catalog
| Figure | Technical Description |
| :--- | :--- |
| `Fig1` | **MVCBench Overview**: Illustrates the 1.1M profiles and the progressive benchmarking protocol [docs/index.html:142](). |
| `Fig2` | **Modality Orthogonality**: Visualizes the distinct biological signals captured by transcriptomics vs. morphology. |
| `Fig3` | **Task 1 & 2 Results**: Benchmarking of independent molecular and gene representations. |
| `Fig4` | **Task 3: MVC Results**: Performance of the `MVCModel` under different fusion strategies. |
| `Fig5` | **Fusion Strategy Analysis**: Detailed comparison of early, mid, and late fusion performance. |
| `Fig6` | **Metric Distributions**: Visualizes the distribution of PCC and RMSE across different datasets. |

### Technical Integration
The figures are integrated into the documentation using standard HTML `<img>` tags with specific styling classes like `main-figure` to maintain consistency with the website's layout [docs/index.html:32-37]().

**Asset Integration Diagram**
```mermaid
graph LR
    subgraph "src/models.py"
        MVC["MVCModel class"]
    end
    
    subgraph "docs/static/images/"
        F1["Fig1.png (Framework)"]
        F4["Fig4.png (MVC Architecture)"]
    end
    
    subgraph "docs/index.html"
        WEB["Project Website View"]
    end

    MVC -.->|Architecture visualized in| F4
    F1 --> WEB
    F4 --> WEB
```
Sources: [docs/index.html:142-148](), [docs/static/images/Fig1.png:1-10](), [docs/static/images/Fig4.png:1-10]()

For more information on the specific data points visualized in these assets, see the child page: **[Figures and Visual Assets](#7.2)**.

Sources: [docs/index.html:141-150](), [docs/static/images/Fig1.png:1-10](), [docs/static/images/Fig3.png:1-10](), [docs/static/images/Fig4.png:1-10](), [docs/static/images/Fig5.png:1-10](), [docs/static/images/Fig6.png:1-10]()

---