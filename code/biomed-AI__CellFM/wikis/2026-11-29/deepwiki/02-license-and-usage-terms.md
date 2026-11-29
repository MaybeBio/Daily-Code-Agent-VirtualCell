# License and Usage Terms

<details>
<summary>Relevant source files</summary>

The following files were used as context for generating this wiki page:

- [LICENSE-cc-by-nc-nd-4.0](LICENSE-cc-by-nc-nd-4.0)

</details>



This page outlines the licensing terms and usage restrictions that apply to CellFM, its codebase, pretrained models, and associated datasets. For installation instructions, see [Installation and Setup](#1.1).

## License Overview

CellFM is released under the **Creative Commons Attribution-NonCommercial-NoDerivatives 4.0 International License (CC BY-NC-ND 4.0)**. This license governs how users can interact with and utilize the CellFM foundation model, source code, and associated materials including pre-trained models, training scripts, and datasets.

**CellFM Component Licensing Structure**
```mermaid
flowchart TD
    subgraph "Repository Contents"
        TrainingScripts["train.py<br>1B_train.py"]
        ModelCode["cellfm/<br>config.py<br>attention.py"]
        DataProcessing["data_process.py<br>SCrna class<br>Prepare class"]
        Notebooks["tutorials/*.ipynb"]
    end

    subgraph "External Resources"
        HFModels["HuggingFace Models<br>ShangguanNingyuan/CellFM"]
        ZenodoData["Zenodo Datasets<br>zenodo.org/records/15138665"]
    end

    License["CC BY-NC-ND 4.0"] --> TrainingScripts
    License --> ModelCode
    License --> DataProcessing
    License --> Notebooks
    License --> HFModels
    License --> ZenodoData
```

Sources: [LICENSE-cc-by-nc-nd-4.0:1-6](), [LICENSE-cc-by-nc-nd-4.0:13]()

## License Permissions and Restrictions

The CC BY-NC-ND 4.0 license provides specific permissions while imposing certain restrictions on the usage of CellFM components and derivatives.

**License Terms and Technical Implications**
```mermaid
flowchart TD
    subgraph "Permitted Actions [Section 2]"
        UseCode["Execute train.py<br>Use CellFM class<br>Run tutorials"]
        ReproduceModel["Download from HuggingFace<br>Load pre-trained weights<br>Generate embeddings"]
        ShareUnmodified["Distribute original code<br>Share tutorial results<br>Publish research findings"]
    end

    subgraph "Restricted Actions [Sections 2a1-2a2]"
        Commercial["Commercial deployment<br>Paid API services<br>Revenue generation"]
        Derivatives["Modified train.py<br>Changed model architecture<br>Distributed adaptations"]
        Sublicense["Grant usage rights<br>Redistribute under different terms"]
    end

    License["CC BY-NC-ND 4.0<br>[LICENSE-cc-by-nc-nd-4.0]"] --> UseCode
    License --> ReproduceModel  
    License --> ShareUnmodified
    License -.->|"Prohibited"| Commercial
    License -.->|"Prohibited"| Derivatives
    License -.->|"Prohibited"| Sublicense
```

Sources: [LICENSE-cc-by-nc-nd-4.0:24-26](), [LICENSE-cc-by-nc-nd-4.0:55](), [LICENSE-cc-by-nc-nd-4.0:16]()

### Allowed Uses

Under the CC BY-NC-ND 4.0 license, you are permitted to:

| Permitted Activity | Technical Implementation | License Reference |
|-------------------|-------------------------|-------------------|
| **Research Use** | Execute `train.py`, run `CellAnnotation.ipynb`, use `CellFM` class for academic studies | [LICENSE-cc-by-nc-nd-4.0:25]() |
| **Reproduce Material** | Download models from HuggingFace, clone repository, process data with `SCrna` class | [LICENSE-cc-by-nc-nd-4.0:25]() |
| **Share Unmodified** | Distribute original `cellfm/` directory, share tutorial notebooks, publish research with original code | [LICENSE-cc-by-nc-nd-4.0:25]() |

### Prohibited Uses

The following activities are **not permitted** under the CC BY-NC-ND 4.0 license:

| Prohibited Activity | Technical Examples | License Reference |
|-------------------|-------------------|-------------------|
| **Commercial Use** | Deploying CellFM as paid API, using for drug discovery with monetary compensation, integrating into commercial software | [LICENSE-cc-by-nc-nd-4.0:16]() |
| **Sharing Derivatives** | Distributing modified `train.py`, sharing adapted `CellFM` architecture, publishing changed `attention.py` | [LICENSE-cc-by-nc-nd-4.0:55]() |
| **Sublicensing** | Granting usage rights to others, redistributing under different license terms | [LICENSE-cc-by-nc-nd-4.0:24]() |

**Note**: The license defines **NonCommercial** as "not primarily intended for or directed towards commercial advantage or monetary compensation" [LICENSE-cc-by-nc-nd-4.0:16]().

Sources: [LICENSE-cc-by-nc-nd-4.0:16](), [LICENSE-cc-by-nc-nd-4.0:24-26](), [LICENSE-cc-by-nc-nd-4.0:55]()

## Attribution Requirements

When sharing or using CellFM materials, you must comply with attribution requirements specified in Section 3 of the license. The attribution must be included whenever you `Share` the Licensed Material.

**Attribution Implementation Requirements**
```mermaid
flowchart TD
    subgraph "Required Attribution Elements [Section 3a1]"
        Creators["Creator Identification<br>Yuansong Zeng, Jiancong Xie, et al."]
        Copyright["Copyright Notice<br>© CellFM Authors"]
        LicenseRef["License Notice<br>CC BY-NC-ND 4.0"]
        URI["URI/Hyperlink<br>github.com/biomed-AI/CellFM"]
        ModificationNotice["Modification Notice<br>(if applicable)"]
    end

    subgraph "Academic Citation Requirements"
        PaperCitation["BibTeX Citation<br>@article{CellFM, ...}"]
        Journal["Journal Reference<br>(when published)"]
    end

    Attribution["Attribution [Section 3a]"] --> Creators
    Attribution --> Copyright
    Attribution --> LicenseRef
    Attribution --> URI
    Attribution --> ModificationNotice
    
    Attribution --> PaperCitation
    Attribution --> Journal
```

**Technical Note**: Attribution requirements apply when you `Share` Licensed Material, defined as providing material "by any means or process that requires permission under the Licensed Rights" [LICENSE-cc-by-nc-nd-4.0:17]().

Sources: [LICENSE-cc-by-nc-nd-4.0:45-53](), [LICENSE-cc-by-nc-nd-4.0:17]()

### Citation Format

When using CellFM in academic work, please cite the original paper as follows:

```
@article{CellFM,
  title={CellFM: a large-scale foundation model pre-trained on transcriptomics of 100 million human cells},
  author={Yuansong Zeng, Jiancong Xie, Zhuoyi Wei, Yun Su, Ningyuan Shangguan, Shuangyu Yang, Chengyang Zhang, Wenbing Li, Jinbo Zhang, Nan Fang, Hongyu Zhang, Huiying Zhao, Yutong Lu, Jue Fan, Weijiang Yu, and Yuedong Yang},
  journal={},
  year={2024},
}
```

Sources: [readme.md:101-107]()

## Components and Their Usage Terms

CellFM consists of several components, each with specific usage considerations under the CC BY-NC-ND 4.0 license.

| Component | Location | Usage Terms |
|-----------|----------|-------------|
| Source Code | GitHub Repository | May be used and reproduced non-commercially with attribution |
| Pre-trained Models | [Hugging Face](https://huggingface.co/ShangguanNingyuan/CellFM) | May be used non-commercially with proper attribution |
| Datasets | [Zenodo](https://zenodo.org/records/15138665) | May be accessed and used non-commercially with attribution |

Sources: [readme.md:19](), [readme.md:73-74]()

## Usage Process and License Compliance

The following workflow demonstrates compliant usage of CellFM components while adhering to CC BY-NC-ND 4.0 terms:

**CellFM Usage Compliance Workflow**
```mermaid
flowchart TD
    Start["Intend to Use CellFM"] --> Purpose{"Commercial Purpose?<br>[Section 2a1]"}
    Purpose -->|"Yes"| Contact["Contact Authors for<br>Commercial License"]
    Purpose -->|"No"| Clone["git clone<br>github.com/biomed-AI/CellFM"]
    
    Clone --> Setup["pip install requirements<br>Download HuggingFace models"]
    Setup --> UseCase{"Usage Type?"}
    
    UseCase -->|"Training"| Train["python train.py<br>python 1B_train.py"]
    UseCase -->|"Inference"| Inference["Load CellFM class<br>Run tutorials/*.ipynb"]
    UseCase -->|"Analysis"| Analysis["Use get_gene_emb.py<br>Process with SCrna class"]
    
    Train --> Modify{"Modifying Code?"}
    Inference --> Share{"Share Results?"}
    Analysis --> Share
    
    Modify -->|"Yes"| Private["Keep modifications private<br>[Section 2a1 restriction]"]
    Modify -->|"No"| Share
    Private --> End["Research Complete"]
    
    Share -->|"Yes"| Attribution["Include Section 3a attribution:<br>- Creator names<br>- Copyright notice<br>- License notice<br>- URI link"]
    Share -->|"No"| End
    
    Attribution --> PublishType{"Publication Type?"}
    PublishType -->|"Academic"| Citation["Add BibTeX citation<br>@article{CellFM, ...}"]
    PublishType -->|"Code Release"| CodeAttrib["Include LICENSE file<br>Preserve copyright notices"]
    
    Citation --> End
    CodeAttrib --> End
```

Sources: [LICENSE-cc-by-nc-nd-4.0:24-26](), [LICENSE-cc-by-nc-nd-4.0:45-53](), [LICENSE-cc-by-nc-nd-4.0:55]()

## License Term and Termination

The CC BY-NC-ND 4.0 license terms and automatic termination conditions are specified in Section 6 of the license agreement.

| Aspect | Details | License Reference |
|--------|---------|-------------------|
| **License Duration** | Applies for the term of Copyright and Similar Rights | [LICENSE-cc-by-nc-nd-4.0:76]() |
| **Automatic Termination** | Rights terminate automatically upon non-compliance | [LICENSE-cc-by-nc-nd-4.0:76]() |
| **Reinstatement** | Automatic if violation cured within 30 days of discovery | [LICENSE-cc-by-nc-nd-4.0:79]() |
| **Express Reinstatement** | Possible upon express reinstatement by Licensor | [LICENSE-cc-by-nc-nd-4.0:80]() |
| **Surviving Sections** | Sections 1, 5, 6, 7, and 8 survive termination | [LICENSE-cc-by-nc-nd-4.0:84]() |

**Practical Impact**: Violating license terms (e.g., commercial use of `train.py`, distributing modified `CellFM` class) results in immediate loss of usage rights. Compliance must be restored within 30 days to automatically reinstate rights.

Sources: [LICENSE-cc-by-nc-nd-4.0:76-84]()

## Warranty Disclaimer

CellFM is provided "as-is" and without warranties of any kind. The licensors make no representations or warranties concerning the material, whether express, implied, statutory, or otherwise.

Sources: [LICENSE-cc-by-nc-nd-4.0:68-73]()

## Obtaining Additional Permissions

For uses not covered by this license (commercial use, creating derivatives, etc.), you must contact the CellFM authors to negotiate separate licensing terms. The license does not reduce any rights that would be allowed without permission under applicable copyright exceptions and limitations.

Sources: [LICENSE-cc-by-nc-nd-4.0:87-89](), [LICENSE-cc-by-nc-nd-4.0:93-96]()

---