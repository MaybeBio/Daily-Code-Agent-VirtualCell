<div align="center">

# Hi, I'm Xuanzhi Chen

**Bioinformatics | Spatial multi-omics | Scientific agents**

Bioinformatics undergraduate at the School of Life Sciences, Peking University,
also pursuing a double degree in Economics at the National School of Development.
Since summer 2026 I have been working with the Qiu Lab at Stanford, and since October 2026
I have also worked part-time at Canchen Technology.

[Personal website](https://xuanzchen.github.io/) |
[CV](https://xuanzchen.github.io/assets/Xuanzhi_Chen_CV.pdf) |
[LinkedIn](https://www.linkedin.com/in/xuanzhi-chen-9a0698408/) |
Email: xuanzhichen (at) stu.pku.edu.cn |
[Repositories](https://github.com/xuanzchen?tab=repositories)

</div>

## Research interests

How gene regulation is organized in tissue, approached from both ends: in situ spatial
multi-omics measurement, and the agent-based software infrastructure needed to analyze
it reproducibly.

- Spatial multi-omics, including spatial transcriptomics and translatomics and multimodal analysis
- Scientific agents that streamline complex analysis workflows and support biological discovery
- AI4Science, including deep-learning methods and virtual cell and tissue modeling
- Reliable and reproducible bioinformatics software

## Preprint

- Nianping Liu, **Xuanzhi Chen**, Miao Cui, Xiaoying Liao, Xiaoke Song, Sairam Pantham, Weize Xu, and Xiaojie Qiu. **Bio-Babel: autonomous cross-language reconstruction of agent-ready computational biology ecosystems.** *bioRxiv*, 2026. [doi:10.64898/2026.08.30.743167](https://doi.org/10.64898/2026.08.30.743167)

## Selected work

| Project | What it explores | Tools |
| --- | --- | --- |
| STATES-GBM Spatial Multi-omics Analysis | STATES jointly profiles the spatial transcriptome and translatome. We are applying it to investigate GBM spatial organization and translational regulation through upstream pipeline optimization and downstream multimodal analysis. Code: [joint-ashlar-stitching](https://github.com/xuanzchen/joint-ashlar-stitching), [gbm-segmentation-benchmark](https://github.com/xuanzchen/gbm-segmentation-benchmark) | Spatial multi-omics, spatial oncology, GBM |
| [Bio-Babel](https://github.com/Bio-Babel) | Bio-Babel enables AI agents to understand, use, and translate scientific software. I built the annotation component that equips reconstructed packages with machine-readable usage contracts, extended coding-agent compatibility and Python-to-C++ reconstruction, and carried out the pancreatic differentiation case study. Code: [pancreas case study](https://github.com/Bio-Babel/bio-babel-pancreas), [UMI-tools-cpp](https://github.com/Bio-Babel/UMI-tools-cpp) | Scientific agents, software translation, research software |
| Joint spot-calling, decoding, and cell segmentation for iST *(Qiu Lab, ongoing)* | Developing and training a model on public MERFISH data to jointly localize RNA molecules, decode barcodes, segment cells, and assign molecules to cells, learning cross-round correspondences without separate image warping to reduce errors propagated by sequential processing | Deep learning, iST, multimodal learning, bioimage analysis |
| [iST Agent](https://github.com/xuanzchen/ist-agent) *(Peking University undergraduate thesis)* | An agent for imaging-based spatial transcriptomics that separates source-derived workflow contracts from memory of execution failures and fixes. On MERlin with public MERFISH data, contracts more than halved failed cluster jobs for both models tested and cut the smaller model's estimated inference cost by 18%; because unreviewed memory could keep a failed run as a fix, new lessons are reviewed before they are stored | Scientific agents, iST, workflow orchestration |
| Agentic world models and Seurat reconstruction *(Canchen Technology)* | Building a full Python mirror of Seurat through agent-driven code reconstruction, and contributing to the design of an agentic world model that combines foundation models, mechanistic models, and LLM agents for tissue perturbation prediction | Scientific agents, virtual tissue, foundation models |

Outside research, I enjoy playing volleyball.

---

<sub>Open to research conversations and collaborations in computational biology.</sub>
