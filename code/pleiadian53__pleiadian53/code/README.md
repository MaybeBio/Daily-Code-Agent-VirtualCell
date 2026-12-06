# Barnett Chiu

**Independent research scientist. End-to-end AI/ML systems for scientific discovery.** New York.

I build the whole stack: models, data pipelines, GPU infrastructure, and the application
layer. I take ambiguous scientific problems from first principles to working implementation,
as researcher, engineer, and product owner.

What excites me most is developing **new ML methods and systems**, with hard scientific problems as the proving ground: noisy measurements, scarce labels, mechanisms only partly known, and simple baselines that are surprisingly hard to beat. My interest is in AI/ML for scientific discovery across **biological and physical systems**.

I am currently developing several ML/AI R&D ideas, with biology as the main setting.

The first is **generative modeling of experimental data**. For images and video the methods are mature: [latent diffusion](https://arxiv.org/abs/2112.10752), [flow matching](https://arxiv.org/abs/2210.02747) and [diffusion transformers](https://arxiv.org/abs/2212.09748) made photorealistic generation routine. Complex scientific data has not followed. Two peer-reviewed benchmarks from 2025 found that deep-learning predictors of a cell's response to a genetic perturbation [do not yet beat simple linear baselines](https://doi.org/10.1038/s41592-025-02772-6), and that single-cell foundation models can be [outperformed by simpler methods](https://doi.org/10.1186/s13059-025-03574-x) on the tasks they were built for. My own benchmark reproduces this: adding the two single-gene effects is still the hardest thing to beat. Closing that gap is the work. For example, given a population of cells and a genetic perturbation that has never been tested, the model should produce the gene-expression measurements the experiment would have yielded, accurately enough that they could be used the way measured data is. The methods draw on generative modeling and self-supervised learning: VAE families, diffusion, flow matching and JEPA.

The second is **action operators**. Instead of treating an intervention, such as switching on a gene in a cell, as a label attached to the data, the model represents it as a mathematical operator that transforms the cell's state. Operators can be combined and compared, so a question like "what happens when two genes are perturbed together" becomes a question about how their two operators combine.

The third is **agentic workflows**: AI agents that search databases, the literature and newly published results on their own. An analysis built this way can keep up as new evidence appears, instead of staying frozen at the moment it was built. This is what the agentic layer of [agentic-spliceai](https://github.com/pleiadian53/agentic-spliceai) is exploring: when the model predicts a new splice site or RNA isoform, agents look for evidence for or against it in the literature, in tissue and tumor expression data such as GTEx, TCGA and ENCODE, and in clinical variant databases such as ClinVar.

All three meet a concrete problem in **RNA therapeutics**: how RNA is spliced and decayed, a line that began with my work at Envisagenics.

The action-operator idea is the oldest of these, and it connects several of my projects. In [GRL](https://github.com/pleiadian53/GRL), which began in my doctoral work, an action is not a discrete symbol but a parametric operator that transforms the state space. Its first application was in physics computing: a pilot factory for the US ATLAS experiment at Brookhaven National Laboratory, which scheduled physics jobs as parametric actions.

Today the idea shows up in three places. GRL is still where the formalism itself is developed. In [ssl-lab](https://github.com/pleiadian53/ssl-lab), the work starts with gene perturbation: a perturbation is represented as an operator that carries a cell's state from its unperturbed form to its perturbed form. The longer-term goal there is world models that roll a state forward under a sequence of interventions, for example tracking a person's health under changes in sleep, diet or medication. In [protein-ml-lab](https://github.com/pleiadian53/protein-ml-lab), the operators are the rotations and translations of a molecule in 3D space. These are known in advance rather than learned from data, which makes protein structure a place to test operator methods where the right answer is known. Physical systems remain a setting I would like to work in.

I go by **Barnett Chiu** and publish as **Po-Hsiang Chiu**; both resolve to
[ORCID 0000-0001-8816-9799](https://orcid.org/0000-0001-8816-9799).

🌐 **[pleiadian53.github.io](https://pleiadian53.github.io/)** &nbsp;·&nbsp;
[Google Scholar](https://scholar.google.com/citations?user=EE3r5rgAAAAJ) &nbsp;·&nbsp;
[LinkedIn](https://www.linkedin.com/in/barnettchiu53) &nbsp;·&nbsp;
[ORCID](https://orcid.org/0000-0001-8816-9799)

---

More than six projects are active at any time, and GitHub pins only six. Here is the whole map.

### RNA Therapeutics &nbsp;·&nbsp; active

Two halves of one question: **where does splicing go, and what survives?**

| | |
|---|---|
| **[agentic-spliceai](https://github.com/pleiadian53/agentic-spliceai)** | Model-agnostic adaptive splice-site prediction and novel isoform discovery, in three layers: **base** (per-nucleotide scores from *any* foundation model), **meta** (adapts them with conservation, chromatin, RNA-seq junctions, RBP binding), and **agentic**. The third is the point: splicing is context-dependent and its evidence is incomplete (ENCODE eCLIP covers ~150 RBPs against the ~1,500 in the human genome), so the agent reaches across variant databases, tissue/tumor RNA-seq and the literature not only to check a predicted site but to find evidence that would support one. · [docs](https://pleiadian53.github.io/agentic-spliceai/) · [DOI](https://doi.org/10.5281/zenodo.21696681) |
| **[meta-spliceai](https://github.com/pleiadian53/meta-spliceai)** | The foundation-adaptor meta-learning predecessor. |
| **nmdiff** *(private)* | Self-supervised quantification of nonsense-mediated decay efficiency per transcript. No labeled dataset exists at scale, so the *labeling rule itself* becomes an interpretable parameter vector, selected by whether its labels are predictable from a disjoint view: expression labels, structure predicts. |

### Generative & Self-Supervised Modeling &nbsp;·&nbsp; active

Novel methods, developed modality-agnostically and aimed at computational biology broadly (gene
expression, perturbation response, in-silico experimentation), not only at the RNA work above.

| | |
|---|---|
| **[ssl-lab](https://github.com/pleiadian53/ssl-lab)** *(active)* | Generating biological data that can be trusted like measured data. Flagship: Perturb-seq, generating perturbed cell populations for gene combinations never measured. JEPA made generative, plus perturbations as *action operators* on the latent state for world models such as digital phenotyping. Two applied studies: [perturbation response](https://github.com/pleiadian53/ssl-lab/tree/main/examples/perturbation_response), where simple arithmetic is still the hardest baseline to beat, and [ECG rhythm](https://github.com/pleiadian53/ssl-lab/tree/main/examples/ecg_rhythm), where learning from unlabeled recordings pays off most when labeled patients are scarce. · [docs](https://pleiadian53.github.io/ssl-lab/) |
| **[tabular-icl-lab](https://github.com/pleiadian53/tabular-icl-lab)** *(early stage)* | Tabular foundation models and in-context learning (TabPFN) for computational biology: tuning-free references for small biological data. First question: can an in-context learner predict the genetic interaction additivity misses? |
| **[genai-lab](https://github.com/pleiadian53/genai-lab)** | Generative AI for computational biology: VAEs, diffusion, DiT, flow matching, foundation-model adaptation. Flagship: Perturb-seq perturbation response with uncertainty quantification. · [docs](https://pleiadian53.github.io/genai-lab/) |
| **[GRL](https://github.com/pleiadian53/GRL)** | Generalized reinforcement learning; actions as *operators* on state space, not discrete symbols. The origin of the action-operator idea that ssl-lab and protein-ml-lab carry forward. · [docs](https://pleiadian53.github.io/GRL/) · [arXiv:2208.04822](https://arxiv.org/abs/2208.04822) |
| **[causal-bio-lab](https://github.com/pleiadian53/causal-bio-lab)** | Causal inference, discovery, and representation learning for drug discovery and target ID. |

### Agentic Systems

| | |
|---|---|
| **[agentic-ai-lab](https://github.com/pleiadian53/agentic-ai-lab)** | Where **Nexus** was built, a multi-agent research system, before being refactored into agentic-spliceai. |
| **openclaw-py** *(private)* | A typed Python SDK for an agent OS, and the use cases that earned it: scheduled research digests, per-topic agent routing, pre-flight migration checks, and semantic memory *measured* rather than trusted. |
| **[llm-lab](https://github.com/pleiadian53/llm-lab)** | Pre-training and post-training building blocks (SFT, DPO, RLHF, alignment) for computational biology. |

### Clinical & Health Data

| | |
|---|---|
| **[ehr-sequencing](https://github.com/pleiadian53/ehr-sequencing)** | Health records as a language: codes as tokens, patient histories as sequences. BEHRT, transformers, recurrent baselines for disease progression and temporal phenotyping. · [docs](https://pleiadian53.github.io/ehr-sequencing/) |
| **[loinc-predictor](https://github.com/pleiadian53/loinc-predictor)** | Three-stage retrieval-and-ranking for LOINC code prediction and reliability assessment. |
| **[cf-ensemble](https://github.com/pleiadian53/cf-ensemble)** | Ensemble learning through latent-factor collaborative filtering, for disease risk modeling and phenotyping. · [docs](https://pleiadian53.github.io/cf-ensemble/) |

### Other Projects &nbsp;·&nbsp; incubating

| | |
|---|---|
| **[pgm-lab](https://github.com/pleiadian53/pgm-lab)** | Probabilistic graphical models: a reusable library of PGM building blocks plus research into novel methods, aimed at computational biology *and* physics. |
| **[protein-ml-lab](https://github.com/pleiadian53/protein-ml-lab)** *(early stage)* | The protein-ML stack: protein language models (ESM), structure prediction in the AlphaFold lineage, generative design (RFdiffusion, ProteinMPNN, Chroma). Its SE(3) symmetries are where action-operator theory is developed against a case with a known answer. |

Earlier work: [probability-lab](https://github.com/pleiadian53/probability-lab),
[biographlab](https://github.com/pleiadian53/biographlab), [combio-lab](https://github.com/pleiadian53/combio-lab),
[pytorch-lab](https://github.com/pleiadian53/pytorch-lab), and more on the profile.

---

<sub>If you use Agentic-SpliceAI, please cite it:
<a href="https://doi.org/10.5281/zenodo.21696681">10.5281/zenodo.21696681</a>.
Full publication list on <a href="https://scholar.google.com/citations?user=EE3r5rgAAAAJ">Google Scholar</a>.</sub>
