# Awesome bio foundation models

A collection of large-scale pretrained models built specifically for biological data.

## DNA and genome language models

- [AgroNT](https://huggingface.co/InstaDeepAI/agro-nucleotide-transformer-1b): nucleotide transformer trained on edible plant genomes
- [Caduceus](https://github.com/kuleshov-group/caduceus): bi-directional, reverse-complement-equivariant long-range DNA model
- [Carbon](https://github.com/huggingface/carbon): causal genomic language models trained on DNA and RNA sequences for sequence generation, zero-shot variant effect prediction, and fine-tuning
- [DNABERT](https://github.com/jerryji1993/DNABERT): first BERT-style pretrained model of the human genome
- [DNABERT-2](https://github.com/MAGICS-LAB/DNABERT_2): efficient multi-species genome model with byte-pair tokenization
- [DNABERT-S](https://github.com/MAGICS-LAB/DNABERT_S): species-aware embeddings for genome discrimination
- [Evo](https://github.com/evo-design/evo): genome-scale generative model spanning molecular to genome scale
- [Evo 2](https://github.com/ArcInstitute/evo2): genome modeling and design across all domains of life
- [GENA-LM](https://github.com/AIRI-Institute/GENA_LM): open-source foundation models trained on human genome sequences using byte-pair encoding
- [GENERator](https://github.com/GenerTeam/GENERator): long-context generative genomic foundation model trained on RefSeq DNA sequences for sequence generation and understanding
- [Genos](https://github.com/BGI-HangzhouAI/Genos): human genome foundation model in 1.2B and 10B parameter versions with up to 1 million base pairs of context
- [GenSLMs](https://github.com/ramanathanlab/genslm): genome-scale language models trained on microbial genomes
- [gLM2](https://github.com/TattaBio/gLM2): mixed-modality genomic language model over the OMG corpus
- [GPN](https://github.com/songlab-cal/gpn): genomic pretrained network, including the multiple-alignment GPN-MSA variant
- [GROVER](https://huggingface.co/PoetschLab/GROVER): DNA language model learning sequence context in the human genome
- [HyenaDNA](https://github.com/HazyResearch/hyena-dna): long-range genomic sequence modeling at single-nucleotide resolution
- [JEPA-DNA](https://github.com/NVIDIA-BioNeMo/JEPA-DNA): continual pretraining that adds a joint-embedding predictive objective to genomic language models (DNABERT-2, NTv3, HyenaDNA), with released checkpoints
- [megaDNA](https://github.com/lingxusb/megaDNA): long-context generative model of bacteriophage genomes
- [Nucleotide Transformer](https://github.com/instadeepai/nucleotide-transformer): multi-species foundation models for genomics

## Regulatory genome models

- [AlphaGenome](https://github.com/google-deepmind/alphagenome): multi-modal regulatory prediction across megabase contexts
- [Borzoi](https://github.com/calico/borzoi): RNA-seq coverage prediction from sequence
- [Enformer](https://github.com/google-deepmind/deepmind-research/tree/master/enformer): long-range transformer for gene expression prediction
- [Sei](https://github.com/FunctionLab/sei-framework): genome-wide model of regulatory sequence activity classes

## Single-cell transcriptome models

- [BMFM-RNA](https://github.com/BiomedSciAI/biomed-multi-omic): IBM single-cell transcriptomic foundation models pretrained with whole-cell expression decoding, with an open training framework
- [Cell2Sentence](https://github.com/vandijklab/cell2sentence): converts single-cell transcriptomes into ranked gene-name sentences for analysis with large language models
- [CellPLM](https://github.com/OmicsML/CellPLM): pretrained cell language model that treats cells as tokens
- [CellWorld](https://github.com/UoM-HealthAI/CellWorld): joint-embedding predictive pretraining for spatial transcriptomics, pretrained on 46 million human cells
- [GeneCompass](https://github.com/xCompass-AI/GeneCompass): knowledge-informed cross-species foundation model pretrained on over 100 million single-cell transcriptomes
- [Geneformer](https://huggingface.co/ctheodoris/Geneformer): transfer-learning model pretrained on ~30 million single-cell transcriptomes
- [Nicheformer](https://github.com/theislab/nicheformer): foundation model spanning dissociated and spatial single-cell data
- [scBERT](https://github.com/TencentAILabHealthcare/scBERT): pretrained model for cell type annotation
- [sCellTransformer](https://huggingface.co/InstaDeepAI/sCellTransformer): long-range model for zero-shot gene expression and cell type prediction in single-cell and spatial transcriptomics
- [scFoundation](https://github.com/biomap-research/scFoundation): large-scale model over the full transcriptome
- [scGPT](https://github.com/bowang-lab/scGPT): generative pretrained model for single-cell multi-omics
- [SCimilarity](https://github.com/Genentech/scimilarity): single-cell foundation model for cell annotation and similarity search
- [scLong](https://github.com/BaiDing1234/scLong): billion-parameter model pretrained on 48 million cells with self-attention across all ~28,000 human genes
- [scMulan](https://github.com/SuperBianC/scMulan): multitask generative model of cell language
- [scPRINT](https://github.com/cantinilab/scPRINT): pretrained model for gene network inference and denoising
- [scPRINT-2](https://github.com/cantinilab/scPRINT-2): single-cell RNA-seq foundation model pretrained on over 350 million cells from 16 species for denoising, embedding, and label prediction
- [Stack](https://github.com/ArcInstitute/stack): single-cell foundation model enabling in-context learning over cell-by-gene matrix chunks
- [STATE](https://github.com/ArcInstitute/state): model of cellular perturbation response
- [SToFM](https://github.com/PharMolix/SToFM): multi-scale spatial transcriptomics foundation model pretrained on about 88 million cells from roughly 2,000 slices across six technologies
- [Tahoe-x1](https://github.com/tahoebio/tahoe-x1): single-cell foundation model up to 3B parameters pretrained on 266 million transcriptomes for perturbation prediction and cellular representation
- [UCE](https://github.com/snap-stanford/UCE): universal cell embeddings across species without cell-type labels

## Single-cell epigenome and chromatin models

- [Atacformer](https://doi.org/10.1101/2025.11.03.685753): transformer foundation model pretrained on 1.2 million scATAC-seq cells using genomic interval tokens
- [ChromFound](https://github.com/SAIS-LifeScience/ChromFound): genome-wide foundation model for single-cell chromatin accessibility
- [EpiAgent](https://github.com/xy-chen16/EpiAgent): foundation model for single-cell epigenomics
- [EpiFoundation](https://github.com/UCSC-VLAA/EpiFoundation): foundation model for single-cell ATAC-seq
- [geniml](https://github.com/databio/geniml): machine learning toolkit for genomic intervals, including region embeddings and tokenizers
- [HiCFoundation](https://github.com/Noble-Lab/HiCFoundation): foundation model pretrained on 118 million Hi-C contact submatrices for 3D chromatin architecture and single-cell analysis
- [scBasset](https://github.com/calico/scBasset): sequence-based model of single-cell accessibility

## RNA models

- [CodonFM](https://github.com/NVIDIA-BioNeMo/CodonFM): codon-level mRNA encoder family (80M to 5B parameters) pretrained on over 130 million protein-coding sequences from over 22,000 species
- [EVA](https://github.com/GENTEL-lab/EVA): long-context generative RNA foundation model pretrained on 114 million full-length RNA sequences for RNA design
- [Orthrus](https://github.com/bowang-lab/Orthrus): contrastive mature RNA model for functional property prediction
- [RhoFold](https://github.com/ml4bio/RhoFold): language-model-based RNA 3D structure prediction
- [RIBOSPAN](https://github.com/GAIR-NLP/RIBOSPAN-FM): 1.6B-parameter long-context RNA foundation model natively pretrained on full transcripts up to 10,240 nt
- [RiNALMo](https://github.com/lbcb-sci/RiNALMo): large RNA language model generalizing across structural tasks
- [RNAErnie](https://github.com/CatIIIIIIII/RNAErnie): motif-aware multi-purpose RNA language model
- [RNA-FM](https://github.com/ml4bio/RNA-FM): foundation model trained on non-coding RNA sequences
- [SpliceBERT](https://github.com/chenkenbio/SpliceBERT): language model pretrained on vertebrate primary RNA sequences for RNA splicing analysis
- [structRFM](https://github.com/heqin-zhu/structRFM): structure-guided RNA foundation model pretrained on 21 million RNA sequence-structure pairs
- [UTR-LM](https://github.com/a96123155/UTR-LM): language model of 5' UTRs for translation prediction

## Protein language models

- [AbLang](https://github.com/oxpig/AbLang): antibody language model pretrained on antibody sequences for sequence restoration and representation learning
- [AMPLIFY](https://github.com/chandar-lab/AMPLIFY): protein language models pretrained on diverse protein sequence databases for representation learning and property prediction
- [Ankh](https://github.com/agemagician/Ankh): optimized general-purpose protein language model
- [DPLM](https://github.com/bytedance/dplm): family of diffusion protein language models (DPLM, DPLM-2) for protein sequence and structure generation and representation learning
- [ESM](https://github.com/facebookresearch/esm): ESM-1b, ESM-2, and ESMFold protein language models
- [ESM3 / ESM C](https://github.com/evolutionaryscale/esm): multimodal generative protein models over sequence, structure, and function
- [IgLM](https://github.com/Graylab/IgLM): generative language model pretrained on antibody sequences for conditionally generating and infilling antibody sequence libraries
- [ProGen](https://github.com/salesforce/progen): generative protein language models for controllable design
- [ProstT5](https://github.com/mheinzinger/ProstT5): bilingual language model translating between protein sequence and structure
- [ProtGPT2](https://huggingface.co/nferruz/ProtGPT2): autoregressive model generating de novo protein sequences
- [ProTrek](https://github.com/westlake-repl/ProTrek): tri-modal protein language model aligning protein sequence, structure, and text representations
- [ProtTrans](https://github.com/agemagician/ProtTrans): transformer models trained on large protein corpora
- [Proust](https://github.com/Furkan9015/proust-inference): causal protein language model pretrained on about 167 million UniRef50 and specialized database sequences for zero-shot fitness estimation
- [RITA](https://github.com/lightonai/RITA): family of autoregressive protein language models pretrained on UniRef100 for protein sequence generation and representation learning
- [SaProt](https://github.com/westlake-repl/SaProt): structure-aware protein language model
- [Tranception](https://github.com/OATML-Markslab/Tranception): autoregressive protein language model with inference-time retrieval for protein fitness prediction
- [xTrimoPGLM](https://github.com/biomap-research/xTrimoPGLM): unified 100B-scale protein language model family for protein understanding and design

## Protein structure and design models

- [AlphaFold](https://github.com/google-deepmind/alphafold): highly accurate protein structure prediction
- [AlphaFold 3](https://github.com/google-deepmind/alphafold3): joint structure prediction for proteins, nucleic acids, and ligands
- [BioEmu](https://github.com/microsoft/bioemu): generative model that samples protein equilibrium structure ensembles from sequence
- [Boltz](https://github.com/jwohlwend/boltz): open biomolecular structure prediction model
- [Chai-1](https://github.com/chaidiscovery/chai-lab): multimodal model for molecular structure prediction
- [EvoDiff](https://github.com/microsoft/evodiff): generative protein diffusion model for sequence generation and design
- [OpenFold](https://github.com/aqlaboratory/openfold): trainable open-source reimplementation of AlphaFold 2
- [ProteinMPNN](https://github.com/dauparas/ProteinMPNN): deep learning based protein sequence design
- [RFdiffusion](https://github.com/RosettaCommons/RFdiffusion): diffusion model for de novo protein design
- [RoseTTAFold All-Atom](https://github.com/baker-laboratory/RoseTTAFold-All-Atom): all-atom structure prediction for biomolecular assemblies

## Pathology and imaging models

- [BioCLIP](https://github.com/Imageomics/bioclip): vision-language foundation model for organismal biology pretrained on TreeOfLife-10M for fine-grained taxonomic classification
- [BiomedCLIP](https://huggingface.co/microsoft/BiomedCLIP-PubMedBERT_256-vit_base_patch16_224): vision-language foundation model pretrained on 15 million biomedical figure-caption pairs for cross-modal retrieval and classification
- [BiomedParse](https://github.com/microsoft/BiomedParse): biomedical foundation model for joint segmentation, detection, and recognition across nine imaging modalities
- [CHIEF](https://github.com/hms-dbmi/CHIEF): clinical histopathology foundation model for cancer evaluation and prognosis
- [CONCH](https://github.com/mahmoodlab/CONCH): vision-language foundation model for computational pathology
- [H-optimus-0](https://huggingface.co/bioptimus/H-optimus-0): open foundation model for pathology image representation
- [Hibou](https://github.com/histai/hibou): vision transformer foundation models pretrained on over 1 million histology whole-slide images for computational pathology
- [OpenPhenom](https://huggingface.co/recursionpharma/OpenPhenom): channel-agnostic masked autoencoder (ViT-S/16) that embeds multi-channel Cell Painting microscopy images
- [Phikon](https://huggingface.co/owkin/phikon): open foundation model for histology representation based on ViT-B/16 pretrained on 40 million human histopathology tiles
- [Phikon-v2](https://huggingface.co/owkin/phikon-v2): vision transformer foundation model pretrained on 450M pan-cancer histology images for biomarker prediction and computational pathology
- [PLIP](https://github.com/PathologyFoundation/plip): vision-language foundation model pretrained on pathology image-text pairs for zero-shot classification and image-text retrieval
- [Prov-GigaPath](https://github.com/prov-gigapath/prov-gigapath): whole-slide foundation model for digital pathology
- [TITAN](https://github.com/mahmoodlab/TITAN): multimodal whole-slide foundation model for pathology
- [UNI](https://github.com/mahmoodlab/UNI): general-purpose pathology image encoder
- [Virchow](https://huggingface.co/paige-ai/Virchow): large pathology foundation model

## Biomedical text and knowledge models

- [BioBERT](https://github.com/dmis-lab/biobert): domain-specific language model pretrained on PubMed biomedical literature
- [BioGPT](https://github.com/microsoft/BioGPT): generative pretrained transformer for biomedical text
- [BioLinkBERT](https://github.com/michiyasunaga/LinkBERT): biomedical language model pretrained on PubMed abstracts and their citation links for text mining and question answering
- [BioMedLM](https://huggingface.co/stanford-crfm/BioMedLM): 2.7B parameter GPT-style model pretrained on PubMed abstracts and full-text papers
- [PubMedBERT](https://huggingface.co/microsoft/BiomedNLP-PubMedBERT-base-uncased-abstract-fulltext): domain-specific language model pretrained from scratch on PubMed abstracts and full-text articles
- [TxGNN](https://github.com/mims-harvard/TxGNN): zero-shot drug repurposing over a medical knowledge graph

## Benchmarks and evaluation

- [BEND](https://github.com/frederikkemarin/BEND): benchmark of DNA language models on realistic genomic tasks
- [DART-Eval](https://github.com/kundajelab/DART-Eval): benchmark of DNA models on regulatory sequence tasks
- [Genomic Benchmarks](https://github.com/ML-Bioinfo-CEITEC/genomic_benchmarks): datasets and baselines for genomic sequence classification
- [Open Problems](https://github.com/openproblems-bio/openproblems): living benchmarks for single-cell analysis tasks
- [ProteinGym](https://github.com/OATML-Markslab/ProteinGym): large-scale benchmark of protein fitness prediction and design
- [scEval](https://github.com/HelloWorldLTY/scEval): evaluation framework for single-cell foundation models

## Frameworks and model hubs

- [AIDO](https://github.com/genbio-ai/AIDO): modular system of foundation models across biological modalities
- [gReLU](https://github.com/Genentech/gReLU): framework for training, interpreting, and designing with sequence models
- [helical](https://github.com/helicalAI/helical): unified API for running bio foundation models
- [Kipoi](https://github.com/kipoi/kipoi): model zoo and standardized API for genomics models
- [scvi-tools](https://github.com/scverse/scvi-tools): probabilistic models and infrastructure for single-cell omics

## Reviews

- [Foundation models in bioinformatics](https://doi.org/10.1093/nsr/nwaf028)
- [Progress and opportunities of foundation models in bioinformatics](https://doi.org/10.1093/bib/bbae548)
- [Genomic language models: opportunities and challenges](https://doi.org/10.1016/j.tig.2024.11.013)
- [A comprehensive survey of genome language models in bioinformatics](https://doi.org/10.1093/bib/bbaf724)
- [The DNA dialect: a comprehensive guide to pretrained genomic language models](https://doi.org/10.1038/s44320-025-00184-4)
- [Benchmarking DNA foundation models for genomic and genetic tasks](https://doi.org/10.1038/s41467-025-65823-8)
- [Single-cell foundation models: bringing artificial intelligence into cell biology](https://doi.org/10.1038/s12276-025-01547-5)
- [A survey on foundation language models for single-cell biology](https://doi.org/10.18653/v1/2025.acl-long.26)
