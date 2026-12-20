#!/usr/bin/env nextflow
/*
 * fm-ancestry-bias: Nextflow (DSL2) wrapper around the numbered analysis scripts.
 *
 * The scripts read and write fixed paths inside the repository (data/processed, results/...),
 * so every task runs from params.repo and Nextflow tracks progress with small "*.done" files.
 * Each script is also staged as an input, so editing a script makes -resume re-run that step
 * and everything downstream of it.
 *
 *   nextflow run main.nf -profile neuron -resume                 # full pipeline on Neuron (SLURM)
 *   nextflow run main.nf -profile neuron -resume --skip_data     # start from data/processed/*_qc.h5ad
 *   nextflow run main.nf -profile local -stub                    # dry run: checks the workflow only
 */
nextflow.enable.dsl = 2

def S(name) { file("${params.repo}/scripts/${name}", checkIfExists: true) }

// A task runs from the repository, then leaves a marker file in its own work directory.
def inRepo(String cmd, String done) {
    """
    WD=\$PWD
    cd ${params.repo}
    ${cmd}
    touch \$WD/${done}
    """
}

/* ---------------------------------------------------------------- data ---------------- */

process DATA_RANDOLPH {
    tag 'randolph'; label 'cpu_big'; conda "${params.envs}/fm-R"
    input:  path(s1); path(s2)
    output: path('randolph_data.done')
    script:
    inRepo("""
    Rscript scripts/${s1}
    conda run -p ${params.envs}/fm-core python scripts/${s2}
    """, 'randolph_data.done')
    stub: "touch randolph_data.done"
}

process DATA_PROSTATE {
    tag 'prostate'; label 'cpu_big'; conda "${params.envs}/fm-core"
    input:  path(s1); path(s2)
    output: path('prostate_data.done')
    script:
    inRepo("""
    python scripts/${s1}
    python scripts/${s2}
    """, 'prostate_data.done')
    stub: "touch prostate_data.done"
}

process QC {
    label 'cpu_big'; conda "${params.envs}/fm-core"
    input:  path(prev); path(s20); path(s21); path(s22); path(s23)
    output: path('qc.done')
    script:
    inRepo("""
    python scripts/${s20}
    python scripts/${s21}
    python scripts/${s22}
    python scripts/${s23}
    """, 'qc.done')
    stub: "touch qc.done"
}

process LABELS {
    label 'cpu_huge'; conda "${params.envs}/fm-core"
    input:  path(prev); path(s30); path(s31); path(s32)
    output: path('labels.done')
    script:
    inRepo("""
    python scripts/${s30} randolph data/processed/randolph_qc.h5ad batch
    python scripts/${s30} prostate data/processed/prostate_qc.h5ad subject_id
    python scripts/${s31}
    python scripts/${s32}
    """, 'labels.done')
    stub: "touch labels.done"
}

/* ---------------------------------------------------------------- baselines and embeddings */

process CELLTYPIST {
    label 'cpu_big'; conda "${params.envs}/fm-core"
    input:  path(prev); path(s)
    output: path('celltypist.done')
    script: inRepo("python scripts/${s}", 'celltypist.done')
    stub:   "touch celltypist.done"
}

process EMBED_SCVI {
    tag "$ds"; label 'gpu'; conda "${params.envs}/fm-scvi"
    input:  path(prev); path(s); val(ds)
    output: path("scvi_${ds}.done")
    script: inRepo("python scripts/${s} --dataset ${ds} --seed ${params.seed}", "scvi_${ds}.done")
    stub:   "touch scvi_${ds}.done"
}

process EMBED_GENEFORMER {
    tag "$ds"; label 'gpu_long'; conda "${params.envs}/fm-scf"
    input:  path(prev); path(s); val(ds)
    output: path("geneformer_${ds}.done")
    script: inRepo("python scripts/${s} --dataset ${ds} --model ${params.geneformer_model}", "geneformer_${ds}.done")
    stub:   "touch geneformer_${ds}.done"
}

process UCE_FILES {
    label 'cpu_small'; conda "${params.envs}/fm-uce"
    input:  path(s)
    output: path('uce_files.done')
    script: inRepo("python scripts/${s}", 'uce_files.done')
    stub:   "touch uce_files.done"
}

process EMBED_UCE {
    tag "$ds"; label 'gpu_long'; conda "${params.envs}/fm-uce"
    input:  path(prev); path(files); path(s); val(ds)
    output: path("uce_${ds}.done")
    script:
    inRepo("""
    python scripts/${s} --stage prep --dataset ${ds} --nlayers ${params.uce_layers} --seed ${params.seed}
    python scripts/${s} --stage run  --dataset ${ds} --nlayers ${params.uce_layers} --seed ${params.seed}
    """, "uce_${ds}.done")
    stub: "touch uce_${ds}.done"
}

process EMBED_SCGPT {
    tag "${ds}_${model}"; label 'gpu'; conda "${params.envs}/fm-scgpt"
    input:  path(prev); path(s); tuple val(ds), val(model)
    output: path("scgpt_${ds}_${model}.done")
    script: inRepo("python scripts/${s} --dataset ${ds} --model ${model} --seed ${params.seed}", "scgpt_${ds}_${model}.done")
    stub:   "touch scgpt_${ds}_${model}.done"
}

process EMBED_SCFOUNDATION {
    tag "$ds"; label 'gpu_long'; conda "${params.envs}/fm-scf"
    input:  path(prev); path(s); val(ds)
    output: path("scfoundation_${ds}.done")
    script: inRepo("python scripts/${s} --dataset ${ds}", "scfoundation_${ds}.done")
    stub:   "touch scfoundation_${ds}.done"
}

/* ---------------------------------------------------------------- annotation and statistics */

process KNN {
    tag "${ds}_${cells}_${seeds}"; label 'cpu_big'; conda "${params.envs}/fm-core"
    input:  path(prev); path(s); tuple val(ds), val(cells), val(seeds)
    output: path("knn_${ds}_${cells}_${seeds.replace(',', '-')}.done")
    script:
    inRepo("""
    export OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=8 MKL_NUM_THREADS=8
    python scripts/${s} --dataset ${ds} --cells ${cells} --seeds ${seeds}
    """, "knn_${ds}_${cells}_${seeds.replace(',', '-')}.done")
    stub: "touch knn_${ds}_${cells}_${seeds.replace(',', '-')}.done"
}

process STATS {
    label 'cpu_big'; conda "${params.envs}/fm-core"
    input:  path(prev); path(s70); path(s80); path(s81)
    output: path('stats.done')
    script:
    inRepo("""
    python scripts/${s70}
    python scripts/${s80}
    python scripts/${s81}
    """, 'stats.done')
    stub: "touch stats.done"
}

process NK_FOLLOWUP {
    label 'cpu_big'; conda "${params.envs}/fm-core"
    input:  path(prev); path(s82); path(s82b); path(s83)
    output: path('nk.done')
    script:
    inRepo("""
    python scripts/${s82}
    conda run -p ${params.envs}/fm-R Rscript scripts/${s82b}
    python scripts/${s83}
    """, 'nk.done')
    stub: "touch nk.done"
}

process SENSITIVITY {
    label 'cpu_big'; conda "${params.envs}/fm-core"
    input:  path(prev); path(s)
    output: path('sensitivity.done')
    script: inRepo("python scripts/${s}", 'sensitivity.done')
    stub:   "touch sensitivity.done"
}

/* ---------------------------------------------------------------- H2 fine-tuning */

process H2_SPLITS {
    label 'cpu_small'; conda "${params.envs}/fm-core"
    input:  path(prev); path(s)
    output: path('h2_splits.done')
    script: inRepo("python scripts/${s}", 'h2_splits.done')
    stub:   "touch h2_splits.done"
}

process FINETUNE_GENEFORMER {
    tag "${regime}_s${seed}"; label 'gpu_long'; conda "${params.envs}/fm-scf"
    input:  path(prev); path(s); tuple val(regime), val(seed)
    output: path("ft_gf_${regime}_${seed}.done")
    script: inRepo("python scripts/${s} --regime ${regime} --seed ${seed} --lr ${params.ft_lr}", "ft_gf_${regime}_${seed}.done")
    stub:   "touch ft_gf_${regime}_${seed}.done"
}

process FINETUNE_SCGPT {
    tag "${regime}_s${seed}"; label 'gpu_long'; conda "${params.envs}/fm-scgpt"
    input:  path(prev); path(s); tuple val(regime), val(seed)
    output: path("ft_scgpt_${regime}_${seed}.done")
    script: inRepo("python scripts/${s} --regime ${regime} --seed ${seed} --lr ${params.ft_lr}", "ft_scgpt_${regime}_${seed}.done")
    stub:   "touch ft_scgpt_${regime}_${seed}.done"
}

process H2_ANALYSIS {
    label 'cpu_small'; conda "${params.envs}/fm-core"
    input:  path(prev); path(s)
    output: path('h2.done')
    script: inRepo("python scripts/${s}", 'h2.done')
    stub:   "touch h2.done"
}

process FIGURES {
    label 'cpu_small'; conda "${params.envs}/fm-core"
    input:  path(prev); path(s)
    output: path('figures.done')
    script: inRepo("python scripts/${s}", 'figures.done')
    stub:   "touch figures.done"
}

/* ---------------------------------------------------------------- workflow */

workflow {
    datasets = Channel.fromList(params.datasets)

    // 1. Data and QC (skip with --skip_data when data/processed/*_qc.h5ad already exist)
    if (params.skip_data) {
        qc = Channel.value(file("${params.repo}/README.md"))
    } else {
        rd = DATA_RANDOLPH(S('11_randolph_inspect.R'), S('12_randolph_build.py'))
        pd = DATA_PROSTATE(S('13_prostate_check.py'), S('14_prostate_build.py'))
        qc = QC(rd.mix(pd).collect(), S('20_qc.py'), S('21_qc_diagnostics.py'),
                S('22_prostate_batch_check.py'), S('23_qc_finalise.py'))
    }

    // 2. Reference labels and donor splits
    labels = LABELS(qc, S('30_labels.py'), S('31_labels_finalise.py'), S('32_split.py'))

    // 3. Baseline classifier and embeddings (one task per dataset and model)
    ct    = CELLTYPIST(labels, S('41_celltypist_all.py'))
    scvi  = EMBED_SCVI(labels, S('52_embed_scvi.py'), datasets)
    gf    = EMBED_GENEFORMER(labels, S('50_embed_geneformer.py'), datasets)
    uce   = EMBED_UCE(labels, UCE_FILES(S('51a_fetch_uce_files.py')), S('51_embed_uce.py'), datasets)
    scgpt = EMBED_SCGPT(labels, S('53_embed_scgpt.py'), datasets.combine(Channel.fromList(params.scgpt_models)))
    scf   = EMBED_SCFOUNDATION(labels, S('54_embed_scfoundation.py'), datasets)
    embeddings = scvi.mix(gf, uce, scgpt, scf).collect()

    // 4. kNN annotation: primary seed, sensitivity seeds, and infected cells (Randolph only)
    knn_jobs = Channel.fromList(params.datasets)
        .flatMap { ds ->
            def jobs = [[ds, 'primary', params.seed.toString()],
                        [ds, 'primary', params.sens_seeds]]
            if (ds == 'randolph') jobs << [ds, 'flu', params.seed.toString()]
            jobs
        }
    knn = KNN(embeddings, S('60_knn_annotate.py'), knn_jobs).collect()

    // 5. Metrics, H1/H1b/H3/H4 statistics, NK/CD8 follow-up, sensitivity analyses
    stats = STATS(knn.mix(ct).collect(), S('70_metrics.py'), S('80_stats.py'), S('81_h4_mixing.py'))
    nk    = NK_FOLLOWUP(stats, S('82_nk_followup.py'), S('82b_nk_deseq2.R'), S('83_reannotate_nk_cd8.py'))
    sens  = SENSITIVITY(stats, S('84_sensitivity.py'))
    done  = stats.mix(nk, sens)

    // 6. H2 fine-tuning (skip with --skip_h2)
    if (!params.skip_h2) {
        h2s   = H2_SPLITS(labels, S('90_h2_splits.py'))
        grid  = Channel.fromList(params.regimes).combine(Channel.fromList(params.ft_seeds))
        ftgf  = FINETUNE_GENEFORMER(h2s, S('91_finetune_geneformer.py'), grid)
        ftsg  = FINETUNE_SCGPT(h2s, S('92_finetune_scgpt.py'), grid)
        h2    = H2_ANALYSIS(ftgf.mix(ftsg).collect(), S('93_h2_analysis.py'))
        done  = done.mix(h2)
    }

    // 7. Figures 1-5
    FIGURES(done.collect(), S('95_figures.py'))
}
