# CHANGES · 副agent脚本变更登记

## 规则(2026-12-10 用户指示)
- 副agent拥有与主会话同级的**脚本写权限**
- 所有**新建或修改**的脚本一律放在本目录(research_work\), 并在下方登记:
  日期 | 文件 | 新建/修改 | 改了什么 | 为什么
- <local-runtime>\ 工作层与 <local-archive>\ 归档层为**主会话
  管辖**, 副agent只读不写(需要改动时: 复制到本目录改, 并登记)
- 主会话可随时读取本目录审查; 未登记的变更视为未授权

## 登记簿

| 日期 | 文件 | 新建/修改 | 改了什么 | 为什么 |
|---|---|---|---|---|
| 2026-12-10 | gpl8798_symdelta_v3.py | 新建 | 流式解析 GPL8798_family.soft.gz 内嵌 GENE_SYMBOL→GSE47755 符号级 delta(TOL-STA/TOL-CR/STA-CR 三对,多探针同符号取均值)→跨队列矩阵 v3(8轴全 pairwise) | 主会话裁决书裁决 B1-4; 纠正原 t2v3_matrix2.py 用错分桶路径 GPL87nnn 导致 47755 轴缺失; 全部只读输入,产物写 results\,不覆盖 C 盘原件 |
| 2026-12-10 | gpl8798_symdelta_v4.py | 新建 | 方向口径修正:cohort_expand 约定键"A\|B"=A−B,v3 轴名全反号;v4 对 47755 三轴/GSE22229 TOL-SI/GSE28842 取负,HV-SI 用正确键 HV\|SI,217762/224445 不动;delta JSON 存修正值+source_pair/negated;重算 cross_cohort_matrix_v4.json | 主会话裁决包 B4-v4 修正单;v3 产物保留不删;含生物学锚点验收(BANK1/MS4A1/IGH@ 应正) |
| 2026-12-10 | gse173879_baseline.py | 新建 | 从 RAW.tar 读 6 样本(3 veh+3 Nav)10x 矩阵,算数值形态五件套;按每细胞 CP10k→log1p→组内均值造 3 行基线 CSV(OIS_3p_veh/OIS_5p_veh/DDIS_veh) | 裁决包 A3 批准下 RAW + A 书面规格基线构造;产物写 results\senolytic\,不调 API 不读 key |
| 2026-12-10 | senolytic_predict.py | 新建 | 包装 oc_wire_upload 模块:补 dose_uM 字段(CLI 不支持)+只用 key2/key3(跳 key1 已烧尽);5 发核心预测(OIS_3p×nav/DQ/fisetin + 5p×nav + DDIS×nav),hours=72/top_k=1324 | 裁决包 A 书面规格;只存预测原档不判读;结果写 results\senolytic\ |
| 2026-12-10 | gse276742_recon.py | 新建 | E1 侦察:读 final_total_cell.h5ad 的 obs 全部列+分类列计数/X dtype 与数值范围/layers/uns/obsm,出 JSON;不做分解 | 裁决包 E1;anndata 0.14.0 已装;只读 h5ad |
| 2026-12-11 | gse173879_v2_truth_baseline.py | 新建 | 从 RAW.tar 重建 v2 基线CSV(基因列=features.tsv第1列Ensembl ID→双映射);生成3对真值delta(Nav−veh,log1p-CP10k)存truth_*.json;本地统计新旧表达覆盖度(不调API) | 裁决包一:符号映射丢失29,839,改用Ensembl ID;裁决包三:真值delta供计分 |
| 2026-12-11 | senolytic_predict_v2.py | 新建 | v2五发预测(Ensembl基线,key2/3,hours72/top1324)存v2\;每发算Spearman(旧delta,新delta)+n按symbol对齐 | 裁决包一:新旧对拍判定映射丢失是否伤预测;只算不判 |
| 2026-12-11 | senolytic_score.py | 新建 | 读truth_*.json与新旧pred top lists,每发算Spearman(预测delta,真值delta)+n;附衰老标志(CDKN2A/CDKN1A/SASP)与BCL2家族锚符号;输出score_senolytic.json | 裁决包三:senolytic计分规格;只算不判,阈值/结论主会话下 |
| 2026-12-11 | gse276742_recon_v2.py / gse276742_cat_read.py | 新建 | 侦察5GB final_total.h5ad(superblock自洽,h5py可开):88,940细胞×21,799基因,CSR float32;obs 58列含细胞类型/分组;分类列codes+categories正确解码出celltype/group/Group/Donor等计数 | 裁决包二第②路:5GB文件健康,拿到带标签资产;只侦察不分解 |
| 2026-12-11 | decompose_gse276742.py | 新建 | E2两水平分解(照decompose_gse224445公式):排斥轴PostOP-BPR vs PostOP-Non(comp_pct=49.0%)+次轴Non组PreOP−PostOP(11.2%);celltype_1主/0复核;logcounts;每类型n列全;输出decomposition_postop/prepost.json | 裁决包E2语义确认;只算不判 |
| 2026-12-11 | composition_shift_gse173879.py | 新建 | 任务F:每对veh/nav逐细胞打ECM/Mito/凋亡引信程序分(CP10k→log1p),比较均值/分位数/占比位移(veh p75阈值)+Mann-Whitney;输出composition_shift.json | 裁决包新任务F:组成位移假设直接检验;无API;只算不判 |
| 2026-12-11 | score_il27_trajectory.py | 新建 | IL-27时序窗计分:读三发trajectory原档,逐时点臂均值(STAT1臂11基因/TOL臂7基因,只对面板内取并报入算数,TOL臂仅CD274在面板)、翻转点(TOL_mean>STAT1_mean首时点)、哨兵表、il27 vs rep确定性(逐字delta比对+逐时点全面板Spearman)、双药vs单药逐时点全面板Spearman+pooled;输出score_il27.json | 主会话工单IL-27时序窗(T4):只算不判,窗口/阈值/生物学定性归主会话;无API |
| 2026-12-11 | navitoclax_healthy_baseline.py | 新建 | W4b健康基线对照:GSE173879增殖4样本(GSM5282307-10全3prime)按每细胞CP10k→log1p→组内均值造Ensembl基线CSV(v2双映射),predict navitoclax 1uM/hours72/top1324,提BCL2L1/BCL2/BAX方向并与衰老v2三发对比;输出results\senolytic\healthy\ | 工单包W4b:检验药理反转是否系统性(独立于衰老基线);1发API;只算不判 |
| 2026-12-11 | download_data.py | 新建 | W3数据可用性下载器:11条原始数据(GSE173879/GSE276742/GSE22229/28842/47755/224445/GPL8798 SOFT/GPL570 annot/Parse mini)HEAD核验直链+Content-Length,分步--group/--id下载+大小/MD5校验,只链接原始来源不转传 | 工单包W3:数据与代码可用性包;无API(纯数据下载);交付委外\docs_草稿\DATA_AVAILABILITY.md |
| 2026-12-11 | collect_factor_vectors.py | 新建 | W5逐因子预测向量checkpoint采集:88因子predict(pbmc/hours24/top1324/return_full_panel=false,口径逐位对齐t2v3_blind.py),逐条落盘results\factor_vectors\{factor}.json可断点续跑;--selftest复现IFN-gamma 0.254/0.137/n104;429退避90s连续2次暂停;key2/3 | 裁决包W5方案①:补落盘原盲筛未存的基因级向量;88发API;确定性对拍容差1e-6 |
| 2026-12-11 | drift_step0.py | 新建 | 步0漂移定量:今日后端重预测IL-10/TGFB1(参数逐字对齐存档),IL-10走t1_scorecard管线vs Parse真值(旧+0.494),TGFB1走t2v3盲筛管线vs GSE224445 TOT-BPAR(旧0.087),与存档full重算+旧值对拍;输出results\drift_table.json | 裁决包W5方向A+C步0:检验headline因子跨后端是否稳,决定是否给T1加as-of backend-1210限定;2发API;只算不判 |
| 2026-12-11 | build_reannotation.py | 新建 | W5因子×轴重标注:读factor_vectors今日新后端向量,复刻v4映射(GPL8798 SOFT/GPL570 annot/GSE217762)构8轴真值向量(方向修正),算Spearman矩阵(8轴×88因子各带n)→reannotation_87factors.csv+reannotation_axes.json;6存档因子旧vs新corr+向量top movers补入drift_table.json;标backend-20261211 | 裁决包W5方向A:后端漂移后用今日新向量建矩阵;无API;只算不判,榜首洗牌判定归主会话 |
| 2026-12-11 | collect_combo_vectors.py | 新建 | W5收官最后3发:组合因子TGFB1_IL10/TGFB1_IFNG/IFNG_IL10今日后端重预测(双cytokine action参数逐字照存档),向量落factor_vectors\,旧corr从存档full同管线重算补入drift_table三行(组合不在单因子盲筛表) | 裁决包W5收官:补齐6存档因子漂移表最后3行;研究侧最后3发API;只算不判 |
| 2026-12-12 | 全仓(主会话直改) | 修改 | 外部评审修复包: ①新增requirements.txt(7依赖)+中英README快速上手改引; ②docs/results_master.csv产物路径列改仓库相对路径+新增original_local_path provenance列; ③46个脚本的工作站绝对路径全部参数化为os.path.join(VCTB_LOCAL_*环境变量)模式, gen_report三件套对pdf-skill字体兜底的断import改为可选降级, qc_report2改读reports/, results/parse_truth/scorecard.json补齐; ④中英README'这是什么'节加OrbitCell训练数据in-sample风险前置声明; ⑤新增docs/SENOLYTIC_LESSONS.md(3条可迁移评估设计原则, 双语) | 外部AI评审4条建议全部核实采纳+自主发现2条(scorecard.json缺档/gen_report断import); 全仓59脚本编译校验0败; 盘符残留扫描=0 |
