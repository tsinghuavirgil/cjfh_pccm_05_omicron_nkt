LOOM_FILE='/public/home/tf_adata/cd4balf.loom'
TF_FILE='/public/home/tf_adata/allTFs_hg38.txt'
RANKINGS_DB='/public/home/tf_adata/hg38_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather'
MOTIFS_DB='/public/home/tf_adata/motifs-v9-nr.hgnc-m0.001-o0.0.tbl'
ADJ_OUT='/public/home/tf_adata/adjacencies_01_cd4balf.tsv'
CTX_OUT='/public/home/tf_adata/regulons_01_cd4balf.csv'
AUC_OUT='/public/home/tf_adata/aucell_01_cd4balf.loom'

# 运行 pySCENIC 步骤
echo '开始 pySCENIC GRN 推断...'
pyscenic grn ${LOOM_FILE} ${TF_FILE} -o ${ADJ_OUT} --num_workers ${SLURM_CPUS_PER_TASK}

echo '开始 pySCENIC cisTarget...'
pyscenic ctx ${ADJ_OUT} ${RANKINGS_DB} --annotations_fname ${MOTIFS_DB} \
    --expression_mtx_fname ${LOOM_FILE} \
    --output ${CTX_OUT} \
    --num_workers ${SLURM_CPUS_PER_TASK}

echo '开始 pySCENIC AUCell...'
pyscenic aucell ${LOOM_FILE} ${CTX_OUT} --output ${AUC_OUT} --num_workers ${SLURM_CPUS_PER_TASK}
