import numpy as np
import pandas as pd
import h5py
import os
import argparse
import scipy.sparse as sparse
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib import font_manager as fm, rcParams
import csv
import scanpy as sc
import scanpy.external as sce
import anndata
import bbknn
import scvelo as scv
import loompy as lp
from scipy.stats import pearsonr
from igraph import *
from anndata import read_h5ad
from anndata import read_csv
from matplotlib import rcParams
sc.settings.verbosity = 3
sc.logging.print_versions()

%matplotlib inline

sc.settings.set_figure_params(300)#
#read_adata
umap_adata = sc.read('adata_02_umap.h5ad')

sc.pl.umap(umap_adata, color=['EPCAM','KRT8',#Epithelial cells
                              'CD79A','CD79B',#B cells
                              'CST3','CD74',#DC cells
                              'APOE','MRC1',#Macrophages
                              'CPA3','KIT',#Mast cell
                              'PF4','PPBP',#Megakaryocyte
                              'C1QB','LYZ',#Monocyte
                              'S100A9','CCRL2',#Neutrophil
                              'CD3D','CD3E','CD4','CD8A','CD8B'#T cells
                             ], cmap = 'Reds', vmax = 10)
umap_adata.obs['major_cluster'] = umap_adata.obs['leiden'].map(
    {
        '0': 'Neutrophil',
        '1': 'TNK',
        '2': 'Monocyte'
        ...
    }
)
###############
#marker_visual#
###############
ax = sc.pl.heatmap(umap_adata, celltype_marker, groupby='celltype', cmap='cividis',
                   dendrogram=False, vmax = 1, figsize=(2,5),
                   save = '_celltype_marker.pdf'
                  )#
###############
#density_adata#
###############
sc.tl.embedding_density(umap_adata, basis='umap', groupby='g_03_outcome')
#'g03o_01_donor', 'g03o_02_survival', 'g03o_03_death'
sc.pl.embedding_density(umap_adata, basis='umap',
                        key='umap_density_g_03_outcome',
                        group='g03o_01_donor',colorbar_loc=None,
                        save = 'density_01_donor.pdf')
#############
#dotplot_nkt#
#############
umap_adata.layers['scaled'] = sc.pp.scale(umap_adata, copy=True).X
marker_dict = {'AEC': ['EPCAM','KRT8'],
               'BPC': ['CD79A','CD79B'],
               'DC': ['CST3','CD74'],
               'Ma': ['APOE','MRC1'],
               'MC': ['CPA3','KIT'],
               'Mega': ['PF4','PPBP'],
               'Mono': ['C1QB','LYZ'],
               'Neu': ['S100A9','CCRL2'],
               'T&NK': ['CD3D','CD3E','CD4','CD8A','CD8B'
                             ]
                }
x = sc.pl.stacked_violin(umap_adata, marker_dict, groupby='celltype',
                          cmap = 'Spectral_r', rotation=90, vmax = 1,
                          save = 'marker_adata.pdf'
                         )#

###########
#score_nkt#
###########
score_01_inflammatory=['ABCA1','ABI1','ACVR1B','ACVR2A','ADGRE1','ADM','ADORA2B','ADRM1','AHR','APLNR','AQP9','ATP2A2','ATP2B1','ATP2C1'
                       ,'AXL','BDKRB1','BEST1','BST2','BTG2','C3AR1','C5AR1','CALCRL','CCL17','CCL2','CCL20','CCL22','CCL24','CCL5'
                       ,'CCL7','CCR7','CCRL2','CD14','CD40','CD48','CD55','CD69','CD70','CD82','CDKN1A','CHST2','CLEC5A','CMKLR1','CSF1'
                       ,'CSF3','CSF3R','CX3CL1','CXCL10','CXCL11','CXCL6','CXCL8','CXCL9','CXCR6','CYBB','DCBLD2','EBI3','EDN1','EIF2AK2'
                       ,'EMP3','EREG','F3','FFAR2','FPR1','FZD5','GABBR1','GCH1','GNA15','GNAI3','GP1BA','GPC3','GPR132','GPR183','HAS2'
                       ,'HBEGF','HIF1A','HPN','HRH1','ICAM1','ICAM4','ICOSLG','IFITM1','IFNAR1','IFNGR2','IL10','IL10RA','IL12B','IL15'
                       ,'IL15RA','IL18','IL18R1','IL18RAP','IL1A','IL1B','IL1R1','IL2RB','IL4R','IL6','IL7R','INHBA','IRAK2','IRF1'
                       ,'IRF7','ITGA5','ITGB3','ITGB8','KCNA3','KCNJ2','KCNMB2','KIF1B','KLF6','LAMP3','LCK','LCP2','LDLR','LIF','LPAR1'
                       ,'LTA','LY6E','LYN','MARCO','MEFV','MEP1A','MET','MMP14','MSR1','MXD1','MYC','NAMPT','NDP','NFKB1','NFKBIA'
                       ,'NLRP3','NMI','NMUR1','NOD2','NPFFR2','OLR1','OPRK1','OSM','OSMR','P2RX4','P2RX7','P2RY2','PCDH7','PDE4B','PDPN'
                       ,'PIK3R5','PLAUR','PROK2','PSEN1','PTAFR','PTGER2','PTGER4','PTGIR','PTPRE','PVR','RAF1','RASGRP1','RELA','RGS1'
                       ,'RGS16','RHOG','RIPK2','RNF144B','ROS1','RTP4','SCARF1','SCN1B','SELE','SELENOS','SELL','SEMA4D','SERPINE1'
                       ,'SGMS2','SLAMF1','SLC11A2','SLC1A2','SLC28A2','SLC31A1','SLC31A2','SLC4A4','SLC7A1','SLC7A2','SPHK1','SRI'
                       ,'STAB1','TACR1','TACR3','TAPBP','TIMP1','TLR1','TLR2','TLR3','TNFAIP6','TNFRSF1B','TNFRSF9','TNFSF10','TNFSF15'
                       ,'TNFSF9','TPBG','VIP']

sc.tl.score_genes(umap_adata, gene_list=score_01_inflammatory, score_name='score_01_inflammatory')

############
#nkt_subset#
############
adata=sc.read('adata_01_raw.h5ad')
adata.obs['major_cluster']=adata.obs['library_id'].tolist()
umap_adata.obs['major_cluster'] = umap_adata.obs['major_cluster'].tolist()
adata.obs.loc[umap_adata.obs_names,'major_cluster'] = pd.Series(umap_adata.obs['major_cluster'],
                                                                         index = umap_adata.obs_names)
adata_nkt=adata[adata.obs['major_cluster'].isin(['T&NK'])]
adata_nkt


######
#Save#
######
adata.write('adata_01_raw.h5ad')
umap_adata.write('adata_02_umap.h5ad')
adata_nkt.write('adata_01_raw_01_nkt.h5ad')