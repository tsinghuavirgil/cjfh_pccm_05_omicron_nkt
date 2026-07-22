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

import scvelo as scv
import cellrank as cr
from cellrank.estimators import GPCCA

sc.settings.verbosity = 3
sc.logging.print_versions()

%matplotlib inline

scv.set_figure_params('scvelo')

############
#read_adata#
############
cd4balf_velo=sc.read('balf_cd4.h5ad')
cd4balf_velo

scv.pl.proportions(cd4balf_velo)

scv.pp.filter_and_normalize(cd4balf_velo, min_shared_counts=20, n_top_genes=2000)
scv.pp.moments(cd4balf_velo, n_pcs=30, n_neighbors=30)
cd4balf_velo

scv.tl.velocity(cd4balf_velo,mode='dynamical')

scv.tl.velocity_graph(cd4balf_velo, n_jobs = 32)

pk_cd4balf = cr.kernels.PseudotimeKernel(cd4balf_velo, time_key='ss_pseudotime')
pk_cd4balf

pk_cd4balf.compute_transition_matrix()

pk_cd4balf.plot_random_walks(
    seed=0,
    n_sims=100,
    start_ixs={'clusters': 'CD4_Tnm-CCR7-SELL'},
    basis='umap',
    legend_loc='right',
    dpi=150,figsize=[4,4]
)

pk_cd4balf.plot_projection(basis='umap', recompute=True,figsize=[4,4]
                                 ,arrow_size=1,arrow_style= '->'
                                 ,legend_loc='none'
                       )


top_genes = cd4balf_velo.var['fit_likelihood'].sort_values(ascending=False).index
scv.pl.scatter(cd4balf_velo, basis=top_genes[:25], ncols=5,frameon=False)

scv.pl.heatmap(cd4balf_velo,var_names=top_genes,sortby='ss_pseudotime',col_color='clusters',n_convolve=100,figsize=(4, 4),rasterized=True)

##########################
#initial_terminal_cd4balf#
##########################
g_bcd4 = GPCCA(pk_cd4balf)

g_bcd4.fit(cluster_key='clusters',n_states=[4,12])
g_bcd4

g_bcd4.plot_macrostates(which='all', discrete=True, legend_loc='right', s=100 ,figsize=[4,4])

g_bcd4.predict_terminal_states(method='top_n',n_states=3,allow_overlap=True)

g_bcd4.plot_macrostates(which='terminal', legend_loc='right', s=100,figsize=[4,4])

g_bcd4.predict_initial_states(allow_overlap=True)
g_bcd4.plot_macrostates(which='initial', legend_loc='right', s=100,figsize=[4,4])

##############
#fate_cd4balf#
##############
g_bcd4.compute_fate_probabilities()
g_bcd4.plot_fate_probabilities(same_plot=False,figsize=[4,4])

cr.pl.circular_projection(cd4balf_velo, keys=['clusters'], legend_loc='right')