import numpy as np
import pandas as pd
import h5py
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

import os, glob
import pickle
import scirpy as ir
import muon as mu
from cycler import cycler

sc.settings.verbosity = 3
sc.logging.print_versions()

%matplotlib inline

sc.settings.set_figure_params(300)#

############
#read_adata#
############
tcr_cd4balf = mu.read_h5mu('tcr_cd4balf.h5mu')
tcr_cd4balf

mu.pl.embedding(tcr_cd4balf,basis='gex:umap',color=['gex:library_id','gex:cluster'],ncols=3,wspace=0.7,)

ir.pp.index_chains(tcr_cd4balf)

ir.tl.chain_qc(tcr_cd4balf)

_ = ir.pl.group_abundance(tcr_cd4balf, groupby='airr:receptor_subtype', target_col='gex:cluster')

_ = ir.pl.group_abundance(tcr_cd4balf,groupby='airr:chain_pairing', target_col='gex:cluster')

mu.pp.filter_obs(tcr_cd4balf, 'airr:chain_pairing', lambda x: x != 'multichain')
tcr_cd4balf

ir.pp.ir_dist(tcr_cd4balf)

ir.tl.define_clonotypes(tcr_cd4balf, receptor_arms='all', dual_ir='primary_only')
tcr_cd4balf

clone_counts = pd.value_counts(tcr_cd4balf['airr'].obs['clone_id'])
print(clone_counts.head())

tcr_cd4balf['airr'].obs['clone_id'] = (
    tcr_cd4balf['airr'].obs['clone_id']
    .astype(str)
    .str.strip()
    .replace('nan', pd.NA)
)

ir.tl.clonotype_network(tcr_cd4balf, min_cells=2)

_ = ir.pl.clonotype_network(tcr_cd4balf, color='gex:cluster', base_size=20, label_fontsize=9, panel_size=(7, 7))