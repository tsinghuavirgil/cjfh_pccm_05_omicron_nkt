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

import statsmodels.api as sm
from hmmlearn import hmm
from collections import defaultdict
from sklearn.metrics import silhouette_score
from sklearn.preprocessing import normalize
from sklearn.cluster import AgglomerativeClustering
from hmmlearn.base import BaseHMM
from scipy.stats import beta
from tqdm import tqdm
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler
scaler = StandardScaler()
from sklearn.preprocessing import MinMaxScaler
#scaler = StandardScaler()
scaler = MinMaxScaler(feature_range=(0, 1))

%matplotlib inline

sc.settings.set_figure_params(300)#
#read_adata
umap_adata = sc.read('adata_02_umap.h5ad')

##############
#ratio_subset#
##############
cell_counts=(umap_adata.obs.groupby(['library_id','cluster']).size().unstack(fill_value=0))

total_cells=cell_counts.sum(axis=1).rename('total_cells')

cell_props=cell_counts.apply(lambda x: x / x.sum() * 100, axis=1).reset_index()

cell_counts_long=(cell_counts.reset_index().melt(id_vars='library_id',var_name='cluster',value_name='cell_count'))

cell_props_long=(cell_props.melt(id_vars='library_id',var_name='cluster',value_name='ratio'))

cell_props_long=cell_props_long.merge(cell_counts_long[['library_id','cluster','cell_count']],on=['library_id','cluster'],how='left')

cell_props_long=cell_props_long.merge(total_cells.reset_index()[['library_id','total_cells']],on='library_id',how='left')

sample_meta=(umap_adata.obs[['library_id','sample_name','g_03_outcome']].drop_duplicates())#,'g_01_diagnosis','g_03_outcome'

ratio_nkt=(cell_props_long.merge(sample_meta,on='library_id',how='left').sort_values(['library_id','cluster']))
ratio_nkt

#############
#scaled_freq#
#############
ratio_nkt['ratio_norm'] = scaler.fit_transform(ratio_nkt[['ratio']])

ratio_nkt = ratio_nkt[ratio_nkt['time_from_onset'] != 'day_01']
ratio_nkt=ratio_nkt[['library_id','cluster','ratio_norm']]
ratio_nkt

#########
#GMM-HMM#
#########
sequences = df.groupby('library_id').apply(
    lambda x: x[['cluster', 'ratio_norm']].values
).tolist()
lengths = [len(seq) for seq in sequences]

# 获取所有唯一时间点
all_time_points = np.unique(np.concatenate([seq[:,0] for seq in sequences]))
time_to_idx = {t:i for i,t in enumerate(all_time_points)}

module_merge = []

np.random.seed(2025)

for i in range(200):
    train_indices = np.random.choice(len(sequences), size=int(len(sequences)*0.8), replace=False)
    train_seqs = [sequences[idx] for idx in train_indices]
    train_lengths = [lengths[idx] for idx in train_indices]
    
    for n_states in range(2, 10):
        model = hmm.GMMHMM(
            n_components=n_states,
            n_mix=2,
            covariance_type='diag',
            init_params='mc',
            n_iter=200,
            random_state=123
        )
        
        try:
            train_obs = np.concatenate([seq[:,1].reshape(-1,1) for seq in train_seqs])
            model.fit(train_obs, lengths=train_lengths)
            
            time_state_mapping = {t:[] for t in all_time_points}
            
            for seq in train_seqs:
                obs = seq[:,1].reshape(-1,1) 
                states = model.predict(obs)
                
                for time_point, state in zip(seq[:,0], states):
                    time_state_mapping[time_point].append(state)
            
            dominant_states = {}
            for time_point, states in time_state_mapping.items():
                if states:
                    dominant_states[time_point] = np.argmax(np.bincount(states))
            
            state_groups = {}
            for time_point, state in dominant_states.items():
                if state not in state_groups:
                    state_groups[state] = []
                state_groups[state].append(time_point)
            
            for state, time_points in state_groups.items():
                module_merge.append(time_points)
                
        except Exception as e:
            print(f'Iteration {i}, n_states={n_states} failed: {str(e)}')
            continue

###############
#co-occurrence#
###############
cooccur_mat = np.zeros((len(all_time_points), len(all_time_points)))

for module in module_merge:
    indices = [time_to_idx[t] for t in module]
    for i in indices:
        for j in indices:
            cooccur_mat[i,j] += 1

print('Co-occurrence matrix summary:')
print(f'Range: {np.min(cooccur_mat)} - {np.max(cooccur_mat)}')
print('Value distribution:')
unique, counts = np.unique(cooccur_mat, return_counts=True)
for val, cnt in zip(unique, counts):
    print(f'{val}: {cnt}')

#############
#save_co_mtx#
#############
np.savetxt('gmmhmm_co_mtx.csv', cooccur_mat, 
           delimiter=',', header=','.join(map(str, all_time_points)), 
           comments='')