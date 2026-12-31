"""Generate publication figures from actual research outputs."""
import json, csv, os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

BASE = os.path.join(os.path.dirname(__file__), '..', '..',
    'paper1-final-publication_20261229', 'results')
OUT = os.path.join(os.path.dirname(__file__), '..', 'figures')
os.makedirs(OUT, exist_ok=True)

# Figure 1: H0 decomposition
with open(os.path.join(BASE, 'h0_decomposition.json')) as f:
    d = json.load(f)
labels = ['PE self-pairing\n(baseline)', 'Host z (point\nmedian dL)', 'Raw pair\nweighting', 'Flat-prior\npair weighting']
vals = [d['pe_redshift_self_pairing_median_H0'],
        d['host_z_with_median_dL_H0'],
        d['raw_pairs_host_z_median_H0'],
        d['flat_prior_host_z_median_H0']]
fig, ax = plt.subplots(figsize=(7, 4))
bars = ax.bar(labels, vals, color=['#999','#bbb','#777','#333'])
ax.axhline(70, color='red', linestyle='--', label='H0=70 (truth)')
for b, v in zip(bars, vals):
    ax.text(b.get_x()+b.get_width()/2, v+3, f'{v:.0f}', ha='center', fontsize=9)
ax.set_ylabel('H0 median')
ax.set_title('H0 decomposition: catalogue-selection effect')
ax.legend()
fig.tight_layout()
fig.savefig(os.path.join(OUT, 'fig1_h0_decomposition.png'), dpi=150)
plt.close(fig)
print('Fig1 saved')

# Figure 2: Cluster jackknife variance ratio vs cluster size
import pandas as pd
df = pd.read_csv(os.path.join(BASE, 'stage5_main.csv'))
fig, ax = plt.subplots(figsize=(7, 4))
for method, color, marker in [('diagonal','red','o'),
                              ('whole_block','orange','s'),
                              ('cluster_jackknife','green','^')]:
    sub = df[df['method']==method].sort_values('m')
    ax.plot(sub['m'], sub['var_ratio'], marker=marker, color=color,
            label=method, linewidth=2)
ax.axhline(1.0, color='black', linestyle='--', label='Nominal (1.0)')
ax.set_xscale('log', base=2)
ax.set_xlabel('Cluster size m')
ax.set_ylabel('Variance ratio (est/emp)')
ax.set_title('Variance estimator calibration by cluster size')
ax.legend()
fig.tight_layout()
fig.savefig(os.path.join(OUT, 'fig2_cluster_jackknife.png'), dpi=150)
plt.close(fig)
print('Fig2 saved')

# Figure 3: Bias decomposition (fixed-quota vs multinomial, N=400)
bdf = pd.read_csv(os.path.join(BASE, 'paper1_np400_bias_decomposition.csv'))
row = bdf[(bdf['N_p']==400) & (bdf['N_mod_K']==16)]
fig, ax = plt.subplots(figsize=(6, 4))
methods = ['fixed_quota', 'multinomial']
# Re-extract from the np400 file: fixed_quota row and multinomial row
fq = bdf[(bdf['N_p']==400)&(bdf['allocation']=='fixed_quota')].iloc[0]
mn = bdf[(bdf['N_p']==400)&(bdf['allocation']=='multinomial')].iloc[0]
x = np.arange(2)
total = [fq['total_bias_Hstar'], mn['total_bias_Hstar']]
meanq = [fq['mean_q_shift_component'], mn['mean_q_shift_component']]
nonlin = [fq['nonlinear_remainder'], mn['nonlinear_remainder']]
w = 0.25
ax.bar(x-w, total, w, label='Total bias', color='#333')
ax.bar(x, meanq, w, label='Mean-q shift', color='#777')
ax.bar(x+w, nonlin, w, label='Nonlinear remainder', color='#bbb')
ax.set_xticks(x)
ax.set_xticklabels(['Fixed quota', 'Multinomial'])
ax.set_ylabel('Bias in H*')
ax.set_title('Bias decomposition (N=400, K=32)')
ax.legend()
fig.tight_layout()
fig.savefig(os.path.join(OUT, 'fig3_bias_decomposition.png'), dpi=150)
plt.close(fig)
print('Fig3 saved')
print('All figures generated in', OUT)