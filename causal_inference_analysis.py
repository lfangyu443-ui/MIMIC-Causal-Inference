"""
SPH5104 Group 2 — Causal Inference Analysis
IMV vs Non-Invasive Ventilation in Cancer ICU Patients
MIMIC-IV Dataset | AY2025/26

Methods:
  1. IPTW  — Inverse Probability of Treatment Weighting (primary)
  2. PSM   — Propensity Score Matching 1:1 (sensitivity)
  3. AIPW  — Augmented IPTW / Doubly Robust (sensitivity)

Requirements:
  pip install pandas numpy scikit-learn matplotlib

Usage:
  1. Run SQL scripts 01-07 in BigQuery
  2. Download final_analysis_table_v2 as CSV
  3. Update DATA_PATH below
  4. python causal_inference_analysis.py
"""

import pandas as pd
import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.neighbors import NearestNeighbors
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
import warnings
warnings.filterwarnings('ignore')

np.random.seed(42)

# ── UPDATE THIS PATH ─────────────────────────────────────────────────────────
DATA_PATH = 'final_analysis_table_v2.csv'

# ── 1. Load data ─────────────────────────────────────────────────────────────
df = pd.read_csv(DATA_PATH)
print(f"Loaded: {df.shape[0]} patients, {df.shape[1]} columns")

# ── 2. Prepare variables ──────────────────────────────────────────────────────
df = df.drop(columns=['gcs_mean', 'temp_mean'], errors='ignore')
df['treatment']    = (df['exposure'] == 'IMV').astype(int)
df['gender_male']  = (df['gender'] == 'M').astype(int)
df['cancer_solid'] = (df['cancer_type'] == 'Solid').astype(int)
df['metastatic']   = df['metastatic'].fillna(0).astype(int)

covariates = [
    'age_at_icu', 'gender_male', 'cancer_solid', 'metastatic', 'sofa_total',
    'hr_mean', 'rr_mean', 'map_mean',
    'lactate_mean', 'creatinine_mean', 'wbc_mean',
    'hb_mean', 'platelets_mean', 'sodium_mean',
    'pao2_mean', 'ph_mean'
]

X_raw   = df[covariates].copy()
y       = df['treatment'].values
outcome = df['mortality_28day'].values

# ── 3. Impute + scale ─────────────────────────────────────────────────────────
imputer = SimpleImputer(strategy='median')
X_imp   = pd.DataFrame(imputer.fit_transform(X_raw), columns=covariates)
scaler  = StandardScaler()
X_sc    = scaler.fit_transform(X_imp)

# ── 4. Propensity score model ─────────────────────────────────────────────────
ps_model = LogisticRegression(max_iter=1000, random_state=42)
ps_model.fit(X_sc, y)
ps = ps_model.predict_proba(X_sc)[:, 1]
df['ps'] = ps

# ── 5. SMD function ───────────────────────────────────────────────────────────
def smd(x, trt, w=None):
    if w is None:
        m1,m0 = x[trt==1].mean(), x[trt==0].mean()
        s1,s0 = x[trt==1].std(),  x[trt==0].std()
    else:
        m1 = np.average(x[trt==1], weights=w[trt==1])
        m0 = np.average(x[trt==0], weights=w[trt==0])
        s1 = np.sqrt(np.average((x[trt==1]-m1)**2, weights=w[trt==1]))
        s0 = np.sqrt(np.average((x[trt==0]-m0)**2, weights=w[trt==0]))
    denom = np.sqrt((s1**2+s0**2)/2)
    return abs(m1-m0)/denom if denom > 0 else 0

# ── 6. Bootstrap CI ───────────────────────────────────────────────────────────
def bootstrap_rd(out, trt, wts, n=1000):
    rds = []
    for _ in range(n):
        idx = np.random.choice(len(out), len(out), replace=True)
        o,t,w = out[idx], trt[idx], wts[idx]
        if t.sum()>0 and (1-t).sum()>0:
            rds.append(np.average(o[t==1],weights=w[t==1]) -
                       np.average(o[t==0],weights=w[t==0]))
    return np.percentile(rds,2.5), np.percentile(rds,97.5)

# ════════════════════════════════════════════════════════════════════════════
# ANALYSIS 1 — IPTW
# ════════════════════════════════════════════════════════════════════════════
print("\n" + "="*60)
print("ANALYSIS 1: IPTW")
print("="*60)

mask_trim = (ps >= 0.05) & (ps <= 0.95)
df_t = df[mask_trim].copy()
ps_t = df_t['ps'].values
y_t  = df_t['treatment'].values
o_t  = df_t['mortality_28day'].values
X_t  = pd.DataFrame(imputer.transform(df_t[covariates]), columns=covariates)

print(f"After trimming: {len(df_t)} patients (removed {(~mask_trim).sum()})")

p1 = y_t.mean(); p0 = 1-p1
iptw_w = np.where(y_t==1, p1/ps_t, p0/(1-ps_t))

bal = []
for col in covariates:
    bal.append({'Variable':col,
                'SMD_before':round(smd(X_t[col].values, y_t),3),
                'SMD_after': round(smd(X_t[col].values, y_t, iptw_w),3)})
bal_df = pd.DataFrame(bal)
bal_df['Balanced'] = bal_df['SMD_after'].apply(lambda x: 'Yes' if x<0.10 else 'No')
print(f"Balance: {(bal_df['SMD_after']<0.10).sum()}/{len(bal_df)} variables balanced")
bal_df.to_csv('balance_iptw.csv', index=False)

m_imv = np.average(o_t[y_t==1], weights=iptw_w[y_t==1])
m_niv = np.average(o_t[y_t==0], weights=iptw_w[y_t==0])
rd_iptw = m_imv - m_niv
rr_iptw = m_imv / m_niv
ci_lo, ci_hi = bootstrap_rd(o_t, y_t, iptw_w)

print(f"IPTW RD: {rd_iptw*100:.1f}% (95% CI: {ci_lo*100:.1f}%, {ci_hi*100:.1f}%)")

# ════════════════════════════════════════════════════════════════════════════
# ANALYSIS 2 — PSM
# ════════════════════════════════════════════════════════════════════════════
print("\n" + "="*60)
print("ANALYSIS 2: PSM")
print("="*60)

log_odds = np.log(ps / (1 - ps + 1e-8))
caliper  = 0.2 * log_odds.std()
treated_idx = np.where(y==1)[0]
control_idx = np.where(y==0)[0]

nn = NearestNeighbors(n_neighbors=1, metric='euclidean')
nn.fit(log_odds[control_idx].reshape(-1,1))
distances, matches = nn.kneighbors(log_odds[treated_idx].reshape(-1,1))

matched_treated, matched_control = [], []
used_controls = set()
for i,(dist,match) in enumerate(zip(distances.flatten(), matches.flatten())):
    ctrl_orig = control_idx[match]
    if dist <= caliper and ctrl_orig not in used_controls:
        matched_treated.append(treated_idx[i])
        matched_control.append(ctrl_orig)
        used_controls.add(ctrl_orig)

matched_idx = np.array(matched_treated + matched_control)
df_psm = df.iloc[matched_idx].copy()
y_psm  = df_psm['treatment'].values
o_psm  = df_psm['mortality_28day'].values
w_psm  = np.ones(len(df_psm))

print(f"Matched pairs: {len(matched_treated)}")

m_imv_psm = o_psm[y_psm==1].mean()
m_niv_psm = o_psm[y_psm==0].mean()
rd_psm    = m_imv_psm - m_niv_psm
rr_psm    = m_imv_psm / m_niv_psm
ci_lo_psm, ci_hi_psm = bootstrap_rd(o_psm, y_psm, w_psm)

X_psm = pd.DataFrame(imputer.transform(df_psm[covariates]), columns=covariates)
bal_psm = [{'Variable':col,
            'SMD_before':round(smd(X_t[col].values, y_t),3),
            'SMD_after': round(smd(X_psm[col].values, y_psm),3)} for col in covariates]
bal_psm_df = pd.DataFrame(bal_psm)
bal_psm_df['Balanced'] = bal_psm_df['SMD_after'].apply(lambda x: 'Yes' if x<0.10 else 'No')
bal_psm_df.to_csv('balance_psm.csv', index=False)

print(f"PSM RD: {rd_psm*100:.1f}% (95% CI: {ci_lo_psm*100:.1f}%, {ci_hi_psm*100:.1f}%)")

# ════════════════════════════════════════════════════════════════════════════
# ANALYSIS 3 — AIPW
# ════════════════════════════════════════════════════════════════════════════
print("\n" + "="*60)
print("ANALYSIS 3: AIPW")
print("="*60)

X_full_sc = scaler.transform(pd.DataFrame(imputer.transform(df[covariates]), columns=covariates))
om_1 = LogisticRegression(max_iter=1000, random_state=42)
om_0 = LogisticRegression(max_iter=1000, random_state=42)
om_1.fit(X_full_sc[y==1], outcome[y==1])
om_0.fit(X_full_sc[y==0], outcome[y==0])

mu1 = om_1.predict_proba(X_full_sc)[:,1]
mu0 = om_0.predict_proba(X_full_sc)[:,1]
aipw_1 = mu1 + (y==1)*(outcome-mu1)/(ps+1e-8)
aipw_0 = mu0 + (y==0)*(outcome-mu0)/(1-ps+1e-8)
rd_aipw = aipw_1.mean() - aipw_0.mean()
rr_aipw = aipw_1.mean() / aipw_0.mean()

aipw_rds = []
for _ in range(1000):
    idx = np.random.choice(len(df), len(df), replace=True)
    a1 = mu1[idx]+(y[idx]==1)*(outcome[idx]-mu1[idx])/(ps[idx]+1e-8)
    a0 = mu0[idx]+(y[idx]==0)*(outcome[idx]-mu0[idx])/(1-ps[idx]+1e-8)
    aipw_rds.append(a1.mean()-a0.mean())
ci_lo_aipw = np.percentile(aipw_rds,2.5)
ci_hi_aipw = np.percentile(aipw_rds,97.5)

print(f"AIPW RD: {rd_aipw*100:.1f}% (95% CI: {ci_lo_aipw*100:.1f}%, {ci_hi_aipw*100:.1f}%)")

# ════════════════════════════════════════════════════════════════════════════
# SUMMARY
# ════════════════════════════════════════════════════════════════════════════
print("\n" + "="*60)
print("SUMMARY")
print("="*60)
print(f"{'Method':<12} {'RD':>8} {'95% CI':>22} {'RR':>6}")
print("-"*52)
unadj_rd = o_t[y_t==1].mean()-o_t[y_t==0].mean()
print(f"{'Unadj.':<12} {unadj_rd*100:>7.1f}% {'(no CI)':>22} {o_t[y_t==1].mean()/o_t[y_t==0].mean():>6.2f}")
print(f"{'IPTW':<12} {rd_iptw*100:>7.1f}% {f'({ci_lo*100:.1f}%, {ci_hi*100:.1f}%)':>22} {rr_iptw:>6.2f}")
print(f"{'PSM':<12} {rd_psm*100:>7.1f}% {f'({ci_lo_psm*100:.1f}%, {ci_hi_psm*100:.1f}%)':>22} {rr_psm:>6.2f}")
print(f"{'AIPW':<12} {rd_aipw*100:>7.1f}% {f'({ci_lo_aipw*100:.1f}%, {ci_hi_aipw*100:.1f}%)':>22} {rr_aipw:>6.2f}")

# ════════════════════════════════════════════════════════════════════════════
# FIGURE
# ════════════════════════════════════════════════════════════════════════════
fig = plt.figure(figsize=(18,14), facecolor='white')
gs  = gridspec.GridSpec(3,3, figure=fig, hspace=0.45, wspace=0.35)

ax1 = fig.add_subplot(gs[0,0])
ax1.hist(ps[y==1],bins=30,alpha=0.6,color='#2E75B6',label='IMV',density=True)
ax1.hist(ps[y==0],bins=30,alpha=0.6,color='#ED7D31',label='NonInvasive',density=True)
ax1.axvline(0.05,color='red',linestyle='--',lw=1.2)
ax1.axvline(0.95,color='red',linestyle='--',lw=1.2,label='Trim bounds')
ax1.set_xlabel('Propensity Score'); ax1.set_ylabel('Density')
ax1.set_title('Propensity Score Distribution',fontweight='bold')
ax1.legend(fontsize=8)

yp = range(len(covariates))
vars_s = [v.replace('_mean','').replace('_at_icu','').replace('_male','').replace('_solid','') for v in covariates]

ax2 = fig.add_subplot(gs[0,1])
ax2.scatter(bal_df['SMD_before'],list(yp),color='#C00000',marker='o',s=50,label='Before',zorder=3)
ax2.scatter(bal_df['SMD_after'], list(yp),color='#2E75B6',marker='D',s=50,label='After', zorder=3)
ax2.axvline(0.10,color='gray',linestyle='--',lw=1)
ax2.set_yticks(list(yp)); ax2.set_yticklabels(vars_s,fontsize=7)
ax2.set_xlabel('SMD'); ax2.set_title('Love Plot — IPTW',fontweight='bold')
ax2.legend(fontsize=8); ax2.grid(axis='x',alpha=0.3)

ax3 = fig.add_subplot(gs[0,2])
ax3.scatter(bal_psm_df['SMD_before'],list(yp),color='#C00000',marker='o',s=50,label='Before',zorder=3)
ax3.scatter(bal_psm_df['SMD_after'], list(yp),color='#70AD47',marker='D',s=50,label='After', zorder=3)
ax3.axvline(0.10,color='gray',linestyle='--',lw=1)
ax3.set_yticks(list(yp)); ax3.set_yticklabels(vars_s,fontsize=7)
ax3.set_xlabel('SMD'); ax3.set_title('Love Plot — PSM',fontweight='bold')
ax3.legend(fontsize=8); ax3.grid(axis='x',alpha=0.3)

methods = ['Unadjusted','IPTW','PSM','AIPW']
mort_imv_all = [o_t[y_t==1].mean()*100, m_imv*100, m_imv_psm*100, aipw_1.mean()*100]
mort_niv_all = [o_t[y_t==0].mean()*100, m_niv*100, m_niv_psm*100, aipw_0.mean()*100]
ax4 = fig.add_subplot(gs[1,:2])
x = np.arange(len(methods)); w = 0.35
b1 = ax4.bar(x-w/2,mort_imv_all,w,color='#2E75B6',alpha=0.85,label='IMV')
b2 = ax4.bar(x+w/2,mort_niv_all,w,color='#ED7D31',alpha=0.85,label='NonInvasive')
for b,v in zip(b1,mort_imv_all): ax4.text(b.get_x()+b.get_width()/2,v+0.3,f'{v:.1f}%',ha='center',fontsize=8,fontweight='bold')
for b,v in zip(b2,mort_niv_all): ax4.text(b.get_x()+b.get_width()/2,v+0.3,f'{v:.1f}%',ha='center',fontsize=8,fontweight='bold')
ax4.set_xticks(x); ax4.set_xticklabels(methods)
ax4.set_ylabel('28-day Mortality (%)'); ax4.set_title('Mortality by Method and Exposure',fontweight='bold')
ax4.legend(); ax4.grid(axis='y',alpha=0.3)

rds    = [rd_iptw*100,   rd_psm*100,   rd_aipw*100]
ci_los = [(rd_iptw-ci_lo)*100, (rd_psm-ci_lo_psm)*100, (rd_aipw-ci_lo_aipw)*100]
ci_his = [(ci_hi-rd_iptw)*100, (ci_hi_psm-rd_psm)*100, (ci_hi_aipw-rd_aipw)*100]
ax5 = fig.add_subplot(gs[1,2])
for i,(m,lo,hi,c,lbl) in enumerate(zip(rds,ci_los,ci_his,['#2E75B6','#70AD47','#ED7D31'],['IPTW','PSM','AIPW'])):
    ax5.errorbar(m,[2,1,0][i],xerr=[[lo],[hi]],fmt='o',color=c,capsize=5,markersize=8,label=lbl)
ax5.axvline(0,color='black',lw=1.5)
ax5.set_yticks([2,1,0]); ax5.set_yticklabels(['IPTW','PSM','AIPW'])
ax5.set_xlabel('Risk Difference (%)'); ax5.set_title('Forest Plot — Risk Difference',fontweight='bold')
ax5.grid(axis='x',alpha=0.3)

cancer_types = ['Solid','Haematological']
sg_results = []
for ct in cancer_types:
    for met in [0,1]:
        mask = (df['cancer_type']==ct)&(df['metastatic']==met)
        sub  = df[mask]
        if len(sub)<30: continue
        n_imv=(sub['treatment']==1).sum(); n_niv=(sub['treatment']==0).sum()
        if n_imv<10 or n_niv<10: continue
        m_i=sub.loc[sub['treatment']==1,'mortality_28day'].mean()*100
        m_n=sub.loc[sub['treatment']==0,'mortality_28day'].mean()*100
        sg_results.append({'label':f"{ct}\n{'Metastatic' if met else 'Non-met'}\n(n={len(sub)})","imv":m_i,"niv":m_n})
sg_df = pd.DataFrame(sg_results)
xsg = np.arange(len(sg_df)); wsg=0.35
ax6 = fig.add_subplot(gs[2,:])
bg1=ax6.bar(xsg-wsg/2,sg_df['imv'],wsg,color='#2E75B6',alpha=0.85,label='IMV')
bg2=ax6.bar(xsg+wsg/2,sg_df['niv'],wsg,color='#ED7D31',alpha=0.85,label='NonInvasive')
for b,v in zip(bg1,sg_df['imv']): ax6.text(b.get_x()+b.get_width()/2,v+0.3,f'{v:.0f}%',ha='center',fontsize=7)
for b,v in zip(bg2,sg_df['niv']): ax6.text(b.get_x()+b.get_width()/2,v+0.3,f'{v:.0f}%',ha='center',fontsize=7)
ax6.set_xticks(xsg); ax6.set_xticklabels(sg_df['label'],fontsize=8)
ax6.set_ylabel('28-day Mortality (%)'); ax6.set_title('Subgroup Analysis by Cancer Type',fontweight='bold')
ax6.legend(); ax6.grid(axis='y',alpha=0.3)

plt.suptitle('SPH5104 Group 2 — Causal Inference Analysis\nIMV vs Non-Invasive Ventilation in Cancer ICU Patients',
             fontsize=14,fontweight='bold',y=1.01)
plt.savefig('Full_Analysis_Results.png',dpi=180,bbox_inches='tight',facecolor='white')
plt.close()
print("\nFigure saved as Full_Analysis_Results.png")
