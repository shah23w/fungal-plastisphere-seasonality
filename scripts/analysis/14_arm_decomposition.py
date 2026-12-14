"""Decompose the seasonal MP-NP reversal into its three arms.

Every number that appears in the new Results paragraph or in Figure 5 is written
here to results/NUMBERS.json and read from there. Nothing is typed by hand.
Positive control first: S13 must reproduce the published 0.443x winter / 5.470x
summer before any new number is trusted.
"""
import json, os, sys
import numpy as np, pandas as pd
from scipy import stats

XL = '/Volumes/Shah_Drive/JHM/JHM_Supplementary_Tables_S1-S25.xlsx'
OUT = '/Volumes/Shah_Drive/WR/analysis/results'
os.makedirs(OUT, exist_ok=True)
N, fails = {}, []
def chk(c, m):
    print(('[ OK ] ' if c else '[FAIL] ') + m)
    if not c: fails.append(m)

# ── positive control
s13 = pd.read_excel(XL, sheet_name='S13', header=0).set_index('season')
chk(abs(s13.loc['Winter','hl_fold'] - 0.443) < 5e-4, 'S13 reproduces winter 0.443x')
chk(abs(s13.loc['Summer','hl_fold'] - 5.470) < 5e-4, 'S13 reproduces summer 5.470x')
chk(abs(s13.loc['Summer','P_holm'] - 0.0105) < 5e-5, 'S13 reproduces Holm P = 0.0105')

# ── per-run fungal fraction
r = pd.read_excel(XL, sheet_name='S25', header=0)
b = r.groupby(['season','site','arm','run'], as_index=False)[
        ['total_read_pairs','fungal_clade_reads']].first()
b['log2'] = np.log2(b.fungal_clade_reads / b.total_read_pairs)
chk(len(b) == 180, f'180 libraries recovered ({len(b)})')
chk(sorted(b.arm.unique()) == ['MP','NP','RW'], 'three arms present')
piv = b.pivot_table(index=['season','site'], columns='arm', values='log2')
temp = pd.read_excel(XL, sheet_name='S22', header=0)[['season','site','temp_C']]
j = piv.reset_index().merge(temp, on=['season','site'], how='left')
chk(j.temp_C.notna().all(), 'every block has a water temperature')

# independent cross-check against S13's medians
med = piv.groupby('season').median()
for s_ in ['Winter','Summer']:
    for arm, col in (('MP','median_log2_MP'), ('NP','median_log2_NP')):
        chk(abs(med.loc[s_, arm] - s13.loc[s_, col]) < 0.35,
            f'S25-derived {arm} median for {s_} matches S13 '
            f'({med.loc[s_,arm]:.2f} vs {s13.loc[s_,col]:.2f})')

def paired(a, bb, arm):
    p1 = j.set_index(['season','site'])[arm].xs(a, level='season')
    p2 = j.set_index(['season','site'])[arm].xs(bb, level='season')
    c = sorted(set(p1.index) & set(p2.index))
    d = (p2.loc[c] - p1.loc[c]).dropna()
    t, p = stats.ttest_1samp(d, 0)
    w = stats.wilcoxon(d)[1]
    return dict(mean_log2=float(d.mean()), fold=float(2**d.mean()), t=float(t),
                P=float(p), P_wilcoxon=float(w), n=int(len(d)),
                n_rise=int((d > 0).sum()))

def slopes(sub, arm):
    sl = [np.polyfit(g.temp_C, g[arm], 1)[0] for _, g in sub.groupby('site')
          if g[arm].notna().sum() >= 3 and g.temp_C.std() > 0]
    sl = np.array(sl); t, p = stats.ttest_1samp(sl, 0)
    return dict(slope=float(sl.mean()), t=float(t), P=float(p),
                n_sites=int(len(sl)), n_positive=int((sl > 0).sum()))

for arm in ['MP','NP','RW']:
    N[f'{arm}_winter_to_summer'] = paired('Winter','Summer', arm)
    N[f'{arm}_spring_to_summer'] = paired('Spring','Summer', arm)
    N[f'{arm}_slope_all']        = slopes(j, arm)
    N[f'{arm}_slope_within_deposit'] = slopes(j[j.season != 'Winter'], arm)

tot = sum(abs(N[f'{a}_winter_to_summer']['mean_log2']) for a in ['MP','NP','RW'])
N['MP_share_of_reversal_pct'] = float(
    abs(N['MP_winter_to_summer']['mean_log2']) / tot * 100)

# ── confound checks: depth and classification rate
s2 = pd.read_excel(XL, sheet_name='S2', header=0)
key = r.groupby('run', as_index=False)[['season','site','arm']].first()
m = s2.merge(key, on='run', how='inner')
dep = m.pivot_table(index='season', columns='arm', values='total_pairs', aggfunc='median')
cls = m.pivot_table(index='season', columns='arm', values='class_rate', aggfunc='median')
N['depth_median_pairs'] = {s_: {a: float(dep.loc[s_, a]) for a in ['MP','NP','RW']}
                           for s_ in dep.index}
N['class_rate_median_pct'] = {s_: {a: float(cls.loc[s_, a]) for a in ['MP','NP','RW']}
                              for s_ in cls.index}
N['fungal_rpm_MP_winter'] = float(2**med.loc['Winter','MP'] * 1e6)
N['fungal_rpm_MP_summer'] = float(2**med.loc['Summer','MP'] * 1e6)
N['fp_floor_rpm'] = 0.16

chk(N['MP_slope_within_deposit']['P'] < 0.01,
    f"MP slope is significant inside the single deposit (P = {N['MP_slope_within_deposit']['P']:.4f})")
chk(N['NP_slope_within_deposit']['P'] > 0.05 and N['RW_slope_within_deposit']['P'] > 0.05,
    'NP and RW slopes are not significant inside the single deposit')
chk(N['MP_winter_to_summer']['n_rise'] >= 14, 'MP rises at >=14 of 15 sites')
chk(cls.loc['Summer','MP'] < cls.loc['Winter','MP'],
    'classification rate FALLS in summer, so it cannot inflate the summer MP signal')
chk(N['fungal_rpm_MP_winter'] / N['fp_floor_rpm'] > 10,
    f"winter MP sits {N['fungal_rpm_MP_winter']/N['fp_floor_rpm']:.0f}x above the false-positive floor")

json.dump(N, open(os.path.join(OUT, 'NUMBERS.json'), 'w'), indent=1)
j.to_csv(os.path.join(OUT, 'block_level_by_arm.tsv'), sep='\t', index=False)
print(f'\nwrote {OUT}/NUMBERS.json and block_level_by_arm.tsv')
print(f'SUMMARY checks_failed={len(fails)}')
sys.exit(1 if fails else 0)
