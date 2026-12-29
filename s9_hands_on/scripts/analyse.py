#!/usr/bin/env python3
"""Pre-registered S9 analysis for DUD-E `ada`, 400-compound subset."""
import json, os, sys, csv, math
import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFingerprintGenerator, DataStructs
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
RDLogger.DisableLog('rdApp.*')

WORK, RAW, OUTDIR = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(OUTDIR, exist_ok=True)
recs = json.load(open(os.path.join(WORK, 'compounds.json')))

# ---------- vina scores ----------
def best_score(path):
    for line in open(path):
        if line.startswith('REMARK VINA RESULT:'):
            return float(line.split()[3])
    return None

missing = []
for r in recs:
    p = os.path.join(WORK, 'out', r['id'] + '_out.pdbqt')
    if not os.path.exists(p):
        p = os.path.join(WORK, 'out', r['id'] + '.pdbqt')
    r['vina_score'] = best_score(p) if os.path.exists(p) else None
    if r['vina_score'] is None:
        missing.append(r['id'])
print(f"ligands with a Vina score: {sum(r['vina_score'] is not None for r in recs)}/{len(recs)}")
if missing: print("  MISSING:", ", ".join(missing[:20]))

# ---------- ECFP4 vs crystal ligand ----------
q = Chem.MolFromMol2File(os.path.join(RAW, 'crystal_ligand.mol2'), removeHs=True, sanitize=True)
gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
qfp = gen.GetFingerprint(q)
for r in recs:
    m = Chem.MolFromSmiles(r['smiles'])
    r['ecfp4_tanimoto'] = DataStructs.TanimotoSimilarity(qfp, gen.GetFingerprint(m))

# ---------- metrics ----------
y = np.array([r['is_active'] for r in recs])
N, NA, ND = len(y), int(y.sum()), int((1 - y).sum())

def roc(scores, y):
    """scores: higher = predicted more active. Returns fpr, tpr, auc (rank-based, ties averaged)."""
    s = np.asarray(scores, float)
    order = np.argsort(-s, kind='mergesort')
    ys = y[order]
    tpr = np.concatenate([[0], np.cumsum(ys) / ys.sum()])
    fpr = np.concatenate([[0], np.cumsum(1 - ys) / (1 - ys).sum()])
    # Mann-Whitney AUC with tie handling
    ranks = np.empty(len(s), float)
    o = np.argsort(s, kind='mergesort')
    sv = s[o]; i = 0; rk = np.empty(len(s), float)
    while i < len(sv):
        j = i
        while j + 1 < len(sv) and sv[j + 1] == sv[i]: j += 1
        rk[i:j + 1] = (i + j) / 2.0 + 1
        i = j + 1
    ranks[o] = rk
    auc = (ranks[y == 1].sum() - NA * (NA + 1) / 2) / (NA * ND)
    return fpr, tpr, auc

def ef(scores, y, frac=0.10):
    s = np.asarray(scores, float)
    n = int(round(frac * len(s)))
    top = np.argsort(-s, kind='mergesort')[:n]
    return (y[top].sum() / n) / (y.sum() / len(y)), int(y[top].sum()), n

have = np.array([r['vina_score'] is not None for r in recs])
vina = np.array([r['vina_score'] if r['vina_score'] is not None else 0.0 for r in recs])
ecfp = np.array([r['ecfp4_tanimoto'] for r in recs])
heavy = np.array([r['heavy_atoms'] for r in recs], float)

res = {}
fpr_d, tpr_d, auc_d_neg = roc(-vina, y)      # more negative = better
_,     _,     auc_d_pos = roc(vina,  y)      # more positive = better
fpr_f, tpr_f, auc_f = roc(ecfp, y)
fpr_h, tpr_h, auc_h = roc(heavy, y)          # more heavy atoms = better

se_hanley = math.sqrt((auc_d_neg*(1-auc_d_neg) + (NA-1)*(auc_d_neg/(2-auc_d_neg)-auc_d_neg**2)
                       + (ND-1)*(2*auc_d_neg**2/(1+auc_d_neg)-auc_d_neg**2)) / (NA*ND))

ef_d = ef(-vina, y); ef_f = ef(ecfp, y); ef_h = ef(heavy, y)

print(f"\nN={N}  actives={NA}  decoys={ND}")
print(f"AUC docking  (more negative better) : {auc_d_neg:.4f}   <-- Vina convention")
print(f"AUC docking  (more positive better) : {auc_d_pos:.4f}")
print(f"AUC ECFP4 vs crystal ligand         : {auc_f:.4f}")
print(f"AUC heavy-atom null                 : {auc_h:.4f}")
print(f"Hanley-McNeil SE on docking AUC     : {se_hanley:.4f}")
print(f"EF10% docking : {ef_d[0]:.3f}  ({ef_d[1]}/{ef_d[2]} actives in top {ef_d[2]})")
print(f"EF10% ECFP4   : {ef_f[0]:.3f}  ({ef_f[1]}/{ef_f[2]})")
print(f"EF10% null    : {ef_h[0]:.3f}  ({ef_h[1]}/{ef_h[2]})")
print(f"max possible EF10% = {len(y)/ef_d[2]*0 + (1/ (y.sum()/len(y))):.3f} (if top 10% were all actives)"
      if False else "")

# ---------- plots ----------
def roc_plot(fname, curves, title):
    plt.figure(figsize=(5.2, 5))
    for (f, t, a, lab, col) in curves:
        plt.plot(f, t, color=col, lw=2, label=f"{lab} (AUC {a:.3f})")
    plt.plot([0, 1], [0, 1], 'k--', lw=1, label='random (AUC 0.500)')
    plt.xlabel('false positive rate'); plt.ylabel('true positive rate')
    plt.title(title); plt.legend(loc='lower right', fontsize=8)
    plt.xlim(0, 1); plt.ylim(0, 1); plt.tight_layout()
    plt.savefig(os.path.join(OUTDIR, fname), dpi=150); plt.close()

C = [(fpr_d, tpr_d, auc_d_neg, 'Vina docking', '#1f77b4'),
     (fpr_f, tpr_f, auc_f, 'ECFP4 vs crystal ligand', '#d62728'),
     (fpr_h, tpr_h, auc_h, 'heavy-atom null', '#7f7f7f')]
roc_plot('roc_all.png', C, 'DUD-E ada, 93 actives / 307 decoys')
for (f, t, a, lab, col), nm in zip(C, ['roc_docking.png', 'roc_ecfp4.png', 'roc_null.png']):
    roc_plot(nm, [(f, t, a, lab, col)], f'DUD-E ada — {lab}')

# enrichment plot
plt.figure(figsize=(5.2, 5))
for (sc, lab, col) in [(-vina, 'Vina docking', '#1f77b4'), (ecfp, 'ECFP4 vs crystal ligand', '#d62728'),
                       (heavy, 'heavy-atom null', '#7f7f7f')]:
    o = np.argsort(-np.asarray(sc, float), kind='mergesort')
    x = np.arange(1, N + 1) / N
    plt.plot(x, np.cumsum(y[o]) / NA, color=col, lw=2, label=lab)
plt.plot([0, 1], [0, 1], 'k--', lw=1, label='random')
plt.axvline(0.10, color='k', lw=0.8, alpha=.4)
plt.xlabel('fraction of database screened'); plt.ylabel('fraction of actives found')
plt.title('Enrichment — DUD-E ada'); plt.legend(loc='lower right', fontsize=8)
plt.xlim(0, 1); plt.ylim(0, 1); plt.tight_layout()
plt.savefig(os.path.join(OUTDIR, 'enrichment.png'), dpi=150); plt.close()

# ---------- CSV ----------
with open(os.path.join(OUTDIR, 'ada_docking_scores.csv'), 'w', newline='') as fh:
    w = csv.writer(fh)
    w.writerow(['id', 'smiles', 'is_active', 'vina_score', 'heavy_atoms'])
    for r in recs:
        w.writerow([r['id'], r['smiles'], r['is_active'],
                    '' if r['vina_score'] is None else f"{r['vina_score']:.2f}", r['heavy_atoms']])

json.dump({'n': N, 'n_actives': NA, 'n_decoys': ND,
           'auc_docking_more_negative_better': auc_d_neg,
           'auc_docking_more_positive_better': auc_d_pos,
           'auc_ecfp4': auc_f, 'auc_heavy_atom_null': auc_h,
           'hanley_mcneil_se_docking': se_hanley,
           'ef10_docking': ef_d[0], 'ef10_ecfp4': ef_f[0], 'ef10_null': ef_h[0],
           'ef10_counts': {'docking': ef_d[1], 'ecfp4': ef_f[1], 'null': ef_h[1], 'n_top': ef_d[2]},
           'missing_scores': missing},
          open(os.path.join(OUTDIR, 'metrics.json'), 'w'), indent=1)
print("\nwrote plots + CSV to", OUTDIR)
