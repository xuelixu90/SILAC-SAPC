# -*- coding: utf-8 -*-
"""v10 defaults: 5284 vs MRB comparison + high-confidence reproducibility."""
import pandas as pd

root = r'F:\WYF\NP_1\提交'
A = root + r'\results_v10hhb-无_case2-0.1_case1约束H_统计含H0_5284'
B = root + r'\results_v10hhb-无_case2-0.1_case1约束H_统计含H0_MRB'
groups = ['DGEV_PC_1-3', 'DGEV_PC_10-12', 'DGEV_PC_4-9', 'UCEVPC']
key = 'Representative_ID'
prim = ['Acquired-only (Level 1)', 'Acquired-only (Level 2)',
        'Source-corrected, high confidence',
        'Source-corrected, medium confidence']
order = prim + ['Source-corrected, single-peptide strong candidate',
                'Source-corrected, single-peptide candidate', 'Unclassified',
                'Ambiguous', 'Likely_residual', 'Control_absent_other',
                'Target_group_missing']

rows, detail = [], []
for g in groups:
    a = pd.read_csv(A + '\\' + g + '_vs_UCEV_all.csv')
    b = pd.read_csv(B + '\\' + g + '_vs_UCEV_all_MRB.csv')
    ca, cb = a.classification.value_counts(), b.classification.value_counts()
    print('=' * 62)
    print(g)
    print('%-50s %6s %6s' % ('classification', '5284', 'MRB'))
    for k in order:
        v1, v0 = ca.get(k, 0), cb.get(k, 0)
        if v1 or v0:
            print('%-50s %6d %6d' % (k, v1, v0))
    pa = set(a[a.classification.isin(prim)][key])
    pb = set(b[b.classification.isin(prim)][key])
    inter = pa & pb
    union = pa | pb
    r1 = len(inter) / len(pa) if pa else float('nan')
    r2 = len(inter) / len(pb) if pb else float('nan')
    jac = len(inter) / len(union) if union else float('nan')
    print('primary: 5284=%d  MRB=%d  交集=%d' % (len(pa), len(pb), len(inter)))
    print('高置信重复率: 交集/5284=%.3f  交集/MRB=%.3f  Jaccard=%.3f'
          % (r1, r2, jac))
    rows.append([g, len(pa), len(pb), len(inter), round(r1, 3), round(r2, 3),
                 round(jac, 3)])
    m = a[[key, 'classification']].merge(
        b[[key, 'classification']], on=key, suffixes=('_5284', '_MRB'))
    m = m[m.classification_5284 != m.classification_MRB]
    m.insert(0, 'group', g)
    detail.append(m)

t = pd.DataFrame(rows, columns=['group', 'primary_5284', 'primary_MRB',
                                '交集', '重合率_对5284', '重合率_对MRB',
                                'Jaccard'])
print('=' * 62)
print(t.to_string(index=False))
out = root + r'\v10默认_5284对比MRB_高置信重复率_20261204.xlsx'
with pd.ExcelWriter(out, engine='openpyxl') as w:
    t.to_excel(w, sheet_name='高置信重复率', index=False)
    pd.concat(detail, ignore_index=True).to_excel(
        w, sheet_name='分类差异明细', index=False)
print('saved:', out)
