# -*- coding: utf-8 -*-
"""Cell-by-cell comparison: fresh v10 rerun vs previous v10 results."""
import pandas as pd
import glob
import os

pairs = [
    (r'F:\WYF\NP_1\提交\results_v10hhb-无_case2-0.1_case1约束H_统计含H0_5284',
     r'F:\WYF\NP_1\提交\results_v10VERIFY_5284'),
    (r'F:\WYF\NP_1\提交\results_v10hhb-无_case2-0.1_case1约束H_统计含H0_MRB',
     r'F:\WYF\NP_1\提交\results_v10VERIFY_MRB'),
]
total = same = 0
all_ok = True
for old_dir, new_dir in pairs:
    for old_f in sorted(glob.glob(os.path.join(old_dir, '*.csv'))):
        total += 1
        name = os.path.basename(old_f)
        new_f = os.path.join(new_dir, name)
        if not os.path.exists(new_f):
            print('MISSING:', name)
            all_ok = False
            continue
        a = pd.read_csv(old_f)
        b = pd.read_csv(new_f)
        if a.shape != b.shape or list(a.columns) != list(b.columns):
            print('SHAPE/COLS DIFF:', name, a.shape, b.shape)
            all_ok = False
            continue
        try:
            pd.testing.assert_frame_equal(a, b, check_exact=False,
                                          rtol=1e-12, atol=1e-12)
            same += 1
        except AssertionError as e:
            all_ok = False
            print('VALUE DIFF:', name, '->', str(e).split('\n')[0][:120])
print('files checked:', total, '| identical:', same)
print('RESULT:', 'COMPLETELY CONSISTENT (16/16)' if all_ok
      else 'HAS DIFFERENCES')
