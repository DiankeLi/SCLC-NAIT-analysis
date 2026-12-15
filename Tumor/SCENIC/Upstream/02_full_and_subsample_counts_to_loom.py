# Tumor expression matrices to Loom

import os
SCLC_ROOT = os.path.abspath(os.environ.get("SCLC_PROJECT_DIR", "."))

import os
import numpy as np
import scanpy as sc
import loompy as lp
import warnings

warnings.filterwarnings('ignore')

work_dir = os.path.join(SCLC_ROOT, "data_out/tumor_new/scenic_tumor")
csv_path = "tumor_exp_fast.csv"
loom_path = "tumor_sclc.loom"

os.chdir(work_dir)

if os.path.exists(csv_path):

    x = sc.read_csv(csv_path)

    row_attrs = {"Gene": np.array(x.var_names)}
    col_attrs = {"CellID": np.array(x.obs_names)}

    lp.create(loom_path, x.X.transpose(), row_attrs, col_attrs)

    del x
else:
    print(f"Error: {csv_path} not found in {work_dir}!")

work_dir = os.path.join(SCLC_ROOT, "data_out/tumor_new/scenic_tumor_sub")
os.chdir(work_dir)

csv_path = "tumor_sub_exp_fast.csv"
loom_path = "tumor_sub_sclc.loom"

x = sc.read_csv(csv_path)

row_attrs = {"Gene": np.array(x.var_names)}
col_attrs = {"CellID": np.array(x.obs_names)}

lp.create(loom_path, x.X.transpose(), row_attrs, col_attrs)

del x
