# Convert T-cell expression matrices to Loom

import os
SCLC_ROOT = os.path.abspath(os.environ.get("SCLC_PROJECT_DIR", "."))

source_path_01 = os.path.join(SCLC_ROOT, "data_out/tnk/cd4_scenic_v2/")
source_path_02 = os.path.join(SCLC_ROOT, "data_out/tnk/cd8_scenic_v2/")

import os
import loompy as lp
import numpy as np
import scanpy as sc

os.chdir(source_path_01)

x4 = sc.read_csv("cd4_exp_fast.csv")
row_attrs_4 = {"Gene": np.array(x4.var_names)}
col_attrs_4 = {"CellID": np.array(x4.obs_names)}
lp.create("cd4_sclc.loom", x4.X.transpose(), row_attrs_4, col_attrs_4)

os.chdir(source_path_02)

x8 = sc.read_csv("cd8_exp_fast.csv")
row_attrs_8 = {"Gene": np.array(x8.var_names)}
col_attrs_8 = {"CellID": np.array(x8.obs_names)}
lp.create("cd8_sclc.loom", x8.X.transpose(), row_attrs_8, col_attrs_8)
