# Convert myeloid expression matrices to Loom

import os
SCLC_ROOT = os.path.abspath(os.environ.get("SCLC_PROJECT_DIR", "."))

source_path_01 = os.path.join(SCLC_ROOT, "data_out/monomacro/")

import os
import numpy as np
import scanpy as sc
import loompy as lp
import warnings

warnings.filterwarnings('ignore')

base_dir = source_path_01

lineages = {
    "Mono": {
        "folder": "scenic_mono", 
        "csv_file": "mono_exp_fast.csv", 
        "loom_file": "mono_sclc.loom"
    },
    "DC": {
        "folder": "scenic_dc", 
        "csv_file": "dc_exp_fast.csv", 
        "loom_file": "dc_sclc.loom"
    },
    "Mac": {
        "folder": "scenic_mac", 
        "csv_file": "mac_exp_fast.csv", 
        "loom_file": "mac_sclc.loom"
    }
}

for name, info in lineages.items():
    work_dir = os.path.join(base_dir, info["folder"])

    os.chdir(work_dir)
    
    csv_path = info["csv_file"]
    loom_path = info["loom_file"]

    if os.path.exists(csv_path):
                     
        x = sc.read_csv(csv_path)

        row_attrs = {"Gene": np.array(x.var_names)}
        col_attrs = {"CellID": np.array(x.obs_names)}

        lp.create(loom_path, x.X.transpose(), row_attrs, col_attrs)

        del x
    else:
        print(f"Error: {csv_path} not found in {work_dir}!")
