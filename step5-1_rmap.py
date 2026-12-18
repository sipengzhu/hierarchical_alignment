from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
from neuromaps.datasets import fetch_fslr
from neuromaps.transforms import mni152_to_fslr
from nilearn.maskers import NiftiLabelsMasker
from surfplot import Plot

# 1. Configuration

wd = Path(__file__).resolve().parent
out_dir = wd / "s5_dbs"
out_dir.mkdir(parents=True, exist_ok=True)

rmap = wd / "sourcedata" / "Rmap.nii"
atlas_img = wd / "sourcedata" / (
    "Schaefer2018_400Parcels_7Networks_order_FSLMNI152_2mm.nii.gz"
)

# 2. MNI152 to fsLR and medial-wall masking

gii_lh, _ = mni152_to_fslr(str(rmap))
data_lh = gii_lh.agg_data().astype(float, copy=True)

surfaces = fetch_fslr()
lh, _ = surfaces["inflated"]

sulc_lh = nib.load(surfaces["sulc"][0]).agg_data()
medial_lh = nib.load(surfaces["medial"][0]).agg_data()
data_lh[medial_lh == 0] = np.nan

# 3. Surface visualization

p = Plot(
    surf_lh=lh,
    views=["lateral", "medial"],
    layout="row",
    size=(500, 230),
    zoom=1.25,
)

p.add_layer({"left": sulc_lh}, cmap="binary_r", cbar=False)
p.add_layer(
    {"left": data_lh},
    cmap="coolwarm",
    color_range=(-0.5, 0.5),
    zero_transparent=True,
)

fig = p.build(
    cbar_kws={"location": "right", "decimals": 1, "shrink": 0.5}
)
fig.savefig(out_dir / "rmap.pdf", bbox_inches="tight")

# 4. Schaefer-400 parcellation

masker = NiftiLabelsMasker(
    labels_img=str(atlas_img),
    strategy="mean",
    standardize=None,
)

parcel_values = masker.fit_transform(str(rmap)).ravel()
if len(parcel_values) != 400:
    raise ValueError("Expected 400 Schaefer parcel values.")

df = pd.DataFrame({
    "parcel": [f"parcel_{i + 1}" for i in range(len(parcel_values))],
    "value": parcel_values,
})
df.to_csv(out_dir / "rmap_schaefer400.csv", index=False)
