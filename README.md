
# Cortical hierarchical alignment and consciousness

This repository contains the analysis and visualization code for our study **"A shared cortical hierarchical signature links loss of consciousness and thalamic stimulation outcomes"**. The study investigates the alignment of cortical functional connectivity (FC) with the sensorimotor–association (S–A) axis across pathological, pharmacological, and physiological loss of consciousness (LOC), and its relevance to clinical improvement following thalamic deep brain stimulation (DBS).

## Code

- `step1_alignment.R`: Quantifies whole-brain hierarchical alignment at the group and individual levels and compares conscious and unconscious states across the three LOC models.
- `step2_coupling.R`: Examines consciousness-dependent associations of hierarchical alignment with functional integration, segregation, and cognitive matching.
- `step3_net_alignment.R`: Characterizes within- and between-network hierarchical alignment across consciousness states.
- `step4_lmm.R`: Identifies large-scale network connections associated with hierarchical alignment using linear mixed-effects models and examines default mode–action mode network connectivity across LOC models.
- `step5-1_rmap.py`: Visualizes the DBS therapeutic connectivity map (R-map) and projects it onto the Schaefer-400 cortical parcellation.
- `step5-2_dbs.R`: Examines the spatial alignment of the therapeutic R-map with the S–A axis and the associations between preoperative hierarchical alignment and clinical outcomes following DBS, including sensitivity and nested regression analyses.
