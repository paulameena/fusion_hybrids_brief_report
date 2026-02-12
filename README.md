# Cell-Cell Fusions in NSCLC Speed Cancer Evolution Via Treatment Resistant Hybrids

-   Experimental Design and Data Generation: Dagim S. Tadele, with assistance from Simon Rayner, SIqing Liu, and Endalkachew A. Alemu

-   Code Production and Data Analysis: Paulameena V. Shultes and Arda Durmaz

-   Experimental Design and Interpretation: all of the above plus Davis T. Weaver, Mina N. Dinh, Rowan Barker-Clarke, Jacob G. Scott, and Andriy Marusyk

-   Supervising Authors: Andriy Marusyk and Jacob G. Scott

-   Corresponding Author(s): Jacob G. Scott at scottj10\@ccf.org and Paulameena Shultes pvs13\@case.edu

## Figure 1D

Run Figure1D.ipynb in a folder with cell_fusion_double_positive.xlsx. Ensure working directory is set to the folder holding both files (e.g. Figure 1 folder). Code is annotated for interpretability; we recommend running it in Jupyter Notebook or Jupyter Lab using python3.12 or later.

## Figure 2A

This figure is objectively the most complicated to generate. This is a multi-step process using a combination of Python and R. Ensure your working directory is set properly to the folder containing all relevant files e.g. Figure 2A. Follow these steps to reproduce:

1.  (Optional) Run cell_cell_viability_convert_to_csv.ipynb to generate the individual CSV files for each drug assay. This code relies on the consolidated_scaled_viability.xlsx file, and will generate CSV files in the nested /drug_data2 folder. We recommend running this notebook in Jupyter Lab or Notebook using python3.12 or later. The drug_data2 folder has been pre-populated with the CSV files for ease.
2.  (Optional) Run local_dose_IC50boxplots.R in Rstudio or a terminal. This code relies on the CSV files generated in step 1. Make sure your working directory is set to the folder containing the R file and the subfolder drug_data2/. This file runs bootsrtaps the drug response data to curve-fit a hill function over multiple runs. This will generate the drug_res.csv and drugIC50s.csv files. These have been prepopulated in the folder for ease.
3.  To generate the plot, run IC50_heatmap.ipynb in Jupyter Notebook or Lab using python 3.12 or a later version. This will take the median values of the IC50 estimates from drugIC50s.csv and convert to a heatmap as displayed in figure 2A of the manuscript.

## Figure 2B and Table 1

Run rna-seq-analysis-Fig2b_and-table.Rmd to generate Figure 2B and Table 1 of the manuscript. This code has file dependencies with rna_2_counts (1).csv, tx2_gene (1).csv, obs_ft (1).csv and f_list.csv, and relies on gencode annotations encoded in gencode.v47.chr_patch_hapl_scaff.annotation.gtf. Ensure your working directory is set to the folder holding all of these files (e.g. Figure 2B + Table 1 folder). Due to github file size constraints, the gencode file has not been provided for you, so you will need to download it separately. 
