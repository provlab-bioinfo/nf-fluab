nextclade-datasets.csv_org was from nf-flu 
# list is updated: 2026-12-23, updated nexclade-datasets.csv added tag col. 
singularity shell /nfs/APL_Genomics/apps/production/NXF_HOME/NXF_SINGULARITY_CACHEDIR/depot.galaxyproject.org-singularity-nextclade-3.23.0--h9ee0642_0.img
bash refresh_nextclade_datasets.sh nextclade-datasets.csv
bash download_nextclade_datasets.sh 

