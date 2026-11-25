# CPSC545-Final-Project

### Setup

MuSiC is a tool that came from GitHub and requires separate installation. Run the following:

```
conda env create -f environment.yml
conda activate decon
R -e 'remotes::install_github("xuranw/MuSiC@f21fe67f5670d5e9fca0ad7550abaae3423eb59c")'
```

This should install v1.0.0 of MuSiC at the specified commit used to initially run this analysis.