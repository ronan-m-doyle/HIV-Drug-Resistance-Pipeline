# HIV Drug Resistance Pipeline
Bioinformatics pipeline for predicting HIV resistance from ONT amplicon sequences from gag-pol region.

## Install

```
git clone https://github.com/ronan-m-doyle/HIV-Drug-Resistance-Pipeline.git
cd HIV-Drug-Resistance-Pipeline/

conda env create -f hiv_pipeline_env.yml -n HIV_pipeline

git clone https://github.com/rrwick/Porechop.git
cd Porechop
make
./porechop-runner.py -h
cd ..
cp -vf adapters.py Porechop/porechop/

```

## Run

```
conda activate HIV_pipeline
bash hiv_pipeline.sh --samplesheet samplesheet.csv --threads 1 --rundir example_run_directory/
```
