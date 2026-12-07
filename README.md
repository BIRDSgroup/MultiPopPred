# MultiPopPred

This is the official repository of the manuscript "MultiPopPred: A Trans-Ethnic Disease Risk Prediction Method, and its Application to the South Asian Population" by Ritwiz Kamal and Manikandan Narayanan.

- [License Preamble](#license-preamble)
- [Getting Started](#section-1-multipoppred---getting-started)
- [Using MultiPopPred](#section-2-using-multipoppred)
  - [Running via Command Line](#running-via-command-line)  
  - [Running Jupyter Notebooks](#running-jupyter-notebooks)
  - [Input Requirements](#input-requirements)
  - [Expected Outputs](#multipoppred-output)
  - [Example Data](#running-multipoppred-with-example-data)
- [Data Availability and Reproducibility](#section-4-data-availability-and-reproducibility)
- [MultiPopPred - Five Versions](#section-5-multipoppred---five-versions)
- [Support](#section-6-support)
- [Citation](#section-7-citation)

## License Preamble
Copyright 2024 BIRDS Group, IIT Madras

MultiPopPred is a free software: you can redistribute it and modify it under the terms of the GNU Lesser General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.

MultiPopPred is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. Please take a look at the GNU Lesser General Public License for more details.

You should have received a copy of the GNU Lesser General Public License along with MultiPopPred. If not, see [https://www.gnu.org/licenses/](https://www.gnu.org/licenses/).

## Section 1: MultiPopPred - Getting Started

- The MultiPopPred Github repository can be downloaded using
   ```
   git clone https://github.com/BIRDSgroup/MultiPopPred.git
   ```
- Example data for running the scripts is made available here:
    - [Link to example data 1: Continuous Phenotype (without covariates)](https://1drv.ms/u/c/1d2cade3bfb64a9a/IQBLR4sk1b0bQKwGStjnr6W_AZUv78COHeU_neWaNOM_cVg?e=F0WnDB)
    - [Link to example data 2: Continuous Phenotype (with covariates)](https://1drv.ms/u/c/1d2cade3bfb64a9a/IQDEheuQoZhES6tlc8sF5if4AT1s9UFrOVJ1TEgyznWS8Mc?e=hHQB5y)
    - [Link to example data 3: Binary Phenotype (with covariates)](https://1drv.ms/u/c/1d2cade3bfb64a9a/IQCiPrCsjm4US4tUFVCdXYGBAWHVwLaR0ffxRpHcOUx98OE?e=r3xhjA)
- Hardware Requirements
  - MultiPopPred requires only a standard computer with enough RAM and CPU-cores to support the in-memory operations. 
- Software Requirements
   - OS Requirements
     - MultiPopPred is supported for MacOS and Linux. We have tested MultiPopPred on the following systems:
       - Linux: Ubuntu 18.04, 24.04 and CentOS 7.9.2009
       - MacOS: Ventura 13.5
   - Python Dependencies
     - Basic Python packages required to use MultiPopPred are available in [requirements.txt](./requirements.txt). Typical install time for each package on a "normal" desktop computer is ~2-5 minutes.
     - Optional: The complete conda environment can be reproduced using [environment.yml](./environment.yml).
       ```
       conda env create -f environment.yml
       ```
  - [PLINK2](https://www.cog-genomics.org/plink/2.0/) must be downloaded and kept in the working directory.
- Additional information such as Supplementary Data files associated with the manuscript are provided in [Supplementary Data](https://docs.google.com/spreadsheets/d/1VuHLhNLbnReKbVP-_tcBvtcsDuvDXGk-rILpnUrgPAY/edit?gid=138629910#gid=138629910) .

## Section 2: Using MultiPopPred

### Running via Command Line

A unified MultiPopPred master python (.py) file including all versions of the method is now available for use. Below we demonstrate a sample usage of for our default version (MPP-PRS+) along with details on all optional and mandatory arguments. Other versions can be used in a similar manner depending on their specific input requirements. 

```
bash
python MPP_master.py \
  --version MPP-PRS+ \
  --chr 1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22 \
  --trait_type continuous \
  --bfileTrain /data/target/train_chr \
  --phenoTrain /data/target/train_pheno.txt \
  --covTrain /data/target/train_cov.txt \
  --auxPops EUR,EAS,AFR \
  --prsAux /data/aux/EUR_prs_chr,/data/aux/EAS_prs_chr,/data/aux/AFR_prs_chr \
  --validate True \
  --bfileVal /data/target/val_chr \
  --phenoVal /data/target/val_pheno.txt \
  --covVal /data/target/val_cov.txt \
  --L1 0.001,0.01,0.1,1,10,1000,10000 \
  --out /data/output/mpp_results \
  --Nthreads all \
  --verbose False
```
#### File Format Specifications

The pipeline relies on several tab-separated text files. **Note:** For chromosome-specific files (genotypes, PRS, SS, Covariates), you only provide the **prefix** to the script, and the pipeline automatically appends the chromosome number and the extension (e.g., `prefix1.txt`, `prefix1.bed`).

1. Summary Statistics (SS) & Polygenic Risk Score (PRS) Files
Whether you are providing Auxiliary PRS (`--prsAux`), Auxiliary Summary Statistics (`--ssAux`), Target PRS (`--prsTar`), or Target Summary Statistics (`--ssTar`), the input `.txt` files **must** be tab-separated and contain the following column headers:

| CHR | SNP | POS | A1 | A2 | BETA |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 1 | rs12345 | 10000 | A | G | 0.052 |
| 1 | rs67890 | 10500 | C | T | -0.014 |

*Note 1: The pipeline filters SNPs by intersecting the `SNP` column across the target genotypes and auxiliary datasets.*

*Note 2: The BETA column should be populated with logOR values in case of binary traits.*

*Note 3: It is assumed that the GWAS summary statistics and PRS input files have been through allele harmonization. If not, the [allele_harmonization.R](./Scripts/allele_harmonization.R) script could be used for the same as a pre-prcessing step.*

2. Phenotype Files (`--phenoTrain`, `--phenoVal`)
Must be a tab-separated file containing three columns explicitly named `FID`,`IID`,`Pheno`.
* For **continuous** traits: Float/integer values.
* For **binary** traits: Must be coded as `0` (controls) and `1` (cases).

3. Covariate Files (`--covTrain`, `--covVal`) *(Optional)*
Must be a tab-separated file. The script ignores the first two columns (`FID` and `IID` in PLINK formats) and reads all subsequent columns as covariates starting from index 2.

#### Command-Line Arguments

General & System Settings

* **`--version`** `<str>` (Default: `MPP-PRS+`)
  Specify which version of the MultiPopPred model to use. 
  *Choices: `MPP-PRS+`, `MPP-PRS`, `MPP-PRS-TarSS`, `MPP-GWAS`, `MPP-GWAS-TarSS`, `MPP-GWAS-Admix`.*
* **`--chr`** `<str>` (Default: `1,2,3,...,22`)
  Comma-separated integers specifying which chromosomes to process.
* **`--trait_type`** `<str>`
  Specify whether the phenotype trait is `binary` or `continuous`.
* **`--out`** `<str>` **(Required)**
  Absolute or relative path to the output directory where results will be saved.
* **`--Nthreads`** `<str>` (Default: `all`)
  Number of threads to use for parallelizing across chromosomes. Acceptable inputs are an integer or `'all'`.
* **`--seed`** `<int>` (Default: `123`)
  Seed value to ensure reproducibility across runs.
* **`--verbose`** `<bool>` (Default: `True`)
  Set to `True` or `False` to enable or disable detailed console output. `False` is advised when using parallel processing to avoid clutter in outputs. 

---

Target Population Training Files

* **`--bfileTrain`** `<str>`
  Prefix path to the target population's training genotype data in PLINK binary format (e.g., `/path/tar_train_chr`). The script will append the chromosome number and `.bed`/`.bim`/`.fam` extensions.
* **`--bfileExtLD`** `<str>`
  Prefix path to the target population's external LD reference file. Required for `TarSS` model versions.
* **`--phenoTrain`** `<str>`
  Path to the target population's ground-truth training phenotype file.
* **`--covTrain`** `<str>` *(Optional)*
  Path to the target population's training set covariates.
* **`--ssTar`** `<str>`
  Path to the target population's summary statistics file (`.txt`). Required for version `MPP-GWAS-TarSS`.
* **`--prsTar`** `<str>`
  Path to the target population's single ancestry PRS file (`.txt`). Required for version `MPP-PRS-TarSS`.

---

Auxiliary Population Files

* **`--auxPops`** `<str>`
  Comma-separated list of auxiliary population identifiers (e.g., `EUR,EAS,AMR,AFR`).
* **`--ssAux`** `<str>`
  Comma-separated prefix paths to the auxiliary populations' summary statistics files. Must match the order provided in `--auxPops`.
* **`--prsAux`** `<str>`
  Comma-separated prefix paths to the auxiliary populations' single ancestry PRS files. Must match the order provided in `--auxPops`.
* **`--AdmixWeights`** `<str>`
  Path to the file containing admixture proportions. Required exclusively for the `MPP-GWAS-Admix` version.
* **`--Neff`** `<str>`
  Comma-separated effective sample sizes for auxiliary populations, followed by the target population's effective sample size at the very end.

---

Validation Settings

* **`--validate`** `<bool>` (Default: `True`)
  Enable or disable the validation step to tune hyperparameters.
* **`--bfileVal`** `<str>`
  Prefix path to the validation target genotype data in PLINK format.
* **`--phenoVal`** `<str>`
  Path to the validation ground-truth phenotype file.
* **`--covVal`** `<str>` *(Optional)*
  Path to the validation dataset covariates.

---

Optimization & Penalties (L-BFGS)

* **`--L1`** `<str>` (Default: `0.0001,0.001,0.01,0.1,1,10,100,1000,10000`)
  Comma-separated list of L1 penalty floats to test during validation cross-checking. If `--validate False`, you must provide a single float.
* **`--L2`** `<str>` (Default: `0.0001,0.001,0.01,0.1,0.5,0.9,0.99`)
  Comma-separated list of L2 penalty floats (utilized in `TarSS` versions). If `--validate False`, you must provide a single float.
* **`--smoothing`** `<float>` (Default: `0.1`)
  Nesterov smoothing parameter used for calculating the L1 penalty derivative.
* **`--max_iter`** `<int>` (Default: `10000`)
  Maximum number of iterations allowed for the L-BFGS optimizer.
* **`--tol`** `<float>` (Default: `0.0001`)
  Tolerance threshold for L-BFGS convergence.
* **`--max_fun`** `<int>` (Default: `100000`)
  Maximum number of function evaluations for L-BFGS.

---
---
### Running Jupyter Notebooks

The basic code for all five versions of MultiPopPred has been provided as Jupyter Notebooks (.ipynb files). To run these notebooks, one must have Jupyter installed on their systems which can easily be done following the instructions [over here](https://jupyter.org/install). Once Jupyter has been installed properly, Jupyter Notebook can be initialized as follows:

(a) For initializing Jupyter Notebook on local system
```
jupyter-notebook
```
(b) For initializing Jupyter Notebook on remote server

Step 1: From terminal 1 enter the command
```
jupyter-notebook --no-browser
```
Step 2: From terminal 2 login to remote server using 
```
ssh -L 8080:localhost:xxxx username@hostname
```
(Here xxxx comes from the port number that you get after Step 1)

Step 3: From your browser, go to [http://localhost:8080/](http://localhost:8080/) and enter the token (Obtained after Step 1) for logging into jupyter notebook.

### Input Requirements

This section describes the input requirements for the five versions of MultiPopPred - MPP-PRS+, MPP-PRS, MPP-GWAS, MPP-GWAS-TarSS, MPP-GWAS-Admixture.

#### MPP-PRS+

The code for MPP-PRS+ is available at [MPP-PRS+.ipynb](./Scripts/MPP-PRS+.ipynb)

MPP-PRS+ requires the following inputs:
1. Outputs (from single-ancestry PRS analysis) from Lassosum-TrueLD for each auxiliary population (and optionally the target population).
   (A detailed account of the code, input and output requirements for Lassosum-TrueLD are provided later in this section)
   ```
     CHR	SNP	        POS	        A1 A2 BETA
     22	rs5747999	17075353.0	A  C  0.0004
     22	rs1807512	17221495.0	C  T  -0.0009
   ```
2. Target Population's Genotype files for training, validation and testing datasets in [PLINK's](https://www.cog-genomics.org/plink/) bed/bim/fam format.
   
   2.1. The .bed file contains the binary encoded genotypes

   2.2. The .bim file contains information on SNPs in the following format
   ```
   22 rs5747999 0 17075353 A C
   22 rs1807512 0 17221495 C T
   ```

   2.3. The .fam file contains information on samples/individuals in the following format
   ```
   1001 1001 0 0 0 -9
   1002 1002 0 0 0 -9
   ```
   
3. Target Population's Phenotype files for training, validation and testing datasets in the following format
   ```
   FID   IID   Pheno
   1001  1001  -0.5708
   1002  1002  -0.5035
   ```
4. A L1 penalty value.

#### Lassosum-TrueLD

The master code for Lassosum (our implementation) is available at [Lassosum_master.py](./Scripts/Lassosum_master.py). Lassosum_master.py works with both continuous and binary traits. The script supports functionality with true LD (Lassosum-TrueLD) and without true LD (Lassosum-ExternalLD) for continuous traits and only with true LD for binary traits. A jupyter notebook based version of the Lassosum-TrueLD code is also available at [Lassosum_TrueLD.ipynb](./Scripts/Lassosum_TrueLD.ipynb).

Lassosum-TrueLD works on a single population/anestry at a time and requires the following inputs:

1. The population in consideration's Genotype files for training, validation and testing datasets in [PLINK's](https://www.cog-genomics.org/plink/) bed/bim/fam format.
   
   1.1. The .bed file contains the binary encoded genotypes.

   1.2. The .bim file contains information on SNPs in the same format as depicted in point 2.2 under MPP-PRS+ input requirements.

   1.3. The .fam file contains information on samples/individuals in the same format as depicted in point 2.3 under MPP-PRS+ input requirements.
   
2. The population in consideration's Phenotype files for training, validation and testing datasets in the same format as depicted in point 3 under MPP-PRS+ input requirements.
   
3. A L1 penalty value.

#### MPP-PRS

The code for MPP-PRS is available at [MPP-PRS.ipynb](./Scripts/MPP-PRS.ipynb)

MPP-PRS requires the following inputs:

1. Outputs from Lassosum-ExternalLD ([Lassosum_master.py](./Scripts/Lassosum_master.py) or [Lassosum2 (Zhang et al., Nat. Comms., 2024)](https://github.com/Jingning-Zhang/PROSPER)) for each auxiliary population (and optionally the target population). The expected input format for MPP-PRS is the same as MPP-PRS+.
   (A detailed account of the code, input and output requirements for Lassosum-ExternalLD are provided later in this section)
   
2. Target Population's Genotype files for training, validation and testing datasets in [PLINK's](https://www.cog-genomics.org/plink/) bed/bim/fam format.
   
   2.1. The .bed file contains the binary encoded genotypes

   2.2. The .bim file contains information on SNPs in the same format as depicted in point 2.2 under MPP-PRS+ input requirements.

   2.3. The .fam file contains information on samples/individuals in the same format as depicted in point 2.3 under MPP-PRS+ input requirements.
   
3. Target Population's Phenotype files for training, validation and testing datasets in the same format as depicted in point 3 under MPP-PRS+ input requirements.
   
4. A L1 penalty value.

#### Lassosum-ExternalLD

The code for Lassosum-ExternalLD can be found at [Lassosum_master.py](./Scripts/Lassosum_master.py) (our implementation) or at the Github repository of PROSPER (Lassosum2) ([Zhang et al., Nat. Comms., 2024](https://github.com/Jingning-Zhang/PROSPER)).

Lassosum-ExternalLD works on a single population/anestry at a time and requires the following inputs (A more detailed account of Lassosum2's code, input and output requirements can be found on [PROSPER's Github](https://github.com/Jingning-Zhang/PROSPER)):

1. The population in consideration's GWAS summary statistics
   
2. The population in consideration's Genotype files for training, validation and testing datasets in [PLINK's](https://www.cog-genomics.org/plink/) bed/bim/fam format.

   2.1. The .bed file contains the binary encoded genotypes.

   2.2. The .bim file contains information on SNPs in the same format as depicted in point 2.2 under MPP-PRS+ input requirements.

   2.3. The .fam file contains information on samples/individuals in the same format as depicted in point 2.3 under MPP-PRS+ input requirements.
       
3. The population in consideration's Phenotype files for training, validation and testing datasets merged into a single file in the following format:
   
4. The population in consideration's external LD reference panel which can be obtained from [PROSPER's Github](https://github.com/Jingning-Zhang/PROSPER).

#### MPP-GWAS

The code for MPP-GWAS can be found at [MPP-GWAS.ipynb](./Scripts/MPP-GWAS.ipynb)

MPP-GWAS requires the following inputs:

1. GWAS Summary Statistics for each auxiliary population (and optionally the target population) in the same format as MPP-PRS+.
   
2. Target Population's Genotype files for training, validation and testing datasets in [PLINK's](https://www.cog-genomics.org/plink/) bed/bim/fam format.
   
   2.1. The .bed file contains the binary encoded genotypes

   2.2. The .bim file contains information on SNPs

   2.3. The .fam file contains information on samples/individuals
   
3. Target Population's Phenotype files for training, validation and testing datasets
   
4. A L1 penalty value.

#### MPP-GWAS-TarSS

The code for MPP-GWAS-TarSS can be found at [MPP-GWAS-TarSS.ipynb](./Scripts/MPP-GWAS-TarSS.ipynb)

MPP-GWAS-TarSS requires the following inputs:

1. GWAS Summary Statistics for each auxiliary population as well as the target population in the same format as MPP-PRS+.
  
2. Target Population's external LD reference panel in [PLINK's](https://www.cog-genomics.org/plink/) bed/bim/fam format. The reference panel can be obtained from an appropriate source such as [1000 Genomes](https://cncr.nl/research/magma/). The computation of LD happens during runtime of the code.
   
3. L1 and L2 penalty values.

#### MPP-GWAS-Admixture

The code for MPP-GWAS-Admixture can be found at [MPP-GWAS-Admixture.ipynb](./Scripts/MPP-GWAS-Admixture.ipynb)

MPP-GWAS-Admixture requires the following inputs:

1. GWAS Summary Statistics for each auxiliary population (and optionally the target population) in the same format as MPP-PRS+.
   
2. Target Population's Genotype files for training, validation and testing datasets in [PLINK's](https://www.cog-genomics.org/plink/) bed/bim/fam format.
   
   2.1. The .bed file contains the binary encoded genotypes

   2.2. The .bim file contains information on SNPs

   2.3. The .fam file contains information on samples/individuals
   
3. Target Population's Phenotype files for training, validation and testing datasets.
   
4. The admixture proportions for individuals in the target population in the following format (minus the header):
   (The admixture proportions can be obtained with the help of the tool [Admixture](https://dalexander.github.io/admixture/))
   ```
   AUX1.PROP   AUX2.PROP   AUX3.PROP   AUX4.PROP
   0.663683    0.000010    0.243133    0.093174
   0.726047    0.000010    0.000010    0.273933
   0.512244    0.000010    0.000010    0.487736
   0.616460    0.021437    0.248714    0.113389
   ```
5. A L1 penalty value.

### MultiPopPred Output

All five versions of MultiPopPred produce output in the following format:
```
CHR	SNP	        POS	        A1	BETA
22	rs5747999	17075353.0	A	0.008025369947048135
22	rs1807512	17221495.0	C	0.0011822995349338257   
```
Here ```BETA``` represents the improved effect size estimates of SNPs present in the ```SNP``` column, for the target population as obtained by MultiPopPred. The PRS can then be computed with these improved target betas using either the ```evaluate``` function provided in the jupyter notebooks or using PLINK's ```--score``` flag.

### Running MultiPopPred with example data

To run MultiPopPred on the provided example datasets ([example data 1](https://1drv.ms/u/c/1d2cade3bfb64a9a/IQBLR4sk1b0bQKwGStjnr6W_AZUv78COHeU_neWaNOM_cVg?e=lxaUxv), [example data 2](https://1drv.ms/u/c/1d2cade3bfb64a9a/IQDEheuQoZhES6tlc8sF5if4AT1s9UFrOVJ1TEgyznWS8Mc?e=cybUc9), [example data 3](https://1drv.ms/u/c/1d2cade3bfb64a9a/IQCiPrCsjm4US4tUFVCdXYGBAWHVwLaR0ffxRpHcOUx98OE?e=557G3M)), the following steps need to be followed:

1. Download example_data_updated.zip (~66 Mb) from the link given above and decompress it using
   ```
   unzip example_data_updated.zip
   ```
2. Download MultiPopPred master scripts MPP_master.py.
3. Run the script using the following template command (here shown for MPP-PRS+, with similar template commands provided in the Expected Outputs directory of the example_data_updated.zip file)

```
python MPP_master.py \
--version MPP-PRS+ \
--chr 22 \
--trait_type continuous \
--bfileTrain /example_data/Genotypes/target_training_geno_chr \
--phenoTrain /example_data/Phenotypes/pheno_tar_sas_train_truepheno.txt \
--auxPops EUR,EAS,AMR,AFR \
--prsAux /example_data/Lassosum_PRSfiles/lassosum_trueLD_eur_chr,/example_data/Lassosum_PRSfiles/lassosum_trueLD_eas_chr,/example_data/Lassosum_PRSfiles/lassosum_trueLD_amr_chr,/example_data/Lassosum_PRSfiles/lassosum_trueLD_afr_chr \
--validate True \
--bfileVal /example_data/Genotypes/target_validation_geno_chr \
--phenoVal /example_data/Phenotypes/pheno_tar_sas_val_truepheno.txt \
--L1 0.001,0.01,0.1,1,10,1000,10000 \
--out /example_data/ExpectedOutputs/mpp_prs_plus \
--Nthreads all \
--verbose True                  
```

Typical expected runtime on a "normal" desktop computer is ~1-3 seconds for each of the five versions of MultiPopPred applied to the provided example data, for a given single hyperparameter configuration.

4. Similar steps should be followed for example datasets 2 and 3. The commands and expected outputs for the respective example datasets have also been provided within the zip files.

## Section 4: Data Availability and Reproducibility

### Data Availability

Simulated Genotype-Phenotype data generated in this work is available through the following links:

- Complete simulated genotype data for EUR, EAS, AMR, AFR, SAS populations are available as follows:
  - EUR: [EUR_Genotypes.tar.gz](https://1drv.ms/u/c/1d2cade3bfb64a9a/EVAa1COvh3xOpMR3UyhzI6wBUeughLFGhB3bY0kevXxsHw?e=LQbKNb) (~1.29 Gb)
  - EAS: [EAS_Genotypes.tar.gz](https://1drv.ms/u/c/1d2cade3bfb64a9a/EaYLcnGM1b9EvuZaz5vcu8IBeG2-AXzHPwjwe5-uBp51vg?e=qcDo0T) (~1.21 Gb)
  - AMR: [AMR_Genotypes.tar.gz](https://1drv.ms/u/c/1d2cade3bfb64a9a/EYk-OlxuZllEm322-iYK33YBHk2verUXRtr1i3ctRgu14w?e=3QDWOY) (~1.31 Gb)
  - AFR: [AFR_Genotypes.tar.gz](https://1drv.ms/u/c/1d2cade3bfb64a9a/EV87FzGZi_xFjntyxVNekYcBRTOy45NkxlbyuivyM_etqg?e=frYcfR) (~600 Mb)
  - SAS: [SAS_Genotypes_PartI.tar.gz](https://1drv.ms/u/c/1d2cade3bfb64a9a/ERMvCYqp5OhHtvbip629-qsBMNmOKE9EWsxdx6FuNIIhnw?e=zkcIbK) (~6.11 Gb), [SAS_Genotypes_PartII.tar.gz](https://1drv.ms/u/c/1d2cade3bfb64a9a/EbHV-K0rpyFEr690i0kUHFMB3IWJXJoV-8fUX30oRXq-cQ?e=144Rxm) (~8.30 Gb) 

- Complete simulated genotype-phenotype data for each of our simulation analyses are available as follows:
  - Simulation Analyses 1 (Varying heritability of simulated trait): [Simulation_Analyses_1](https://1drv.ms/f/c/1d2cade3bfb64a9a/EgrjGhUBFMxItVfu53Nb4o4Bi2LMfmPbzTXzPWfNbx7mIA?e=3KMfXp)
  - Simulation Analyses 2 (Varying number of samples in auxiliary populations): [Simulation_Analyses_2](https://1drv.ms/f/c/1d2cade3bfb64a9a/El18a1CHg21InTva6DtnnxsBVC8bIgkW2Gfub8y8T0uquA?e=sBEs3u)
  - Simulation Analyses 3 (Varying number of sample in target population): [Simulation_Analyses_3](https://1drv.ms/f/c/1d2cade3bfb64a9a/Ep8cRApKdepOtlcWMXKTTdwBRAYDtkpOeGpuvCJJgV9TiA?e=2gkl5q)
  - Simulation Analyses Binary Phenotypes: [Simulation Analysis Binary Phenotypes](https://1drv.ms/u/c/1d2cade3bfb64a9a/IQAeeDjzaCPhSb74J3Ax1DNeAQ680NrThG1RFR_mpkuG8FU?e=yqqOgE)

Real-world eigen-decomposed SAS LD Matrices are available through the following links:
  - 1000 Genomes based: [1KG_SAS_External_LD](https://1drv.ms/u/c/1d2cade3bfb64a9a/IQCSS2S6go7TSZYO5DWvV072AZu7DJ4oQQm4_OfmnqBRzag?e=h9PKZ7)
  - UK Biobank based: [UKB_SAS_True_LD](https://1drv.ms/u/c/1d2cade3bfb64a9a/IQDLFLgTiMPtRoWHGAzQiGNjAUHnKNETke3ch9fWiWc5ycA?e=0PvgiV)

### Reproducibility - Level 1: Reproducing Figures from Final Results

- Data for reproducing the main text figures from final results are available in [Figures/Data](./Figures/Data).
- Code for reproducing the main text figures from final results are available in [Figures](./Figures).
- The code-data mapping for each figure is as follows:
  - Figures 2 and 3 -> Data: [SimulExp1.csv](./Figures/Data/SimulExp1.csv), [SimulExp2.csv](./Figures/Data/SimulExp2.csv), [SimulExp3.csv](./Figures/Data/SimulExp3.csv) -> Code: [Figure_2_and_3.ipynb](./Figures/Figure_2_and_3.ipynb)
  - Figure 4 -> Data: [SimulBinary.csv](./Figures/Data/SimulBinary.csv) -> Code: [Figure_4.ipynb](./Figures/Figure_4.ipynb)
  - Figure 5 -> Data: [SemiSimulExp.csv](./Figures/Data/SemiSimulExp.csv) -> Code: [Figure_5.ipynb](./Figures/Figure_5.ipynb)
  - Figure 6 -> Data: [QT_1K.csv](./Figures/Data/QT_1K.csv), [QT_2K.csv](./Figures/Data/QT_2K.csv) -> Code: [Figure_6.ipynb](./Figures/Figure_6.ipynb)
  - Figure 7 -> Data: [BT_Log.csv](./Figures/Data/BT_Log.csv) -> Code: [Figure_7.ipynb](./Figures/Figure_7.ipynb)
  - Figure 8 -> Data: [QT_1K.csv](./Figures/Data/QT_1K.csv), [QT_2K.csv](./Figures/Data/QT_2K.csv), [BT_Log.csv](./Figures/Data/BT_Log.csv) -> Code: [Figure_8.ipynb](./Figures/Figure_8.ipynb)
- To reproduce each figure
  - The corresponding data and code scripts should be placed in the same directory.
  - The PATH variables to load data should be modified appropriately in the code script.
  - The code script should be run from start to finish with no further intervention.
  - Code for reproducing the supplementary figures from final results are available in [Supplementary Figures](<./Figures/Supplementary Figures>).

### Reproducibility - Level 2: Reproducing Final Results from Raw Outputs

- Data for reproducing the final results from raw outputs are available in ./.../Results_MultiPopPred/ and ./.../Results_SOTAmethods/ at [Simulated_Genotype_Phenotype_Data](https://1drv.ms/f/c/1d2cade3bfb64a9a/EkQ4N5Pt3YJMkkN1Jy2N6KkBi0qePp6arGFB9IxHGSFZEQ?e=1CxJis).
- Code for reproducing the final results from raw outputs is available at [Reproducbility_Level2.ipynb](./Reproducibility/Reproducibility_Level2.ipynb).
   - The code depicts reproducbility for a few sample datasets corresponding to some simulation configurations.
   - Instructions to extend the same to other/all simulation configurations is included within the code.

### Reproducibility - Level 3: Reproducing Raw Outputs from Input Genotype-Phenotype Data

- Data for reproducing the raw outputs from input genotype-phenotype data are available at [Simulated_Genotype_Phenotype_Data](https://1drv.ms/f/c/1d2cade3bfb64a9a/EkQ4N5Pt3YJMkkN1Jy2N6KkBi0qePp6arGFB9IxHGSFZEQ?e=1CxJis).
- Codes for reproducing the raw outputs from input genotype-phenotype data are available at [Reproducibility](./Reproducibility) as follows:
  - MPP-PRS+: [Reproducibility_Level3_MPP-PRS+.ipynb](./Reproducibility/Reproducibility_Level3_MPP-PRS+.ipynb)
  - MPP-PRS: [Reproducibility_Level3_MPP-PRS.ipynb](./Reproducibility/Reproducibility_Level3_MPP-PRS.ipynb)
  - MPP-GWAS: [Reproducibility_Level3_MPP-GWAS.ipynb](./Reproducibility/Reproducibility_Level3_MPP-GWAS.ipynb)
  - MPP-GWAS-TarSS: [Reproducibility_Level3_MPP-GWAS-TarSS.ipynb](./Reproducibility/Reproducibility_Level3_MPP-GWAS-TarSS.ipynb)
  - MPP-GWAS-Admix: [Reproducibility_Level3_MPP-GWAS-Admix.ipynb](./Reproducibility/Reproducibility_Level3_MPP-GWAS-Admix.ipynb)
- The code depicts reproducbility for a few sample datasets corresponding to some simulation configurations.
- Instructions to extend the same to other/all simulation configurations is included within the code.

### Reproducibility - Level 4: Reproducing Input Genotype-Phenotype Data

- Data for reproducing input genotype-phenotype data is available at [Reproducibility_Level4.tar.gz](https://1drv.ms/u/c/1d2cade3bfb64a9a/Ec7uZf7weg9FrDK4s9uG0PIBZ_5QjEP5SncE5Fc-zEVkgg?e=dPzMY9)
- Script for reproducing input genotype-phenotype data is available at [simulate_phenotypes.R](./Reproducibility/simulate_phenotypes.R) and [simulate_binary_phenotype.R](./Reproducibility/simulate_binary_phenotype.R)
- The code depicts reproducbility for a few sample datasets corresponding to some simulation configurations.
- Instructions to extend the same to other/all simulation configurations is included within the code.

## Section 5: MultiPopPred - five versions
The code for five versions of MultiPopPred, as illustrated in the figure below, are provided in MPP_master.py as well as [Scripts](./Scripts).

[View Methodology Overview](./Figures/Plots/Figure_1.pdf)

## Section 6: Support

For any queries regarding MultiPopPred, please contact Ritwiz Kamal (ritwiz@cse.iitm.ac.in) and/or Manikandan Narayanan (nmanik@cse.iitm.ac.in)

## Section 7: Citation

Kamal, R. and Narayanan, M., 2025. MultiPopPred: A Trans-Ethnic Disease Risk Prediction Method, and its Application to the South Asian Population. bioRxiv, pp.2024-11. [https://doi.org/10.1101/2024.11.26.625410](https://doi.org/10.1101/2024.11.26.625410)


[⬆️ Back to top](#multipoppred)



