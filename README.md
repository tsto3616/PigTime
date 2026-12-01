# PigTime
The repository stores all data for the temporal analysis of pig embryos sequenced and analysed seperately by Oomen et al., 2025.

## Experimental Background:
Oomen et al., 2025 performed sequencing for the 5' and internal mRNA of genes as well as detect transposable elements within the transcriptome. The files used within the repurposed data were restricted to the 5' counts of the transcripts from:
1. Oocyte: 12 Oocytes. 
2. Zygote: 12 zygotes 10-hr old. 
3. Two cell: 12 two cell embryos harvested at either 25 or 29-hr old. Only the 2-cell_1 to 2-cell_4 embryos were harvested at 29 hours.
4. Four cell: 12 four cell embryos harvested at either 33.5 hours or 34 hours. Only the 4-cell_5 to 4-cell_8 were harvested at 33.5 hours. 
5. Day two: 12 day two embryos were all harvested at 48 hours.
6. Day three: 12 day three embryos were harvested either at 72 or 72.5 hours. Only Day-3_10 to Day-3_12 were collected at 72.5 hours old. 
7. Morula: 12 morula were harvested at 96.5, 97 or 100 hours old. Morula_5 to Morula_8 were harvested at 96.5 hours and Morula_9 to Morula_12 at 97 hours old. 

A minimum of 11 samples were determined by Oomen et al. (2025) to have passed the quality control (QC). Only these 11-12 samples per embryonic stage were used for the experiments detailed within this GitHub repository. Further detail can be found below in "Data Source"

### Data Source:
All data can be found within: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE225056 

The only file retrieved for this study belongs to the GSE225056_Pig_count_5prime.txt.gz file.

The file had been subject to QC by Oomen et al., (2025) and hence no subsequent gene filtering was conducted within this re-analysis. 

A custom .csv file was constructed to accompany the .txt file obtained from GEO Datasets. The .csv file is called "metadata_labels.csv" and contains all needed metadata that was otherwise scattered throughout variou spreadsheets and GEO metadata. 

## Workflow:
### Differentially Expressed Genes:
The differentially expressed genes (DEGs) of the developmental stages were isolated in a stepwise manner best described as splitting two stages into experimental treatements and comparing the effect of treatment (developmental age). The developmental stepwise experiments are:
1. Oocyte to zygote (stage 1)
2. zygote to two cell (stage 2)
3. two cell to four cell (stage 3)
4. four cell to 2 days old (stage 4)
5. two days old to three days old (stage 5)
6. three days old to Morula (stage 6)

The DEGs from each stage are retained and all of genes discarded. For each stage the input data would be sourced from the whole gene set rather than the earlier stage's DEGs. 

If a DEG was missing in another stage - for example if COX-1 was a DEG in stage 1 but not stage 2, it would subsequently be added to the final dataset by retrieving the values from the GEO Dataset counts published by Oomen et al., 2025. Such a measure is needed to ensure a balanced statistical design for subsequent experiments without overfitting the model. 

**Code accompanying the DEGs can be found in the following .py files within this GitHub repository:**
**FILL IN**

### References:
Oomen M., Rodriguez-Terrones D., Kurome M., Zakhartchenko V., Mottes L., Simmet K., Noll C., Nakatani T., Mourra-Diaz C.M., Aksoy I., Savatier P., Goke J., Wolf E., Kaessmann H., Torres-Padilla M.E.; An atlas of transcription initiation reveals regulatory principles of gene and transposable element expression in early mammalian development; Cell, 2025; 188, 1156-1174.e20