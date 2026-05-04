
This is the README file for the sample computer code in R for the manuscript entitled "On the Restricted Mean Survival Time Curve in Survival Analysis" by Lihui Zhao, Brian Claggett, Lu Tian, Hajime Uno, Marc A. Pfeffer, Scott D. Solomon, Lorenzo Trippa, and L. J. Wei.

Unfortunately we do not own the two data sets we used in our manuscript. However, we have included sample computer code in R for generating the confidence band for the RMST curve, using the publicly available Mayo Clinic primary biliary cirrhosis (PBC) Data as illustration. 

There are two R files: "FUN-RMST-code.R", and "Sample-RMST-code.R". The file "FUN-RMST-code.R" contains R functions for generating the confidence bands for the RMST curve and difference in RMST curves. The file "Sample-RMST-code.R" contains the code to call the R functions for generating the figures. The data needs to be prepared such that the firt column is event time, the second column is censoring indicator (0 for censoring and 1 for event), and the third column is treatment indicator (0 or 1). The tL and tU are the lower and upper bound of the time interval for constructing confidence bands, respectively.

We have been updating the R-package we previously developed (survRM2) to include this function. The updated package will be submitted to CRAN shortly.

