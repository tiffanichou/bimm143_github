# Class 17 Homework
Tiffani Chou (200060122)

## Section 4: Population Scale Analysis

> Q13: Read this file into R and determine the sample size for each
> genotype and their corresponding median expression levels for each of
> these genotypes.

``` r
# Read the data
expr <- read.table("rs8067378_ENSG00000172057.6.txt", header = TRUE)

# Sample size for each genotype
table(expr$geno)
```

    A/A A/G G/G 
    108 233 121 

``` r
# Median expression for each genotype
tapply(expr$exp, expr$geno, median)
```

         A/A      A/G      G/G 
    31.24847 25.06486 20.07363 

> Q14: Generate a boxplot with a box per genotype, what could you infer
> from the relative expression value between A/A and G/G displayed in
> this plot? Does the SNP effect the expression of ORMDL3?

``` r
library(ggplot2)

ggplot(expr) + aes(geno, exp, fill=geno) +
  geom_boxplot(notch=TRUE) +
  geom_jitter(alpha = 0.3, width = 0.2) +
  labs(x = "Genotype", y = "Expression")
```

![](class17hw_files/figure-commonmark/unnamed-chunk-2-1.png)

Based off the boxplot, the A/A genotype has the highest median
expression of ORMDL3, while the G/G genotype has the lowest median
expression. It can be inferred that individuals with the A/A genotype
have higher ORMDL3 expression than individuals with the G/G genotype.
This suggests that the SNP rs8067378 affects the expression of ORMDL3,
with the A allele associated with increased expression and the G allele
associated with decreased expression.
