# Class 13: RNA Seq Analysis with DESeq2
Tiffani Chou (200060122)

- [Background](#background)
- [Data Import](#data-import)
- [Analysis](#analysis)
  - [Our Plan](#our-plan)
- [DESeq2 Analysis](#deseq2-analysis)
- [Summary Figure](#summary-figure)
- [Save our results so far](#save-our-results-so-far)
- [Adding Annotation](#adding-annotation)
- [Pathway Analysis](#pathway-analysis)

## Background

Today we will do our first RNASeq analysis of a dataset from a study of
a common synthetic glucocorticoid, called dexamethasone, on airway
smooth muscle cells.

## Data Import

There are two input CSV files to read, the first is so-called “counts”
data the 2nd is metadata about the design of the experiment (i.e. the
columns in “counts”):

``` r
counts <- read.csv("airway_scaledcounts.csv", row.names=1)
metadata <- read.csv("airway_metadata.csv")
```

``` r
head(counts)
```

                    SRR1039508 SRR1039509 SRR1039512 SRR1039513 SRR1039516
    ENSG00000000003        723        486        904        445       1170
    ENSG00000000005          0          0          0          0          0
    ENSG00000000419        467        523        616        371        582
    ENSG00000000457        347        258        364        237        318
    ENSG00000000460         96         81         73         66        118
    ENSG00000000938          0          0          1          0          2
                    SRR1039517 SRR1039520 SRR1039521
    ENSG00000000003       1097        806        604
    ENSG00000000005          0          0          0
    ENSG00000000419        781        417        509
    ENSG00000000457        447        330        324
    ENSG00000000460         94        102         74
    ENSG00000000938          0          0          0

``` r
head(metadata)
```

              id     dex celltype     geo_id
    1 SRR1039508 control   N61311 GSM1275862
    2 SRR1039509 treated   N61311 GSM1275863
    3 SRR1039512 control  N052611 GSM1275866
    4 SRR1039513 treated  N052611 GSM1275867
    5 SRR1039516 control  N080611 GSM1275870
    6 SRR1039517 treated  N080611 GSM1275871

> Q1. How many genes are in this dataset?

``` r
nrow(counts)
```

    [1] 38694

> Q2. How many ‘control’ cell lines do we have?

``` r
sum(metadata$dex=="control")
```

    [1] 4

## Analysis

``` r
head(counts)
```

                    SRR1039508 SRR1039509 SRR1039512 SRR1039513 SRR1039516
    ENSG00000000003        723        486        904        445       1170
    ENSG00000000005          0          0          0          0          0
    ENSG00000000419        467        523        616        371        582
    ENSG00000000457        347        258        364        237        318
    ENSG00000000460         96         81         73         66        118
    ENSG00000000938          0          0          1          0          2
                    SRR1039517 SRR1039520 SRR1039521
    ENSG00000000003       1097        806        604
    ENSG00000000005          0          0          0
    ENSG00000000419        781        417        509
    ENSG00000000457        447        330        324
    ENSG00000000460         94        102         74
    ENSG00000000938          0          0          0

### Our Plan

We want to compare “control” vs “treated” (i.e. no-drug vs drug
experiments). We can calculate the mean count value for every gene
(rows) in all 4 “control” experiments and compare it to the mean “count”
value in all “treated” experiments (i.e. columns).

1.  Extract all “control” columns
2.  Calculate the mean of these columns
3.  Do the same for “treated” to get a

``` r
control.inds <- metadata$dex == "control"
```

``` r
control.counts <- counts[,control.inds]
dim(control.counts)
```

    [1] 38694     4

> Q3. How would you make the above code in either approach more robust?
> Is there a function that could help here?

The function `rowMeans()` could make the code more robust.

``` r
control.mean <- rowMeans(control.counts)
head(control.mean)
```

    ENSG00000000003 ENSG00000000005 ENSG00000000419 ENSG00000000457 ENSG00000000460 
             900.75            0.00          520.50          339.75           97.25 
    ENSG00000000938 
               0.75 

> Q4. Follow the same procedure for the treated samples (i.e. calculate
> the mean per gene across drug treated samples and assign to a labeled
> vector called treated.mean)

``` r
treated.mean <- rowMeans( counts[,metadata$dex == "treated"] )
head(treated.mean)
```

    ENSG00000000003 ENSG00000000005 ENSG00000000419 ENSG00000000457 ENSG00000000460 
             658.00            0.00          546.00          316.50           78.75 
    ENSG00000000938 
               0.00 

For easy book-keeping lets store these two mean values together in one
data.frame called `meancounts`

``` r
meancounts <- data.frame(control.mean, treated.mean)
```

> Q5. Make a plot with base R or ggplot2 of treated vs control mean
> values?

``` r
plot(meancounts)
```

![](class13_files/figure-commonmark/unnamed-chunk-11-1.png)

``` r
library(ggplot2)

ggplot(meancounts, aes(control.mean, treated.mean)) +
  geom_point(alpha=0.2)
```

![](class13_files/figure-commonmark/unnamed-chunk-12-1.png)

> Q6. Re-draw or re-plot these on a log-log axis scale.

The argument to plot() that allows this is log.

``` r
plot(meancounts, log="xy")
```

    Warning in xy.coords(x, y, xlabel, ylabel, log): 15032 x values <= 0 omitted
    from logarithmic plot

    Warning in xy.coords(x, y, xlabel, ylabel, log): 15281 y values <= 0 omitted
    from logarithmic plot

![](class13_files/figure-commonmark/unnamed-chunk-13-1.png)

We can compare the mean values of treated and control in terms of “log
fold change values”. Typically we use log2 units of “treated/control”:

``` r
# No change = 0
log2(20/20)
```

    [1] 0

``` r
# Up x2 = 1
log2(40/20)
```

    [1] 1

``` r
#Down
log2(20/40)
```

    [1] -1

Let’s add our Log2 Fold Change `log2fc` values to our `meancounts` data
frame.

``` r
meancounts$log2fc <- log2(meancounts$treated.mean /
                          meancounts$control.mean)
```

``` r
head(meancounts)
```

                    control.mean treated.mean      log2fc
    ENSG00000000003       900.75       658.00 -0.45303916
    ENSG00000000005         0.00         0.00         NaN
    ENSG00000000419       520.50       546.00  0.06900279
    ENSG00000000457       339.75       316.50 -0.10226805
    ENSG00000000460        97.25        78.75 -0.30441833
    ENSG00000000938         0.75         0.00        -Inf

A common threshold for calling a gene “up regulated” is a log2fc value
of +2. For “down regulated” it is -2.

First filter out zero count genes - as we can’t say anything about them
if we don’t have any count data for them.

``` r
zero.vals <- which(meancounts[,1:2]==0, arr.ind=TRUE)

to.rm <- unique(zero.vals[,1])
mycounts <- meancounts[-to.rm,]
head(mycounts)
```

                    control.mean treated.mean      log2fc
    ENSG00000000003       900.75       658.00 -0.45303916
    ENSG00000000419       520.50       546.00  0.06900279
    ENSG00000000457       339.75       316.50 -0.10226805
    ENSG00000000460        97.25        78.75 -0.30441833
    ENSG00000000971      5219.00      6687.50  0.35769358
    ENSG00000001036      2327.00      1785.75 -0.38194109

> Q7. What is the purpose of the `arr.ind` argument in the `which()`
> function call above? Why would we then take the first column of the
> output and need to call the `unique()` function?

The arr.ind=TRUE argument above makes the which() function tell us which
genes (rows) and samples (columns) have zero counts. We take the first
column of the output to identify the rows containing zeros and we call
the unique() function to remove duplicate row numbers.

> Q8. How many genes are “up regulated” at +2 or above? (In-class
> question)

``` r
sum(mycounts$log2fc >= 2)
```

    [1] 314

> Q8. Using the up.ind vector above can you determine how many up
> regulated genes we have at the greater than 2 fc level? (Lab sheet
> question)

``` r
sum(mycounts$log2fc > 2)
```

    [1] 250

## DESeq2 Analysis

Let’s do this properly and put a P-value on these differences to keep
our inner stats nerd happy!

``` r
library(DESeq2)
```

To use DESeq2 we need to have our input data (our `counts` and
`metadata`) stored together in a specific format that DESeq uses.

``` r
## Setup for DESeq
dds <- DESeqDataSetFromMatrix(countData = counts,
                              colData = metadata,
                              design = ~dex)
```

    converting counts to integer mode

    Warning in DESeqDataSet(se, design = design, ignoreRank): some variables in
    design formula are characters, converting to factors

Now we can run the main analysis with the `DESeq()` function:

``` r
dds <- DESeq(dds)
```

    estimating size factors

    estimating dispersions

    gene-wise dispersion estimates

    mean-dispersion relationship

    final dispersion estimates

    fitting model and testing

We can get our main results table from this `dds` object with the
`results()` function:

``` r
res <- results(dds)
head(res)
```

    log2 fold change (MLE): dex treated vs control 
    Wald test p-value: dex treated vs control 
    DataFrame with 6 rows and 6 columns
                      baseMean log2FoldChange     lfcSE      stat    pvalue
                     <numeric>      <numeric> <numeric> <numeric> <numeric>
    ENSG00000000003 747.194195      -0.350703  0.168242 -2.084514 0.0371134
    ENSG00000000005   0.000000             NA        NA        NA        NA
    ENSG00000000419 520.134160       0.206107  0.101042  2.039828 0.0413675
    ENSG00000000457 322.664844       0.024527  0.145134  0.168996 0.8658000
    ENSG00000000460  87.682625      -0.147143  0.256995 -0.572550 0.5669497
    ENSG00000000938   0.319167      -1.732289  3.493601 -0.495846 0.6200029
                         padj
                    <numeric>
    ENSG00000000003  0.163017
    ENSG00000000005        NA
    ENSG00000000419  0.175937
    ENSG00000000457  0.961682
    ENSG00000000460  0.815805
    ENSG00000000938        NA

``` r
2000*0.05
```

    [1] 100

``` r
38600*0.05
```

    [1] 1930

## Summary Figure

A common plot in this type of work combines log2fc values and adjusted
P-values together into one figure to highlight genes to focus on that
both change alot in expression values and that change is significant.
Some folks call this a volcano plot.

``` r
ggplot(res) +
  aes(log2FoldChange, -log(padj)) +
  geom_point() +
  geom_vline(xintercept = -2, col="red") +
  geom_vline(xintercept = 2, col="red") +
  geom_hline(yintercept = -log(0.05), col="red")
```

    Warning: Removed 23549 rows containing missing values or values outside the scale range
    (`geom_point()`).

![](class13_files/figure-commonmark/unnamed-chunk-27-1.png)

Add color to our volcano plot to more clearly highlight the subset of
genes that we will take forward next day to further analysis…

``` r
# Setup our custom point color vector 
mycols <- rep("gray", nrow(res))
mycols[ abs(res$log2FoldChange) > 2 ]  <- "red" 

inds <- (res$padj < 0.01) & (abs(res$log2FoldChange) > 2 )
mycols[ inds ] <- "blue"

# Volcano plot with custom colors 
plot( res$log2FoldChange,  -log(res$padj), 
 col=mycols, ylab="-Log(P-value)", xlab="Log2(FoldChange)" )

# Cut-off lines
abline(v=c(-2,2), col="gray", lty=2)
abline(h=-log(0.1), col="gray", lty=2)
```

![](class13_files/figure-commonmark/unnamed-chunk-28-1.png)

## Save our results so far

``` r
write.csv(res, file="my_results.csv")
```

## Adding Annotation

Our main results to date are in the object called `res`. It has only
ENSEMBLE IDs at the moment `rownames(res)`

``` r
head(res)
```

    log2 fold change (MLE): dex treated vs control 
    Wald test p-value: dex treated vs control 
    DataFrame with 6 rows and 6 columns
                      baseMean log2FoldChange     lfcSE      stat    pvalue
                     <numeric>      <numeric> <numeric> <numeric> <numeric>
    ENSG00000000003 747.194195      -0.350703  0.168242 -2.084514 0.0371134
    ENSG00000000005   0.000000             NA        NA        NA        NA
    ENSG00000000419 520.134160       0.206107  0.101042  2.039828 0.0413675
    ENSG00000000457 322.664844       0.024527  0.145134  0.168996 0.8658000
    ENSG00000000460  87.682625      -0.147143  0.256995 -0.572550 0.5669497
    ENSG00000000938   0.319167      -1.732289  3.493601 -0.495846 0.6200029
                         padj
                    <numeric>
    ENSG00000000003  0.163017
    ENSG00000000005        NA
    ENSG00000000419  0.175937
    ENSG00000000457  0.961682
    ENSG00000000460  0.815805
    ENSG00000000938        NA

We will use two bioconductor packages to add gene symbols and entrez IDs
to our results. These are **AnnotationDbi** and **org.Hs.eg.db**

To install these we need to use BiocManager `BiocManager::install()`

``` r
library(AnnotationDbi)
library(org.Hs.eg.db)
```

Let’s first have a peak at the different database formats we can “map”
between:

``` r
columns(org.Hs.eg.db)
```

     [1] "ACCNUM"       "ALIAS"        "ENSEMBL"      "ENSEMBLPROT"  "ENSEMBLTRANS"
     [6] "ENTREZID"     "ENZYME"       "EVIDENCE"     "EVIDENCEALL"  "GENENAME"    
    [11] "GENETYPE"     "GO"           "GOALL"        "IPI"          "MAP"         
    [16] "OMIM"         "ONTOLOGY"     "ONTOLOGYALL"  "PATH"         "PFAM"        
    [21] "PMID"         "PROSITE"      "REFSEQ"       "SYMBOL"       "UCSCKG"      
    [26] "UNIPROT"     

We can use the `mapIds()` function to translate or map our “ENSEMBL”
format rownames to gene “SYMBOL” etc.

``` r
res$symbol <- mapIds(org.Hs.eg.db,
                     keys=rownames(res), # Our current IDs
                     keytype= "ENSEMBL", # Their current format
                     column="SYMBOL") # The format we want!
```

    'select()' returned 1:many mapping between keys and columns

``` r
head(res)
```

    log2 fold change (MLE): dex treated vs control 
    Wald test p-value: dex treated vs control 
    DataFrame with 6 rows and 7 columns
                      baseMean log2FoldChange     lfcSE      stat    pvalue
                     <numeric>      <numeric> <numeric> <numeric> <numeric>
    ENSG00000000003 747.194195      -0.350703  0.168242 -2.084514 0.0371134
    ENSG00000000005   0.000000             NA        NA        NA        NA
    ENSG00000000419 520.134160       0.206107  0.101042  2.039828 0.0413675
    ENSG00000000457 322.664844       0.024527  0.145134  0.168996 0.8658000
    ENSG00000000460  87.682625      -0.147143  0.256995 -0.572550 0.5669497
    ENSG00000000938   0.319167      -1.732289  3.493601 -0.495846 0.6200029
                         padj      symbol
                    <numeric> <character>
    ENSG00000000003  0.163017      TSPAN6
    ENSG00000000005        NA        TNMD
    ENSG00000000419  0.175937        DPM1
    ENSG00000000457  0.961682       SCYL3
    ENSG00000000460  0.815805       FIRRM
    ENSG00000000938        NA         FGR

We can also add “GENENAME” and “ENTREZID”, can you add these in the same
way resulting in a `res$genename` and `res$entrez` columns in our main
`res` results object:

``` r
res$genename <- mapIds(org.Hs.eg.db,
                     keys=rownames(res), # Our current IDs
                     keytype= "ENSEMBL", # Their current format
                     column="GENENAME") # The format we want!
```

    'select()' returned 1:many mapping between keys and columns

``` r
res$entrez <- mapIds(org.Hs.eg.db,
                     keys=rownames(res), # Our current IDs
                     keytype= "ENSEMBL", # Their current format
                     column="ENTREZID") # The format we want!
```

    'select()' returned 1:many mapping between keys and columns

## Pathway Analysis

For this analysis we need 3 more packages that I can install with
`BiocManager::install( c("pathview", "gage", "gageData") )`

``` r
library(gage)
```

``` r
library(gageData)
library(pathview)
```

    ##############################################################################
    Pathview is an open source software package distributed under GNU General
    Public License version 3 (GPLv3). Details of GPLv3 is available at
    http://www.gnu.org/licenses/gpl-3.0.html. Particullary, users are required to
    formally cite the original Pathview paper (not just mention it) in publications
    or products. For details, do citation("pathview") within R.

    The pathview downloads and uses KEGG data. Non-academic uses may require a KEGG
    license agreement (details at http://www.kegg.jp/kegg/legal.html).
    ##############################################################################

As input gage wants a simple vector of importance (e.g. our log2
fold-change values) that has the correct gene IDs set as the `names()`.

``` r
x <- c(barry=1, kris=5, ana=10)
x
```

    barry  kris   ana 
        1     5    10 

``` r
names(x) <- c("student1", "student2", "student3")
x
```

    student1 student2 student3 
           1        5       10 

``` r
foldchanges <- res$log2FoldChange
names(foldchanges) <- res$entrez
```

``` r
# Load my gene-sets/pathways
data(kegg.sets.hs)
keggres = gage(foldchanges, gsets=kegg.sets.hs)
```

What is in our gage results?

``` r
attributes(keggres)
```

    $names
    [1] "greater" "less"    "stats"  

Look at the top 3 “down regulated” KEGG pathways

``` r
head(keggres$less, 3)
```

                                          p.geomean stat.mean        p.val
    hsa05332 Graft-versus-host disease 0.0004250607 -3.473335 0.0004250607
    hsa04940 Type I diabetes mellitus  0.0017820379 -3.002350 0.0017820379
    hsa05310 Asthma                    0.0020046180 -3.009045 0.0020046180
                                            q.val set.size         exp1
    hsa05332 Graft-versus-host disease 0.09053792       40 0.0004250607
    hsa04940 Type I diabetes mellitus  0.14232788       42 0.0017820379
    hsa05310 Asthma                    0.14232788       29 0.0020046180

We can take any of these “pathways” via their KEGG hsa ID and our
`foldchanges` vector and see how our genes map to the pathway.

``` r
pathview(gene.data=foldchanges, pathway.id="hsa05310")
```

    'select()' returned 1:1 mapping between keys and columns

    Info: Working in directory /Users/tiffanichou/Desktop/BIMM143/bimm143/class13

    Info: Writing image file hsa05310.pathview.png

![](hsa05310.pathview.png)

``` r
pathview(gene.data=foldchanges, pathway.id="hsa04940")
```

    'select()' returned 1:1 mapping between keys and columns

    Info: Working in directory /Users/tiffanichou/Desktop/BIMM143/bimm143/class13

    Info: Writing image file hsa04940.pathview.png

![](hsa04940.pathview.png)
