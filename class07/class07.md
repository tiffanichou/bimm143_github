# Class 7: Machine Learning 1
Tiffani Chou (200060122)

- [Background](#background)
- [K-means](#k-means)
- [Hierarchical Clustering](#hierarchical-clustering)
- [Principal Component Analysis
  (PCA)](#principal-component-analysis-pca)
  - [Analysis of UK food data](#analysis-of-uk-food-data)
- [Data import](#data-import)
  - [Pairs plots and heatmaps](#pairs-plots-and-heatmaps)
- [PCA to the rescue!](#pca-to-the-rescue)

## Background

Today we will explore some core machine learning methods that are very
popular in bioinformatics. These include **clustering** and
**dimensionality reduction**.

## K-means

The main function in “base R” for K-means clustering is called
`kmeans()`

Before we go too deep let’s make up some “simple” data that we can
cluster and know if we are getting good results or not. To do this we
can use the `rnorm()` function.

``` r
rnorm(10)
```

     [1] -0.54122978  0.23715513 -1.06946485 -0.27643056 -1.08510658  0.10136471
     [7] -0.33064801 -0.38055757  0.17749903 -0.08989119

``` r
hist( rnorm(100000))
```

![](class07_files/figure-commonmark/unnamed-chunk-2-1.png)

Give me 30 points centered at -3 and a second set with a mean of +3

``` r
tmp <- c( rnorm(30, mean = -3), rnorm(30, mean = 3) )

x <- cbind(x = tmp, y = rev(tmp))
x
```

                   x          y
     [1,] -3.9009498  3.0292975
     [2,] -2.7814726  3.1590095
     [3,] -1.9410989  1.9420491
     [4,] -3.7821796  2.8964696
     [5,] -2.1721551  3.4216728
     [6,] -2.9153609  3.5043195
     [7,] -1.7464653  4.6875008
     [8,] -2.5396687  1.3616615
     [9,] -1.8650587  1.8855452
    [10,] -1.5378405  0.6858059
    [11,] -2.4820480  2.3063020
    [12,] -2.2296668  2.5190093
    [13,] -3.5362088  4.6713813
    [14,] -3.7210808  2.3519307
    [15,] -4.0672536  2.2192236
    [16,] -1.8463962  4.4668669
    [17,] -1.7267861  3.8476301
    [18,] -4.0997070  3.1575610
    [19,] -3.7083284  1.5159859
    [20,] -2.6860370  1.6000320
    [21,] -2.3934818  1.1932877
    [22,] -1.7493999  2.7919253
    [23,] -3.1749791  4.1988424
    [24,] -2.8674562  2.3596313
    [25,] -2.7973799  2.4232580
    [26,] -1.9730536  2.4498965
    [27,] -2.0181861  4.0596968
    [28,] -2.1838255  2.9036085
    [29,] -2.5348666  4.6820218
    [30,] -3.1137369  1.4857569
    [31,]  1.4857569 -3.1137369
    [32,]  4.6820218 -2.5348666
    [33,]  2.9036085 -2.1838255
    [34,]  4.0596968 -2.0181861
    [35,]  2.4498965 -1.9730536
    [36,]  2.4232580 -2.7973799
    [37,]  2.3596313 -2.8674562
    [38,]  4.1988424 -3.1749791
    [39,]  2.7919253 -1.7493999
    [40,]  1.1932877 -2.3934818
    [41,]  1.6000320 -2.6860370
    [42,]  1.5159859 -3.7083284
    [43,]  3.1575610 -4.0997070
    [44,]  3.8476301 -1.7267861
    [45,]  4.4668669 -1.8463962
    [46,]  2.2192236 -4.0672536
    [47,]  2.3519307 -3.7210808
    [48,]  4.6713813 -3.5362088
    [49,]  2.5190093 -2.2296668
    [50,]  2.3063020 -2.4820480
    [51,]  0.6858059 -1.5378405
    [52,]  1.8855452 -1.8650587
    [53,]  1.3616615 -2.5396687
    [54,]  4.6875008 -1.7464653
    [55,]  3.5043195 -2.9153609
    [56,]  3.4216728 -2.1721551
    [57,]  2.8964696 -3.7821796
    [58,]  1.9420491 -1.9410989
    [59,]  3.1590095 -2.7814726
    [60,]  3.0292975 -3.9009498

``` r
plot(x)
```

![](class07_files/figure-commonmark/unnamed-chunk-4-1.png)

Now try `kmeans()` on this input data `x`

``` r
k <- kmeans(x, centers = 2)
k
```

    K-means clustering with 2 clusters of sizes 30, 30

    Cluster means:
              x         y
    1 -2.669738  2.792573
    2  2.792573 -2.669738

    Clustering vector:
     [1] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 2 2 2 2 2 2 2 2
    [39] 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2

    Within cluster sum of squares by cluster:
    [1] 53.79105 53.79105
     (between_SS / total_SS =  89.3 %)

    Available components:

    [1] "cluster"      "centers"      "totss"        "withinss"     "tot.withinss"
    [6] "betweenss"    "size"         "iter"         "ifault"      

To get to the results we can use `k$size` etc. to access each component
result:

> Q. How many points are in each cluster?

``` r
k$size
```

    [1] 30 30

> Q. What “component” of your results object details cluster membership?

``` r
k$cluster
```

     [1] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 2 2 2 2 2 2 2 2
    [39] 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2

> Q. What “component” of your results object details cluster centers?

``` r
k$centers
```

              x         y
    1 -2.669738  2.792573
    2  2.792573 -2.669738

> Q. Make a results figure of our data with points colored by cluster
> along with cluster centers?

``` r
plot(x, col = c(1,2))
```

![](class07_files/figure-commonmark/unnamed-chunk-9-1.png)

``` r
plot(x, col = k$cluster)
points(k$centers, col = "blue", pch = 15)
```

![](class07_files/figure-commonmark/unnamed-chunk-10-1.png)

> Q. Run kmeans again and cluster into 4 clusters producing a results
> figure with points colored by cluster and showing the cluster centers?

``` r
k4 <- kmeans(x, centers = 4)
plot(x, col = k4$cluster)
points(k4$centers, col = "blue", pch = 15)
```

![](class07_files/figure-commonmark/unnamed-chunk-11-1.png)

> **N.B.** You need to tell K-means the number of clusters (i.e. set
> `centers=2`)!!

One approach is to try different values for `centers` and then pick the
best one:

``` r
ans <- NULL

for(i in 1:10) {
  #cat(i, "\n")
  km <- kmeans(x, centers = i)
  ans <- c(ans, km$tot.withinss)
}
```

``` r
plot(ans, typ="o",
     xlab="Number of clusters",
     ylab="Total sum of Squares Distance")
```

![](class07_files/figure-commonmark/unnamed-chunk-13-1.png)

## Hierarchical Clustering

The main function in “base” R for Hierarchical Clustering is called
`hclust()`

This function does not take your “raw” data for clustering. You must
first build a “distance matrix” from your data and pass this as input
for `hclust()`.

``` r
d <- dist(x)
hc <- hclust(d)
hc
```

    Call:
    hclust(d = d)

    Cluster method   : complete 
    Distance         : euclidean 
    Number of objects: 60 

``` r
plot(hc)
abline(h=8, col="red")
```

![](class07_files/figure-commonmark/unnamed-chunk-15-1.png)

Once we have our `hclust` object (our “tree” or “cluster dendrogram”) we
can “cut” the tree to reveal the clustering pattern:

``` r
cutree(hc, h=8)
```

     [1] 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 1 2 2 2 2 2 2 2 2
    [39] 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2 2

You can use either `h=` or `k=` arguments to `cutree()`

``` r
cutree(hc, k=4)
```

     [1] 1 2 1 1 2 2 2 1 1 1 1 1 2 1 1 2 2 1 1 1 1 1 2 1 1 1 2 1 2 1 3 4 3 4 3 3 3 4
    [39] 3 3 3 3 3 4 4 3 3 4 3 3 3 3 3 4 4 4 3 3 4 3

> Q. Make a plot of input data `x` with your clusters from `hclust()`
> (i.e colored by cluster membership from cutting the tree)?

``` r
grps <- cutree(hc, h=8)
plot(x, col = grps)
```

![](class07_files/figure-commonmark/unnamed-chunk-18-1.png)

## Principal Component Analysis (PCA)

PCA is a dimensionality reduction method that is popular for revealing
patterns in complex datasets.

### Analysis of UK food data

Let’s look at some data on eating habits of folk from the UK to see if
there are patterns and trends that have some regions being distinct from
others.

## Data import

The data is made available in CSV format so we can use `read.csv()`:

``` r
x <- read.csv("https://tinyurl.com/UK-foods", row.names=1)
x
```

                        England Wales Scotland N.Ireland
    Cheese                  105   103      103        66
    Carcass_meat            245   227      242       267
    Other_meat              685   803      750       586
    Fish                    147   160      122        93
    Fats_and_oils           193   235      184       209
    Sugars                  156   175      147       139
    Fresh_potatoes          720   874      566      1033
    Fresh_Veg               253   265      171       143
    Other_Veg               488   570      418       355
    Processed_potatoes      198   203      220       187
    Processed_Veg           360   365      337       334
    Fresh_fruit            1102  1137      957       674
    Cereals                1472  1582     1462      1494
    Beverages                57    73       53        47
    Soft_drinks            1374  1256     1572      1506
    Alcoholic_drinks        375   475      458       135
    Confectionery            54    64       62        41

> Q1. How many rows and columns are in your new data frame named x? What
> R functions could you use to answer this questions?

``` r
nrow(x)
```

    [1] 17

``` r
ncol(x)
```

    [1] 4

Some plots:

``` r
barplot(as.matrix(x), beside=T, col=rainbow(nrow(x)))
```

![](class07_files/figure-commonmark/unnamed-chunk-21-1.png)

> Q3. Changing what optional argument in the above barplot() function
> results in the following plot?

``` r
barplot(as.matrix(x), beside=F, col=rainbow(nrow(x)))
```

![](class07_files/figure-commonmark/unnamed-chunk-22-1.png)

### Pairs plots and heatmaps

One plot that can be useful for relatively small datasets is a `pairs()`
plot.

``` r
pairs(x, col=rainbow(nrow(x)), pch=16)
```

![](class07_files/figure-commonmark/unnamed-chunk-23-1.png)

> **Key-point**: Even relatively small datasets can prove challenging to
> interpret

Given that it is quite difficult to make sense of even this relatively
small data set. Hopefully, we can clearly see that a powerful analytical
method is absolutely necessary if we wish to observe trends and patterns
in larger datasets.

## PCA to the rescue!

The main function in “base” R for PCA is called `prcomp()`:

This function will require the transpose of our dataset

``` r
pca <- prcomp( t(x) )
```

We can see how well our PCA results are doing in terms of the *variance
captured* form the original data in each PC.

``` r
summary(pca)
```

    Importance of components:
                                PC1      PC2      PC3       PC4
    Standard deviation     324.1502 212.7478 73.87622 2.921e-14
    Proportion of Variance   0.6744   0.2905  0.03503 0.000e+00
    Cumulative Proportion    0.6744   0.9650  1.00000 1.000e+00

I can see what is in my `pca` result object by:

``` r
attributes(pca)
```

    $names
    [1] "sdev"     "rotation" "center"   "scale"    "x"       

    $class
    [1] "prcomp"

Of these `pca$x` is our main result. We can use it to make a results
figure often called a PCA plot (or score-plot).

``` r
pca$x
```

                     PC1         PC2        PC3           PC4
    England   -144.99315   -2.532999 105.768945 -9.152022e-15
    Wales     -240.52915 -224.646925 -56.475555  5.560040e-13
    Scotland   -91.86934  286.081786 -44.415495 -6.638419e-13
    N.Ireland  477.39164  -58.901862  -4.877895  1.329771e-13

``` r
library(ggplot2)

# Plot from class
ggplot(pca$x) +
  aes(PC1, PC2) +
  geom_point(col=c("orange", "red", "blue", "darkgreen"))
```

![](class07_files/figure-commonmark/unnamed-chunk-28-1.png)

> Q7. Complete the code below to generate a plot of PC1 vs PC2. The
> second line adds text labels over the data points.

``` r
# Create a data frame for plotting
df <- as.data.frame(pca$x)
df$Country <- rownames(df)

# Plot PC1 vs PC2 with ggplot
ggplot(pca$x) +
  aes(x = PC1, y = PC2, label = rownames(pca$x)) +
  geom_point(size = 3) +
  geom_text(vjust = -0.5) +
  xlim(-270, 500) +
  xlab("PC1") +
  ylab("PC2") +
  theme_bw()
```

![](class07_files/figure-commonmark/unnamed-chunk-29-1.png)

> Q8. Customize your plot so that the colors of the country names match
> the colors in our UK and Ireland map and table at start of this
> document.

``` r
# Create a data frame for plotting
df <- as.data.frame(pca$x)
df$Country <- rownames(df)

# Plot PC1 vs PC2 with ggplot
ggplot(pca$x) +
  aes(x = PC1, y = PC2, label = rownames(pca$x)) +
  geom_point(size = 3) +
  geom_text(vjust = -0.5, col=c("orange", "red", "blue", "darkgreen")) +
  xlim(-270, 500) +
  xlab("PC1") +
  ylab("PC2") +
  theme_bw()
```

![](class07_files/figure-commonmark/unnamed-chunk-30-1.png)

A “loadings plot” can show us how the original dimensions/variables
contribute to our new PC axis. This is detailed in the `pca$rotation`
component of our result object:

``` r
pca$rotation
```

                                 PC1          PC2         PC3          PC4
    Cheese              -0.056955380  0.016012850  0.02394295 -0.409382587
    Carcass_meat         0.047927628  0.013915823  0.06367111  0.729481922
    Other_meat          -0.258916658 -0.015331138 -0.55384854  0.331001134
    Fish                -0.084414983 -0.050754947  0.03906481  0.022375878
    Fats_and_oils       -0.005193623 -0.095388656 -0.12522257  0.034512161
    Sugars              -0.037620983 -0.043021699 -0.03605745  0.024943337
    Fresh_potatoes       0.401402060 -0.715017078 -0.20668248  0.021396007
    Fresh_Veg           -0.151849942 -0.144900268  0.21382237  0.001606882
    Other_Veg           -0.243593729 -0.225450923 -0.05332841  0.031153231
    Processed_potatoes  -0.026886233  0.042850761 -0.07364902 -0.017379680
    Processed_Veg       -0.036488269 -0.045451802  0.05289191  0.021250980
    Fresh_fruit         -0.632640898 -0.177740743  0.40012865  0.227657348
    Cereals             -0.047702858 -0.212599678 -0.35884921  0.100043319
    Beverages           -0.026187756 -0.030560542 -0.04135860 -0.018382072
    Soft_drinks          0.232244140  0.555124311 -0.16942648  0.222319484
    Alcoholic_drinks    -0.463968168  0.113536523 -0.49858320 -0.273126013
    Confectionery       -0.029650201  0.005949921 -0.05232164  0.001890737

``` r
ggplot(pca$rotation) +
  aes(PC1, row.names(pca$rotation)) +
  geom_col()
```

![](class07_files/figure-commonmark/unnamed-chunk-32-1.png)

> Q9. Generate a similar ‘loadings plot’ for PC2. What two food groups
> feature prominantely and what does PC2 maninly tell us about?

``` r
ggplot(pca$rotation) +
  aes(x = PC2, 
      y = reorder(rownames(pca$rotation), PC2)) +
  geom_col(fill = "steelblue") +
  xlab("PC2 Loading Score") +
  ylab("") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 9))
```

![](class07_files/figure-commonmark/unnamed-chunk-33-1.png)

The two food groups that feature prominently are soft drinks and fresh
potatoes. According to `summary(pca)`, the proportion of variance for
PC2 is 0.2905, which indicates that PC2 explains 29.05% of the total
variance. PC2 also separates the countries mainly based on their
consumption of fresh potatoes vs. soft drinks.
