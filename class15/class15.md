# Class 15: Using AWS Instances
Tiffani Chou (200060122)

> Q1. What does the star character accomplish in gunzip \*.faa.gz
> command here? Ask Barry, or your class neighbor, if you are not sure!

Wild card, matches anything… In the command, it allows `gunzip` to unzip
all files ending in `.faa.gz` at once.

> Q2. How many sequences are in this mouse.1.protein.faa file? Hint: Try
> using grep to figure this out…

57055

> Q3. What happens if you run the above head command without the \>
> mm-first.fa part?

Without `> mm-first.fa`, the `head` commands displays the first 11 lines
of the file directly in the terminal instead of saving them to a new
file.

> Q4. What happens if you were to use two ‘\>’ symbols (i.e. \>\>
> mm-first.fa)?

Using `>> mm-first.fa` adds the output to the end of the existing file.

> Q5. How would you determine how many sequences are in the mm-second.fa
> file?

Use the command `grep -c ">" mm-second.fa`.

> Q6. From reading your results into R how many alignments did we
> generate statistics for in total?

``` r
res <- read.delim("mm-second.x.zebrafish.tsv",
                  header = FALSE)

colnames(res) <- c("qseqid", "sseqid", "pident",
                   "length", "mismatch", "gapopen",
                   "qstart", "qend", "sstart",
                   "send", "evalue", "bitscore")
```

``` r
nrow(res)
```

    [1] 52447

We generated statistics for 52447 alignments.

> Q7. Using the ggplot2 package make a histogram of the bitscore values.
> What do you notice here? Recall that larger bitscores are better. What
> are the 6 number summary statistics of these bitscore values?

``` r
library(ggplot2)

ggplot(res, aes(x = bitscore)) +
  geom_histogram(bins = 30)
```

![](class15_files/figure-commonmark/unnamed-chunk-3-1.png)

I notice that the histogram shows a right-skewed distribution, with most
bitscores falling between 150 and 300. The highest frequency is around
200 to 250, and there are few alignments with very high bitscores,
indicating that only a small proportion have very strong matches.

``` r
summary(res$bitscore)
```

       Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
       26.2   184.0   225.0   223.3   266.0   897.0 

The six number summary statistics are min: 26.2, 1st quartile: 184.0,
median: 225.0, mean: 223.3, 3rd quartile: 266.0. and max: 897.0.

> Q8. From a new plot determine if there is a straightforward
> relationship between percent identity (pident) and bitscore (bitscore)
> for the alignments we generated (i.e. a plot of pident vs bitscore)?

``` r
ggplot(res, aes(x = pident, y = bitscore)) +
  geom_point(alpha = 0.3) +
  labs(x = "Percent Identity",
       y = "Bitscore")
```

![](class15_files/figure-commonmark/unnamed-chunk-5-1.png)

There is not a straightforward relationship between percent identity and
bitscore. Bitscores are only somewhat related to pident; they take into
account not only the percent identity but also the length of the
alignment.

> Q9. Finally, generate the following plot with associated trend line?
> Hint: The “alignment length” is in the length column. You could also
> estimate it from qend - qstart; why are these two not quite the same?

``` r
ggplot(res, aes(x = pident * length, y = bitscore)) +
  geom_point(alpha = 0.2) +
  geom_smooth(method = "lm",
              se = FALSE,
              color = "red") +
  labs(x = "Percent Identity * Alignment Length",
       y = "Bit Score")
```

    `geom_smooth()` using formula = 'y ~ x'

![](class15_files/figure-commonmark/unnamed-chunk-6-1.png)

The alignment length is not exactly the same as `qend - qstart` because
the alignment length has gaps while `qend - qstart` does not.

> Q10. Can you generate a similar plot with -log(evalue) on the y-axis?
> Why do we typically work with -log values in this case? Note that an
> E-value of exactly 0 gives Inf here, so those points will be dropped
> from your plot.

``` r
ggplot(res, aes(x = pident * length, y = -log(evalue))) +
  geom_point(alpha = 0.2) +
  geom_smooth(method = "lm",
              se = FALSE,
              color = "red") +
  labs(x = "Percent Identity * Alignment Length",
       y = "-log(E-value)")
```

    `geom_smooth()` using formula = 'y ~ x'

    Warning: Removed 284 rows containing non-finite outside the scale range
    (`stat_smooth()`).

![](class15_files/figure-commonmark/unnamed-chunk-7-1.png)

We use -log(E-value) because E-values are usually very small, and
converting them to -log makes it easier to compare and visualize the
results. This also changes smaller E-values, which indicate more
significant matches, into larger positive numbers.
