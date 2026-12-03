# Class 6: R Functions
Tiffani Chou (200060122)

- [Background](#background)
- [A first function](#a-first-function)
- [A generate DNA function](#a-generate-dna-function)
- [A new generate protein function](#a-new-generate-protein-function)
- [Generate random protein sequences of length 6 to
  13](#generate-random-protein-sequences-of-length-6-to-13)
- [BLASTp search against nr — are your peptides “unique in
  nature”?](#blastp-search-against-nr--are-your-peptides-unique-in-nature)
- [Connecting your findings to immunology (MHC class II and T-cell
  activation)](#connecting-your-findings-to-immunology-mhc-class-ii-and-t-cell-activation)

## Background

All functions in R have at least 3 things:

- a *name* (we pick that and use it to call the function)
- input *arguments* (one or more comma seperated inputs that go inside
  the brackets when we call the function)
- the *body* (the lines of R code that do the work of the function)

## A first function

Here we will create a function `add()` to add numbers together.

> **Q1a.** Your first version of the function should add two input
> numbers together. For example, add(4, 7) should return 11. \[1 pt\]

``` r
# Input arguments can have defaults
add <- function(x, y=0) {
  
  # Adds values x and y, with y=0 default
  x + y
}
```

Let’s test our new function

``` r
add(4, 7)
```

    [1] 11

How about:

``` r
add(10)
```

    [1] 10

``` r
add <- function(x, y=0, z=0) {
  
  # Adds values x, y, and z
  x + y + z
}
```

``` r
add(10, 10, 100)
```

    [1] 120

> **Q1b.** For you second version, adapt your first function so it can
> take a single input vector or two inputs as before. For example,
> add(4, 7) and add( c(4,7,10) ). \[1 pt\]

``` r
add <- function(x, y=0) {
  
  # Sums values in x and y
  sum(x, y)
}
```

``` r
add( c(4,7,10) )
```

    [1] 21

``` r
add(4, 7)
```

    [1] 11

> **Q1c.** Finally, on your own (outside of class) create a third
> version of your function that can add any number of inputs that the
> user provides. For example, add(1, 2, 3, -4) should return 2. Hint:
> explore the … (dots) argument or the base R function sum(). \[2 pts\]

``` r
add <- function(...) {
  
  # Sums the values of any number of inputs
  sum(...)
}
```

``` r
add(1, 2, 3, -4)
```

    [1] 2

## A generate DNA function

Write a function `generate_dna()` that returns a random DNA sequence of
a length specified by the user.

> **Q2a.** Your first version should return a multi-element vector of
> single character nucleotides. For example `generate_dna(6)` might
> return “A”, “T”, “T”, “G”, “A”, “C”. \[1 pt\]

Useful base R functions that you may (or may not) find useful for this
lab include: `sample()`, `paste()`, `paste0()`, `if()`, `for()`,
`sapply()`, `nchar()`, and `cat()`.

The `sample()` function looks useful. There are two **required
arguments** (i.e. inputs I must give that dont have a default value)

``` r
# Randomly generates a single number between 1 to 10
sample(x=1:10, size=1)
```

    [1] 8

We can use this with “A” “C” “G” and “T” as input x to make random
nucleotide sequences:

``` r
# Randomly generates a 6 nucleotide sequence and allows for repeats
sample(x=c("A","C","G","T"), size=6, replace = TRUE)
```

    [1] "A" "G" "C" "T" "T" "A"

Cool! We have a working snippet of code that does something useful! This
can serve as the *body* of our first `generate_dna()` function.

``` r
generate_dna <- function(len) {
  
  # Randomly generates a nucleotide sequence of chosen length, repeats allowed
  sample(x=c("A","C","G","T"), size=len, replace = TRUE)
}
```

``` r
generate_dna(6)
```

    [1] "A" "G" "T" "C" "T" "T"

> Q2b. Your second version should optionally be able to return either a
> multi-element vector of single character nucleotides (as before) or a
> single character string (not a vector of single letters but a singe
> vector of multiple letters). For example “AAGGCTG”. \[1 pt\]

The functions `paste()`, `paste0()`, and `if()` might be useful here…

``` r
paste( c("A","C","A"), collapse = "")
```

    [1] "ACA"

``` r
flag <- TRUE
if(flag) {
  cat("Look at me! We are in here")
} else {
  cat("NOoooooo!")
}
```

    Look at me! We are in here

Let’s combine these two things into our new improved function:

``` r
generate_dna <- function(len, collapse=FALSE) {
  # Multi-element nucleotide vector
  s <- sample(x=c("A","C","G","T"), size=len, replace = TRUE)
  
  if(collapse) {
    # Make a single element vector
    s <- paste( s, collapse = "")
    #cat("You picked TRUE!!")
  }
  return(s)
}
```

``` r
generate_dna(6, collapse = F)
```

    [1] "G" "G" "A" "A" "G" "A"

``` r
generate_dna(6, collapse = T)
```

    [1] "ATAAGG"

``` r
generate_dna(6)
```

    [1] "G" "C" "T" "A" "C" "C"

> **Q2c.** Finally, create a final version of your function that prints
> out a FASTA format sequence with an id line indicating the sequence
> length.

``` r
len <- 9
paste(">length", len, sep="")
```

    [1] ">length9"

``` r
generate_dna <- function(len, fasta=FALSE) {
  # Multi-element nucleotide vector
  s <- sample(x=c("A","C","G","T"), size=len, replace = TRUE)
  
  if(fasta) {
    # Make a single element vector
    s <- paste( s, collapse = "")
    
    ## Add a FASTA >id line
    id <- paste(">length", len, sep="")
    s <- paste(id, s, sep="\n")
    cat(s)
  }
  return(s)
}
```

``` r
x <- generate_dna(10, fasta=T)
```

    >length10
    TCAAAATGCA

## A new generate protein function

> **Q3.** Write a function generate_protein() that returns a random
> peptide/protein sequence of a length specified by the user. For
> example generate_protein(6) might return “WQRTAG”.

``` r
## From page 1 of the lab-sheet
aa <- c("A", "R", "N", "D", "C", "E", "Q", "G", "H", "I", "L", "K", "M", "F", "P", "S",
"T", "W", "Y", "V")
```

``` r
generate_protein <- function(len, fasta=FALSE) {
  
  # The 20 standard amino-acids
  aa <- c("A", "R", "N", "D", "C", "E", "Q", "G", "H", "I", "L", "K",
          "M", "F", "P", "S", "T", "W", "Y", "V")
  
  # Multi-element amino-acid vector
  s <- sample(x=aa, size=len, replace = TRUE)
  
  if(fasta) {
    # Make a single element vector
    s <- paste( s, collapse = "")
    
    ## Add a FASTA >id line
    id <- paste(">length", len, sep="")
    s <- paste(id, s, "\n", sep="\n")
    cat(s)
  }
  return(s)
}
```

``` r
x <- generate_protein(10, fasta = T)
```

    >length10
    QPCSWSIMGE

## Generate random protein sequences of length 6 to 13

> **Q4.** Adapt and use your `generate_protein()` function to generate a
> series of random protein sequences ranging from 6 to 13 amino acids in
> length (one sequence per length). Take advantage of the base R
> function `for()` or `sapply()` so that you do not have to call
> `generate_protein()` eight times by hand.

``` r
x <- generate_protein(6, fasta=T)
```

    >length6
    GEESRV

``` r
x <- generate_protein(7, fasta=T)
```

    >length7
    VMHQSNE

``` r
x <- generate_protein(8, fasta=T)
```

    >length8
    KCREWPPM

``` r
x <- generate_protein(9, fasta=T)
```

    >length9
    FELKWRQER

``` r
x <- generate_protein(10, fasta=T)
```

    >length10
    FGCQVLQHGH

``` r
x <- generate_protein(11, fasta=T)
```

    >length11
    SCCAKHDVHDQ

``` r
x <- generate_protein(12, fasta=T)
```

    >length12
    HLIGLDWDAMFH

``` r
x <- generate_protein(13, fasta=T)
```

    >length13
    LTDPWLKIPSKIK

We can do this for a `for()` loop:

``` r
# Loop through numbers 1 to 10
for(i in 1:10) {
  
  # Print each number on a new line
  cat(i, "\n")
}
```

    1 
    2 
    3 
    4 
    5 
    6 
    7 
    8 
    9 
    10 

``` r
for(len in 6:13) {
  
  # Generate random protein sequence of lengths 6 to 13 in FASTA format
  x <- generate_protein(len, fasta=T)
}
```

    >length6
    GNYDRM

    >length7
    MGEICCS

    >length8
    CLTSCGEK

    >length9
    QLGDEPLHV

    >length10
    NWMWLFTTEQ

    >length11
    HYYEQDHFTKN

    >length12
    SLWGMDMRHKFT

    >length13
    RDATNTVSLPCSK

``` r
# Apply generate_protein from lengths 6 to 13 in FASTA format
sapply(6:13, generate_protein, fasta=T)
```

    >length6
    FYSDQW

    >length7
    DNSLEDL

    >length8
    HVIPKKWM

    >length9
    VDCAFTRWM

    >length10
    GSMEEILPNE

    >length11
    CKAKADLFILH

    >length12
    IAAVPTEEPDFC

    >length13
    QQKFWGFSHTLGY

    [1] ">length6\nFYSDQW\n\n"         ">length7\nDNSLEDL\n\n"       
    [3] ">length8\nHVIPKKWM\n\n"       ">length9\nVDCAFTRWM\n\n"     
    [5] ">length10\nGSMEEILPNE\n\n"    ">length11\nCKAKADLFILH\n\n"  
    [7] ">length12\nIAAVPTEEPDFC\n\n"  ">length13\nQQKFWGFSHTLGY\n\n"

## BLASTp search against nr — are your peptides “unique in nature”?

> **Q5.** Take your FASTA-formatted peptides from Q4 and run them as a
> single BLASTp search against the Non-redundant protein sequences (nr)
> database at https://blast.ncbi.nlm.nih.gov/.

| Length | Best hit % identity | Best hit % coverage | Unique (Y/N) |
|--------|---------------------|---------------------|--------------|
| 6      | 100                 | 100                 | N            |
| 7      | 100                 | 100                 | N            |
| 8      | 100                 | 100                 | N            |
| 9      | 88.89               | 100                 | Y            |
| 10     | 80                  | 100                 | Y            |
| 11     | 90                  | 91                  | Y            |
| 12     | 90.91               | 92                  | Y            |
| 13     | 90                  | 77                  | Y            |

> **Q5a.** At which sequence length do your randomly generated peptides
> start to look “unique in nature” (i.e. no 100% coverage + 100%
> identity hit)? \[1 pt\]

9

> **Q5b.** Speculate why very short random peptides are almost always
> found in nr, while longer ones typically are not. Your answer should
> refer both to the size of the sequence space (20𝐿 for a peptide of
> length 𝐿) and to the size of the known protein universe. \[1 pt\]

Very short random peptides are more likely to be found in nr because
there are fewer possible combinations of amino acids. Since there are 20
possible amino acids, the possible combinations of amino acids grows
exponentially as the peptide length increases, which can be represented
with 20^L. Additionally, the known protein universe contains a large
number of amino acid sequences, making it likely that shorter peptide
sequences will appear within these already known sequences, while longer
peptides are less likely to appear because there are so many more
possible combinations.

## Connecting your findings to immunology (MHC class II and T-cell activation)

> **Q6.** In 3–6 sentences total and using your Q5 data and the
> reasoning from Q5b, what do you think this minimum length is and why
> might it be a bad design choice for the immune system to present very
> short peptides? \[3 pt\]

According to the Q5 data, the randomly generated peptides started to
look “unique in nature” at 9 amino acids in length, suggesting that the
minimum peptide length MHC class II molecules bind to is around 9 amino
acids. It may be a bad design choice for the immune system to present
very short peptides because short peptide sequences are more commonly
found in both self and non-self proteins, according to Q5b, where
shorter peptide sequences are more likely to be found in nr than longer
sequences. This could make it difficult for CD4+ T helper cells to
distinguish between self and non-self peptides. If MHC class II
molecules presented longer peptide sequences with more possible amino
acid combinations, it could help T cells recognize foreign peptides more
specifically.
