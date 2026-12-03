# Class 11: AlphaFold analysis
Tiffani Chou (200060122)

## Background

We ran 3 AlphaFold2 predictions,

- HIV-PR_monomer
- HIV-PR_dimer
- My find-a-gene protein sequence

Here we analyze the resulting models and make some diagnostic plots that
inform on model realibility

## 1. HIV-PR Monomer

### Read the 5 AF models

``` r
pdb_files <- list.files(path="HIV_monomer_94b5b",
           full.names=T,
           pattern=".pdb")
```

``` r
library(bio3d)

pdbs <- pdbaln(pdb_files, fit=TRUE, exefile="msa")
```

    Reading PDB files:
    HIV_monomer_94b5b/HIV_monomer_94b5b_unrelaxed_rank_001_alphafold2_ptm_model_4_seed_000.pdb
    HIV_monomer_94b5b/HIV_monomer_94b5b_unrelaxed_rank_002_alphafold2_ptm_model_5_seed_000.pdb
    HIV_monomer_94b5b/HIV_monomer_94b5b_unrelaxed_rank_003_alphafold2_ptm_model_3_seed_000.pdb
    HIV_monomer_94b5b/HIV_monomer_94b5b_unrelaxed_rank_004_alphafold2_ptm_model_1_seed_000.pdb
    HIV_monomer_94b5b/HIV_monomer_94b5b_unrelaxed_rank_005_alphafold2_ptm_model_2_seed_000.pdb
    .....

    Extracting sequences

    pdb/seq: 1   name: HIV_monomer_94b5b/HIV_monomer_94b5b_unrelaxed_rank_001_alphafold2_ptm_model_4_seed_000.pdb 
    pdb/seq: 2   name: HIV_monomer_94b5b/HIV_monomer_94b5b_unrelaxed_rank_002_alphafold2_ptm_model_5_seed_000.pdb 
    pdb/seq: 3   name: HIV_monomer_94b5b/HIV_monomer_94b5b_unrelaxed_rank_003_alphafold2_ptm_model_3_seed_000.pdb 
    pdb/seq: 4   name: HIV_monomer_94b5b/HIV_monomer_94b5b_unrelaxed_rank_004_alphafold2_ptm_model_1_seed_000.pdb 
    pdb/seq: 5   name: HIV_monomer_94b5b/HIV_monomer_94b5b_unrelaxed_rank_005_alphafold2_ptm_model_2_seed_000.pdb 

``` r
pdbs
```

                                   1        .         .         .         .         50 
    [Truncated_Name:1]HIV_monome   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:2]HIV_monome   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:3]HIV_monome   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:4]HIV_monome   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:5]HIV_monome   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
                                   ************************************************** 
                                   1        .         .         .         .         50 

                                  51        .         .         .         .        99 
    [Truncated_Name:1]HIV_monome   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:2]HIV_monome   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:3]HIV_monome   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:4]HIV_monome   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:5]HIV_monome   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
                                   ************************************************* 
                                  51        .         .         .         .        99 

    Call:
      pdbaln(files = pdb_files, fit = TRUE, exefile = "msa")

    Class:
      pdbs, fasta

    Alignment dimensions:
      5 sequence rows; 99 position columns (99 non-gap, 0 gap) 

    + attr: xyz, resno, b, chain, id, ali, resid, sse, call

### RMSD

Calculate the RMSD of all models to each other (i.e. pairwise RMSD)

``` r
rd <- rmsd(pdbs, fit=T)
```

    Warning in rmsd(pdbs, fit = T): No indices provided, using the 99 non NA positions

``` r
range(rd)
```

    [1] 0.000 1.234

add a heatmap display

``` r
library(pheatmap)

colnames(rd) <- paste0("m",1:5)
rownames(rd) <- paste0("m",1:5)
pheatmap(rd)
```

![](class11_files/figure-commonmark/unnamed-chunk-4-1.png)

### RMSF

Calculate RMSF - how far apart each amino-acid is across all 5 AlphaFold
models

``` r
rf <- rmsf(pdbs$xyz)
plot.bio3d(rf)
```

![](class11_files/figure-commonmark/rmsf-1.png)

### Residue conservation

Read the AF MSA

``` r
aln_file <- list.files(path="HIV_monomer_94b5b",
                       pattern=".a3m$",
                        full.names = TRUE)
#aln_file

aln <- read.fasta(aln_file[1], to.upper = TRUE)
```

    [1] " ** Duplicated sequence id's: 101 **"

We can score residue conservation in the alignment with the `conserv()`
function.

``` r
sim <- conserv(aln)
```

Plot this conservation result

``` r
plot(sim, typ="h")
```

![](class11_files/figure-commonmark/unnamed-chunk-7-1.png)

``` r
con <- consensus(aln, cutoff = 0.9)
con$seq
```

      [1] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [19] "-" "-" "-" "-" "-" "-" "D" "T" "G" "A" "-" "-" "-" "-" "-" "-" "-" "-"
     [37] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [55] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [73] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [91] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [109] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [127] "-" "-" "-" "-" "-" "-"

For a final visualization of these functionally important sites we can
map this conservation score to the Occupancy column of a PDB file for
viewing in molecular viewer programs such as Mol\*, PyMol, VMD, chimera
etc.

``` r
m1.pdb <- read.pdb(pdb_files[1])
occ <- vec2resno(sim[1:99], m1.pdb$atom$resno)
write.pdb(m1.pdb, o=occ, file="m1_conserv.pdb")
```

### AF scores (pLDDT & PAE score plots)

The pLDDT scores are stored in the PDB models “B-factor” col and in a
separate JSON format file in the results directory. We can use either:

``` r
plotb3(pdbs$b[1,], typ="l", lwd=2)
points(pdbs$b[2,], typ="l", col="red")
points(pdbs$b[3,], typ="l", col="blue")
points(pdbs$b[4,], typ="l", col="darkgreen")
points(pdbs$b[5,], typ="l", col="orange")
```

![](class11_files/figure-commonmark/unnamed-chunk-10-1.png)

``` r
#plot(m1.pdv$atom$b[m1.pdc$calpha], typ="h")
```

## 2. HIV-PR Dimer

### Read AF models

``` r
pdb_files2 <- list.files(path="HIV_dimer_23119_0",
           full.names=T,
           pattern=".pdb")

pdbs2 <- pdbaln(pdb_files2, fit=TRUE, exefile="msa")
```

    Reading PDB files:
    HIV_dimer_23119_0/HIV_dimer_23119_0_unrelaxed_rank_001_alphafold2_multimer_v3_model_4_seed_000.pdb
    HIV_dimer_23119_0/HIV_dimer_23119_0_unrelaxed_rank_002_alphafold2_multimer_v3_model_1_seed_000.pdb
    HIV_dimer_23119_0/HIV_dimer_23119_0_unrelaxed_rank_003_alphafold2_multimer_v3_model_5_seed_000.pdb
    HIV_dimer_23119_0/HIV_dimer_23119_0_unrelaxed_rank_004_alphafold2_multimer_v3_model_2_seed_000.pdb
    HIV_dimer_23119_0/HIV_dimer_23119_0_unrelaxed_rank_005_alphafold2_multimer_v3_model_3_seed_000.pdb
    .....

    Extracting sequences

    pdb/seq: 1   name: HIV_dimer_23119_0/HIV_dimer_23119_0_unrelaxed_rank_001_alphafold2_multimer_v3_model_4_seed_000.pdb 
    pdb/seq: 2   name: HIV_dimer_23119_0/HIV_dimer_23119_0_unrelaxed_rank_002_alphafold2_multimer_v3_model_1_seed_000.pdb 
    pdb/seq: 3   name: HIV_dimer_23119_0/HIV_dimer_23119_0_unrelaxed_rank_003_alphafold2_multimer_v3_model_5_seed_000.pdb 
    pdb/seq: 4   name: HIV_dimer_23119_0/HIV_dimer_23119_0_unrelaxed_rank_004_alphafold2_multimer_v3_model_2_seed_000.pdb 
    pdb/seq: 5   name: HIV_dimer_23119_0/HIV_dimer_23119_0_unrelaxed_rank_005_alphafold2_multimer_v3_model_3_seed_000.pdb 

``` r
pdbs2
```

                                   1        .         .         .         .         50 
    [Truncated_Name:1]HIV_dimer_   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:2]HIV_dimer_   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:3]HIV_dimer_   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:4]HIV_dimer_   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
    [Truncated_Name:5]HIV_dimer_   PQITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGI
                                   ************************************************** 
                                   1        .         .         .         .         50 

                                  51        .         .         .         .         100 
    [Truncated_Name:1]HIV_dimer_   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFP
    [Truncated_Name:2]HIV_dimer_   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFP
    [Truncated_Name:3]HIV_dimer_   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFP
    [Truncated_Name:4]HIV_dimer_   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFP
    [Truncated_Name:5]HIV_dimer_   GGFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNFP
                                   ************************************************** 
                                  51        .         .         .         .         100 

                                 101        .         .         .         .         150 
    [Truncated_Name:1]HIV_dimer_   QITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIG
    [Truncated_Name:2]HIV_dimer_   QITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIG
    [Truncated_Name:3]HIV_dimer_   QITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIG
    [Truncated_Name:4]HIV_dimer_   QITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIG
    [Truncated_Name:5]HIV_dimer_   QITLWQRPLVTIKIGGQLKEALLDTGADDTVLEEMSLPGRWKPKMIGGIG
                                   ************************************************** 
                                 101        .         .         .         .         150 

                                 151        .         .         .         .       198 
    [Truncated_Name:1]HIV_dimer_   GFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:2]HIV_dimer_   GFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:3]HIV_dimer_   GFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:4]HIV_dimer_   GFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
    [Truncated_Name:5]HIV_dimer_   GFIKVRQYDQILIEICGHKAIGTVLVGPTPVNIIGRNLLTQIGCTLNF
                                   ************************************************ 
                                 151        .         .         .         .       198 

    Call:
      pdbaln(files = pdb_files2, fit = TRUE, exefile = "msa")

    Class:
      pdbs, fasta

    Alignment dimensions:
      5 sequence rows; 198 position columns (198 non-gap, 0 gap) 

    + attr: xyz, resno, b, chain, id, ali, resid, sse, call

### RMSD

``` r
# Calculate the RMSD of all models to each other
rd2 <- rmsd(pdbs2, fit=T)
```

    Warning in rmsd(pdbs2, fit = T): No indices provided, using the 198 non NA positions

``` r
range(rd2)
```

    [1]  0.000 13.518

``` r
# Add a heatmap display
colnames(rd2) <- paste0("m",1:5)
rownames(rd2) <- paste0("m",1:5)
pheatmap(rd2)
```

![](class11_files/figure-commonmark/unnamed-chunk-12-1.png)

### RMSF

``` r
# Calculate RMSF
rf2 <- rmsf(pdbs2$xyz)
plot.bio3d(rf2)
```

![](class11_files/figure-commonmark/unnamed-chunk-13-1.png)

### Residue Conservation

``` r
# Read the AF MSA
aln_file2 <- list.files(path="HIV_dimer_23119_0",
                       pattern=".a3m$",
                        full.names = TRUE)

aln2 <- read.fasta(aln_file2[1], to.upper = TRUE)
```

    [1] " ** Duplicated sequence id's: 101 **"
    [2] " ** Duplicated sequence id's: 101 **"

``` r
# Score residue conservation in the alignment
sim2 <- conserv(aln2)

# Plot conservation result
plot(sim2, typ="h")
```

![](class11_files/figure-commonmark/unnamed-chunk-14-1.png)

``` r
con2 <- consensus(aln2, cutoff = 0.9)
con2$seq
```

      [1] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [19] "-" "-" "-" "-" "-" "-" "D" "T" "G" "A" "-" "-" "-" "-" "-" "-" "-" "-"
     [37] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [55] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [73] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [91] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [109] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [127] "-" "-" "-" "-" "-" "-"

``` r
# Map conservation score to Occypancy column of a PDB file for viewing in molecular viewer programs
m2.pdb <- read.pdb(pdb_files2[1])
occ2 <- vec2resno(c(sim[1:99], sim[1:99]), m2.pdb$atom$resno)
write.pdb(m2.pdb, o=occ2, file="m2_conserv.pdb")
```

### pLDDT & PAE score plots

``` r
plotb3(pdbs2$b[1,], typ="l", lwd=2)
points(pdbs2$b[2,], typ="l", col="red")
points(pdbs2$b[3,], typ="l", col="blue")
points(pdbs2$b[4,], typ="l", col="darkgreen")
points(pdbs2$b[5,], typ="l", col="orange")
```

![](class11_files/figure-commonmark/unnamed-chunk-15-1.png)

## 3. My Find-A-Gene Sequence

### Read AF models

``` r
pdb_files3 <- list.files(path="findagene_9b97d",
           full.names=T,
           pattern=".pdb")

pdbs3 <- pdbaln(pdb_files3, fit=TRUE, exefile="msa")
```

    Reading PDB files:
    findagene_9b97d/findagene_9b97d_unrelaxed_rank_001_alphafold2_ptm_model_4_seed_000.pdb
    findagene_9b97d/findagene_9b97d_unrelaxed_rank_002_alphafold2_ptm_model_2_seed_000.pdb
    findagene_9b97d/findagene_9b97d_unrelaxed_rank_003_alphafold2_ptm_model_3_seed_000.pdb
    findagene_9b97d/findagene_9b97d_unrelaxed_rank_004_alphafold2_ptm_model_5_seed_000.pdb
    findagene_9b97d/findagene_9b97d_unrelaxed_rank_005_alphafold2_ptm_model_1_seed_000.pdb
    .....

    Extracting sequences

    pdb/seq: 1   name: findagene_9b97d/findagene_9b97d_unrelaxed_rank_001_alphafold2_ptm_model_4_seed_000.pdb 
    pdb/seq: 2   name: findagene_9b97d/findagene_9b97d_unrelaxed_rank_002_alphafold2_ptm_model_2_seed_000.pdb 
    pdb/seq: 3   name: findagene_9b97d/findagene_9b97d_unrelaxed_rank_003_alphafold2_ptm_model_3_seed_000.pdb 
    pdb/seq: 4   name: findagene_9b97d/findagene_9b97d_unrelaxed_rank_004_alphafold2_ptm_model_5_seed_000.pdb 
    pdb/seq: 5   name: findagene_9b97d/findagene_9b97d_unrelaxed_rank_005_alphafold2_ptm_model_1_seed_000.pdb 

``` r
pdbs3
```

                                   1        .         .         .         .         50 
    [Truncated_Name:1]findagene_   LLGGPVDVDINREDVQNALQFAVSEHNKASNDAFVSQVSRVIKAQTQIVS
    [Truncated_Name:2]findagene_   LLGGPVDVDINREDVQNALQFAVSEHNKASNDAFVSQVSRVIKAQTQIVS
    [Truncated_Name:3]findagene_   LLGGPVDVDINREDVQNALQFAVSEHNKASNDAFVSQVSRVIKAQTQIVS
    [Truncated_Name:4]findagene_   LLGGPVDVDINREDVQNALQFAVSEHNKASNDAFVSQVSRVIKAQTQIVS
    [Truncated_Name:5]findagene_   LLGGPVDVDINREDVQNALQFAVSEHNKASNDAFVSQVSRVIKAQTQIVS
                                   ************************************************** 
                                   1        .         .         .         .         50 

                                  51        .         .         .         .         100 
    [Truncated_Name:1]findagene_   GVNYIFTVELVRTACRKGGVEKVCPTLKNPDPAVSHECRLKVWNQPWTGT
    [Truncated_Name:2]findagene_   GVNYIFTVELVRTACRKGGVEKVCPTLKNPDPAVSHECRLKVWNQPWTGT
    [Truncated_Name:3]findagene_   GVNYIFTVELVRTACRKGGVEKVCPTLKNPDPAVSHECRLKVWNQPWTGT
    [Truncated_Name:4]findagene_   GVNYIFTVELVRTACRKGGVEKVCPTLKNPDPAVSHECRLKVWNQPWTGT
    [Truncated_Name:5]findagene_   GVNYIFTVELVRTACRKGGVEKVCPTLKNPDPAVSHECRLKVWNQPWTGT
                                   ************************************************** 
                                  51        .         .         .         .         100 

                                 101       109 
    [Truncated_Name:1]findagene_   IKLVENTCQ
    [Truncated_Name:2]findagene_   IKLVENTCQ
    [Truncated_Name:3]findagene_   IKLVENTCQ
    [Truncated_Name:4]findagene_   IKLVENTCQ
    [Truncated_Name:5]findagene_   IKLVENTCQ
                                   ********* 
                                 101       109 

    Call:
      pdbaln(files = pdb_files3, fit = TRUE, exefile = "msa")

    Class:
      pdbs, fasta

    Alignment dimensions:
      5 sequence rows; 109 position columns (109 non-gap, 0 gap) 

    + attr: xyz, resno, b, chain, id, ali, resid, sse, call

### RMSD

``` r
# Calculate the RMSD of all models to each other
rd3 <- rmsd(pdbs3, fit=T)
```

    Warning in rmsd(pdbs3, fit = T): No indices provided, using the 109 non NA positions

``` r
range(rd3)
```

    [1] 0.000 1.773

``` r
# Add a heatmap display
colnames(rd3) <- paste0("m",1:5)
rownames(rd3) <- paste0("m",1:5)
pheatmap(rd3)
```

![](class11_files/figure-commonmark/unnamed-chunk-17-1.png)

### RMSF

``` r
# Calculate RMSF
rf3 <- rmsf(pdbs3$xyz)
plot.bio3d(rf3)
```

![](class11_files/figure-commonmark/unnamed-chunk-18-1.png)

### Residue Conservation

``` r
# Read the AF MSA
aln_file3 <- list.files(path="findagene_9b97d",
                       pattern=".a3m$",
                        full.names = TRUE)

aln3 <- read.fasta(aln_file3[1], to.upper = TRUE)
```

    [1] " ** Duplicated sequence id's: 101 **"

``` r
# Score residue conservation in the alignment
sim3 <- conserv(aln3)

# Plot conservation result
plot(sim3, typ="h")
```

![](class11_files/figure-commonmark/unnamed-chunk-19-1.png)

``` r
con3 <- consensus(aln3, cutoff = 0.9)
con3$seq
```

      [1] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [19] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [37] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [55] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [73] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
     [91] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [109] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [127] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [145] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [163] "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-" "-"
    [181] "-" "-" "-" "-" "-" "-" "-" "-"

``` r
# Map conservation score to Occypancy column of a PDB file for viewing in molecular viewer programs
m3.pdb <- read.pdb(pdb_files3[1])
occ3 <- vec2resno(sim[1:109], m3.pdb$atom$resno)
write.pdb(m3.pdb, o=occ3, file="m3_conserv.pdb")
```

### pLDDT & PAE score plots

``` r
plotb3(pdbs3$b[1,], typ="l", lwd=2)
points(pdbs3$b[2,], typ="l", col="red")
points(pdbs3$b[3,], typ="l", col="blue")
points(pdbs3$b[4,], typ="l", col="darkgreen")
points(pdbs3$b[5,], typ="l", col="orange")
```

![](class11_files/figure-commonmark/unnamed-chunk-20-1.png)
