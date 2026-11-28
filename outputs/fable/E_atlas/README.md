# Lane E atlas analyses (src/fable/lane_e_atlas.py)

## E1 monocyte-fibroblast loop

Signature (inflammatory_fibroblast): PDPN, FAP, THY1, IL11, IL13RA2, IL24, CXCL5, CXCL6, MMP1, MMP3, OSMR, IL1R1, TWIST1

CD: 187 Fibroblast rows with n_cells>=10; by condition {'Healthy': 104, 'CD_inflamed': 48, 'CD_uninflamed': 35}; missing genes []; zero-variance genes [].
UC: 47 pooled-fibroblast samples with n_cells>=10; by Health {'Non-inflamed': 18, 'Inflamed': 17, 'Healthy': 12}; missing genes []; zero-variance genes []; samples with zero myeloid cells (frac NaN, dropped) 0.

```
                                                analysis      rho            p   n
                                       CD (a) all donors 0.438381 3.494037e-10 187
                                 CD (b) CD_inflamed only 0.677524 1.230296e-07  48
                     CD (c) all CD (inflamed+uninflamed) 0.657193 1.500187e-11  83
                 UC score vs infl-mono frac, all samples 0.488187 4.992661e-04  47
               UC score vs infl-mono frac, Inflamed only 0.553035 2.129980e-02  17
  UC InflFib cluster frac vs infl-mono frac, all samples 0.588833 1.338450e-05  47
UC InflFib cluster frac vs infl-mono frac, Inflamed only 0.793350 1.445174e-04  17
```

## E2 CD uninflamed vs healthy (padj_unin < 0.05)

```
                        label  n_padj_unin_lt_0.05  n_up  n_down  n_genes_tested_nonNA_padj_unin
                  Fibroblasts                    1     1       0                           11723
Macrophages CCL3/4+ CXCL9/10+                    1     0       1                            7769
         Macrophages CD163-hi                  224   122     102                            6984
         Macrophages CD163-lo                    1     0       1                            6116
           Macrophages ITGA4+                   18    15       3                           12208
          Monocytes S100A8/9+                    0     0       0                            3885
              Monocytes SOD2+                    0     0       0                            1577
```

OT Crohn top150 ∪ OT IBD top150 = 198 genes; 7 genes / 7 gene-label rows with padj_unin<0.05:

```
symbol         gene_id                label  log2FoldChange_unin  padj_unin  log2FoldChange         padj
 FOXO1 ENSG00000150907 Macrophages CD163-hi            -0.278130   0.022197       -0.334634 9.016299e-05
 LITAF ENSG00000189067 Macrophages CD163-hi             0.481973   0.001632        0.749980 2.138346e-11
 NR3C1 ENSG00000113580 Macrophages CD163-hi            -0.144359   0.049789       -0.193013 4.738853e-04
  PLAU ENSG00000122861 Macrophages CD163-hi             0.810068   0.000128        1.226289 7.982959e-14
 PLCG2 ENSG00000197943 Macrophages CD163-hi            -0.896919   0.014575       -0.469470 1.023472e-01
PTPN22 ENSG00000134242 Macrophages CD163-hi             0.369621   0.003776        0.399646 4.562483e-05
   SYK ENSG00000165025   Macrophages ITGA4+            -0.201177   0.000496       -0.254380 2.493679e-08
```

## E3 Discovery vs Replication (genes with pvalue_disc < 0.05)

```
                        label  n_disc_p_lt_0.05  spearman_rho    spearman_p  sign_agree_pct  rep_p_lt_0.05_same_sign_pct  n_rep_p_lt_0.05_same_sign
                  Fibroblasts              1463      0.760125 7.712097e-276       83.937116                    32.535885                        476
Macrophages CCL3/4+ CXCL9/10+                 0           NaN           NaN             NaN                          NaN                          0
         Macrophages CD163-hi              3012      0.836644  0.000000e+00       91.832669                    51.328021                       1546
         Macrophages CD163-lo               837      0.715715 2.562220e-132       85.543608                    38.948626                        326
           Macrophages ITGA4+              1942      0.761769  0.000000e+00       88.722966                    34.294542                        666
          Monocytes S100A8/9+               197      0.168673  1.781846e-02       56.345178                     7.614213                         15
              Monocytes SOD2+                 0           NaN           NaN             NaN                          NaN                          0
```

## E4 direction of effect (201 genes; 0 absent from Tamma bulk)

Flagged (n_falls>=2 & n_rises==0): 19 genes

```
    gene  cd_rank  ibd_rank  n_falls  n_rises                                                                                      details
 CCDC122     66.0       183        4        0 falls: CD:Macrophages CD163-hi(-0.72); cd_ileum_z=-4.9; cd_colon_z=-3.3; uc_z=-3.6 | rises: 
   PPARG     97.0        17        4        0      falls: UC:UC Fibroblasts(-1.15); cd_ileum_z=-4.4; cd_colon_z=-5.1; uc_z=-10.0 | rises: 
   ABCB1    912.0       150        3        0                                 falls: cd_ileum_z=-6.1; cd_colon_z=-6.2; uc_z=-8.0 | rises: 
     ABO     63.0       164        3        0                                 falls: cd_ileum_z=-5.5; cd_colon_z=-4.7; uc_z=-7.5 | rises: 
    ALPI    807.0        80        3        0                                falls: cd_ileum_z=-3.1; cd_colon_z=-6.8; uc_z=-10.2 | rises: 
  ERGIC1   3268.0       125        3        0                                 falls: cd_ileum_z=-3.0; cd_colon_z=-3.2; uc_z=-5.8 | rises: 
   NR5A2    178.0        54        3        0                                 falls: cd_ileum_z=-3.7; cd_colon_z=-5.1; uc_z=-7.3 | rises: 
    RORC    432.0       108        3        0                                 falls: cd_ileum_z=-5.5; cd_colon_z=-4.6; uc_z=-8.8 | rises: 
   SATB2    948.0        67        3        0                                 falls: cd_ileum_z=-3.7; cd_colon_z=-4.2; uc_z=-9.6 | rises: 
 SLC22A4    130.0       126        3        0                                 falls: cd_ileum_z=-5.4; cd_colon_z=-4.9; uc_z=-6.3 | rises: 
 SLC26A3    310.0        92        3        0                                falls: cd_ileum_z=-4.4; cd_colon_z=-5.1; uc_z=-10.0 | rises: 
   SMAD7    120.0       158        3        0                                 falls: cd_ileum_z=-4.4; cd_colon_z=-3.9; uc_z=-4.9 | rises: 
  SPRED2     93.0        99        3        0                                 falls: cd_ileum_z=-5.0; cd_colon_z=-3.5; uc_z=-5.7 | rises: 
   ADAP1    106.0       217        2        0                                                  falls: cd_colon_z=-3.9; uc_z=-8.6 | rises: 
  CELA3B     78.0       173        2        0                                                  falls: cd_colon_z=-5.5; uc_z=-6.2 | rises: 
   GPR35     18.0        27        2        0                                                  falls: cd_colon_z=-7.0; uc_z=-7.6 | rises: 
   INAVA     70.0        13        2        0                                                  falls: cd_colon_z=-3.8; uc_z=-7.1 | rises: 
 LDLRAP1    114.0       273        2        0                                                  falls: cd_colon_z=-3.5; uc_z=-7.0 | rises: 
SLC39A11    186.0        84        2        0                                                  falls: cd_colon_z=-3.3; uc_z=-6.1 | rises: 
```

Distribution of n_falls / n_rises across the gene set:

```
n_rises   0   1   2   3   4
n_falls                    
0        29  45  36  27  16
1        20   4   1   1   0
2         6   3   0   0   0
3        11   0   0   0   0
4         2   0   0   0   0
```
