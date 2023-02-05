# Transfer entropy calculation from expression data and pseudotime

## prepare the example data
```sh 
$ cat expr.csv
,GENE_A,GENE_B,GENE_C
cell_a,0.0,0.0,0.0
cell_b,0.1,0.0,0.0
cell_c,0.2,0.0,0.0
cell_d,0.3,0.0,0.0
cell_e,0.4,0.2,0.0
cell_f,0.3,0.4,0.0
cell_g,0.2,0.6,0.1
cell_h,0.1,0.8,0.2
cell_i,0.0,0.6,0.3
cell_j,0.0,0.4,0.4
cell_k,0.0,0.2,0.3
cell_l,0.0,0.0,0.2
cell_m,0.0,0.0,0.1
cell_n,0.0,0.0,0.0

$ cat traj.tsv
0.0
0.1
0.2
0.3
0.4
0.5
0.6
0.7
0.8
0.9
1.0
1.1
1.2
1.3
```


## Load the libraries
```py
from NOLAN import *
import pandas as pd
```

## Read the expression and pseudotime data
```py
expr, cells, genes = parseGenes('expr.csv')
traj = parseTrajectory('traj.tsv')
mask = [1] * len(cells) # we use all cells, so we don't have a mask file.
print(expr)
```

```
            GENE_A  GENE_B  GENE_C
Unnamed: 0                        
cell_a         0.0     0.0     0.0
cell_b         0.1     0.0     0.0
cell_c         0.2     0.0     0.0
cell_d         0.3     0.0     0.0
cell_e         0.4     0.2     0.0
cell_f         0.3     0.4     0.0
cell_g         0.2     0.6     0.1
cell_h         0.1     0.8     0.2
cell_i         0.0     0.6     0.3
cell_j         0.0     0.4     0.4
cell_k         0.0     0.2     0.3
cell_l         0.0     0.0     0.2
cell_m         0.0     0.0     0.1
cell_n         0.0     0.0     0.0
```

## Calculate Transfer Entropy matrix from the expression data and trajectory
```py
network = inferNetwork(expr, genes, traj, mask)
print(network)
```

```
          GENE_A    GENE_B    GENE_C
GENE_A         0  0.761549  0.453857
GENE_B  0.549634         0  0.761549
GENE_C  0.607703  0.511925         0
```

## Seralize and filter the TE matrix into a GRN

```py
grn = reconstructNet(network, alpha=0.05)
print(grn)
```

```
   source relationship  target     tstat      pval  adj_pval
1  GENE_A     0.761549  GENE_B  1.190132  0.116997  0.350992
5  GENE_B     0.761549  GENE_C  1.190132  0.116997  0.350992
2  GENE_A     0.453857  GENE_C -1.190132  0.883003  0.883003
3  GENE_B     0.549634  GENE_A -0.449208  0.673359  0.883003
6  GENE_C     0.607703  GENE_A       0.0  0.500000  0.883003
7  GENE_C     0.511925  GENE_B -0.740924  0.770630  0.883003
```

## Trim indirect edges from the grn
```py
trimmed = trimIndirect(grn)
print(trimmed)
```

```
   source relationship  target     tstat      pval  adj_pval
6  GENE_C     0.607703  GENE_A       0.0  0.500000  0.883003
1  GENE_A     0.761549  GENE_B  1.190132  0.116997  0.350992
5  GENE_B     0.761549  GENE_C  1.190132  0.116997  0.350992
```

## Compare the results with the original TENET
```sh
$ ./TENET expr.csv 1 traj.tsv select.tsv 1
2023-02-06 04:26:56.501955
2023-02-06 04:26:56.502497
2023-02-06 04:26:56.502958

real    0m1.389s
user    0m1.110s
sys     0m0.206s
$ cat TE_result_matrix.txt
TE      GENE_A  GENE_B  GENE_C
GENE_A  0       0.7615488099915483      0.4538565022992404
GENE_B  0.5496343867482045      0       0.7615488099915483
GENE_C  0.6077026561453944      0.5119247716964302      0
```