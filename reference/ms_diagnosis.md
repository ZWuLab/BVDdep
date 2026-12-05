# Diagnoses of multiple sclerosis by two neurologists

Two neurologists, one in New Orleans and one in Winnipeg, each
classified the same patients into four diagnostic classes. The data are
the two tables of Landis and Koch (1977, Table 1), who attribute them to
a study by Westlund and Kurland (1953). One table is for 149 patients
from Winnipeg, and the other is for 69 patients from New Orleans.

## Usage

``` r
ms_diagnosis
```

## Format

A list of two contingency tables, that is, 4 by 4 matrices of counts:
`winnipeg` for the 149 Winnipeg patients and `new_orleans` for the 69
New Orleans patients. In each table, the rows are the diagnoses of the
New Orleans neurologist, and the columns are the diagnoses of the
Winnipeg neurologist. The four classes, in order, are

- certain:

  certain multiple sclerosis;

- probable:

  probable multiple sclerosis;

- possible:

  possible multiple sclerosis (odds 50:50);

- doubtful:

  doubtful, unlikely, or definitely not multiple sclerosis.

## Source

Landis, J. R. and Koch, G. G. (1977). The measurement of observer
agreement for categorical data. *Biometrics*, 33(1), 159-174. Table 1.

## Details

The two neurologists agreed on 64 of the 149 Winnipeg patients and on 33
of the 69 New Orleans patients. Cohen's kappa is 0.208 for the Winnipeg
patients and 0.297 for the New Orleans patients.

## Examples

``` r
ms_diagnosis$winnipeg
#>                        winnipeg_neurologist
#> new_orleans_neurologist certain probable possible doubtful
#>                certain       38        5        0        1
#>                probable      33       11        3        0
#>                possible      10       14        5        6
#>                doubtful       3        7        3       10
bvd_value(ms_diagnosis$winnipeg, "kappa")
#> [1] 0.2079425
```
