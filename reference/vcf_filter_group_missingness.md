# vcf_filter_group_missingness

Remove loci above a missingness threshold within groups from a VCFArrow
object

## Usage

``` r
vcf_filter_group_missingness(
  vcf_arrow,
  threshold = 0.1,
  min_groups = NULL,
  verbose = TRUE
)
```

## Arguments

- vcf_arrow:

  -\> VCFArrow object

- threshold:

  -\> decimal missingness threshold per group, default 0.1; a single
  value for all groups, or a vector named by group, where groups not
  named get the default 0.1 (numeric)

- min_groups:

  -\> minimum number of groups in which a locus must pass the threshold,
  default all groups (integer)

- verbose:

  -\> flag to report total % missing data after filtering, default TRUE
  (Boolean)

## Value

subsetted VCFArrow object

## Details

This function removes loci with too much missing data within groups from
a VCFArrow object, returning a new VCFArrow object. Unlike
vcf_filter_missingness(), which measures missingness over all samples
together, it measures missingness separately in each group (set with
set_vcf_groups()): the proportion of the group's genotypes at the locus
that are missing. A locus passes in a group if this proportion is at or
below the group's threshold, and it is kept if it passes in at least
`min_groups` groups. With the default, every group must pass, so a locus
well genotyped overall but missing in one group is removed.

`threshold` is either one value for every group or a vector named by
group, e.g. `c(GS = 0.2, OG = 0.5)`; groups it does not name get the
default threshold, 0.1, and a message lists them. A group without any
genotype row at a locus counts as entirely missing.

Every sample must have a group. With verbose = TRUE, the number of
retained variants and the final % missing data (missing genotypes over
the retained variants and samples) are reported.

## Author

Tomas Hrbek December 2026

## Examples

``` r
f <- system.file("extdata", "vaillantii_discosnp_sub.vcf.gz",
                 package = "VCFArrow")
vcf <- read_vcf(f) |> set_vcf_groups(dirname(f))
#> ℹ VCF is being read in chunks of 50000 variants
#> ✔ VCF successfully read into a VCFArrow object
vcf_filter_group_missingness(vcf, threshold = 0.2)
#> ℹ Applying per-group locus missingness filter
#> ℹ Retained 1277 / 10000 variants (missingness <= 0.2 in >= 4 of 4 groups) | Missing data: 2.27%
#> 
#> An object of class "VCFArrow"
#> 
#> Dimensions:
#>   Variants: 1277 
#>   Samples:  18 
#> 
#> Variant types:
#>   Biallelic SNVs: 1171 
#>   Multiallelic:   0 
#>   Indels:         106 
#> 
#> Groups: 4 
#> 
#> BS GS OG WA 
#>  5  5  3  5 
#> 
#> Genotypes (first chunk with variants): 22986 
#>   Missing: 2.27% 
#>   Phased:  5688 
#> 
#> Storage:
#>   Path: /tmp/Rtmp9d3a4I/arrow_vcf_333e65cc9acc 
#>   Genotype chunk files: 1 
#> 
#> Variants (first 5 rows):
#>                        CHROM POS        ID REF ALT QUAL FILTER Rk RPT n_alt
#> 77   SNP_higher_path_7688542  44 7688542_4   T   C    .      .  1  NA     1
#> 136  SNP_higher_path_6271717  30   6271717   A   C    .      .  1  NA     1
#> 193  SNP_higher_path_4759738  42   4759738   A   G    .      .  1  NA     1
#> 195  SNP_higher_path_4663868  32   4663868   C   T    .      .  1  NA     1
#> 262 SNP_higher_path_40238172  43  40238172   A   T    .      .  1  NA     1
#>     is_biallelic is_indel .row_id
#> 77          TRUE    FALSE      77
#> 136         TRUE    FALSE     136
#> 193         TRUE    FALSE     193
#> 195         TRUE    FALSE     195
#> 262         TRUE    FALSE     262
#>   ... 1272 more
#> 
#> INFO (first 5):
#> [1] "Ty=SNP;Rk=1.0;UL=3;UR=0;CL=3;CR=0;Genome=.;Sd=.;Cluster=13843457;ClSize=1"    
#> [2] "Ty=SNP;Rk=1.0;UL=0;UR=36;CL=0;CR=36;Genome=.;Sd=.;Cluster=17102126;ClSize=3"  
#> [3] "Ty=SNP;Rk=1.0;UL=12;UR=0;CL=12;CR=0;Genome=.;Sd=.;Cluster=19240024;ClSize=1"  
#> [4] "Ty=SNP;Rk=1.0;UL=2;UR=5;CL=2;CR=5;Genome=.;Sd=.;Cluster=18749679;ClSize=2"    
#> [5] "Ty=SNP;Rk=1.0;UL=13;UR=16;CL=13;CR=16;Genome=.;Sd=.;Cluster=11363606;ClSize=6"
#> 
#> FORMAT (first 5):
#>  .row_id         FORMAT
#>       77 GT:DP:PL:AD:HQ
#>      136 GT:DP:PL:AD:HQ
#>      193 GT:DP:PL:AD:HQ
#>      195 GT:DP:PL:AD:HQ
#>      262 GT:DP:PL:AD:HQ
#> 
#> Samples (first 5):
#> [1] "Pv120" "Pv126" "Pv13"  "Pv14"  "Pv27" 
#>   ... 13 more
vcf_filter_group_missingness(vcf, threshold = 0.2, min_groups = 3)
#> ℹ Applying per-group locus missingness filter
#> ℹ Retained 3059 / 10000 variants (missingness <= 0.2 in >= 3 of 4 groups) | Missing data: 11.98%
#> 
#> An object of class "VCFArrow"
#> 
#> Dimensions:
#>   Variants: 3059 
#>   Samples:  18 
#> 
#> Variant types:
#>   Biallelic SNVs: 2827 
#>   Multiallelic:   0 
#>   Indels:         232 
#> 
#> Groups: 4 
#> 
#> BS GS OG WA 
#>  5  5  3  5 
#> 
#> Genotypes (first chunk with variants): 55062 
#>   Missing: 11.98% 
#>   Phased:  12150 
#> 
#> Storage:
#>   Path: /tmp/Rtmp9d3a4I/arrow_vcf_333e65cc9acc 
#>   Genotype chunk files: 1 
#> 
#> Variants (first 5 rows):
#>                      CHROM POS       ID REF ALT QUAL FILTER Rk RPT n_alt
#> 3  SNP_higher_path_9967574  50  9967574   A   C    .      .  1  NA     1
#> 4   SNP_higher_path_993510  88 993510_4   A   G    .      .  1  NA     1
#> 27 SNP_higher_path_9160465 158  9160465   C   T    .      .  1  NA     1
#> 44 SNP_higher_path_8507041  30  8507041   C   T    .      .  1  NA     1
#> 52  SNP_higher_path_834734  31   834734   A   T    .      .  1  NA     1
#>    is_biallelic is_indel .row_id
#> 3          TRUE    FALSE       3
#> 4          TRUE    FALSE       4
#> 27         TRUE    FALSE      27
#> 44         TRUE    FALSE      44
#> 52         TRUE    FALSE      52
#>   ... 3054 more
#> 
#> INFO (first 5):
#> [1] "Ty=SNP;Rk=1.0;UL=20;UR=4;CL=20;CR=4;Genome=.;Sd=.;Cluster=18266172;ClSize=3" 
#> [2] "Ty=SNP;Rk=1.0;UL=1;UR=0;CL=1;CR=0;Genome=.;Sd=.;Cluster=16400006;ClSize=2"   
#> [3] "Ty=SNP;Rk=1.0;UL=98;UR=0;CL=128;CR=0;Genome=.;Sd=.;Cluster=19875537;ClSize=5"
#> [4] "Ty=SNP;Rk=1.0;UL=0;UR=7;CL=0;CR=7;Genome=.;Sd=.;Cluster=20284570;ClSize=3"   
#> [5] "Ty=SNP;Rk=1.0;UL=1;UR=3;CL=1;CR=3;Genome=.;Sd=.;Cluster=16426942;ClSize=4"   
#> 
#> FORMAT (first 5):
#>  .row_id         FORMAT
#>        3 GT:DP:PL:AD:HQ
#>        4 GT:DP:PL:AD:HQ
#>       27 GT:DP:PL:AD:HQ
#>       44 GT:DP:PL:AD:HQ
#>       52 GT:DP:PL:AD:HQ
#> 
#> Samples (first 5):
#> [1] "Pv120" "Pv126" "Pv13"  "Pv14"  "Pv27" 
#>   ... 13 more
vcf_filter_group_missingness(vcf, threshold = c(GS = 0.2, OG = 0.5))
#> ℹ Groups "WA" and "BS" not named in `threshold`: using the default threshold 0.1
#> ℹ Applying per-group locus missingness filter
#> ℹ Retained 1095 / 10000 variants (missingness <= per-group threshold in >= 4 of 4 groups) | Missing data: 1.28%
#> 
#> An object of class "VCFArrow"
#> 
#> Dimensions:
#>   Variants: 1095 
#>   Samples:  18 
#> 
#> Variant types:
#>   Biallelic SNVs: 1005 
#>   Multiallelic:   0 
#>   Indels:         90 
#> 
#> Groups: 4 
#> 
#> BS GS OG WA 
#>  5  5  3  5 
#> 
#> Genotypes (first chunk with variants): 19710 
#>   Missing: 1.28% 
#>   Phased:  4770 
#> 
#> Storage:
#>   Path: /tmp/Rtmp9d3a4I/arrow_vcf_333e65cc9acc 
#>   Genotype chunk files: 1 
#> 
#> Variants (first 5 rows):
#>                        CHROM POS        ID REF ALT QUAL FILTER Rk RPT n_alt
#> 77   SNP_higher_path_7688542  44 7688542_4   T   C    .      .  1  NA     1
#> 136  SNP_higher_path_6271717  30   6271717   A   C    .      .  1  NA     1
#> 409  SNP_higher_path_3734068  53   3734068   A   T    .      .  1  NA     1
#> 521 SNP_higher_path_35434096  32  35434096   C   T    .      .  1  NA     1
#> 696 SNP_higher_path_32460649  36  32460649   A   C    .      .  1  NA     1
#>     is_biallelic is_indel .row_id
#> 77          TRUE    FALSE      77
#> 136         TRUE    FALSE     136
#> 409         TRUE    FALSE     409
#> 521         TRUE    FALSE     521
#> 696         TRUE    FALSE     696
#>   ... 1090 more
#> 
#> INFO (first 5):
#> [1] "Ty=SNP;Rk=1.0;UL=3;UR=0;CL=3;CR=0;Genome=.;Sd=.;Cluster=13843457;ClSize=1"    
#> [2] "Ty=SNP;Rk=1.0;UL=0;UR=36;CL=0;CR=36;Genome=.;Sd=.;Cluster=17102126;ClSize=3"  
#> [3] "Ty=SNP;Rk=1.0;UL=23;UR=17;CL=23;CR=17;Genome=.;Sd=.;Cluster=18748834;ClSize=5"
#> [4] "Ty=SNP;Rk=1.0;UL=2;UR=0;CL=2;CR=0;Genome=.;Sd=.;Cluster=16601149;ClSize=4"    
#> [5] "Ty=SNP;Rk=1.0;UL=6;UR=14;CL=6;CR=14;Genome=.;Sd=.;Cluster=17335948;ClSize=3"  
#> 
#> FORMAT (first 5):
#>  .row_id         FORMAT
#>       77 GT:DP:PL:AD:HQ
#>      136 GT:DP:PL:AD:HQ
#>      409 GT:DP:PL:AD:HQ
#>      521 GT:DP:PL:AD:HQ
#>      696 GT:DP:PL:AD:HQ
#> 
#> Samples (first 5):
#> [1] "Pv120" "Pv126" "Pv13"  "Pv14"  "Pv27" 
#>   ... 13 more
```
