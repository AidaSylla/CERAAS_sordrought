######################
# BC10 genotype data #
######################

library(qtl)
library(dplyr)

# load phenotype data ----
pheno <- read.csv(file = "data/pheno/pheno_BC10_BC24.csv", sep = ";")

# keep only BC10 genotypes
pheno$cross <- substr(pheno$Lines, 1, 4)
pheno <- pheno[pheno$cross == "BC10" , ]

cr_obj <- read.cross(format="csv", file = "data/geno/KK/BC10_final_RQTL_input.txt",
                     na.strings="NA", error.prob=0.05,
                     map.function="Kosambi", BC.gen=1, F.gen=3)

# Filter cross object to keep only the genotype present in
pheno_cr_obj <- cr_obj$pheno
geno_id_org <- pheno_cr_obj$id
pheno_cr_obj$id <- toupper(pheno_cr_obj$id)

# determine common genotype
geno_com <- intersect(pheno_cr_obj$id, pheno$Lines)

# filter cross-object
cr_obj <- subset(cr_obj, ind = pheno_cr_obj$id %in% geno_com)

# get the filter genotype id and order the pheno in the same order
pheno_cr_obj <- cr_obj$pheno
pheno_cr_obj$id <- toupper(pheno_cr_obj$id)


colnames(pheno)[1] <- 'id'
my_pheno <- left_join(pheno_cr_obj, pheno)

my_pheno <- my_pheno |> select(-pheno_1, -pheno_2, -cross)

cr_obj$pheno <- my_pheno


SIM <- scanone(cross = cr_obj, pheno.col = 2, method = "hk")
plot(SIM, col = "blue")

