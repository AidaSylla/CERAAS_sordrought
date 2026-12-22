#######################################
# Analyse données anatomiques racines #
#######################################

# library ----
library(dplyr)
library(ggplot2)
library(lme4)
library(readxl)
library(desplot)
library(tidyr)
library(leaflet)
library(SpATS)

# load global data matrix ----
# point de départ: données présentes dans le BMS compilées dans un objet unique
# (à envoyer)
load(file = "data/pheno/global_data_matrix.RData")

# selection environnements

env_id <- unique(data$Env)

env_sel <- c('BAM_2024_anatomy_root', 'BAM_2024_STD', 'AGEI_2025_IRR', 'VERS_2025_SEC',
             'RIVI_2025_gen', "AGEI_2025_root", "RIVI_2025_root","VERS_2025_root")

data_s <- data |> filter(Env %in% env_sel)

trait_id <- colnames(data)[23:ncol(data)]
trait_sel <- c("GWPcle_C_gpcle", "GHvYld_C_kgha", "RMA_LAT_um2",
               "RS_angle_degree", "RMN_LAT_num", "RMAA_LAT_um2")
trait_nm <- c("grain_weight_pan", "grain_yield", "metaxylem_area",
              "root_angle", "metaxylem_number", "average_area_metaxylem")

# autres traits non enregistrés dans BMS

# variable meta data
var_meta <- c("Env", "LOCATION_NAME", "REP_NO", "BLOCK_NO", "SUB_BLOCK",
              "ROW","COL", "PLOT_NO","DESIGNATION",
              "PLANT_NO_CIRAD")
meta_nm <- c("env", "location", "rep", 'block', "subblock", "row", "col",
             "plot", 'geno', 'plant')

data_s <- data_s[, c(var_meta, trait_sel)]
colnames(data_s) <- c(meta_nm, trait_nm)

# information par traits
trait_miss <- apply(X = data_s[, 11:ncol(data_s)], 2,
                    FUN = function(x) sum(!is.na(x)) / length(x))

# focus sur un trait: average_area_metaxylem
fct_per_non_miss <- function(x) sum(!is.na(x)) / length(x)
miss_av_area_metxyl <- data_s |> group_by(env) |>
  summarise(per_non_miss = fct_per_non_miss(average_area_metaxylem))

# nous avons l'information complète pour les 4 sites dans les "essais" (données) anatomies

# Nous séparons les données en parties agronomiques et anatomies

essais_agro <- c('AGEI_2025_IRR', "BAM_2024_STD", "RIVI_2025_gen", "VERS_2025_SEC")
essais_anat <- c('BAM_2024_anatomy_root', "AGEI_2025_root", "RIVI_2025_root","VERS_2025_root")

data_anat <- data_s |> filter(env %in% essais_anat)
data_agro <- data_s |> filter(env %in% essais_agro)

# possibilité de commencer à partir des données compilées
data_clean <- readxl::read_excel("data/pheno/dc.xlsx", sheet= 1)
# si possibilité d'avoir cette matrice en format large (1 colonne par traits).
# ensuite on peut la fusionner avec ...


# modèle spatial pour chaque sites afin d'estimer l'héritabilité

data_anat$row_f <- factor(data_anat$row)
data_anat$col_f <- factor(data_anat$col)

env_id <- unique(data_anat$env)
n_env <- length(env_id)
h2_res <- data.frame(env = env_id, h2 = NA)

# possibilité de faire une double boucle pour calculer h2 pour chaque trait
# sur chaque sites.

# essayer de faire varier le modèles. Pour les essais avec répétition et block
# ajouter ces termes au modèles. pour les essais sans block/rep (verfeuil, agen)
# garder un modèle simple ligne colonne aléatoire

for(i in 1:n_env){
  
  d_i <- data_anat[data_anat$env == env_id[i], ]
  
  m <- SpATS(response = "average_area_metaxylem", genotype = "geno",
             genotype.as.random = TRUE,
             spatial = ~SAP(col, row, nseg = c(20,20)),
             fixed = NULL, random = '~ row_f + col_f',
             data = d_i,
             control = list(maxit = 50, tolerance = 1e-06, monitoring = 1))
  
  h2_res$h2[i] <- getHeritability(m)
  
}
