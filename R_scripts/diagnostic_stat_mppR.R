################################
# build diagnostic stat - mppR #
################################

library(mppR)
library(dplyr)
library(ggplot2)

data("mppData")

# SIM
sim <- mpp_SIM(mppData = mppData)
Q_sim <- QTL_select(sim)
cim <- mpp_CIM(mppData = mppData, cofactors = Q_sim)
plot(cim)
Q_cim <- QTL_select(cim)

QTL_proc <- mpp_proc(mppData = mppData, Q.eff = "par", output.loc = tempdir())
Q_sel <- QTL_proc$QTL

# plot QTL1

# form a data frame object with pheno and ABH marker information


#mppData = mppData
#mppData = subset(mppData, mk.list = sample(1:nrow(mppData$map), 50))
#QTL = Q_sel
#Qpos = 1
#trait = "ULA"

QTLeffect_diagnostics <- function(mppData, trait = 1, QTL, Qpos = 1){
  
  # process/check arguments ----
  pheno <- mppData$pheno
  if(is.numeric(trait)){
    trait_id <- colnames(pheno)[trait]
  } else if (is.character(trait)){
    if(!(trait %in% colnames(pheno))){
      message <- paste('trait must be one of:',
                       paste(colnames(pheno), collapse = ", "))
      stop(message)
    } else{
      trait_id <- trait
    }
  }
  
  Q_i <- QTL[Qpos, ]
  d_geno <- mppData$geno.IBD$geno[[Q_i$chr]]
  mk_pos <- which(names(d_geno$map) == Q_i$mk.names)
  
  IBD_proba <- d_geno$prob[, mk_pos, ]
  geno <- c(NA, rep = nrow(IBD_proba))
  for(i in 1:nrow(IBD_proba)){
    geno[i] <- colnames(IBD_proba)[which.max(IBD_proba[i, ])]
  }
  
  # Plot: data process ----
  
  cr_names <- paste(mppData$par.per.cross[, 2], "x", mppData$par.per.cross[, 3])
  names(cr_names) <- mppData$par.per.cross[, 1]
  cross_par_id <- cr_names[mppData$cross.ind]
  
  d_plot <- data.frame(cross = mppData$cross.ind,
                       cross_par_id = cross_par_id,
                       geno = geno,
                       pheno = pheno[, trait_id])
  
  d_plot <- d_plot[!is.na(d_plot$pheno), ]
  
  # Plot: plot ----
  
  p_title <- paste0("Genotype distribution plot - ", trait_id)
  
  p <- ggplot(d_plot, aes(x = geno, y = pheno)) +
  geom_point() +
  geom_smooth(method = "lm", aes(group = 1)) +
  facet_wrap(~ cross_par_id) + ggtitle(p_title)
  
  # summary of N geno per catetories ----
  N_ind_cat <- d_plot |> group_by(cross, cross_par_id, geno) |>
    summarise(N = length(pheno),
              trait_av = mean(pheno), .groups = "drop_last")
  
  # return results ----
  rownames(Q_i) <- NULL
  data = data.frame(Q_i, d_plot)


  return(list(plot = p, data = data, N_ind_cat = N_ind_cat))
  
}


# plot/distribution
Q_diag <- QTLeffect_diagnostics(mppData = mppData, QTL = Q_sel,
                              Qpos = 1,
                              trait = "ULA")

Q_diag$plot

Q_diag$N_ind_cat


# Effect value
Qpos <- 1
par_names <- rownames(QTL_proc$QTL.effects[[1]][[Qpos]])
Qeff <- QTL_proc$QTL.effects[[1]][[Qpos]]$Effect
names(Qeff) <- par_names
Qeff

# % valeur moyenne du trait
trait <- "ULA"
trait_av <- mean(mppData$pheno[, trait], na.rm = TRUE)
(Qeff/trait_av) * 100

# R2
R2 <- QTL_proc$R2$part.adj.R2.diff[Qpos]

# Constrasting individual selection ...
data_QTL <- Q_diag$data

<<<<<<< HEAD
#----












#Demande evaporative SorDrought 2026----


#Ici j"utilise les seuils obtenus par permutation pour détecter les QTLs pour la demande evaporative dans le sous-population BC12-31. Le script utilise la fonction mpp_proc du package mppR pour effectuer l'analyse de QTL et sauvegarder les résultats. L'effet du QTL est converti en pourcentage de la valeur moyenne du trait et le R2 est calculé pour chaque QTL détecté. Le script inclut également une fonction pour visualiser la distribution des génotypes et des phénotypes pour chaque QTL détecté."
#Ce script permet de détecter les QTLs pour la demande evaporative dans le sous-population BC12-31. Il utilise la fonction mpp_proc du package mppR pour effectuer l'analyse de QTL et sauvegarder les résultats.
#ICi l'effet du QTL est converti en pourcentage de la valeur moyenne du trait et le R2 est calculé pour chaque QTL détecté. Le script inclut également une fonction pour visualiser la distribution des génotypes et des phénotypes pour chaque QTL détecté.

# QTL detection ----
load(file = "data/mppData/mppData.RData")

trait <- "angle"

load("results/perm_1000_Angle_Qeff_par.RData")
thr_95 <- unname(perm$q.val)

QTL_proc <- mpp_proc(mppData = mppData, trait= trait, Q.eff = "par", thre.cof = thr_95, thre.QTL = thr_95,
                     output.loc = "./Results/results_Angle_pourcentage")

#Save
save(QTL_proc, file = "./Results/results_Angle_pourcentage/QTL_proc_Angle_perm.RData")

Q_sel <- QTL_proc$QTL

#Qpos est le qtl sur lequel on veut faire le diagnostic, ici le premier QTL de la liste
Qpos <- 1


QTLeffect_diagnostics <- function(mppData, trait = 1, QTL, Qpos = 1){
  
  # process/check arguments ----
  pheno <- mppData$pheno
  if(is.numeric(trait)){
    trait_id <- colnames(pheno)[trait]
  } else if (is.character(trait)){
    if(!(trait %in% colnames(pheno))){
      message <- paste('trait must be one of:',
                       paste(colnames(pheno), collapse = ", "))
      stop(message)
    } else{
      trait_id <- trait
    }
  }
  
  Q_i <- QTL[Qpos, ]
  d_geno <- mppData$geno.IBD$geno[[Q_i$chr]]
  mk_pos <- which(names(d_geno$map) == Q_i$mk.names)
  
  IBD_proba <- d_geno$prob[, mk_pos, ]
  geno <- c(NA, rep = nrow(IBD_proba))
  for(i in 1:nrow(IBD_proba)){
    geno[i] <- colnames(IBD_proba)[which.max(IBD_proba[i, ])]
  }
  
  # Plot: data process ----
  
  cr_names <- paste(mppData$par.per.cross[, 2], "x", mppData$par.per.cross[, 3])
  names(cr_names) <- mppData$par.per.cross[, 1]
  cross_par_id <- cr_names[mppData$cross.ind]
  
  d_plot <- data.frame(cross = mppData$cross.ind,
                       cross_par_id = cross_par_id,
                       geno = geno,
                       pheno = pheno[, trait_id])
  
  d_plot <- d_plot[!is.na(d_plot$pheno), ]
  
  # Plot: plot ----
  
  p_title <- paste0("Genotype distribution plot - ", trait_id)
  
  p <- ggplot(d_plot, aes(x = geno, y = pheno)) +
    geom_point() +
    geom_smooth(method = "lm", aes(group = 1)) +
    facet_wrap(~ cross_par_id) + ggtitle(p_title)
  
  # summary of N geno per catetories ----
  N_ind_cat <- d_plot |> group_by(cross, cross_par_id, geno) |>
    summarise(N = length(pheno),
              trait_av = mean(pheno), .groups = "drop_last")
  
  # return results ----
  rownames(Q_i) <- NULL
  data = data.frame(Q_i, d_plot)
  
  
  return(list(plot = p, data = data, N_ind_cat = N_ind_cat))
  
}

# plot/distribution
Q_diag <- QTLeffect_diagnostics(mppData = mppData, QTL = Q_sel,
                                Qpos = Qpos,
                                trait = trait)


Q_diag$plot

Q_diag$N_ind_cat


# Effect value
par_names <- rownames(QTL_proc$QTL.effects[[1]][[Qpos]])
Qeff <- QTL_proc$QTL.effects[[1]][[Qpos]]$Effect
names(Qeff) <- par_names
Qeff

# % valeur moyenne du trait
#trait <- trait
trait_av <- mean(mppData$pheno[, trait], na.rm = TRUE)
(Qeff/trait_av) * 100

# R2
R2 <- QTL_proc$R2$part.adj.R2.diff[Qpos]

# Constrasting individual selection ...
data_QTL <- Q_diag$data
#Save the data for further analysis
write.csv(data_QTL, file = "./Results/Demande_Evaporative_2026/data_QTL_Genotype_Slope_Qpos1_chr9.csv", row.names = FALSE)



=======
# distribution of QTL effects on individuals

# QTL detection
data("mppData")
sim <- mpp_SIM(mppData = mppData, Q.eff = "par")
QTL <- QTL_select(sim)

# Calculate the QTL effects
Qeff <- QTL_gen_effects(mppData = mppData, QTL = QTL, Q.eff = "par")

Qeff$tab.Qeff

Qeff$Qeff$Q1

# format the effects

# Get the genotype score at the QTL effect

# project the effects given matrix ...
>>>>>>> f87ebf570134c60511671212366e8060e9191058
