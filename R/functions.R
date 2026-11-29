## Helper functions for pedigree BLUP and genomic evaluation.
## Provided with the MSc PRIAM practical "Genetic and Genomic Evaluation"
## (course instructors); used here with the analysis in analysis/02_genetic_genomic_evaluation.Rmd.

## function to construct the relationship matrix from the pedigree
matA_construction <- function(pedigree) {
  
  matA <- matrix(c(0),length(pedigree$animal_ID),length(pedigree$animal_ID),byrow=T)
  
  for (i in 1:length(pedigree$animal_ID)) {
    ## diagonal term A(i,i)
    if (pedigree[i,"sire_ID"]>=pedigree[i,"animal_ID"] || pedigree[i,"dam_ID"]>=pedigree[i,"animal_ID"]){
      cat("Error: sire or dam ID > animal ID :","\n")
      cat("animal_ID=",pedigree[i,"animal_ID"]," / sire_ID=",pedigree[i,"sire_ID"]," / dam_ID=",pedigree[i,"dam_ID"],"\n")
      cat("pedigree file is not sorted form oldest to youngest indiv.", "\n")
      break
    }
    # case where animal has sire or dam (or both) unknown : sire and dam can not be related
    if(pedigree[i,"sire_ID"]==0 || pedigree[i,"dam_ID"]==0) { 
      matA[i,i] <- 1 }
    # case where animal has both sire and dam known
    if (pedigree[i,"sire_ID"]!=0 & pedigree[i,"dam_ID"]!=0) {
      matA[i,i] <- 1 + 0.5*matA[pedigree[i,"sire_ID"],pedigree[i,"dam_ID"]]
    }
    ## off-diagonal terms A(i,j)
    if (i>1){
      for (j in 1:(i-1)) {
        if (pedigree[i,"sire_ID"]!=0 & pedigree[i,"dam_ID"]!=0) {
          matA[i,j] <- 0.5* ( matA[pedigree[i,"sire_ID"],j] + matA[pedigree[i,"dam_ID"],j] )}
        if (pedigree[i,"sire_ID"]!=0 & pedigree[i,"dam_ID"]==0) {
          matA[i,j] <- 0.5* ( matA[pedigree[i,"sire_ID"],j] )}
        if (pedigree[i,"sire_ID"]==0 & pedigree[i,"dam_ID"]!=0) {
          matA[i,j] <- 0.5* ( matA[pedigree[i,"dam_ID"],j] )}
        # off-diagonal term A(j,i) : A is a symetric matrix
        matA[j,i] <- matA[i,j]
      }
    }
  }
  return(matA)
}

getF_fromA <- function(pedigree, matA) {
  inbreeding<-matrix(c(0),length(pedigree$animal_ID),1,byrow=T)
  inbreeding[,1]<-diag(matA)-1
  inbreeding<-as.data.frame(inbreeding)
  return(inbreeding)
}


calculateGeneticValues <- function(TBV_pop, inbreeding) {
  
  nb_rounds <- 0
  noTBV_pop <- TBV_pop[(TBV_pop[,"indic_TBV"]==0),]
  
  while( nrow(noTBV_pop ) > 0 ) { 
    ## will loop until there is no more individuals to evaluate
    
    nb_rounds <- nb_rounds + 1
    
    TBV_peres <- TBV_pop[,c("animal_ID","TBV1","TBV2","indic_TBV")]
    colnames(TBV_peres)<-c("sire_ID","TBV1_pere","TBV2_pere","indic_TBV_pere")
    TBV_meres <- TBV_peres
    colnames(TBV_meres)<-c("dam_ID","TBV1_mere","TBV2_mere","indic_TBV_mere")
    
    
    TBV_pop2 <- merge(x=TBV_pop,y=TBV_peres,by.x="sire_ID",by.y="sire_ID",all.x=TRUE)
    TBV_pop3 <- merge(x=TBV_pop2,y=TBV_meres,by.x="dam_ID",by.y="dam_ID",all.x=TRUE)
    TBV_pop3[, "indic_TBV_pere"][is.na(TBV_pop3[, "indic_TBV_pere"])] <- 0
    TBV_pop3[, "indic_TBV_mere"][is.na(TBV_pop3[, "indic_TBV_mere"])] <- 0
    
    rm(TBV_meres,TBV_peres)
    
    
    for (i in 1:nrow(TBV_pop3)) {
      if((TBV_pop3[i,"indic_TBV"]!=1) & (TBV_pop3[i,"indic_TBV_pere"]==1) & (TBV_pop3[i,"indic_TBV_mere"]==1) ) { # animal sans TBV1 mais avec 2 parents qui ont une TBV1
        # on calcule les variances d alea de meiose
        Fp<-inbreeding[TBV_pop3[i,"sire_ID"],1]
        Fm<-inbreeding[TBV_pop3[i,"dam_ID"],1]
        sigma2_alea <- matrix(c(0),2,2)
        sigma2_alea[1,1] <- sigma2_g[1,1]*(0.5 - 0.25*(Fp+Fm))  # VARIANCE alea de meiose car1
        sigma2_alea[2,2] <- sigma2_g[2,2]*(0.5 - 0.25*(Fp+Fm))  # VARIANCE alea de meiose car2
        sigma2_alea[1,2] <- rho * sqrt(sigma2_alea[1,1] * sigma2_alea[2,2])
        sigma2_alea[2,1] <- sigma2_alea[1,2]   
        #cat("individu ID = ",TBV_pop3[i,"animal_ID"]," matrice de variances-covariances alea meiose :","\n")
        #cat(sigma2_alea[1,1:2],"\n",sigma2_alea[2,1:2],"\n")
        data_alea <- mvrnorm(1, mu, sigma2_alea)
        TBV_pop3[i,"alea1"] <- data_alea[1]
        TBV_pop3[i,"alea2"] <- data_alea[2]
        TBV_pop3[i,"TBV1"] <- 0.5*(TBV_pop3[i,"TBV1_pere"] +  TBV_pop3[i,"TBV1_mere"]) + TBV_pop3[i,"alea1"]
        TBV_pop3[i,"TBV2"] <- 0.5*(TBV_pop3[i,"TBV2_pere"] +  TBV_pop3[i,"TBV2_mere"]) + TBV_pop3[i,"alea2"]
        TBV_pop3[i,"indic_TBV"] <- 1
      }
      if((TBV_pop3[i,"indic_TBV"]!=1) & (TBV_pop3[i,"indic_TBV_pere"]==1) & (TBV_pop3[i,"dam_ID"]==0) ) { # animal sans TBV1 dont le pere a une TBV1 mais la mere est inconnue
        # on calcule les variances d alea de meiose
        Fp<-inbreeding[TBV_pop3[i,"sire_ID"],1]
        #Fm<-inbreeding[TBV_pop3[i,"dam_ID"],1]
        sigma2_alea <- matrix(c(0),2,2)
        sigma2_alea[1,1] <- sigma2_g[1,1]*(0.75 - 0.5*Fp)  # VARIANCE alea de meiose car1
        sigma2_alea[2,2] <- sigma2_g[2,2]*(0.75 - 0.5*Fp)  # VARIANCE alea de meiose car2
        sigma2_alea[1,2] <- rho * sqrt(sigma2_alea[1,1] * sigma2_alea[2,2])
        sigma2_alea[2,1] <- sigma2_alea[1,2]   
        #cat("individu ID = ",TBV_pop3[i,"animal_ID"]," matrice de variances-covariances alea meiose :","\n")
        #cat(sigma2_alea[1,1:2],"\n",sigma2_alea[2,1:2],"\n")
        data_alea <- mvrnorm(1, mu, sigma2_alea)
        TBV_pop3[i,"alea1"] <- data_alea[1]
        TBV_pop3[i,"alea2"] <- data_alea[2]
        ## on tire la TBV du parent inconnu # retire car TBV parent inconnu mis a 0 car variance alea meiose plus fort quand 1 parent inconnu
        #data <- mvrnorm(1, mu, sigma2)
        #TBV_pop3[i,"TBV1_2emePar"] <- data[1]
        #TBV_pop3[i,"TBV2_2emePar"] <- data[2]
        #TBV_pop3[i,"TBV1"] <- 0.5*(TBV_pop3[i,"TBV1_pere"] +  TBV_pop3[i,"TBV1_2emePar"]) + TBV_pop3[i,"alea1"]
        #TBV_pop3[i,"TBV2"] <- 0.5*(TBV_pop3[i,"TBV2_pere"] +  TBV_pop3[i,"TBV2_2emePar"]) + TBV_pop3[i,"alea2"]
        TBV_pop3[i,"TBV1"] <- 0.5*(TBV_pop3[i,"TBV1_pere"]) + TBV_pop3[i,"alea1"]
        TBV_pop3[i,"TBV2"] <- 0.5*(TBV_pop3[i,"TBV2_pere"]) + TBV_pop3[i,"alea2"]
        TBV_pop3[i,"indic_TBV"] <- 1
      }
      if((TBV_pop3[i,"indic_TBV"]!=1) & (TBV_pop3[i,"indic_TBV_mere"]==1) & (TBV_pop3[i,"sire_ID"]==0) ) { # animal sans TBV1 dont la mere a une TBV1 mais le pere est inconnu
        # on calcule les variances d alea de meiose
        #Fp<-inbreeding[TBV_pop3[i,"sire_ID"],1]
        Fm<-inbreeding[TBV_pop3[i,"dam_ID"],1]
        sigma2_alea <- matrix(c(0),2,2)
        sigma2_alea[1,1] <- sigma2_g[1,1]*(0.75 - 0.5*Fm)  # VARIANCE alea de meiose car1
        sigma2_alea[2,2] <- sigma2_g[2,2]*(0.75 - 0.5*Fm)  # VARIANCE alea de meiose car2
        sigma2_alea[1,2] <- rho * sqrt(sigma2_alea[1,1] * sigma2_alea[2,2])
        sigma2_alea[2,1] <- sigma2_alea[1,2]   
        #cat("individu ID = ",TBV_pop3[i,"animal_ID"]," matrice de variances-covariances alea meiose :","\n")
        #cat(sigma2_alea[1,1:2],"\n",sigma2_alea[2,1:2],"\n")
        data_alea <- mvrnorm(1, mu, sigma2_alea)
        TBV_pop3[i,"alea1"] <- data_alea[1]
        TBV_pop3[i,"alea2"] <- data_alea[2]
        ## on tire la TBV du parent inconnu # retire car TBV parent inconnu mis a 0 car variance alea meiose plus fort quand 1 parent inconnu
        #data <- mvrnorm(1, mu, sigma2_g)
        #TBV_pop3[i,"TBV1_2emePar"] <- data[1]
        #TBV_pop3[i,"TBV2_2emePar"] <- data[2]
        #TBV_pop3[i,"TBV1"] <- 0.5*(TBV_pop3[i,"TBV1_mere"] +  TBV_pop3[i,"TBV1_2emePar"]) + TBV_pop3[i,"alea1"]
        #TBV_pop3[i,"TBV2"] <- 0.5*(TBV_pop3[i,"TBV2_mere"] +  TBV_pop3[i,"TBV2_2emePar"]) + TBV_pop3[i,"alea2"]
        TBV_pop3[i,"TBV1"] <- 0.5*(TBV_pop3[i,"TBV1_mere"]) + TBV_pop3[i,"alea1"]
        TBV_pop3[i,"TBV2"] <- 0.5*(TBV_pop3[i,"TBV2_mere"]) + TBV_pop3[i,"alea2"]
        TBV_pop3[i,"indic_TBV"] <- 1
      }
      
    }
    #TBV_pop3[which(TBV_pop3[,"animal_ID"]==89610),]
    
    TBV_pop <- TBV_pop3[,c("animal_ID","sex","generation","sire_ID","dam_ID","TBV1","TBV2","indic_TBV")]
    
    noTBV_pop <- TBV_pop[(TBV_pop[,"indic_TBV"]==0),] # pour savoir s il reste des individus sans TBV1 et sans TBV2
    
  }
  return(list(TBV_pop, noTBV_pop))
}

construct_incidenceMatrixX <- function(perf_herd, effect_herd) {
  matX <- matrix(c(0),nrow(perf_herd),nrow(effect_herd),byrow=T)
  for (i in 1:nrow(perf_herd)) {
    matX[i,perf_herd[i,"num_herd"]]<-1
  }
  return(matX)
}

construct_incidenceMatrixZ <- function(perf_herd, TBV_pop) {
  matZ <- matrix(c(0),nrow(perf_herd),nrow(TBV_pop),byrow=T)
  for (i in 1:nrow(perf_herd)) {
    matZ[i,perf_herd[i,"animal_ID"]]<-1
  }
  return(matZ)
}


construct_incidenceMatrixX_multi <- function(perf_herd, effect_herd) {
  matX_multi <- matrix(c(0),nb_traits*nrow(perf_herd),nb_traits*nrow(effect_herd),byrow=T)
  for (i in 1:nrow(perf_herd)) {
    for (k in 1:nb_traits)  {
      matX_multi[((nb_traits*(i-1))+k), ((nb_traits*(perf_herd[i,"num_herd"]-1))+k) ]<-1
    }
  }
  return(matX_multi)
}

construct_incidenceMatrixZ_multi <- function(perf_herd, TBV_pop) {
  matZ_multi <- matrix(c(0),nb_traits*nrow(perf_herd),nb_traits*nrow(TBV_pop),byrow=T)
  for (i in 1:nrow(perf_herd)) {
    for (k in 1:nb_traits)  {
      matZ_multi[((nb_traits*(i-1))+k), ((nb_traits*(perf_herd[i,"animal_ID"]-1))+k) ]  <-1
    }
  }
  return(matZ_multi)
}

construct_vecY_multi <- function(perf_herd, nb_traits) {
  vecY_multi <- matrix(c(0),nb_traits*nrow(perf_herd),1,byrow=T)
  for (i in 1:nrow(perf_herd)) {
    for (k in 1:nb_traits)  {
      vecY_multi[((nb_traits*(i-1))+k), 1 ]  <- Pheno[i,(k+1)]
    }
  }
  return(vecY_multi)
}

construct_inv_R_multi <- function(sigma2_res,perf_herd) {
  inv_R_multi <- matrix(c(0),nb_traits*nrow(perf_herd),nb_traits*nrow(perf_herd),byrow=T)
  for (i in 1:nrow(perf_herd)) {
    inv_R_multi[ (nb_traits*(i-1)+1):(nb_traits*(i-1)+nb_traits) , (nb_traits*(i-1)+1):(nb_traits*(i-1)+nb_traits) ] <- solve(sigma2_res)
  }
  return(inv_R_multi)
}




########################################

# =========================================================================
# The following function determines the number of the birth generation 
# for each animals based on pedigree file : founders= Generation 1, ...
# =========================================================================

# ------------------------------------------------------------
# Initialization
# ------------------------------------------------------------

determine_generation <- function(pedigree) {

# vector that will contain the birth generation for each animal in the pedigree
generation <- numeric(nrow(pedigree))

# Initialization at NA
generation[] <- NA

for (i in 1:nrow(pedigree)) {
  
  sire <- pedigree$sire_ID[i]
  dam  <- pedigree$dam_ID[i]
  
  # check for each animal if the parents are known in pedigree file
  sire_known <- !is.na(sire) && sire != 0
  dam_known  <- !is.na(dam)  && dam != 0
  
  if (!sire_known && !dam_known) {
    
    # both parents are unknown = animal is a founder = G1
    generation[i] <- 1
    
  } else if (sire_known && dam_known) {
    
    # Both parents are known
    generation[i] <- max(
      generation[pedigree$animal_ID == sire],
      generation[pedigree$animal_ID == dam]
    ) + 1
    
  } else {
    
    # if only 1 parent is known and the other is unknown
    if (sire_known) {
      parent <- sire
    } else {
      parent <- dam
    }
    
    generation[i] <-
      generation[pedigree$animal_ID == parent] + 1
  }
}
 return(generation)
}
# =====================================================


# =========================================================================
# The following function build the Numerator Relationship Matrix A 
# using the pedigree file ordered from youngest to oldest animals and
# applying the tabular method
# =========================================================================

matA_construction_fast <- function(pedigree) {
  
  n <- nrow(pedigree)
  
  # Vérification de l'ordre du pedigree
  if (any(pedigree$sire_ID >= pedigree$animal_ID) ||
      any(pedigree$dam_ID >= pedigree$animal_ID)) {
    
    cat("Error: sire or dam ID > animal ID\n")
    cat("Pedigree file is not sorted from oldest to youngest individuals.\n")
    return(NULL)
  }
  
  # Matrice A
  matA <- matrix(0, nrow = n, ncol = n)
  
  # Boucle uniquement sur les individus
  for (i in seq_len(n)) {
    
    sire <- pedigree$sire_ID[i]
    dam  <- pedigree$dam_ID[i]
    
    # --------------------------------------------------------
    # Diagonale A(i,i)
    # --------------------------------------------------------
    
    if (sire == 0 || dam == 0) {
      
      # Au moins un parent inconnu
      matA[i, i] <- 1
      
    } else {
      
      # Les deux parents sont connus
      matA[i, i] <- 1 + 0.5 * matA[sire, dam]
    }
    
    
    # --------------------------------------------------------
    # Termes hors diagonale
    # --------------------------------------------------------
    
    if (i > 1) {
      
      if (sire != 0 && dam != 0) {
        
        # Deux parents connus
        matA[i, 1:(i-1)] <-
          0.5 * (matA[sire, 1:(i-1)] +
                   matA[dam,  1:(i-1)])
        
      } else if (sire != 0) {
        
        # Père seul connu
        matA[i, 1:(i-1)] <-
          0.5 * matA[sire, 1:(i-1)]
        
      } else if (dam != 0) {
        
        # Mère seule connue
        matA[i, 1:(i-1)] <-
          0.5 * matA[dam, 1:(i-1)]
      }
      
      # Symétrie
      matA[1:(i-1), i] <- matA[i, 1:(i-1)]
    }
  }
  
  return(matA)
}
# =========================================================================



# ===========================================================================
# The following function build the INVERSE ofNumerator Relationship Matrix A 
# using the pedigree file ordered from youngest to oldest animals and 
# a vector containing the inbreednig coefficients of animals, and
# applying Henderson's rules
# =========================================================================

Ainv_construction <- function(pedigree, inbreeding) {
  
  n <- nrow(pedigree)
  
  # Checking
  if (length(inbreeding) != n) {
    stop("inbreeding must have the same number of rows as pedigree")
  }
  
  if (!all(pedigree$animal_ID == seq_len(n))) {
    stop("animal_ID must be equal to row number")
  }
  
  # inverse of Matrix A
  Ainv <- matrix(0, nrow = n, ncol = n)
  
  # ----------------------------------------------------------
  # go over all animals
  # ----------------------------------------------------------
  
  for (i in seq_len(n)) {
    
    sire <- pedigree$sire_ID[i]
    dam  <- pedigree$dam_ID[i]
    
    
    # ========================================================
    # CASE 1 : both parents are unknown
    # ========================================================
    
    if (sire == 0 && dam == 0) {
      
      Ainv[i, i] <- Ainv[i, i] + 1
      
    }
    
    
    # ========================================================
    # CASE 2 : both parents are known
    # ========================================================
    
    else if (sire != 0 && dam != 0) {
      
      # Variance of Mendelian smapling term Mi
      d <- 0.5 -
        0.25 * (inbreeding[sire] + inbreeding[dam])
      
      q <- 1 / d
      
      # Contribution of animal i
      Ainv[i, i] <- Ainv[i, i] + q
      
      # Contributions of parents
      Ainv[sire, sire] <- Ainv[sire, sire] + 0.25 * q
      Ainv[dam,  dam]  <- Ainv[dam,  dam]  + 0.25 * q
      
      # animal-parent Terms
      Ainv[i, sire] <- Ainv[i, sire] - 0.5 * q
      Ainv[sire, i] <- Ainv[sire, i] - 0.5 * q
      
      Ainv[i, dam] <- Ainv[i, dam] - 0.5 * q
      Ainv[dam, i] <- Ainv[dam, i] - 0.5 * q
      
      # parent - parent termsd
      Ainv[sire, dam] <- Ainv[sire, dam] + 0.25 * q
      Ainv[dam, sire] <- Ainv[dam, sire] + 0.25 * q
      
    }
    
    
    # ========================================================
    # CASE 3 : only sire is known
    # ========================================================
    
    else if (sire != 0 && dam == 0) {
      
      d <- 0.75 -
        0.25 * inbreeding[sire]
      
      q <- 1 / d
      
      Ainv[i, i] <- Ainv[i, i] + q
      
      Ainv[sire, sire] <- Ainv[sire, sire] + 0.25 * q
      
      Ainv[i, sire] <- Ainv[i, sire] - 0.5 * q
      Ainv[sire, i] <- Ainv[sire, i] - 0.5 * q
      
    }
    
    
    # ========================================================
    # CASE 4 : only dam is known
    # ========================================================
    
    else if (sire == 0 && dam != 0) {
      
      d <- 0.75 -
        0.25 * inbreeding[dam]
      
      q <- 1 / d
      
      Ainv[i, i] <- Ainv[i, i] + q
      
      Ainv[dam, dam] <- Ainv[dam, dam] + 0.25 * q
      
      Ainv[i, dam] <- Ainv[i, dam] - 0.5 * q
      Ainv[dam, i] <- Ainv[dam, i] - 0.5 * q
      
    }
  }
  
  return(Ainv)
}
## ===============================================================


# ===========================================================================
# Function to convert a plink format into a genotype format
# need a .ped and a .map input files
# pathFile: path where the .ped and .map files are kept
# prefixFile: name of the .ped and .map files
# =========================================================================

ped_to_geno <- function(pathFile, prefixFile) {
  
  ## function to convert a ped file into a genotype
  data.ped <- read.table(paste0(pathFile, prefixFile, ".ped"))
  data.map <- read.table(paste0(pathFile, prefixFile, ".map"))
  
  missing_code <- "0"
  
  nSNP <- nrow(data.map)
  idSNP <- data.map$V2
  
  info <- data.ped[,1:6]
  colnames(info) <- c("FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE")
  
  geno <- as.matrix(data.ped[, -(1:6)])
  a1 <- geno[, seq(1, ncol(geno), by = 2), drop = FALSE]
  a2 <- geno[, seq(2, ncol(geno), by = 2), drop = FALSE]
  
  dosage <- matrix(NA_integer_, nrow = nrow(data.ped), ncol = nSNP, dimnames = list(paste(info$FID, info$IID, sep = "_"), idSNP))
  minor_alleles <- character(nSNP)
  
  for(i in seq_len(nSNP)) {
    x <- a1[,i] ## dim = nb_ind
    y <- a2[,i] 
    alleles <- c(x,y)
    alleles <- alleles[alleles != missing_code]
    counts <- sort(table(alleles)) ## minor allele is first
    if(length(counts) > 2) {
      warning("SNP ", idSNP[i], " has >2 alleles; using the least frequent as 'minor'.")
    } 
    if(length(counts) == 1) { ## if the allele is fixed
      minor <- "0"
    } else {
      minor <- names(counts)[1]
    }
    minor_alleles[i] <- minor
    allele.dosage <- (x == minor) + (y == minor) ## number of minor allele per individual 
    allele.dosage[x == missing_code | y == missing_code] <- NA
    dosage[, i] <- allele.dosage
  }
  
  colnames(dosage) <- paste0(colnames(dosage), "_", minor_alleles)
  
  data <- cbind(info, dosage)
  
  return(data)
}


