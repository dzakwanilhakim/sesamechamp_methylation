# Required libraries
library(minfi)
library(ChAMP)
library(methylumi)
library(wateRmelon)
library(sesame)
library(IlluminaHumanMethylation450kmanifest)
library(IlluminaHumanMethylationEPICmanifest)
library(IlluminaHumanMethylationEPICv2manifest)
library(impute)

# 1. --- Function to read and preprocess a dataset ---

'
1) Read IDAT to beta matrox
2) Extract detP
3) Extract beadcount

'
process_array <- function(idat_path) {
  print("Reading sheet...")
  targets <- read.metharray.sheet(idat_path)
  
  print("RGSet Processing...")
  rgSet <- read.metharray.exp(targets = targets, extended = TRUE, force = TRUE)
  
  print("Detection P...")
  detP <- detectionP(rgSet)
  
  print("Preprocess Illumina...")
  mSet <- preprocessIllumina(rgSet)
  
  print("Get Beta matrix...")
  beta <- getBeta(mSet)
  
  print("Bead count...")
  bead <- beadcount(rgSet)
  #colnames(bead) <- substr(colnames(bead), 2, nchar(colnames(bead)))
  #colnames(bead) <- gsub("\\.", "-", colnames(bead))
  colnames(bead) <- colnames(beta)
  bead <- as.matrix(bead)
  
  #print("Sorting rownames and colnames:")
  #beta <- beta[sort(rownames(beta)), sort(colnames(beta))]
  #detP <- detP[sort(rownames(detP)), sort(colnames(detP))]
  #bead <- bead[sort(rownames(bead)), sort(colnames(bead))]
  
  # Fix here
  rows_match <- identical(rownames(beta), rownames(detP)) && identical(rownames(beta), rownames(bead))
  cols_match <- identical(colnames(beta), colnames(detP)) && identical(colnames(beta), colnames(bead))
  cat("Row match:", rows_match, "\nCol match:", cols_match, "\n")
  
  return(list(beta = beta, detP = detP, bead = bead))
}

# 2. Champ Filtering

'
1) probe level filtering
  - probe if det P > 0.01
  - noCG
  - SNP 
  - Multihit 
  - X, Y 
  - probe if beadcount < 3 5% accross all sample
  - probe if NA > 0.01
  
2) sample level filtering
  - sample if NA > 0.1
'

process_filter <- function(myimport, pd, probethreshold = 0.01, samplethreshold = 0.1){
  if (identical(pd$Sample_Name, colnames(myimport$beta))){
    filtered <- champ.filter(beta=myimport$beta,
                             M=NULL,
                             pd=pd,
                             intensity=NULL,
                             Meth=NULL,
                             UnMeth=NULL,
                             detP=myimport$detP,
                             beadcount=myimport$bead,
                             autoimpute=FALSE,
                             filterDetP=TRUE,
                             ProbeCutoff= probethreshold,
                             SampleCutoff=samplethreshold,
                             detPcut=0.01,
                             filterBeads=TRUE,
                             beadCutoff=0.05,
                             filterNoCG = TRUE,
                             filterSNPs = TRUE,
                             population = NULL,
                             filterMultiHit = TRUE,
                             filterXY = TRUE,
                             fixOutlier = TRUE,
                             arraytype = "450K")
  } else { 
    stop("Not identical between sample name and beta matrix column")
  }
  return(filtered)
}

process_handleNA <- function(beta,pd, probethreshold = 0.01, samplethreshold = 0.1){
    nahandled <- champ.impute(beta=beta,
                              pd=pd,
                              method="Combine",
                              k=5,
                              ProbeCutoff=probethreshold,
                              SampleCutoff=samplethreshold)
  return(nahandled)
}


# 3. SESAME PIPELINE

## 1. READ
sesame_read <- function(dataDir){
  ssets <- lapply(
    searchIDATprefixes(dataDir),
    readIDATpair)
}

## 2. RENAME

rename_ssets <- function(ssets, pd, key = "Key.Sample", target = "Sample_Name") {
  original_names <- names(ssets)
  matched_indices <- match(original_names, pd[[key]])
  
  # Replace matched names
  new_names <- original_names
  new_names[!is.na(matched_indices)] <- pd[[target]][matched_indices[!is.na(matched_indices)]]
  
  names(ssets) <- new_names
  return(ssets)
}

## 3. Remove Probe

# Function to filter rows based on reference (vector of row names)
row_filter_ssets <- function(df, ref) {
  df <- df[df$Probe_ID %in% ref,]
  return(df)
}

## 4. False Count
check_false_counts <- function(ssets) {
  # Get counts of FALSE in each list element
  false_counts <- sapply(ssets, function(sset) sum(!sset$mask, na.rm = TRUE))
  
  # Total number of elements (e.g., total rows or mask values) in each
  total_counts <- sapply(ssets, function(sset) sum(!is.na(sset$mask)))
  
  # Calculate percentages
  false_percent <- round(false_counts / total_counts * 100, 1)  # Rounded to 1 decimal place
  
  # Combine into a data frame
  result_df <- data.frame(
    Sample = names(ssets),
    Passed_Probe_Count = false_counts,
    Total = total_counts,
    Percent_Passed_QC = paste0(false_percent, "%"),
    stringsAsFactors = FALSE
  )
  
  # Print summary
  if (length(unique(false_counts)) == 1) {
    cat("All lists have the same FALSE count:", false_counts[1], "\n")
  } else {
    cat("FALSE counts vary among lists.\n")
    print(result_df)
  }
  
  return(result_df)
}


## 4. pOOBAH
pOOBAH_ssets <- function(sdf, pval = 0.01){
  sset_poobah <- pOOBAH(sdf = sdf,
                        pval.threshold = pval)
}

## 5. Betas List to df
betas_list_to_df <- function(betas_list) {
  # Combine into a matrix (each list element is a column)
  beta_df <- do.call(cbind, betas_list)
  
  # Convert to data.frame
  beta_df <- as.data.frame(beta_df)
  
  # Set CpG IDs as rownames
  rownames(beta_df) <- names(betas_list[[1]])
  
  return(beta_df)
}


## 6. Probe & Sample Filter
NA_filter <- function(df, samplecutoff = 0.1, probecutoff = 0.01) {
  # Sample Filter
  sample_na_prop <- colMeans(is.na(df))
  samples_to_drop <- names(sample_na_prop[sample_na_prop > samplecutoff])
  
  if (length(samples_to_drop) > 0) {
    message(length(samples_to_drop), " sample(s) have NA proportion > ", samplecutoff, ". These samples will be dropped:")
    print(samples_to_drop)
    df <- df[, !(colnames(df) %in% samples_to_drop)]
  } else {
    message("No samples exceeded the NA proportion cutoff.")
  }
  
  # Probe Filter
  probe_na_prop <- rowMeans(is.na(df))
  probes_to_drop <- rownames(df)[probe_na_prop > probecutoff]
  
  if (length(probes_to_drop) > 0) {
    message(length(probes_to_drop), " probe(s) have NA proportion > ", probecutoff, ". These probes will be dropped:")
    print(probes_to_drop)
    df <- df[!(rownames(df) %in% probes_to_drop), ]
  } else {
    message("No probes exceeded the NA proportion cutoff.")
  }
  
  return(df)
}
