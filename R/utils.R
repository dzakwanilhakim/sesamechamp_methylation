library(dplyr)
library(tidyr)
library(stringr)
library(dplyr)

combine_gene_names <- function(..., sep = ";") {
  cols <- list(...)
  
  vapply(seq_along(cols[[1]]), function(i) {
    genes <- unlist(lapply(cols, function(x) {
      if (is.na(x[i])) return(NULL)
      strsplit(x[i], sep, fixed = TRUE)[[1]]
    }))
    
    genes <- unique(genes)
    genes <- genes[genes != ""]
    
    if (length(genes) == 0) NA_character_ else paste(genes, collapse = sep)
  }, character(1))
}



harmonize_types <- function(dfs) {
  all_cols <- Reduce(union, lapply(dfs, names))
  
  dfs <- lapply(dfs, function(df) {
    missing <- setdiff(all_cols, names(df))
    df[missing] <- NA
    df[all_cols]
  })
  
  # find columns with mixed classes
  col_classes <- lapply(all_cols, function(col) {
    unique(unlist(lapply(dfs, function(df) class(df[[col]]))))
  })
  names(col_classes) <- all_cols
  
  mixed_cols <- names(col_classes)[sapply(col_classes, length) > 1]
  
  # coerce mixed columns to character
  dfs <- lapply(dfs, function(df) {
    for (col in mixed_cols) {
      df[[col]] <- as.character(df[[col]])
    }
    df
  })
  
  dfs
}


## REMOVE AFTER COMMA
remove_after_comma <- function(df) {
  df[] <- lapply(df, function(col) {
    if (is.character(col)) {
      sub(",.*", "", col)
    } else {
      col
    }
  })
  return(df)
}

## SPLIT
split_column <- function(df, col, order = 1) {
  # Use [[col]] to access column by name, not literally "col"
  df[[col]] <- sapply(strsplit(df[[col]], "_"), function(x) {
    if (length(x) >= order) x[order] else NA
  })
  return(df)
}

# GIVE NUMBERING FOR DUPLICATED SAMPLE_NAME

numbering_duplicate <- function(df, col) {
  vals <- df[[col]]
  counts <- ave(vals, vals, FUN = seq_along)
  df[[col]] <- ifelse(duplicated(vals) | duplicated(vals, fromLast = TRUE),
                      paste0(vals, "_", counts),
                      vals)
  return(df)
}

# Read JSON

read_json <- function(filename){
  json <- fromJSON(filename)
  json <- as.data.frame(flatten(json))
}

# Extract annotation from JSON
extract_from_annotations <- function(annotation_list, field) {
  sapply(annotation_list, function(x) {
    if (is.null(x)) {
      return(NA)
    } else if (is.data.frame(x) && field %in% colnames(x)) {
      return(x[[field]][1])  # Use first row if multiple rows
    } else {
      return(NA)
    }
  })
}

# Extract nnotation from json to df
add_annotation_fields <- function(metadata_df, annotation_list, fields) {
  for (field in fields) {
    metadata_df[[field]] <- extract_from_annotations(annotation_list, field)
  }
  return(metadata_df)
}

# CBIND FUNCTION
cbind_function <- function(base, reference, key, target){
  cbind_df <- merge(
    base,
    reference[, c(key, target)],
    by = key,
    all.x = TRUE)
  return(cbind_df)
  
}

# Value Counts
value_count <- function(df, cols) {
  result <- list()
  
  for (col in cols) {
    counts <- table(df[[col]], useNA = "ifany")
    result[[col]] <- as.data.frame(counts)
    names(result[[col]]) <- c("Value", "Count")
  }
  
  print(result)
}

set2na <- function(data){
  data[data == "[Not Available]" | 
         data == "[Not Applicable]" |
         data == "[Not Evaluated]" | 
         data == "[Unknown]" |
         data == "Unknown" |
         data == "" |
         data == "'--" |
         data == "[Discrepancy]" |
         data == "not reported" |
         data == "other" |
         data == "MX" |
         data == "NX" |
         data == "TX" |
         data == "RX" |
         data == "GX" |
         data == "Not Reported"|
         data == "ND"|
         data == "NA"]<- NA
  return(data)
}


# cbind all
cbind_by_id <- function(dfbase, dfref, id_col = "ID") {
  
  base_id <- as.character(dfbase[[id_col]])
  ref_id  <- as.character(dfref[[id_col]])
  
  idx <- match(base_id, ref_id)
  
  dfref_aligned <- dfref[idx, setdiff(names(dfref), id_col), drop = FALSE]
  
  bind_cols(dfbase, dfref_aligned)
}


# drop col with NA
drop_cols_na <- function(df, NAcutoff = 0.5) {
  # Check proportion of NA in each column
  na_proportion <- colMeans(is.na(df))
  
  # Keep only columns with NA proportion <= NAcutoff
  df[, na_proportion <= NAcutoff, drop = FALSE]
}


# rbind
rbind_to_reference <- function(df1, df2) {
  # Identify missing columns in df2
  missing_cols <- setdiff(names(df1), names(df2))
  
  # Add missing columns with NA
  for (col in missing_cols) {
    df2[[col]] <- NA
  }
  
  # Drop extra columns in df2 not in df1
  df2 <- df2[, names(df1), drop = FALSE]
  
  # Bind rows
  rbind(df1, df2)
}

remove_nos <- function(df, col)
{
  df[[col]] <- gsub("[,\\.]?\\s*nos$", "", df[[col]], ignore.case = TRUE)
  return(df)
}
# Define the function first
simplify_treatment_category <- function(treatment_vector) {
  case_when(
    grepl("Radiation", treatment_vector, ignore.case = TRUE) ~ "Radiation Therapy",
    grepl("Chemotherapy", treatment_vector, ignore.case = TRUE) ~ "Chemotherapy",
    grepl("Hormone", treatment_vector, ignore.case = TRUE) ~ "Hormone Therapy",
    grepl("Immunotherapy", treatment_vector, ignore.case = TRUE) ~ "Immunotherapy",
    grepl("Targeted Molecular", treatment_vector, ignore.case = TRUE) ~ "Targeted Therapy",
    grepl("Pharmaceutical", treatment_vector, ignore.case = TRUE) ~ "Pharmaceutical Therapy",
    grepl("Antiseizure", treatment_vector, ignore.case = TRUE) ~ "Antiseizure Therapy",
    grepl("Steroid", treatment_vector, ignore.case = TRUE) ~ "Steroid Therapy",
    grepl("Surgery", treatment_vector, ignore.case = TRUE) ~ "Surgery",
    grepl("Brachytherapy", treatment_vector, ignore.case = TRUE) ~ "Radiation Therapy",
    grepl("Radiosensitizing", treatment_vector, ignore.case = TRUE) ~ "Radiation Therapy",
    grepl("Ancillary", treatment_vector, ignore.case = TRUE) ~ "Ancillary Treatment",
    TRUE ~ "Other"
  )
}


one_hot_treatment_by_case <- function(df, case_col = "case_id", treatment_col = "treatments.treatment_type") {
  df %>%
    distinct(!!sym(case_col), !!sym(treatment_col)) %>%  # remove duplicates per case-treatment pair
    mutate(value = 1) %>%
    pivot_wider(
      names_from = !!sym(treatment_col),
      values_from = value,
      values_fill = list(value = 0)
    )
}

rbind_intersect_cols <- function(df1, df2) {
  common_cols <- intersect(names(df1), names(df2))
  rbind(df1[, common_cols, drop = FALSE], df2[, common_cols, drop = FALSE])
}

subset_duplicates <- function(df, col) {
  df %>%
    group_by(across(all_of(col))) %>%
    filter(n() > 1) %>%
    ungroup()
  return(df)
}


count_value <- function(df, threshold = 10) {
  result <- list()
  
  for (colname in names(df)) {
    column <- df[[colname]]
    n_unique <- length(unique(column))
    
    if (n_unique < threshold) {
      count <- table(column, useNA = "ifany")
      pct <- round(100 * count / sum(count), 2)
      result[[colname]] <- data.frame(Value = names(count), Count = as.vector(count), Percent = as.vector(pct))
    }
  }
  
  return(result)
}
library(ggplot2)
library(dplyr)

plot_column_distribution <- function(df) {
  for (colname in names(df)) {
    column <- df[[colname]]
    n_unique <- length(unique(column))
    cat("\nPlotting:", colname, "\n")
    
    if (n_unique < 10) {
      # Bar plot with percentage labels for low variation categorical data
      count_df <- as.data.frame(table(Value = column, useNA = "ifany")) %>%
        mutate(Percent = round(100 * Freq / sum(Freq), 2),
               Label = paste0(Percent, "%"))
      
      p <- ggplot(count_df, aes(x = as.factor(Value), y = Percent, fill = as.factor(Value))) +
        geom_bar(stat = "identity", width = 0.7) +
        geom_text(aes(label = Label), vjust = -0.5) +
        labs(title = paste("Bar Chart of", colname),
             x = colname,
             y = "Percentage") +
        theme_minimal() +
        theme(legend.position = "none",
              axis.text.x = element_text(angle = 60, hjust = 1))
      
    } else {
      # Histogram for numeric data
      if (is.numeric(column)) {
        p <- ggplot(df, aes_string(x = colname)) +
          geom_histogram(bins = 50, fill = "steelblue", color = "white") +
          labs(title = paste("Histogram of", colname),
               x = colname,
               y = "Count") +
          theme_minimal()
      } else {
        next  # Skip non-numeric high cardinality columns
      }
    }
    
    print(p)
  }
}


count_not_na_percent <- function(df) {
  sapply(df, function(col) {
    percent <- sum(!is.na(col)) / length(col) * 100
    round(percent, 2)
  })
}

impute_mode_df <- function(df) {
  mode_impute <- function(x) {
    if (any(is.na(x))) {
      mode_val <- names(sort(table(x), decreasing = TRUE))[1]
      x[is.na(x)] <- mode_val
    }
    return(x)
  }
  
  df[] <- lapply(df, mode_impute)
  return(df)
}

yn_to_yesno <- function(df, col) {
  stopifnot(col %in% names(df))
  
  x <- df[[col]]
  
  x <- ifelse(
    is.na(x), NA,
    ifelse(tolower(x) == "y", "yes",
           ifelse(tolower(x) == "n", "no", x))
  )
  
  df[[col]] <- x
  df
}


fm_to_female_male <- function(df, col) {
  stopifnot(col %in% names(df))
  
  x <- df[[col]]
  
  x <- ifelse(
    is.na(x), NA,
    ifelse(
      tolower(x) %in% c("f", "female"), "female",
      ifelse(tolower(x) %in% c("m", "male"), "male", x)
    )
  )
  
  df[[col]] <- x
  df
}

