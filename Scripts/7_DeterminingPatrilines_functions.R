# ---- Shared clustering helpers -------------------------------------------------
# Fraction of identical alleles between two haplotypes, ignoring markers missing in either.
haplotype_similarity <- function(hap1, hap2) {
  valid <- !is.na(hap1) & !is.na(hap2)
  if (sum(valid) == 0) return(NA)
  sum(hap1[valid] == hap2[valid]) / sum(valid)
}

# Symmetric worker x worker similarity matrix (diagonal NA), rows/cols named by haplotype row name.
haplotype_similarity_matrix <- function(haps) {
  haps <- as.matrix(haps)
  n <- nrow(haps)
  if (all(haps %in% c(0, 1, NA))) {
    # 0/1 haplotypes: same result as the pairwise loop below, computed with matrix products
    V <- !is.na(haps)                 # marker observed
    X <- haps; X[!V] <- 0             # allele 1 (observed)
    Y <- V - X                        # allele 0 (observed)
    n_valid <- tcrossprod(V * 1)
    S <- (tcrossprod(X) + tcrossprod(Y)) / n_valid
    S[n_valid == 0] <- NA
    diag(S) <- NA
    dimnames(S) <- list(rownames(haps), rownames(haps))
    return(S)
  }
  S <- matrix(NA_real_, n, n, dimnames = list(rownames(haps), rownames(haps)))
  if (n > 1) {
    for (a in 1:(n - 1)) {
      for (b in (a + 1):n) {
        S[a, b] <- S[b, a] <- haplotype_similarity(haps[a, ], haps[b, ])
      }
    }
  }
  S
}

# Similarity between every row of A and every row of B (rows x rows); same definition as
# haplotype_similarity, computed with matrix products for 0/1 haplotypes.
haplotype_similarity_cross <- function(A, B) {
  A <- as.matrix(A); B <- as.matrix(B)
  if (all(A %in% c(0, 1, NA)) && all(B %in% c(0, 1, NA))) {
    VA <- !is.na(A); XA <- A; XA[!VA] <- 0; YA <- VA - XA
    VB <- !is.na(B); XB <- B; XB[!VB] <- 0; YB <- VB - XB
    n_valid <- tcrossprod(VA * 1, VB * 1)
    S <- (tcrossprod(XA, XB) + tcrossprod(YA, YB)) / n_valid
    S[n_valid == 0] <- NA
  } else {
    S <- matrix(NA_real_, nrow(A), nrow(B))
    for (j in seq_len(nrow(A))) for (k in seq_len(nrow(B))) S[j, k] <- haplotype_similarity(A[j, ], B[k, ])
  }
  dimnames(S) <- list(rownames(A), rownames(B))
  S
}

# Single-linkage clustering: workers are in the same group when a chain of worker pairs with
# similarity >= threshold connects them (connected components), so every worker is in exactly one
# group and groups that share a link are merged. Returns a list of character vectors.
single_linkage_groups <- function(S, threshold) {
  ids <- rownames(S)
  n <- length(ids)
  if (n == 0) return(list())
  adj <- !is.na(S) & S >= threshold
  comp <- seq_len(n)
  repeat {  # each worker takes the smallest label among itself and its neighbours until stable
    new_comp <- sapply(seq_len(n), function(a) min(comp[c(a, which(adj[a, ]))]))
    if (all(new_comp == comp)) break
    comp <- new_comp
  }
  unname(split(ids, factor(comp, levels = unique(comp))))
}
# ---------------------------------------------------------------------------------

 calc_nPaternity_Accuracy <- function(results, sister_threshold, pedigree, father_haplotypes, father_test_threshold, recon_pedigree,data_type= NULL, haplo_assignment_type= NULL) {
  
  # Extract paternal haplotypes
  results_paternal <- rownames(results)[grep(paste0("_paternal"), rownames(results))]
  results_paternal <- results[results_paternal, , drop = FALSE]
  
  # Create a loop grouping together sisters using pedigree 
  queen_ids <- unique(pedigree$mother)

  # Save worker assignments
  worker_assignments <- data.frame()
  
  # Initialize a data frame to store the results
  nPaternity <- data.frame(queen_id = queen_ids, 
                           num_dpqs_actual = rep(0, length(queen_ids)),
                           num_dpqs_recon_ped = rep(0, length(queen_ids)),
                           num_fathers_actual = rep(0, length(queen_ids)),
                           num_workers_actual = rep(0, length(queen_ids)),
                           num_workers_recon = rep(0, length(queen_ids)),
                           num_workers_clustered = rep(0, length(queen_ids)),  # workers with haplotypes in results (denominator per worker)
                           num_fathers_estimated = rep(0, length(queen_ids)),
                           num_fathers_correct = rep(0, length(queen_ids)),
                           father_accuracy_threshold = father_test_threshold,
                           sister_threshold = sister_threshold,
                           data_type = data_type,
                           haplo_assignment_type = haplo_assignment_type,
                           stringsAsFactors = FALSE)
  
  for (i in 1:length(queen_ids)) {
    queen_id <- queen_ids[i]
    sister_worker_ids <- t(pedigree[pedigree$mother == queen_id, "id"])
    nPaternity$num_workers_actual[i]  <- length(pedigree[pedigree$mother == queen_id, "id"])
    nPaternity$num_dpqs_actual[i] <- length(unique(pedigree$dpc[pedigree$mother == queen_id]))
    #nPaternity$num_dpqs_recon_ped[i] <- length(unique(recon_pedigree$sire[recon_pedigree$dam == queen_id]))
    
    # Check if recon_pedigree is missing, null, or the string "NA"
    if (is.null(recon_pedigree) || (length(recon_pedigree) == 1 && is.na(recon_pedigree))) {
      nPaternity$num_dpqs_recon_ped[i] <- NA
      nPaternity$num_workers_recon[i] <- NA
    } else {
      # It is a dataframe, proceed with filtering
      matches <- recon_pedigree[recon_pedigree$dam == queen_id, ]
      nPaternity$num_dpqs_recon_ped[i] <- length(unique(matches$sire))
      nPaternity$num_workers_recon[i] <- length(unique(matches$id))
    }
    
    # Pull out the results_paternal with the worker IDs
    pattern <- paste0("^(", paste(sister_worker_ids, collapse = "|"), ")_paternal$")
    matching_indices <- grep(pattern, rownames(results_paternal))
    sister_paternal <- results_paternal[matching_indices, , drop = FALSE]
    nPaternity$num_workers_clustered[i] <- nrow(sister_paternal)
  
    
    # Pull out the father IDs for this queen from the pedigree
    father_ids <- t(unique(pedigree[pedigree$mother == queen_id, "father"]))
    
    # Get the actual father haplotypes for this queen
    pattern_fathers <- paste0("^(", paste(father_ids, collapse="|"), ")_paternal$")
    matching_fathers_indices <- grep(pattern_fathers, rownames(father_haplotypes))
    actual_fathers_haplotypes <- father_haplotypes[matching_fathers_indices, , drop = FALSE]
    
    # Ensure column names (alleles) of haplotypes match before comparison
    common_columns <- intersect(colnames(sister_paternal), colnames(actual_fathers_haplotypes))
    
    sister_paternal <- sister_paternal[, common_columns, drop = FALSE]
    actual_fathers_haplotypes <- actual_fathers_haplotypes[, common_columns, drop = FALSE]
    
    # Store the actual number of fathers
    nPaternity$num_fathers_actual[i] <- length(father_ids)
    
    # Create similarity matrix 
    num_worker_haplotypes <- nrow(sister_paternal)
    num_father_haplotypes <- nrow(actual_fathers_haplotypes)
    similarity_matrix <- matrix(0, nrow = num_father_haplotypes, ncol = num_worker_haplotypes)
    rownames(similarity_matrix) <- rownames(actual_fathers_haplotypes)[1:num_father_haplotypes]
    colnames(similarity_matrix) <- rownames(sister_paternal)[1:num_worker_haplotypes]
    
    # Updated calculate_similarity function with NA handling
    calculate_similarity <- function(hap1, hap2) {
      # Remove positions where either haplotype has an NA value
      valid_indices <- !is.na(hap1) & !is.na(hap2)
      
      if (sum(valid_indices) == 0) {
        return(NA)  # Return NA if no valid comparisons can be made
      }
      
      # Calculate similarity only on valid indices
      sum(hap1[valid_indices] == hap2[valid_indices]) / length(hap1[valid_indices])
    }
    
    # Calculate the similarity matrix (fathers x workers; same values as the former pairwise loop)
    similarity_matrix[] <- haplotype_similarity_cross(actual_fathers_haplotypes, sister_paternal)
    
    # Step 1: Assign workers to father groups based on similarity
    father_groups <- list()
    unmatched_workers <- c()
    
    for (k in 1:num_worker_haplotypes) {
      matching_fathers <- c()
      
      for (j in 1:num_father_haplotypes) {
        if (similarity_matrix[j, k] >= father_test_threshold) {
          matching_fathers <- c(matching_fathers, rownames(actual_fathers_haplotypes)[j])
        }
      }
      
      if (length(matching_fathers) > 1) {
        # Several fathers pass the threshold (with true haplotypes, brother drones from the same DPC
        # are >90% similar, which used to stop() here). Take the most similar father; if the top
        # similarity is tied, leave the worker unmatched so that the sister steps below place it.
        sims <- similarity_matrix[matching_fathers, k]
        best <- matching_fathers[sims == max(sims)]
        matching_fathers <- if (length(best) == 1) best else c()
      }
      
      if (length(matching_fathers) == 1) {
        father <- matching_fathers[1]
        if (!father %in% names(father_groups)) {
          father_groups[[father]] <- c()
        }
        father_groups[[father]] <- c(father_groups[[father]], rownames(sister_paternal)[k])
      } else {
        unmatched_workers <- c(unmatched_workers, rownames(sister_paternal)[k])
      }
    }
    
    # Step 2: attach unmatched workers to father groups by single linkage (similarity to any group
    # member >= sister_threshold). Repeat until nothing changes, so attached workers can pull in
    # further workers. Each round attaches the single most similar worker-member pair, so the result
    # does not depend on worker order and a worker linking to several father groups joins the one
    # with its most similar member.
    S <- haplotype_similarity_matrix(sister_paternal)
    repeat {
      if (length(unmatched_workers) == 0 || length(father_groups) == 0) break
      members <- unlist(father_groups, use.names = FALSE)
      member_group <- rep(names(father_groups), lengths(father_groups))
      sub_S <- S[unmatched_workers, members, drop = FALSE]
      if (all(is.na(sub_S)) || max(sub_S, na.rm = TRUE) < sister_threshold) break
      best <- which(!is.na(sub_S) & sub_S == max(sub_S, na.rm = TRUE), arr.ind = TRUE)[1, ]
      worker <- unmatched_workers[best[1]]
      father_groups[[member_group[best[2]]]] <- c(father_groups[[member_group[best[2]]]], worker)
      unmatched_workers <- setdiff(unmatched_workers, worker)
    }
    still_unmatched <- unmatched_workers
    
    # Step 3: cluster the remaining workers among themselves by single linkage (connected
    # components at sister_threshold); workers linked to nobody form their own group.
    new_groups <- single_linkage_groups(S[still_unmatched, still_unmatched, drop = FALSE], sister_threshold)
    if (length(new_groups) > 0) {  # paste0() on an empty vector still returns one name
      names(new_groups) <- paste0("group_", length(father_groups) + seq_along(new_groups))
    }
    
    # Combine father groups and new groups
    father_groups <- c(father_groups, new_groups)

    # Create worker-level assignment table
    for (group_name in names(father_groups)) {
      workers <- father_groups[[group_name]]

      for (worker in workers) {
        worker_id <- sub("_paternal$", "", worker)
        assigned_father_id <- gsub("_paternal$", "", group_name)
        SPpedigree = as.data.frame(SP$pedigree)
        if (is.null(assigned_father_id) | startsWith(assigned_father_id, "group")) {
          assigned_dpq <- NA
        } else {
          assigned_dpq <- SPpedigree$mother[rownames(SPpedigree) == assigned_father_id]
        }
        if (!is.null(recon_pedigree)) {
          recon_dpq <- recon_pedigree$sire[recon_pedigree$id == worker_id]
        } else  {
          recon_dpq <- NA
        }
        
        actual_father <- pedigree$father[pedigree$id == worker_id]
        actual_dpq <- pedigree$dpc[pedigree$id == worker_id]

        worker_assignments <- rbind(
          worker_assignments,
          data.frame(
            queen_id = queen_id,
            worker_id = worker_id,
            actual_father = actual_father,
            actual_dpq = actual_dpq,
            assigned_father = assigned_father_id,
            assigned_dpq = assigned_dpq,
            recon_dpq = recon_dpq,
            stringsAsFactors = FALSE
          )
        )
      }
    }
    
    # Store the number of estimated fathers
    nPaternity$num_fathers_estimated[i] <- length(father_groups)
    
    # Count correct fathers (those that match the actual fathers)
    correct_fathers <- intersect(names(father_groups), rownames(actual_fathers_haplotypes))
    nPaternity$num_fathers_correct[i] <- length(correct_fathers)
  }
  
  return(list(
  nPaternity = nPaternity,
  worker_assignments = worker_assignments
))
 }

run_paternity_tests <- function(results_arg, sister_thresholds, father_test_thresholds, father_haplotypes, pedigree, recon_pedigree, data_type= NULL, haplo_assignment_type= NULL) {
  
  results_list <- list()
  
  for (sister_threshold in sister_thresholds) {
    for (father_test_threshold in father_test_thresholds) {
      
      result_name <- paste0("sis", sister_threshold, "_fat", father_test_threshold)
      print(paste("Running:", result_name))
      
      # Wrap the core logic in tryCatch to prevent crashing
      result <- tryCatch({
        calc_nPaternity_Accuracy(
          results = results_arg,
          sister_threshold = sister_threshold,
          pedigree = pedigree,
          recon_pedigree = recon_pedigree,
          father_haplotypes = father_haplotypes,
          father_test_threshold = father_test_threshold,
          data_type = data_type,
          haplo_assignment_type = haplo_assignment_type
          )
      }, error = function(e) {
        # This code runs only if an error (like 'stop') occurs
        message(paste("!!! Error in", result_name, ":", e$message))
        return(paste("FAILED:", e$message)) # Return a string instead of a dataframe
      })
      
      results_list[[result_name]] <- result
      print(paste("Completed:", result_name))
    }
  }
  
  return(results_list)
}


plot_paternity_number_grid_DRONES <- function(Results) {
  
  # Combine the list of results into one data frame
  df <- dplyr::bind_rows(Results, .id = "threshold_combination")
  
  # Extract thresholds from the list names if not already in the data
  df <- df %>%
    tidyr::separate(threshold_combination, into = c("sis", "fat"), sep = "_") %>%
    dplyr::mutate(
      sister_threshold = as.numeric(gsub("sis", "", sis)),
      father_accuracy_threshold = as.numeric(gsub("fat", "", fat))
    ) %>%
    dplyr::select(-sis, -fat)
  
  # Pivot to long format, excluding num_workers
  df_long <- df %>%
    tidyr::pivot_longer(
      cols = c(num_fathers_actual, num_fathers_estimated),
      names_to = "measure_type",
      values_to = "count"
    ) %>%
    dplyr::mutate(
      measure_type = dplyr::recode(measure_type,
                                   num_fathers_actual = "Actual nPatrilines",
                                   num_fathers_estimated = "Estimated nPatrilines"),
      measure_type = factor(measure_type, levels = c("Actual nPatrilines", "Estimated nPatrilines"))
    )
  
  # Custom labeller function for facets
  custom_labeller <- function(variable, value) {
    if (variable == "sister_threshold") {
      return(paste0("sis_threshold: ", value))
    } else if (variable == "father_accuracy_threshold") {
      return(paste0("drone_threshold: ", value))
    } else {
      return(as.character(value))
    }
  }
  
  # Plot
  plot <- ggplot(df_long, aes(x = as.factor(queen_id), y = count, color = measure_type, shape = measure_type)) +
    geom_point(size = 2.5, position = position_dodge(width = 0.5)) +
    facet_grid(
      rows = vars(father_accuracy_threshold),
      cols = vars(sister_threshold),
      labeller = labeller(
        sister_threshold = function(x) paste0("sis_threshold: ", x),
        father_accuracy_threshold = function(x) paste0("drone_threshold: ", x)
      )
    ) +
    scale_color_manual(name = "Measure Type",
                       values = c("Actual nPatrilines" = "red", "Estimated nPatrilines" = "blue")) +
    scale_shape_manual(name = "Measure Type",
                       values = c("Actual nPatrilines" = 16, "Estimated nPatrilines" = 17)) +
    labs(x = "Colony ID", y = "Number of Patrilines", title = "Estimated vs Actual number of Patrilines") +
    theme_minimal(base_size = 14) +
    theme(
      legend.position = "right",
      axis.text.x = element_text(angle = 0, hjust = 0.5),
      strip.text.x = element_text(size = 12),
      strip.text.y = element_text(size = 12),
      strip.placement = "outside",
      strip.background = element_rect(fill = NA),
      plot.title = element_text(size = 18, face = "bold")
    ) +
    labs(
      subtitle = NULL,
      caption = NULL
    ) 
  
  return(plot)
}

################################################################################
#******* Route 2 Functions *******************************

SisterONLY_calc_nPaternity_Accuracy <- function(results, sister_threshold, pedigree, recon_pedigree, simulated = NULL, data_type= NULL, haplo_assignment_type= NULL) {
  
  # Extract paternal haplotypes (still named '_paternal' in the results)
  results_paternal <- rownames(results)[grep(paste0("_paternal"), rownames(results))]
  results_paternal <- results[results_paternal, , drop = FALSE]
  
  # Create a loop grouping together sisters using pedigree 
  queen_ids <- unique(pedigree$mother)
  
  # Initialize a data frame to store the results
  if(simulated == TRUE){
    nPaternity <- data.frame(queen_id = queen_ids, 
                             num_dpqs_actual = rep(0, length(queen_ids)),
                             num_dpqs_recon_ped = rep(0, length(queen_ids)),
                             num_workers_actual = rep(0, length(queen_ids)),
                             num_workers_recon = rep(0, length(queen_ids)),
                             num_workers_clustered = rep(0, length(queen_ids)),  # workers with haplotypes in results (denominator per worker)
                             num_sister_groups_estimated = rep(0, length(queen_ids)),
                             stringsAsFactors = FALSE,
                             sister_threshold = sister_threshold,
                             actual_number_fathers = rep(0, length(queen_ids)),
                             data_type = data_type,
                             haplo_assignment_type = haplo_assignment_type)
  }
  if(simulated == FALSE){
    nPaternity <- data.frame(queen_id = queen_ids, 
                             num_dpqs_recon_ped = rep(0, length(queen_ids)),
                             num_workers_actual = rep(0, length(queen_ids)),
                             num_workers_recon = rep(0, length(queen_ids)),
                             num_workers_clustered = rep(0, length(queen_ids)),  # workers with haplotypes in results (denominator per worker)
                             num_sister_groups_estimated = rep(0, length(queen_ids)),
                             stringsAsFactors = FALSE,
                             sister_threshold = sister_threshold,
                             data_type = data_type,
                             haplo_assignment_type = haplo_assignment_type)
  }

  worker_assignments <- data.frame()
  
  for (i in 1:length(queen_ids)) {
    print(i)
    queen_id <- queen_ids[i]
    sister_worker_ids <- t(pedigree[pedigree$mother == queen_id, "id"])
    if (simulated == TRUE){
      nPaternity$num_workers_actual[i]  <- length(pedigree[pedigree$mother == queen_id, "id"])    
      } else if (simulated == FALSE){
    nPaternity$num_workers_actual[i]  <- length(sister_worker_ids)
     }
    
    if(simulated == TRUE){
      queen_group <- pedigree[pedigree$mother == queen_id,]
      father_ids <- t(unique(pedigree[pedigree$mother == queen_id, "father"]))
      nPaternity$actual_number_fathers[i] <- length(father_ids)
      nPaternity$num_dpqs_actual[i] <- length(unique(queen_group$dpc))
    }
    
    # Check if recon_pedigree is missing, null, or the string "NA"
    if (is.null(recon_pedigree) || (length(recon_pedigree) == 1 && is.na(recon_pedigree))) {
      nPaternity$num_dpqs_recon_ped[i] <- NA
      nPaternity$num_workers_recon[i] <- NA
    } else {
      # It is a dataframe, proceed with filtering
      matches <- recon_pedigree[recon_pedigree$dam == queen_id, ]
      nPaternity$num_dpqs_recon_ped[i] <- length(unique(matches$sire))
      nPaternity$num_workers_recon[i] <- length(unique(matches$id))
    }
    
    # Pull out the results_paternal with the worker IDs
    pattern <- paste0("^(", paste(sister_worker_ids, collapse = "|"), ")_paternal$")
    matching_indices <- grep(pattern, rownames(results_paternal))
    sister_paternal <- results_paternal[matching_indices, , drop = FALSE]
    nPaternity$num_workers_clustered[i] <- nrow(sister_paternal)
    
    # Ensure we have data to work with
    if (nrow(sister_paternal) == 0) {
      next
    }
    
    # Group workers by single linkage: workers connected by a chain of pairs with similarity
    # >= sister_threshold form one patriline (connected components). Every worker is in exactly one
    # group; workers linked to nobody form their own group.
    S <- haplotype_similarity_matrix(sister_paternal)
    sister_groups <- single_linkage_groups(S, sister_threshold)
    names(sister_groups) <- paste0("group_", seq_along(sister_groups))
    
    if (simulated) {
    # Create worker-level assignment table
    for (group_name in names(sister_groups)) {
      workers <- sister_groups[[group_name]]

      for (worker in workers) {
        worker_id <- sub("_paternal$", "", worker)
        if (simulated == TRUE) {
          SPpedigree = as.data.frame(SP$pedigree)
          actual_father <- SPpedigree$father[rownames(SPpedigree) == worker_id]
          actual_dpq <- SPpedigree$mother[rownames(SPpedigree) == actual_father]
        } else {
          actual_father <- NA
          actual_dpq <- NA
        }

        if (!is.null(recon_pedigree)) {
          recon_dpq <- recon_pedigree$sire[recon_pedigree$id == worker_id]
        } else  {
          recon_dpq <- NA
        }

        worker_assignments <- rbind(
          worker_assignments,
          data.frame(
            queen_id = queen_id,
            worker_id = worker_id,
            sister_group = group_name,
            actual_father = actual_father,
            actual_dpq = actual_dpq,
            recon_dpq = recon_dpq,
            stringsAsFactors = FALSE
          )
        )
      }
    }
    } else {
      worker_assignments <- NA
    }

    # Store the number of estimated sister groups (clusters)
    nPaternity$num_sister_groups_estimated[i] <- length(sister_groups)
  }
  
  return(list(nPaternity = nPaternity, worker_assignments = worker_assignments))
}

run_sister_clustering_tests <- function(results_arg, sister_thresholds, pedigree, recon_pedigree, simulated = NULL, data_type= NULL, haplo_assignment_type= NULL) {
  
  # Initialize a list to store the results
  results_list <- list()
  
  # Loop over each sister_threshold
  for (sister_threshold in sister_thresholds) {
    
    # Create a descriptive name for the result
    result_name <- paste0("sis", sister_threshold)
    
    # Print to ensure the threshold is being passed correctly
    print(paste("Running for sister_threshold:", sister_threshold))
    
    # Run the function for each sister_threshold
    result <- tryCatch({
      SisterONLY_calc_nPaternity_Accuracy(
      results = results_arg,      # Pass the dynamic results argument here
      sister_threshold = sister_threshold,  # sister threshold
      pedigree = pedigree,# Pass the pedigree information
      recon_pedigree = recon_pedigree, #Pass on reconstructed pedigree info
      simulated = simulated,
      data_type= data_type, 
      haplo_assignment_type= haplo_assignment_type
    )
    }, error = function(e) {
      # This code runs only if an error (like 'stop') occurs
      message(paste("!!! Error in", result_name, ":", e$message))
      return(paste("FAILED:", e$message)) # Return a string instead of a dataframe
    })
    # Store the result with the unique name
    results_list[[result_name]] <- result
    
    # Print to confirm each result has been stored
    print(paste("Finished:", result_name))
  }
  
  # Return the list of results
  return(results_list)
}

plot_paternity_number_grid_SISTERONLY <- function(...) {
  result_sets <- list(...)
  
  # Assign meaningful dataset labels
  names(result_sets) <- c("True_Route2", "nGE_Route2", "GE_Route2")
  
  # Combine all into one dataframe
  df <- purrr::imap_dfr(result_sets, function(results_list, dataset_name) {
    dplyr::bind_rows(results_list, .id = "threshold_combination") %>%
      mutate(dataset = dataset_name)
  })
  
  # Process threshold
  df <- df %>%
    tidyr::separate(threshold_combination, into = c("sis"), sep = "_", fill = "right", extra = "drop") %>%
    dplyr::mutate(
      sister_threshold = as.numeric(gsub("sis", "", sis))
    ) %>%
    dplyr::mutate(
      sister_threshold = factor(sister_threshold, levels = sort(unique(sister_threshold), decreasing = TRUE))
    ) %>%
    dplyr::select(-sis)
  
  # Long format
  df_long <- df %>%
    tidyr::pivot_longer(
      cols = c(actual_number_fathers, num_sister_groups_estimated),
      names_to = "measure_type",
      values_to = "count"
    ) %>%
    dplyr::mutate(
      measure_type = dplyr::recode(measure_type,
                                   actual_number_fathers = "Actual nPatrilines",
                                   num_sister_groups_estimated = "Estimated nPatrilines"),
      measure_type = factor(measure_type, levels = c("Actual nPatrilines", "Estimated nPatrilines"))
    )
  
  # Plot
  plot <- ggplot(df_long, aes(x = as.factor(queen_id), y = count, color = measure_type, shape = measure_type)) +
    geom_point(size = 2.5, position = position_dodge(width = 0.5)) +
    facet_grid(
      rows = vars(dataset),
      cols = vars(sister_threshold),
      labeller = labeller(
        sister_threshold = function(x) paste0("sis_threshold: ", x),
        dataset = function(x) paste0(x)
      )
    ) +
    scale_color_manual(name = "Measure Type",
                       values = c("Actual nPatrilines" = "red", "Estimated nPatrilines" = "blue")) +
    scale_shape_manual(name = "Measure Type",
                       values = c("Actual nPatrilines" = 16, "Estimated nPatrilines" = 17)) +
    labs(x = "Colony ID", y = "Number of Patrilines", title = "Estimated vs Actual number of Patrilines") +
    theme_minimal(base_size = 14) +
    theme(
      legend.position = "right",
      axis.text.x = element_text(angle = 0, hjust = 0.5),
      strip.text.x = element_text(size = 12),
      strip.text.y = element_text(size = 12),
      strip.placement = "outside",
      strip.background = element_rect(fill = NA),
      plot.title = element_text(size = 18, face = "bold")
    )
  
  return(plot)
}

# Route 1 step-5 input for one simulated condition on the given phasing pedigree.
#   recPed: the main step-5 objects (Pipeline/5_Haplotype_ParentAssignments.RData, already loaded by the caller)
#   matPed / noPed: Route1_<GE>_SNP<arr>_<phasing> from the extra step-5 files, loaded into their own environment
#                   so nothing in the main step-5 workspace is replaced.
# The reconstructed pedigree is always the main file's; stops if the extra file used a different one.
# Returns list(results = <results_flipped>, recon_pedigree = <Rec_pedigree_<arr>_<GE>_filtered>).
route1_step5_input <- function(GEType, SNPArray, phasing = "recPed") {
  ped_name <- paste0("Rec_pedigree_", SNPArray, "_", GEType, "_filtered")
  r1_name <- paste0("Route1_", GEType, "_SNP", SNPArray)
  recon_pedigree <- get(ped_name, envir = globalenv())
  if (phasing == "recPed") {
    return(list(results = get(r1_name, envir = globalenv())$results_flipped, recon_pedigree = recon_pedigree))
  }
  files <- c(matPed = "Pipeline/5_Haplotype_ParentAssignments_matPed_Route1.RData",
             noPed  = "Pipeline/5_Haplotype_ParentAssignments_noPed.RData")
  if (!phasing %in% names(files)) stop("phasing must be recPed, matPed or noPed, not '", phasing, "'")
  if (!file.exists(files[[phasing]])) stop("Missing ", files[[phasing]], " - run its step-5 script first")
  env_ph <- new.env()
  load(files[[phasing]], envir = env_ph)
  r1_name <- paste0(r1_name, "_", phasing)
  missing_obj <- setdiff(c(r1_name, ped_name), ls(env_ph))
  if (length(missing_obj) > 0) stop(files[[phasing]], " lacks: ", paste(missing_obj, collapse = ", "))
  ped_extra <- get(ped_name, envir = env_ph)
  same_ped <- nrow(recon_pedigree) == nrow(ped_extra) && ncol(recon_pedigree) == ncol(ped_extra) &&
    all(sapply(seq_len(ncol(ped_extra)), function(j) identical(as.character(recon_pedigree[[j]]), as.character(ped_extra[[j]]))))
  if (!same_ped) stop(ped_name, " in ", files[[phasing]], " differs from the main step-5 file")
  results <- get(r1_name, envir = env_ph)$results_flipped
  if (is.null(results)) stop(r1_name, " has no results_flipped")
  list(results = results, recon_pedigree = recon_pedigree)
}

# Route 2 step-5 input for one simulated condition on the given phasing pedigree (added 2026-12-11).
#   matPed: Route2_<GE>_SNP<arr> of the main step 5 (Pipeline/5_Haplotype_ParentAssignments.RData, already loaded)
#   noPed:  Route2_<GE>_SNP<arr>_noPed from Pipeline/5_Haplotype_ParentAssignments_noPed.RData, loaded into its own
#           environment so nothing in the main step-5 workspace is replaced.
# Route 2 uses only the maternal pedigree (Data/worker_pedigree.csv, read by the caller), so there is no pedigree
# to cross-check. Returns the phased_results_flipped matrix.
route2_step5_input <- function(GEType, SNPArray, phasing = "matPed") {
  r2_name <- paste0("Route2_", GEType, "_SNP", SNPArray)
  if (phasing == "matPed") {
    results <- get(r2_name, envir = globalenv())$phased_results_flipped
  } else if (phasing == "noPed") {
    f <- "Pipeline/5_Haplotype_ParentAssignments_noPed.RData"
    if (!file.exists(f)) stop("Missing ", f, " - run 5_Haplotype_ParentAssignments_noPed_simData.R first")
    env_ph <- new.env()
    load(f, envir = env_ph)
    r2_name <- paste0(r2_name, "_noPed")
    if (!exists(r2_name, envir = env_ph, inherits = FALSE)) stop(f, " lacks ", r2_name)
    results <- get(r2_name, envir = env_ph)$phased_results_flipped
  } else {
    stop("Route 2 phasing must be matPed or noPed, not '", phasing, "'")
  }
  if (is.null(results)) stop(r2_name, " has no phased_results_flipped")
  results
}
