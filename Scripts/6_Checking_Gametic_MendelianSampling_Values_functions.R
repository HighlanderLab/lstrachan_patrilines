
Plotting_Gametic_R1 <- function(df, phased_type, plotting_styles) {
  # 1. Validation
  valid_phases <- c("True", "Phased_NoGE_2k", "Phased_WithGE_2k", 
                    "Phased_NoGE_50k", "Phased_WithGE_50k", "Real")
  if (!all(phased_type %in% valid_phases)) stop("Invalid phased_type.")
  
  # 2. Define scales with text wrapping (\n) to prevent cutoff
  color_scale <- scale_color_manual(name = "Assigned parent\nhaplotype",
                                    values = c("Maternal" = "blue", "Paternal" = "red"))
  
  fill_scale <- scale_fill_manual(name = "Assigned parent\nhaplotype",
                                  values = c("Maternal" = "blue", "Paternal" = "red"))
  
  # 3. Generate individual plots
  plots <- list()
  for (phase in phased_type) {
    phase_plots <- list()
    curr_df <- df[df$Phasing == phase, ]
    m_mean <- mean(curr_df$Maternal_Mendelian, na.rm = TRUE)
    s_df <- sd(curr_df$Maternal_Mendelian, na.rm = TRUE)
    p_mean <- mean(curr_df$Dpc_Mendelian, na.rm = TRUE)
    p_sd <- sd(curr_df$Dpc_Mendelian, na.rm = TRUE)
    
    for (style in plotting_styles) {
      if (style == "histogram") {
        p <- ggplot(curr_df, aes(x = Maternal_Mendelian, fill = "Maternal")) +
          geom_histogram(aes(y = after_stat(count)), bins = 50, alpha = 0.7, position = 'identity') +
          geom_histogram(aes(x = Dpc_Mendelian, y = after_stat(count), fill = "Paternal"), 
                         bins = 50, alpha = 0.7, position = 'identity') +
          labs(title = paste(phase), x = "Mendelian sampling (mean deviation from parent average)", y = "Count") +
          theme_minimal() +
          theme(plot.title = element_text(size = 20),
                axis.title = element_text(size = 16),
                legend.position = "none") +
          fill_scale
      } else if (style == "density") {
        p <- ggplot(curr_df, aes(x = Maternal_Mendelian, color = "Maternal")) +
          geom_density(aes(y = after_stat(scaled)), alpha = 0.7) +
          geom_density(aes(x = Dpc_Mendelian, y = after_stat(scaled), color = "Paternal"), alpha = 0.7) +
          geom_vline(xintercept = m_mean, color = "blue", linetype = "dashed") +
          annotate("rect", xmin = m_mean - s_df, xmax = m_mean + s_df, ymin = -Inf, ymax = Inf, fill = "blue", alpha = 0.1) +
          geom_vline(xintercept = p_mean, color = "red", linetype = "dashed") +
          labs(title = paste(phase), x = "Mendelian sampling (mean deviation from parent average)", y = "Density") +
          theme_minimal() +
          theme(plot.title = element_text(size = 20),
                axis.title = element_text(size = 16),
                legend.position = "none") +
          color_scale
      }
      phase_plots[[style]] <- p
    }
    plots[[phase]] <- do.call(cowplot::plot_grid, c(phase_plots, list(nrow = 1)))
  }
  
  # 4. Grid Logic
  num_rows <- if (length(phased_type) > 3) 2 else 1
  combined_plots <- do.call(cowplot::plot_grid, c(plots, list(nrow = num_rows)))
  
  # 5. Extract Legend with extra padding
  example_plot <- ggplot(df[df$Phasing == phased_type[1], ], aes(x = Maternal_Mendelian, fill = "Maternal")) +
    geom_histogram(alpha = 0.7) +
    geom_histogram(aes(x = Dpc_Mendelian, fill = "Paternal"), alpha = 0.7) +
    fill_scale + 
    theme_minimal() +
    theme(legend.position = "right",
          legend.title = element_text(size = 16),
          legend.text = element_text(size = 14),
          # Add margin to the right of the legend so it doesn't touch the edge
          legend.margin = margin(0, 20, 0, 0)) 
  
  legend <- cowplot::get_legend(example_plot)
  
  # Combine with more room for the legend (0.85 / 0.15)
  final_output <- cowplot::plot_grid(
    combined_plots,
    legend,
    ncol = 2,
    rel_widths = c(0.85, 0.15)
  )
  
  return(final_output)
}

Plotting_Gametic_R2 <- function(df, phased_type, plotting_styles) {
  # 1. Validation
  valid_phases <- c("True", "Phased_NoGE_2k", "Phased_WithGE_2k", 
                    "Phased_NoGE_50k", "Phased_WithGE_50k", "Real")
  if (!all(phased_type %in% valid_phases)) stop("Invalid phased_type.")
  
  # 2. Define scales with text wrapping (\n) to prevent cutoff
  color_scale <- scale_color_manual(name = "Assigned parent\nhaplotype",
                                    values = c("Maternal" = "blue"))
  
  fill_scale <- scale_fill_manual(name = "Assigned parent\nhaplotype",
                                  values = c("Maternal" = "blue"))
  
  # 3. Generate individual plots
  plots <- list()
  for (phase in phased_type) {
    phase_plots <- list()
    curr_df <- df[df$Phasing == phase, ]
    m_mean <- mean(curr_df$Maternal_Mendelian, na.rm = TRUE)
    
    for (style in plotting_styles) {
      if (style == "histogram") {
        p <- ggplot(curr_df, aes(x = Maternal_Mendelian, fill = "Maternal")) +
          geom_histogram(aes(y = after_stat(count)), bins = 50, alpha = 0.7, position = 'identity') +
          labs(title = paste(phase), x = "Mendelian sampling (mean deviation from parent average)", y = "Count") +
          theme_minimal() +
          theme(plot.title = element_text(size = 20),
                axis.title = element_text(size = 16),
                legend.position = "none") +
          fill_scale
      } else if (style == "density") {
        p <- ggplot(curr_df, aes(x = Maternal_Mendelian, color = "Maternal")) +
          geom_density(aes(y = after_stat(scaled)), alpha = 0.7) +
          geom_vline(xintercept = m_mean, color = "blue", linetype = "dashed") +
          labs(title = paste(phase), x = "Mendelian sampling (mean deviation from parent average)", y = "Density") +
          theme_minimal() +
          theme(plot.title = element_text(size = 20),
                axis.title = element_text(size = 16),
                legend.position = "none") +
          color_scale
      }
      phase_plots[[style]] <- p
    }
    plots[[phase]] <- do.call(cowplot::plot_grid, c(phase_plots, list(nrow = 1)))
  }
  
  # 4. Grid Logic
  num_rows <- if (length(phased_type) > 3) 2 else 1
  combined_plots <- do.call(cowplot::plot_grid, c(plots, list(nrow = num_rows)))
  
  # 5. Extract Legend with extra padding
  example_plot <- ggplot(df[df$Phasing == phased_type[1], ], aes(x = Maternal_Mendelian, fill = "Maternal")) +
    geom_histogram(alpha = 0.7) +
    fill_scale + 
    theme_minimal() +
    theme(legend.position = "right",
          legend.title = element_text(size = 16),
          legend.text = element_text(size = 14),
          # Add margin to the right of the legend so it doesn't touch the edge
          legend.margin = margin(0, 20, 0, 0)) 
  
  legend <- cowplot::get_legend(example_plot)
  
  # Combine with more room for the legend (0.85 / 0.15)
  final_output <- cowplot::plot_grid(
    combined_plots,
    legend,
    ncol = 2,
    rel_widths = c(0.85, 0.15)
  )
  
  return(final_output)
}

# Per-worker summary of an assigned haplotype against one parent, with d = offspring allele - mean of
# the parent's two alleles (0, +-0.5 or +-1 at each marker).
#   MS            = mean(d), the signed Mendelian sampling deviation of the haplotype from the parent average
#                   (back to the signed mean on 2026-12-15, user decision; from 2026-11-20 to 2026-12-15 this was
#                   MAD = mean(|d|)). Note: the signed mean is ~0 for a correct AND for a swapped haplotype, so
#                   assignment errors show up in the counts below, not in MS. MAD can be rebuilt exactly from the
#                   counts: MAD = 0.5 * (1 - n_hom / n_markers) + n_opposing / n_markers.
#   n_markers     = markers compared
#   n_hom         = markers where the parent is homozygous (the only markers that can reveal an error)
#   n_opposing    = of those, markers where the haplotype carries the other allele (|d| = 1): wrong
#                   parent-of-origin assignment, phasing/genotyping/imputation error or wrong parent
#   opposing_rate = n_opposing / n_hom (~0 when correct; does not depend on the parent's heterozygosity)
# Keep the counts so rates can be pooled across workers/reps by summing counts.
deviation_summary <- function(offspring_hap, parent_hap1, parent_hap2) {
  h <- as.numeric(offspring_hap)
  d <- h - 0.5 * (parent_hap1 + parent_hap2)
  hom <- parent_hap1 == parent_hap2
  n_hom <- sum(hom)
  n_opposing <- sum(hom & h != parent_hap1)
  c(MS = mean(d), n_markers = length(d), n_hom = n_hom, n_opposing = n_opposing,
    opposing_rate = n_opposing / n_hom)
}

calculate_gametic_relatedness_R1 <- function(sorted_offspring_haplotypes, all_haplotypes, pedigree) {
  # Initialize an empty data frame to store results
  gametic_results <- data.frame(
    Offspring_ID = character(),
    Mother_ID = character(),
    DPC_ID = character(),
    Maternal_Mendelian = numeric(),
    Dpc_Mendelian = numeric(),
    Maternal_n_markers = numeric(),
    Maternal_n_hom = numeric(),
    Maternal_n_opposing = numeric(),
    Maternal_opposing_rate = numeric(),
    Dpc_n_markers = numeric(),
    Dpc_n_hom = numeric(),
    Dpc_n_opposing = numeric(),
    Dpc_opposing_rate = numeric(),
    stringsAsFactors = FALSE
  )
  
  cols <- colnames(sorted_offspring_haplotypes)
  all_haplotypes_cols <- all_haplotypes[, cols, drop = FALSE]
  
  # Loop through each offspring in the pedigree file
  for (i in 1:nrow(pedigree)) {
    print(i)
    offspring_id <- pedigree$id[i]
    mother_id <- pedigree$mother[i]
    dpc_id <- pedigree$dpc[i]
    
    
    #pull out the offspring maternal and paternal genotypes 
    offspring_maternal <- rownames(sorted_offspring_haplotypes)[grep(paste0("^", offspring_id, "_maternal"), rownames(sorted_offspring_haplotypes))]
    offspring_maternal <- sorted_offspring_haplotypes[offspring_maternal, , drop = FALSE]
    
    offspring_paternal <- rownames(sorted_offspring_haplotypes)[grep(paste0("^", offspring_id, "_paternal"), rownames(sorted_offspring_haplotypes))]
    offspring_paternal <- sorted_offspring_haplotypes[offspring_paternal, , drop = FALSE]
    
    # Separate parents into Haplotype 1 and Haplotype 2
    mother_row <- rownames(all_haplotypes_cols)[sapply(rownames(all_haplotypes_cols), function(x) strsplit(x,'_')[[1]][1]) %in% mother_id]
    mother_haplotypes_i <- all_haplotypes_cols[mother_row,]
    Maternal_Hap1 <- as.numeric(mother_haplotypes_i[1,])
    Maternal_Hap2 <- as.numeric(mother_haplotypes_i[2,])
    
    dpc_row <- rownames(all_haplotypes_cols)[sapply(rownames(all_haplotypes_cols), function(x) strsplit(x,'_')[[1]][1]) %in% dpc_id]
    dpc_haplotypes_i <- all_haplotypes_cols[dpc_row,]
    Dpc_Hap1 <- as.numeric(dpc_haplotypes_i[1,])
    Dpc_Hap2 <- as.numeric(dpc_haplotypes_i[2,])
    
    # Deviation of each assigned haplotype from its parent's average (see deviation_summary)
    mat <- deviation_summary(offspring_maternal, Maternal_Hap1, Maternal_Hap2)
    pat <- deviation_summary(offspring_paternal, Dpc_Hap1, Dpc_Hap2)
    
    # Add the values to the results data frame (*_Mendelian = signed MS)
    gametic_results <- rbind(gametic_results, data.frame(
      Offspring_ID = offspring_id,
      Mother_ID = mother_id,
      DPC_ID = dpc_id,
      Maternal_Mendelian = mat[["MS"]],
      Dpc_Mendelian = pat[["MS"]],
      Maternal_n_markers = mat[["n_markers"]],
      Maternal_n_hom = mat[["n_hom"]],
      Maternal_n_opposing = mat[["n_opposing"]],
      Maternal_opposing_rate = mat[["opposing_rate"]],
      Dpc_n_markers = pat[["n_markers"]],
      Dpc_n_hom = pat[["n_hom"]],
      Dpc_n_opposing = pat[["n_opposing"]],
      Dpc_opposing_rate = pat[["opposing_rate"]],
      stringsAsFactors = FALSE
    ))
  }
  
  return(gametic_results)
}

calculate_gametic_relatedness_R2 <- function(sorted_offspring_haplotypes, all_haplotypes, pedigree) {
  # Initialize an empty data frame to store results
  gametic_results <- data.frame(
    Offspring_ID = character(),
    Mother_ID = character(),
    Maternal_Mendelian = numeric(),
    Maternal_n_markers = numeric(),
    Maternal_n_hom = numeric(),
    Maternal_n_opposing = numeric(),
    Maternal_opposing_rate = numeric(),
    stringsAsFactors = FALSE
  )
  
  cols <- colnames(sorted_offspring_haplotypes)
  all_haplotypes_cols <- all_haplotypes[, cols, drop = FALSE]
  
  # Loop through each offspring in the pedigree file
  for (i in 1:nrow(pedigree)) {
    print(i)
    offspring_id <- pedigree$id[i]
    mother_id <- pedigree$mother[i]
    
    #pull out the offspring maternal and paternal genotypes 
    offspring_maternal <- rownames(sorted_offspring_haplotypes)[grep(paste0("^", offspring_id, "_maternal"), rownames(sorted_offspring_haplotypes))]
    offspring_maternal <- sorted_offspring_haplotypes[offspring_maternal, , drop = FALSE]
    
    offspring_paternal <- rownames(sorted_offspring_haplotypes)[grep(paste0("^", offspring_id, "_paternal"), rownames(sorted_offspring_haplotypes))]
    offspring_paternal <- sorted_offspring_haplotypes[offspring_paternal, , drop = FALSE]
    
    # Separate parents into Haplotype 1 and Haplotype 2
    mother_row <- rownames(all_haplotypes_cols)[sapply(rownames(all_haplotypes_cols), function(x) strsplit(x,'_')[[1]][1]) %in% mother_id]
    mother_haplotypes_i <- all_haplotypes_cols[mother_row,]
    Maternal_Hap1 <- as.numeric(mother_haplotypes_i[1,])
    Maternal_Hap2 <- as.numeric(mother_haplotypes_i[2,])
    
    # Deviation of the assigned maternal haplotype from the mother's average (see deviation_summary)
    mat <- deviation_summary(offspring_maternal, Maternal_Hap1, Maternal_Hap2)
    
    # Add the values to the results data frame (Maternal_Mendelian = signed MS)
    gametic_results <- rbind(gametic_results, data.frame(
      Offspring_ID = offspring_id,
      Mother_ID = mother_id,
      Maternal_Mendelian = mat[["MS"]],
      Maternal_n_markers = mat[["n_markers"]],
      Maternal_n_hom = mat[["n_hom"]],
      Maternal_n_opposing = mat[["n_opposing"]],
      Maternal_opposing_rate = mat[["opposing_rate"]],
      stringsAsFactors = FALSE
    ))
  }
  
  return(gametic_results)
}