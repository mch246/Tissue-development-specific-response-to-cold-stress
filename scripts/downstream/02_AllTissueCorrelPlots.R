
library(gridExtra)
library(dplyr)
library(ggplot2)
library(tidyr)
library(stringr)  
library(tibble)

AdultContrasts_pval_LFC<-read.csv('AdultContrastsSTAR_pval_LFC.csv')
rownames(AdultContrasts_pval_LFC)<-AdultContrasts_pval_LFC$X
AdultContrasts_pval_LFC$X<-NULL


LarvContrasts_pval_LFC<-read.csv('LarvContrastsSTAR_pval_LFC.csv')
rownames(LarvContrasts_pval_LFC)<-LarvContrasts_pval_LFC$X
LarvContrasts_pval_LFC$X<-NULL

merged_contrasts_pval_LFC <- merge(LarvContrasts_pval_LFC, AdultContrasts_pval_LFC, 
                                   by = "row.names", all = TRUE)

# Set the row names (merge creates a "Row.names" column)
rownames(merged_contrasts_pval_LFC) <- merged_contrasts_pval_LFC$Row.names
merged_contrasts_pval_LFC$Row.names <- NULL

#make pval and LFC temperature comparisons match in number order and make all v lowercase
colnames(merged_contrasts_pval_LFC) <- colnames(merged_contrasts_pval_LFC) %>%
  gsub("7V21LFC", "7v21LFC", .) %>%
  gsub("0V21LFC", "0v21LFC", .) %>%
  gsub("21AV21LFC", "21Av21LFC", .) %>%
  gsub("21Av0LFC", "0v21ALFC", .)

#View(merged_contrasts_pval_LFC)

#Now just select columns that contain gt in column names which will select all larval and adult related data
#all_gut_pval_LFC<-merged_contrasts_pval_LFC[,grepl ("gt", names(merged_contrasts_pval_LFC))]


#make long format
merged_contrasts_pval_LFC_long <- merged_contrasts_pval_LFC %>%
  rownames_to_column("gene") %>%
  pivot_longer(
    cols = -gene,
    names_to = "column",
    values_to = "value"
  ) %>%
  mutate(source = case_when(
      str_detect(column, "^lgt") ~ "larval gut",
      str_detect(column, "^gt") ~ "adult gut",
      str_detect(column, "^ot") ~ "adult ovary",
      str_detect(column, "^bt") ~ "adult brain"),
    metric = ifelse(str_detect(column, "LFC"), "LFC", "pval"),
    temperature = str_remove(column, "^lgt|^gt|ot|bt") %>% str_remove("LFC$")
  ) %>%
  dplyr::select(-column) %>%
  pivot_wider(
    names_from = metric,
    values_from = value
  ) %>%
  dplyr::select(gene, pval, LFC, temperature, source)

##create new df with only genes where BOTH larval and adults have data (so removes genes with NA from either source...ie if 1 has it and the other does not that both adult and larval lose that gene
#all_gut_pval_LFC_long_SHARED <- all_gut_pval_LFC_long %>%
 # group_by(gene, temperature) %>%
  #filter(n() == 2 & all(!is.na(pval)) & all(!is.na(LFC))) %>%
  #ungroup()

#all_gut_LFC_long_SHARED<- subset(all_gut_pval_LFC_long_SHARED, select = -pval)
#all_gut_pval_long_SHARED<- subset(all_gut_pval_LFC_long_SHARED, select = -LFC)

merged_contrasts_LFC_long<- subset(merged_contrasts_pval_LFC_long, select = -pval)
merged_contrasts_pval_long<- subset(merged_contrasts_pval_LFC_long, select = -LFC)


lfc_wide <- merged_contrasts_LFC_long %>%
  pivot_wider(names_from = source, values_from = LFC) 

pval_wide <- merged_contrasts_pval_long %>%
  pivot_wider(names_from = source, values_from = pval) 


# Reshape to long format for comparison
lfc_long <- lfc_wide %>%
  pivot_longer(
    cols = c("larval gut", "adult ovary", "adult brain"),
    names_to = "tissue",
    values_to = "lfc"
  )

# Apply quadrant logic relative to adult gut
lfc_long <- lfc_long %>%
  mutate(
    Quadrant = case_when(
      lfc > 0 & `adult gut` > 0 ~ "Q1 (+,+)",
      lfc < 0 & `adult gut` > 0 ~ "Q2 (-,+)",
      lfc < 0 & `adult gut` < 0 ~ "Q3 (-,-)",
      lfc > 0 & `adult gut` < 0 ~ "Q4 (+,-)",
      TRUE ~ "Other"
    )
  )



# Join LFC and p-value data
lfc_wide <- lfc_wide %>%
  left_join(pval_wide, by = c("gene", "temperature"), suffix = c("", "_pval"))

# Define a helper function
assign_significance <- function(gut_pval, tissue_pval, tissue_name) {
  gut_sig <- !is.na(gut_pval) && gut_pval < 0.05
  tissue_sig <- !is.na(tissue_pval) && tissue_pval < 0.05
  
  if (gut_sig && tissue_sig) {
    return("both")
  } else if (gut_sig && !tissue_sig) {
    return("adult gut")
  } else if (!gut_sig && tissue_sig) {
    return(tissue_name)
  } else {
    return("none")
  }
}

# Apply the logic across tissues
lfc_wide <- lfc_wide %>%
  rowwise() %>%
  mutate(
    sig_vs_larval_gut = assign_significance(`adult gut_pval`, `larval gut_pval`, "larval gut"),
    sig_vs_adult_ovary = assign_significance(`adult gut_pval`, `adult ovary_pval`, "adult ovary"),
    sig_vs_adult_brain = assign_significance(`adult gut_pval`, `adult brain_pval`, "adult brain")
  ) %>%
  ungroup()

# Function to create correlation plot

create_correlation_plot <- function(data, temp, x_col, y_col, title_suffix) {
  # Filter for temperature
  plot_data <- data %>% filter(temperature == temp)
  
  # Calculate Pearson correlation
  cor_result <- tryCatch({
    cor.test(plot_data[[x_col]], plot_data[[y_col]], method = "pearson")
  }, error = function(e) NULL)
  
  # Correlation text
  if (!is.null(cor_result) && nrow(plot_data) >= 3) {
    pearson_r <- round(cor_result$estimate, 3)
    pearson_p <- format.pval(cor_result$p.value, digits = 3)
    cor_text <- paste0("Pearson r = ", pearson_r, ", p = ", pearson_p)
    show_line <- TRUE
  } else {
    cor_text <- paste0("N = ", nrow(plot_data), " (insufficient data)")
    show_line <- FALSE
  }
  
  # Assign quadrants
  plot_data <- plot_data %>%
    mutate(Quadrant = case_when(
      .data[[x_col]] > 0 & .data[[y_col]] > 0 ~ "Q1 (+,+)",
      .data[[x_col]] < 0 & .data[[y_col]] > 0 ~ "Q2 (-,+)",
      .data[[x_col]] < 0 & .data[[y_col]] < 0 ~ "Q3 (-,-)",
      .data[[x_col]] > 0 & .data[[y_col]] < 0 ~ "Q4 (+,-)",
      TRUE ~ "Other"
    ))
  
  # Count per quadrant
  quadrant_counts <- dplyr::count(plot_data, Quadrant)
  
  # Label positions
  label_df <- data.frame(
    Quadrant = c("Q1 (+,+)", "Q2 (-,+)", "Q3 (-,-)", "Q4 (+,-)"),
    x = c(Inf, -Inf, -Inf, Inf),
    y = c(Inf, Inf, -Inf, -Inf),
    hjust = c(1.1, -0.1, -0.1, 1.1),
    vjust = c(1.5, 1.5, -0.5, -0.5)
  ) %>%
    left_join(quadrant_counts, by = "Quadrant") %>%
    replace_na(list(n = 0)) %>%
    mutate(label = paste0("n=", n))
  
  # Base plot
  p <- ggplot(plot_data, aes(x = .data[[x_col]], y = .data[[y_col]])) +
    geom_point(alpha = 0.5) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "gray50")+
    xlim(-4, 4) +    # Set x-axis limits
    ylim(-7.5, 7.5)  # Set y-axis limits
  
  
  if (show_line) {
    p <- p + geom_smooth(method = "lm", se = TRUE, color = "blue", linewidth = 1)
  }
  
  # Add quadrant counts
  p <- p +
    geom_text(data = label_df, aes(x = x, y = y, label = label, hjust = hjust, vjust = vjust),
              inherit.aes = FALSE, size = 3.5, fontface = "bold") +
    labs(title = NULL,  # No temp in individual plot title #title = paste0(temp, " - ", title_suffix),
         subtitle = cor_text,
         x = paste(x_col, "LFC"),
         y = paste(y_col, "LFC")) +
    theme_minimal()
  
  return(p)
}


temps <- c("7v21", "0v7", "0v21A")

# Adults DE (inclusive)
adults_larval <- lfc_wide %>% filter(sig_vs_larval_gut %in% c("adult gut", "both"))
adults_ovary  <- lfc_wide %>% filter(sig_vs_adult_ovary %in% c("adult gut", "both"))
adults_brain  <- lfc_wide %>% filter(sig_vs_adult_brain %in% c("adult gut", "both"))

plots_adults <- c(
  lapply(temps, function(temp) create_correlation_plot(adults_larval, temp, "larval gut", "adult gut", "Adults DE")),
  lapply(temps, function(temp) create_correlation_plot(adults_ovary, temp, "adult ovary", "adult gut", "Adults DE")),
  lapply(temps, function(temp) create_correlation_plot(adults_brain, temp, "adult brain", "adult gut", "Adults DE"))
)
correl_adults <- grid.arrange(grobs = plots_adults, ncol = 3, top = "Adults DE")

# Other DE (inclusive)
other_larval <- lfc_wide %>% filter(sig_vs_larval_gut %in% c("larval gut", "both"))
other_ovary  <- lfc_wide %>% filter(sig_vs_adult_ovary %in% c("adult ovary", "both"))
other_brain  <- lfc_wide %>% filter(sig_vs_adult_brain %in% c("adult brain", "both"))

plots_other <- c(
  lapply(temps, function(temp) create_correlation_plot(other_larval, temp, "larval gut", "adult gut", "Other DE")),
  lapply(temps, function(temp) create_correlation_plot(other_ovary, temp, "adult ovary", "adult gut", "Other DE")),
  lapply(temps, function(temp) create_correlation_plot(other_brain, temp, "adult brain", "adult gut", "Other DE"))
)
correl_other <- grid.arrange(grobs = plots_other, ncol = 3, top = "Other DE")

# Shared DE
both_larval <- lfc_wide %>% filter(sig_vs_larval_gut == "both")
both_ovary  <- lfc_wide %>% filter(sig_vs_adult_ovary == "both")
both_brain  <- lfc_wide %>% filter(sig_vs_adult_brain == "both")

plots_both <- c(
  lapply(temps, function(temp) create_correlation_plot(both_larval, temp, "larval gut", "adult gut", "Shared DE")),
  lapply(temps, function(temp) create_correlation_plot(both_ovary, temp, "adult ovary", "adult gut", "Shared DE")),
  lapply(temps, function(temp) create_correlation_plot(both_brain, temp, "adult brain", "adult gut", "Shared DE"))
)
correl_both <- grid.arrange(grobs = plots_both, ncol = 3, top = "Shared DE genes")

# Either DE
#########USE FOR FIGURE 3##############
either_larval <- lfc_wide %>% filter(sig_vs_larval_gut %in% c("adult gut", "larval gut", "both"))
either_ovary  <- lfc_wide %>% filter(sig_vs_adult_ovary %in% c("adult gut", "adult ovary", "both"))
either_brain  <- lfc_wide %>% filter(sig_vs_adult_brain %in% c("adult gut", "adult brain", "both"))

plots_either <- c(
  lapply(temps, function(temp) create_correlation_plot(either_larval, temp, "larval gut", "adult gut", "All DE")),
  lapply(temps, function(temp) create_correlation_plot(either_ovary, temp, "adult ovary", "adult gut", "All DE")),
  lapply(temps, function(temp) create_correlation_plot(either_brain, temp, "adult brain", "adult gut", "All DE"))
)
correl_either <- grid.arrange(grobs = plots_either, ncol = 3, top = "All DE genes")
#ggsave(filename="plots/CompositeConsecQuadDEinclusive.pdf", plot=correl_either, width=8, height=8, dpi=300)


# All Genes
plots_all <- c(
  lapply(temps, function(temp) create_correlation_plot(lfc_wide, temp, "larval gut", "adult gut", "All Genes")),
  lapply(temps, function(temp) create_correlation_plot(lfc_wide, temp, "adult ovary", "adult gut", "All Genes")),
  lapply(temps, function(temp) create_correlation_plot(lfc_wide, temp, "adult brain", "adult gut", "All Genes"))
)
correl_all <- grid.arrange(grobs = plots_all, ncol = 3, top = "All Genes")

###Get concordant or discordant genes
###if filtering without quadrants (so based on lfc and pval in EITHER adult or OTHER tissue)
results <- lfc_wide %>%
  filter(
    # All absolute values > 1
    abs(`larval gut`) > 1 & 
      abs(`adult gut`) > 1 & 
      abs(`adult ovary`) > 1 & 
      abs(`adult brain`) > 1,
    # All same sign
    (`larval gut` > 0 & `adult gut` > 0 & `adult ovary` > 0 & `adult brain` > 0) |
      (`larval gut` < 0 & `adult gut` < 0 & `adult ovary` < 0 & `adult brain` < 0),
    #Sig in either or BOTH tissues, which means not "none" in sig_vs columns  
    (sig_vs_larval_gut!="none" & sig_vs_adult_ovary!="none" & sig_vs_adult_brain!="none")
  )

# For each temperature, get positive and negative genes
for(temp in c("7v21", "0v7", "0v21A")) {
  temp_data <- results %>% filter(temperature == temp)
  
  pos_genes <- temp_data %>% filter(`adult gut` > 0) %>% pull(gene) ##was prev larval gut?
  neg_genes <- temp_data %>% filter(`adult gut` < 0) %>% pull(gene) ##was prev larval gut?
  
  # Create objects with temperature in the name
  assign(paste0("positive_genes_", temp), pos_genes)
  assign(paste0("negative_genes_", temp), neg_genes)
  
  cat("\n", temp, ":\n")
  cat("  Positive genes:", length(pos_genes), "\n")
  cat("  Negative genes:", length(neg_genes), "\n")
}


###if filtering without quadrants (so based on lfc no pval)
results <- lfc_wide %>%
  filter(
    # All absolute values > 1
    abs(`larval gut`) > 1 & 
      abs(`adult gut`) > 1 & 
      abs(`adult ovary`) > 1 & 
      abs(`adult brain`) > 1,
    # All same sign
    (`larval gut` > 0 & `adult gut` > 0 & `adult ovary` > 0 & `adult brain` > 0) |
      (`larval gut` < 0 & `adult gut` < 0 & `adult ovary` < 0 & `adult brain` < 0)
  )

# For each temperature, get positive and negative genes
for(temp in c("7v21", "0v7", "0v21A")) {
  temp_data <- results %>% filter(temperature == temp)
  
  pos_genes <- temp_data %>% filter(`adult gut` > 0) %>% pull(gene) ##was prev larval gut?
  neg_genes <- temp_data %>% filter(`adult gut` < 0) %>% pull(gene) ##was prev larval gut?
  
  # Create objects with temperature in the name
  assign(paste0("positive_genes_", temp), pos_genes)
  assign(paste0("negative_genes_", temp), neg_genes)
  
  cat("\n", temp, ":\n")
  cat("  Positive genes:", length(pos_genes), "\n")
  cat("  Negative genes:", length(neg_genes), "\n")
}
#only 1 gene with same sign and abs|LFC| > 1 across all temps 
positive_genes_7v21
#FBgn0267195

##now pull any gene with LFC >1 by tissue and temperature
tissues <- c("larval gut", "adult gut", "adult ovary", "adult brain")
tissue_names <- c("LarvalGut", "AdultGut", "AdultOvary", "AdultBrain")
pval_cols <- c("larval gut_pval", "adult gut_pval", "adult ovary_pval", "adult brain_pval")
temps <- c("7v21", "0v7", "0v21A")

# Loop through each temperature and tissue
for(temp in temps) {
  for(i in 1:length(tissues)) {
    tissue <- tissues[i]
    tissue_name <- tissue_names[i]
    pval_col <- pval_cols[i]
    
    # Filter for genes with |LFC| > 1
    genes <- lfc_wide %>%
      filter(temperature == temp, abs(.data[[tissue]]) > 1) %>%
      dplyr::select(gene, !!tissue, !!pval_col)
    
    # Create object name and assign
    obj_name <- paste0(tissue_name, "absLFC", temp)
    assign(obj_name, genes)
    
    cat(obj_name, ":", nrow(genes), "genes\n")
  }
}
#LarvalGutabsLFC7v21 : 1755 genes
#AdultGutabsLFC7v21 : 1250 genes
#AdultOvaryabsLFC7v21 : 609 genes
#AdultBrainabsLFC7v21 : 333 genes
#LarvalGutabsLFC0v7 : 2067 genes
#AdultGutabsLFC0v7 : 3289 genes
#AdultOvaryabsLFC0v7 : 857 genes
#AdultBrainabsLFC0v7 : 550 genes
#LarvalGutabsLFC0v21A : 3071 genes
#AdultGutabsLFC0v21A : 2668 genes
#AdultOvaryabsLFC0v21A : 1049 genes
#AdultBrainabsLFC0v21A : 599 genes

##Now comparison against Adult gut for each tissue and temp using genes that fall within quadrants (so using LFC_long instead of LFC_wide)

ref_tissue <- "adult gut"
comp_tissues <- c("larval gut", "adult ovary", "adult brain")
comp_names <- c("LarvalGut", "AdultOvary", "AdultBrain")
temps <- c("7v21", "0v7", "0v21A")

for (temp in temps) {
  for (i in seq_along(comp_tissues)) {
    comp_tissue <- comp_tissues[i]
    comp_name <- comp_names[i]
    
    # Filter for rows matching temperature and comparison tissue
    comparison <- lfc_long %>%
      filter(
        temperature == temp,
        tissue == comp_tissue,
        abs(`adult gut`) > 1,
        abs(lfc) > 1
      )
    
    
    # Separate by Quadrant — corrected based on your definitions
    pos_pos <- comparison %>% filter(Quadrant == "Q1 (+,+)") %>% dplyr::select(gene, `adult gut`, lfc)
    neg_neg <- comparison %>% filter(Quadrant == "Q3 (-,-)") %>% dplyr::select(gene, `adult gut`, lfc)
    pos_neg <- comparison %>% filter(Quadrant == "Q2 (-,+)") %>% dplyr::select(gene, `adult gut`, lfc)  # adult gut up, other tissue down
    neg_pos <- comparison %>% filter(Quadrant == "Q4 (+,-)") %>% dplyr::select(gene, `adult gut`, lfc)  # adult gut down, other tissue up
    
    
    # Assign objects
    assign(paste0("AdultGut_", comp_name, "_pospos_", temp), pos_pos)
    assign(paste0("AdultGut_", comp_name, "_negneg_", temp), neg_neg)
    assign(paste0("AdultGut_", comp_name, "_posneg_", temp), pos_neg)
    assign(paste0("AdultGut_", comp_name, "_negpos_", temp), neg_pos)
    
    
    # Print summary
    cat("\n", temp, "- AdultGut vs", comp_name, ":\n")
    cat("  +/+:", nrow(pos_pos), "\n")
    cat("  -/-:", nrow(neg_neg), "\n")
    cat("  +/-:", nrow(pos_neg), "(AdultGut+,", comp_name, "-)\n")
    cat("  -/+:", nrow(neg_pos), "(AdultGut-,", comp_name, "+)\n")
  }
}


##Now comparison again Adult gut for each tissue and temp
# Define the reference tissue and comparison tissues
ref_tissue <- "adult gut"
comp_tissues <- c("larval gut", "adult ovary", "adult brain")
comp_names <- c("LarvalGut", "AdultOvary", "AdultBrain")
temps <- c("7v21", "0v7", "0v21A")

# Loop through each temperature and comparison tissue using just LFC not quadrants so lfc_wide, which is not sorted based on any pval thresholding
for(temp in temps) {
  for(i in 1:length(comp_tissues)) {
    tissue <- comp_tissues[i]
    tissue_name <- comp_names[i]
    
    
    # Define p-value column names dynamically
    ref_pval <- paste0(ref_tissue, "_pval")
    tissue_pval <- paste0(tissue, "_pval")
    
    
    # Filter for genes with |LFC| > 1 in both tissues and pval <.05 in at least 1 tissue
    comparison <- lfc_wide %>%
      filter(temperature == temp,
             #abs(.data[[ref_tissue]]) > 1,
             #abs(.data[[tissue]]) > 1,
             (.data[[ref_pval]] < 0.05 | .data[[tissue_pval]] < 0.05))
    
    # Separate by concordance pattern
    pos_pos <- comparison %>% 
      filter(.data[[ref_tissue]] > 1, .data[[tissue]] > 1) %>% 
      dplyr::select(gene, !!ref_tissue, !!tissue)
    
    neg_neg <- comparison %>% 
      filter(.data[[ref_tissue]] < -1, .data[[tissue]] < -1) %>%  
      dplyr::select(gene, !!ref_tissue, !!tissue)
    
    pos_neg <- comparison %>% 
      filter(.data[[ref_tissue]] > 1, .data[[tissue]] < -1) %>%  
      dplyr::select(gene, !!ref_tissue, !!tissue)
    
    neg_pos <- comparison %>% 
      filter(.data[[ref_tissue]] < -1, .data[[tissue]] > 1) %>%
      dplyr::select(gene, !!ref_tissue, !!tissue)
    
    # Create object names (AdultGut is first in name)
    assign(paste0("AdultGut_", tissue_name, "_pospos_", temp), pos_pos)
    assign(paste0("AdultGut_", tissue_name, "_negneg_", temp), neg_neg)
    assign(paste0("AdultGut_", tissue_name, "_posneg_", temp), pos_neg)
    assign(paste0("AdultGut_", tissue_name, "_negpos_", temp), neg_pos)
    
    cat("\n", temp, "- AdultGut vs", tissue_name, ":\n")
    cat("  +/+:", nrow(pos_pos), "\n")
    cat("  -/-:", nrow(neg_neg), "\n")
    cat("  +/-:", nrow(pos_neg), "(AdultGut+,", tissue_name, "-)\n")
    cat("  -/+:", nrow(neg_pos), "(AdultGut-,", tissue_name, "+)\n")
  }
}

#save each column of genes per comparison as a column in new object with old objectname as column name
comp_names <- c("LarvalGut", "AdultOvary", "AdultBrain")
temps <- c("7v21", "0v7", "0v21A")
patterns <- c("pospos", "negneg", "posneg", "negpos")

# Create an empty list to store all gene vectors
gene_list <- list()

# Loop through all combinations and extract gene column
for(temp in temps) {
  for(tissue_name in comp_names) {
    for(pattern in patterns) {
      obj_name <- paste0("AdultGut_", tissue_name, "_", pattern, "_", temp) # remove , "_pval"
      
      # Check if object exists
      if(exists(obj_name)) {
        # Get the object and extract genes
        obj <- get(obj_name)
        gene_list[[obj_name]] <- obj$gene
      }
    }
  }
}

# Find the maximum length to pad shorter vectors with NA
max_length <- max(sapply(gene_list, length))

# Pad all vectors to the same length with NA
gene_list_padded <- lapply(gene_list, function(x) {
  c(x, rep(NA, max_length - length(x)))
})

# Convert to dataframe
concordant_discordant_df <- as.data.frame(gene_list_padded)

# View the result
cat("Created dataframe with", ncol(concordant_discordant_df), "columns and", nrow(concordant_discordant_df), "rows\n")
head(concordant_discordant_df)

########Save gene list for concordant / discordant DAVID analysis
#write.csv(concordant_discordant_df, "concordant_discordant_df_withpval.csv", row.names=FALSE)

##If trying to save each individual file into a folder
# Create folder if it doesn't exist
dir.create("AdultGut_Comparisons", showWarnings = FALSE)

# Define the comparison tissues and patterns
comp_names <- c("LarvalGut", "AdultOvary", "AdultBrain")
temps <- c("7v21", "0v7", "0v21A")
patterns <- c("pospos", "negneg", "posneg", "negpos")

# Loop through all combinations and save
for(temp in temps) {
  for(tissue_name in comp_names) {
    for(pattern in patterns) {
      obj_name <- paste0("AdultGut_", tissue_name, "_", pattern, "_", temp)
      
      # Check if object exists
      if(exists(obj_name)) {
        # Get the object
        obj <- get(obj_name)
        
        # Save to CSV
        write.csv(obj, paste0("AdultGut_Comparisons/", obj_name, ".csv"), row.names = FALSE)
        
        cat("Saved:", obj_name, "\n")
      }
    }
  }
}

cat("\nAll files saved to AdultGut_Comparisons folder\n")

#######WITHIN TISSUE CORRELATIONS################
get_within_tissue_DE_any <- function(
    df,
    lfc_plot_x, lfc_plot_y,
    pval_cols,
    alpha = 0.05
) {
  
  df %>%
    dplyr::filter(
      !is.na(.data[[lfc_plot_x]]),
      !is.na(.data[[lfc_plot_y]]),
      if_any(all_of(pval_cols), ~ .x < alpha)
    )
}

gut_anyDE <- get_within_tissue_DE_any(
  merged_contrasts_pval_LFC,
  lfc_plot_x = "gt7v21LFC",
  lfc_plot_y = "gt0v7LFC",
  pval_cols = c(
    "gt7v21",
    "gt0v7",
    "gt0v21",
    "gt21Av21",
    "gt0v21A",
    "gt21Av7"
  )
)

ovary_anyDE <- get_within_tissue_DE_any(
  merged_contrasts_pval_LFC,
  lfc_plot_x = "ot7v21LFC",
  lfc_plot_y = "ot0v7LFC",
  pval_cols = c(
    "ot7v21",
    "ot0v7",
    "ot0v21",
    "ot21Av21",
    "ot0v21A",
    "ot21Av7"
  )
)

larval_anyDE <- get_within_tissue_DE_any(
  merged_contrasts_pval_LFC,
  lfc_plot_x = "lgt7v21LFC",
  lfc_plot_y = "lgt0v7LFC",
  pval_cols = c(
    "lgt7v21",
    "lgt0v7",
    "lgt0v21",
    "lgt21Av21",
    "lgt0v21A",
    "lgt21Av7"
  )
)

plot_within_tissue <- function(df, lfc_7v21, lfc_0v7, title) {
     
       plot_df <- df %>%
           dplyr::filter(
               !is.na(.data[[lfc_7v21]]),
               !is.na(.data[[lfc_0v7]])
             ) %>%
           dplyr::mutate(
               Quadrant = dplyr::case_when(
                   .data[[lfc_7v21]] > 0 & .data[[lfc_0v7]] > 0 ~ "Q1 (+,+)",
                   .data[[lfc_7v21]] < 0 & .data[[lfc_0v7]] > 0 ~ "Q2 (-,+)",
                   .data[[lfc_7v21]] < 0 & .data[[lfc_0v7]] < 0 ~ "Q3 (-,-)",
                   .data[[lfc_7v21]] > 0 & .data[[lfc_0v7]] < 0 ~ "Q4 (+,-)",
                   TRUE ~ "Other"
                 )
             )
       
         ## correlation
         cor_res <- cor.test(
             plot_df[[lfc_7v21]],
             plot_df[[lfc_0v7]],
             method = "pearson"
           )
         
           ## count per quadrant
           quad_counts <- plot_df %>%
               dplyr::count(Quadrant)
           
             ## label positions (one per quadrant)
             label_df <- data.frame(
                 Quadrant = c("Q1 (+,+)", "Q2 (-,+)", "Q3 (-,-)", "Q4 (+,-)"),
                 x = c(Inf, -Inf, -Inf, Inf),
                 y = c(Inf, Inf, -Inf, -Inf),
                 hjust = c(1.1, -0.1, -0.1, 1.1),
                 vjust = c(1.5, 1.5, -0.5, -0.5)
               ) %>%
                 dplyr::left_join(quad_counts, by = "Quadrant") %>%
                 tidyr::replace_na(list(n = 0)) %>%
                 dplyr::mutate(label = paste0("n = ", n))
             
               ## plot
               ggplot(plot_df, aes(x = .data[[lfc_7v21]], y = .data[[lfc_0v7]])) +
                 geom_point(alpha = 0.6, size = 1) +
                 geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
                 geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
                 geom_smooth(method = "lm", se = TRUE, color = "blue", linewidth = 1) +
                 geom_text(
                     data = label_df,
                     aes(x = x, y = y, label = label, hjust = hjust, vjust = vjust),
                     inherit.aes = FALSE,
                     fontface = "bold",
                     size = 3.5
                   ) +
                 coord_cartesian(
                     xlim = c(-6, 6),  ###only adding to equalize axis limits based on "any gene" DE
                     ylim = c(-7.5, 7.5) ###only adding to equalize axis limits based on "any gene" DE
                 ) + 
                 labs(
                     title = title,
                    subtitle = paste0(
                         "Pearson r = ", round(cor_res$estimate, 3),
                         ", p = ", format.pval(cor_res$p.value, digits = 3)#,
                        #", N = ", nrow(plot_df)
                         ),
                     x = expression("LFC (7" * degree * "C vs 21" * degree * "C)"),
                     y = expression("LFC (0" * degree * "C vs 7" * degree * "C)")
                   )+
                 theme_minimal()
           }

p_gut_anyDE <- plot_within_tissue(
  gut_anyDE,
  lfc_7v21 = "gt7v21LFC",
  lfc_0v7  = "gt0v7LFC",
  title = expression(bold("b)") ~  "Adult gut")) #: within-tissue LFC correlation (any gene DE)"))

p_gut_anyDE

p_larval_anyDE <- plot_within_tissue(
  larval_anyDE,
  lfc_7v21 = "lgt7v21LFC",
  lfc_0v7  = "lgt0v7LFC",
  title = expression(bold("a)") ~ "Larval gut")) #: within-tissue LFC correlation (any gene DE)"))

p_larval_anyDE

p_ovary_anyDE <- plot_within_tissue(
  ovary_anyDE,
  lfc_7v21 = "ot7v21LFC",
  lfc_0v7  = "ot0v7LFC",
  title = expression(bold("c)") ~ "Adult ovary")) #: within-tissue LFC correlation (any gene DE)"))

p_ovary_anyDE



#######NO FILTERING WITHIN TISSUE CORRELATIONS################
get_within_tissue_DE_or <- function(
    df,
    lfc_7v21, pval_7v21,
    lfc_0v7,  pval_0v7,
    alpha = 0.05
) {
  
  df %>%
    dplyr::filter(
      !is.na(.data[[lfc_7v21]]),
      !is.na(.data[[lfc_0v7]]),
      (.data[[pval_7v21]] < alpha |
         .data[[pval_0v7]] < alpha)
    )
}

gut_DE <- get_within_tissue_DE_or(
  merged_contrasts_pval_LFC,
  lfc_7v21  = "gt7v21LFC",
  pval_7v21 = "gt7v21",
  lfc_0v7   = "gt0v7LFC",
  pval_0v7  = "gt0v7"
)

ovary_DE <- get_within_tissue_DE_or(
  merged_contrasts_pval_LFC,
  lfc_7v21  = "ot7v21LFC",
  pval_7v21 = "ot7v21",
  lfc_0v7   = "ot0v7LFC",
  pval_0v7  = "ot0v7"
)

larval_DE <- get_within_tissue_DE_or(
  merged_contrasts_pval_LFC,
  lfc_7v21  = "lgt7v21LFC",
  pval_7v21 = "lgt7v21",
  lfc_0v7   = "lgt0v7LFC",
  pval_0v7  = "lgt0v7"
)

plot_within_tissue <- function(df, lfc_7v21, lfc_0v7, title) {
  
  plot_df <- df %>%
    dplyr::filter(
      !is.na(.data[[lfc_7v21]]),
      !is.na(.data[[lfc_0v7]])
    ) %>%
    dplyr::mutate(
      Quadrant = dplyr::case_when(
        .data[[lfc_7v21]] > 0 & .data[[lfc_0v7]] > 0 ~ "Q1 (+,+)",
        .data[[lfc_7v21]] < 0 & .data[[lfc_0v7]] > 0 ~ "Q2 (-,+)",
        .data[[lfc_7v21]] < 0 & .data[[lfc_0v7]] < 0 ~ "Q3 (-,-)",
        .data[[lfc_7v21]] > 0 & .data[[lfc_0v7]] < 0 ~ "Q4 (+,-)",
        TRUE ~ "Other"
      )
    )
  
  cor_res <- cor.test(
    plot_df[[lfc_7v21]],
    plot_df[[lfc_0v7]],
    method = "pearson"
  )
  
  quad_counts <- plot_df %>%
    dplyr::count(Quadrant)
  
  label_df <- data.frame(
    Quadrant = c("Q1 (+,+)", "Q2 (-,+)", "Q3 (-,-)", "Q4 (+,-)"),
    x = c(Inf, -Inf, -Inf, Inf),
    y = c(Inf, Inf, -Inf, -Inf),
    hjust = c(1.1, -0.1, -0.1, 1.1),
    vjust = c(1.5, 1.5, -0.5, -0.5)
  ) %>%
    dplyr::left_join(quad_counts, by = "Quadrant") %>%
    tidyr::replace_na(list(n = 0)) %>%
    dplyr::mutate(label = paste0("n = ", n))
  
  ggplot(
    plot_df,
    aes(
      x = .data[[lfc_7v21]],
      y = .data[[lfc_0v7]]
    )
  ) +
    geom_point(alpha = 0.6, size = 1) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      color = "grey60"
    ) +
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      color = "grey60"
    ) +
    geom_smooth(
      method = "lm",
      se = TRUE,
      color = "blue",
      linewidth = 1
    ) +
    geom_text(
      data = label_df,
      aes(
        x = x,
        y = y,
        label = label,
        hjust = hjust,
        vjust = vjust
      ),
      inherit.aes = FALSE,
      fontface = "bold",
      size = 3.5
    ) +
    coord_cartesian(
      xlim = c(-6, 6),
      ylim = c(-7.5, 7.5)
    ) +
    labs(
      title = title,
      subtitle = paste0(
        "Pearson r = ",
        round(cor_res$estimate, 3),
        ", p = ",
        format.pval(cor_res$p.value, digits = 3)
      ),
      x = expression("LFC (7" * degree * "C vs 21" * degree * "C)"),
      y = expression("LFC (0" * degree * "C vs 7" * degree * "C)")
    ) +
    theme_minimal()
}

p_gut <- plot_within_tissue(
  gut_DE,
  lfc_7v21 = "gt7v21LFC",
  lfc_0v7  = "gt0v7LFC",
  title = "Adult gut: within-tissue LFC correlation"
)

p_larval <- plot_within_tissue(
  larval_DE,
  lfc_7v21 = "lgt7v21LFC",
  lfc_0v7  = "lgt0v7LFC",
  title = "Larval gut: within-tissue LFC correlation"
)

p_ovary <- plot_within_tissue(
  ovary_DE,
  lfc_7v21 = "ot7v21LFC",
  lfc_0v7  = "ot0v7LFC",
  title = "Adult ovary: within-tissue LFC correlation"
)

p_gut
p_larval
p_ovary



get_within_tissue_ALL <- function(df,
                                    lfc_7v21, pval_7v21,
                                    lfc_0v7,  pval_0v7) {
  df %>%
    dplyr::filter(
      !is.na(.data[[lfc_7v21]]),
      !is.na(.data[[lfc_0v7]])
    )
}

gut <- get_within_tissue_ALL(
  merged_contrasts_pval_LFC,
  lfc_7v21  = "gt7v21LFC",
  pval_7v21 = "gt7v21",
  lfc_0v7   = "gt0v7LFC",
  pval_0v7  = "gt0v7"
)

ovary <- get_within_tissue_ALL(
  merged_contrasts_pval_LFC,
  lfc_7v21  = "ot7v21LFC",
  pval_7v21 = "ot7v21",
  lfc_0v7   = "ot0v7LFC",
  pval_0v7  = "ot0v7"
)

larval <- get_within_tissue_ALL(
  merged_contrasts_pval_LFC,
  lfc_7v21  = "lgt7v21LFC",
  pval_7v21 = "lgt7v21",
  lfc_0v7   = "lgt0v7LFC",
  pval_0v7  = "lgt0v7"
)


p_gut_ALL <- plot_within_tissue(
  gut,
  lfc_7v21 = "gt7v21LFC",
  lfc_0v7  = "gt0v7LFC",
  title = expression(bold("b)") ~ "Adult gut: within-tissue LFC correlation (all genes)"))

p_gut_ALL

p_larval_ALL <- plot_within_tissue(
  larval,
  lfc_7v21 = "lgt7v21LFC",
  lfc_0v7  = "lgt0v7LFC",
  title = expression(bold("a)") ~ "Larval gut: within-tissue LFC correlation (all genes)"  ))

p_larval_ALL

p_ovary_ALL <- plot_within_tissue(
  ovary,
  lfc_7v21 = "ot7v21LFC",
  lfc_0v7  = "ot0v7LFC",
  title = expression(bold("c)") ~ "Adult ovary: within-tissue LFC correlation (all genes)"))

p_ovary_ALL

p_gut
p_ovary
p_larval

p_gut_anyDE
p_ovary_anyDE
p_larval_anyDE

p_gut_ALL
p_ovary_ALL
p_larval_ALL

library(patchwork)

row1 <- p_larval       + p_gut       + p_ovary
row2 <- p_larval_anyDE + p_gut_anyDE + p_ovary_anyDE
row3 <- p_larval_ALL   + p_gut_ALL   + p_ovary_ALL

(row1 / row2 / row3) +
  plot_annotation(
    title = "Within-tissue LFC correlations (7v21 vs 0v7)"
  )


combined_correlation <-
  (p_larval_anyDE + p_gut_anyDE + p_ovary_anyDE) +
  plot_annotation(
    title = "Within-tissue LFC correlations (pre- vs post-CTmin)", #    title = "Within-tissue LFC correlations (7\u00B0C v 21\u00B0C vs 0\u00B0C v 7\u00B0C)",

    theme = theme(
      plot.title = element_text(
        size = 18,        # increase size
        hjust = 0.5       # center horizontally
      )
    )
  )

combined_correlation


###redoing with universal axes 
combined_correlation <-
  (p_larval_anyDE + p_gut_anyDE + p_ovary_anyDE) +
  plot_annotation(
    title = "Within-tissue LFC correlations (pre- vs post- CTmin)",
    theme = theme(
      plot.title = element_text(size = 18, hjust = 0.5)
    )
  ) +
  plot_layout(axis_titles = "collect") &
  labs(
    x = expression("Pre-CTmin LFC (7" * degree * "C vs 21" * degree * "C)"),
    y = expression("Post-CTmin LFC (0" * degree * "C vs 7" * degree * "C)")
  )

combined_correlation
combined_correlation

### SAVE FOR Figure S2 #####

##ggsave(
  filename = "within_tissue_LFC_correlations.pdf",
  plot = combined_correlation,
  width = 10,
  height = 4,
  units = "in"
)

mean_ci_abs <- function(x, conf = 0.95) {
  x <- abs(x)
  x <- x[!is.na(x)]
  
  n <- length(x)
  mean_x <- mean(x)
  se <- sd(x) / sqrt(n)
  alpha <- 1 - conf
  tval <- qt(1 - alpha/2, df = n - 1)
  
  tibble(
    n = n,
    mean_abs_LFC = mean_x,
    CI_lower = mean_x - tval * se,
    CI_upper = mean_x + tval * se
  )
}
larval_any_7v21 <- mean_ci_abs(larval_anyDE$lgt7v21LFC) %>%
  mutate(tissue = "Larval gut", contrast = "7→21")

larval_any_0v7 <- mean_ci_abs(larval_anyDE$lgt0v7LFC) %>%
  mutate(tissue = "Larval gut", contrast = "0→7")

gut_any_7v21 <- mean_ci_abs(gut_anyDE$gt7v21LFC) %>%
  mutate(tissue = "Adult gut", contrast = "7→21")

gut_any_0v7 <- mean_ci_abs(gut_anyDE$gt0v7LFC) %>%
  mutate(tissue = "Adult gut", contrast = "0→7")

ovary_any_7v21 <- mean_ci_abs(ovary_anyDE$ot7v21LFC) %>%
  mutate(tissue = "Adult ovary", contrast = "7→21")

ovary_any_0v7 <- mean_ci_abs(ovary_anyDE$ot0v7LFC) %>%
  mutate(tissue = "Adult ovary", contrast = "0→7")

absLFC_anyDE_summary <- bind_rows(
  larval_any_7v21, larval_any_0v7,
  gut_any_7v21,    gut_any_0v7,
  ovary_any_7v21,  ovary_any_0v7
)

absLFC_anyDE_summary
