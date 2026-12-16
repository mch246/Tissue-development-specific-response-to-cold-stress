#R

#Script to produce Figure 5 and Figure S4, Figure S5, Figure S6 
#Create correlation plots for subsets of genes (functional categories)
# correlates lfc in adult gut versus all other tissues
# creates 3x3 plots, y axis is always adult gut, x is other tissue
# top row = adult gut vs adult braint, middle = adult gut vs larval gut, bottom = adult gut vs. adult ovary
# left column = 7vs21, middle = 0vs7, right = 21A vs 0

#Hsp genes identified by searching the attributives column of the GTF file:
#grep 'gene_symbol "Hsp' genome/dmel-all-r6.49.gtf | \
#sed -n 's/.*gene_id "\([^"]*\)".*gene_symbol "\([^"]*\)".*/\1\t\2/p' | \
#sort -u

#Cell Division category are genes in GO:0051301, 230 represented genes
#Ribosome biogenesis are genes in GO:0042254, 217 represented genes

library(ggplot2)
library(dplyr)
library(ggpubr)
library(patchwork)
# Run from the repository root; no setwd() is needed.

adult<-read.csv('AdultContrastsSTAR_pval_LFC.csv')
larva<-read.csv('LarvContrastsSTAR_pval_LFC.csv')


names(adult)[1]<-'flybaseID'
names(larva)[1]<-'flybaseID'

alldat<-merge(adult,larva,by = "flybaseID", all.x = TRUE) # added by = "flybaseID", all.x = TRUE) to avoid losing genes in adult comparisons due to not being in larval gut


##### gene lists ######

immune <- c(
  # Attacins
  "FBgn0012042", # AttA
  "FBgn0041581", # AttB
  "FBgn0041579", # AttC
  "FBgn0038530", # AttD
  "FBgn0053493", # CG33493
  
  # Cecropins
  "FBgn0000276", # CecA1
  "FBgn0000277", # CecA2
  "FBgn0000278", # CecB
  "FBgn0000279", # CecC
  
  # Turandots
  "FBgn0028396", # TotA
  "FBgn0038838", # TotB
  "FBgn0044812", # TotC
  "FBgn0053117", # TotE
  "FBgn0044811", # TotF
  "FBgn0031701", # TotM
  "FBgn0044810", # TotX
  "FBgn0044809", # TotZ
  
  # Drosomycins
  "FBgn0283461", # Drs
  "FBgn0052274", # Drsl1
  "FBgn0052279", # Drsl2
  "FBgn0052283", # Drsl3
  "FBgn0052282", # Drsl4
  "FBgn0035434", # Drsl5
  "FBgn0052268"  # Drsl6
)

##### Heat shock proteins #####

hspALL <- data.frame(
  geneID = c("FBgn0015245", "FBgn0001230", "FBgn0011244", "FBgn0031728",
             "FBgn0032525", "FBgn0001233", "FBgn0001229", "FBgn0001223",
             "FBgn0001225", "FBgn0001227", "FBgn0001224", "FBgn0001226",
             "FBgn0026418", "FBgn0013275", "FBgn0013276", "FBgn0013277",
             "FBgn0051354", "FBgn0013278", "FBgn0013279"),
  sym = c("Hsp60A", "Hsp68", "Hsp60B", "Hsp60C", "Hsp60D", "Hsp83",
          "Hsp67Bc", "Hsp22", "Hsp26", "Hsp67Ba", "Hsp23", "Hsp27",
          "Hsp110", "Hsp70Aa", "Hsp70Ab", "Hsp70Ba", "Hsp70Bbb",
          "Hsp70Bb", "Hsp70Bc")
)#Hsp27 annotated on ncbi and flybase as FBgn0289994 but actually FBgn0001226 in GFF

hsp70 <- hspALL$geneID[grepl("^Hsp70", hspALL$sym)]

hsp <- hspALL$geneID
sum(alldat$flybaseID %in% hsp) #18
##### Ribosome biogenesis

library(ontologyIndex)

# ============================================================
# GO:0042254 = ribosome biogenesis
# Current FlyBase release: FB2026_03
# ============================================================


# ------------------------------------------------------------
# 1. Download current FlyBase GO annotations
# ------------------------------------------------------------

gaf_file <- tempfile(fileext = ".gz")

download.file(
  "https://s3ftp.flybase.org/releases/current/precomputed_files/go/gene_association.fb.gz",
  destfile = gaf_file,
  mode = "wb"
)


# ------------------------------------------------------------
# 2. Download GO ontology
# ------------------------------------------------------------

obo_file <- tempfile(fileext = ".obo")

download.file(
  "https://current.geneontology.org/ontology/go-basic.obo",
  destfile = obo_file,
  mode = "wb"
)


# ------------------------------------------------------------
# 3. Read GO ontology
# ------------------------------------------------------------

go <- get_ontology(
  obo_file,
  propagate_relationships = c("is_a", "part_of")
)


# ------------------------------------------------------------
# 4. GO:0042254 + all descendant terms
# ------------------------------------------------------------

root_GO <- "GO:0042254"

go_terms <- c(
  root_GO,
  get_descendants(go, root_GO)
)

cat("Number of GO terms included:", length(go_terms), "\n")


# ------------------------------------------------------------
# 5. Read FlyBase GAF
# ------------------------------------------------------------

gaf <- read.delim(
  gzfile(gaf_file),
  header = FALSE,
  sep = "\t",
  quote = "",
  comment.char = "!",
  stringsAsFactors = FALSE
)

cat("Number of GAF columns:", ncol(gaf), "\n")


# ------------------------------------------------------------
# 6. Name the 16 GAF columns
# ------------------------------------------------------------

colnames(gaf) <- c(
  "DB",
  "DB_Object_ID",
  "DB_Object_Symbol",
  "Qualifier",
  "GO_ID",
  "DB_Reference",
  "Evidence",
  "With_From",
  "Aspect",
  "DB_Object_Name",
  "DB_Object_Synonym",
  "DB_Object_Type",
  "Taxon",
  "Date",
  "Assigned_By",
  "Annotation_Extension"
)


# ------------------------------------------------------------
# 7. Keep D. melanogaster genes annotated to
#    GO:0042254 or any descendant term
# ------------------------------------------------------------

rb <- gaf[
  gaf$GO_ID %in% go_terms &
    grepl("^FBgn", gaf$DB_Object_ID) &
    grepl("taxon:7227", gaf$Taxon),
]


# ------------------------------------------------------------
# 8. Remove explicit NOT annotations
# ------------------------------------------------------------

rb <- rb[
  !grepl("(^|\\|)NOT($|\\|)", rb$Qualifier),
]


# ------------------------------------------------------------
# 9. Create complete FBgn vector
# ------------------------------------------------------------

ribosome_biogenesis_FBgn <- sort(
  unique(rb$DB_Object_ID)
)


# ------------------------------------------------------------
# 10. Number of genes
# ------------------------------------------------------------

cat(
  "Number of D. melanogaster FBgns:",
  length(ribosome_biogenesis_FBgn),
  "\n"
)


# ------------------------------------------------------------
# 11. Print the FBgn vector
# ------------------------------------------------------------

ribosome_biogenesis_FBgn


# ------------------------------------------------------------
# 12. Make a useful FBgn + symbol lookup table
# ------------------------------------------------------------

ribosome_biogenesis_genes <- rb[
  !duplicated(rb$DB_Object_ID),
  c(
    "DB_Object_ID",
    "DB_Object_Symbol"
  )
]

ribosome_biogenesis_genes <- ribosome_biogenesis_genes[
  order(ribosome_biogenesis_genes$DB_Object_Symbol),
]

rownames(ribosome_biogenesis_genes) <- NULL


# View the table
View(ribosome_biogenesis_genes)





######## Cell division #########


# ============================================================
# Cell division gene set
#
# GO:0051301 = cell division
#
# Uses the existing `go` and `gaf` objects from the
# previous FlyBase GO analysis -- no downloads needed
# ============================================================


# ------------------------------------------------------------
# 1. Define GO term
# ------------------------------------------------------------

root_GO_division <- "GO:0051301"


# ------------------------------------------------------------
# 2. Get GO:0051301 + all descendant terms
# ------------------------------------------------------------

cell_division_GO_terms <- c(
  root_GO_division,
  get_descendants(go, root_GO_division)
)

cat(
  "GO term:",
  root_GO_division,
  "= cell division\n"
)

cat(
  "Number of GO terms included:",
  length(cell_division_GO_terms),
  "\n"
)


# ------------------------------------------------------------
# 3. Extract D. melanogaster genes annotated to
#    GO:0051301 or any descendant term
# ------------------------------------------------------------

cell_division <- gaf[
  gaf$GO_ID %in% cell_division_GO_terms &
    grepl("^FBgn", gaf$DB_Object_ID) &
    grepl("taxon:7227", gaf$Taxon),
]


# ------------------------------------------------------------
# 4. Remove explicit NOT annotations
# ------------------------------------------------------------

cell_division <- cell_division[
  !grepl("(^|\\|)NOT($|\\|)", cell_division$Qualifier),
]


# ------------------------------------------------------------
# 5. Create unique FBgn vector
# ------------------------------------------------------------

cell_division_FBgn <- sort(
  unique(cell_division$DB_Object_ID)
)


# ------------------------------------------------------------
# 6. Number of genes
# ------------------------------------------------------------

cat(
  "Number of D. melanogaster FBgns:",
  length(cell_division_FBgn),
  "\n"
)


# ------------------------------------------------------------
# 7. Print the FBgn vector
# ------------------------------------------------------------

cell_division_FBgn


# ------------------------------------------------------------
# 8. Make FBgn + symbol lookup table
# ------------------------------------------------------------

cell_division_genes <- cell_division[
  !duplicated(cell_division$DB_Object_ID),
  c(
    "DB_Object_ID",
    "DB_Object_Symbol"
  )
]

cell_division_genes <- cell_division_genes[
  order(cell_division_genes$DB_Object_Symbol),
]

rownames(cell_division_genes) <- NULL


# ------------------------------------------------------------
# 9. View the gene table
# ------------------------------------------------------------

View(cell_division_genes)


sum(alldat$flybaseID %in% ribosome_biogenesis_FBgn) #217 ##221 when not dropping larval NAs
sum(alldat$flybaseID %in% cell_division_FBgn) #230 #236 when not dropping larval NAs


# categ<-ribosome_biogenesis_FBgn
# categ<-cell_division_FBgn
# categ-immune
# 
# alldat %>%
#   filter(flybaseID %in% categ) %>%
#   ggplot(aes(x = lgt7V21LFC, y = gt7V21LFC)) +
#   geom_point()
# 
# alldat %>%
#   filter(flybaseID %in% categ) %>%
#   ggplot(aes(x = lgt21Av0LFC, y = gt21Av0LFC)) +
#   geom_point()


#categ<-cell_division_FBgn
cons<-c('7v21','0v7','21Av0')
tissues<-c('bt','lgt','ot')
#con<-cons[1]
#tissue<-tissues[2]

corPlot <- function(con, tissue, categ, df, square_genes = NULL) {
  
  ### 21Av0 LFC columns correspond to 0v21A significance columns
  ### all other contrasts use the same name for significance and LFC
  
  sigcon <- ifelse(con == "21Av0", "0v21A", con)
  
  p <- df %>%
    
    filter(flybaseID %in% categ) %>%
    
    mutate(
      
      ### Gene is significant if either tissue in the comparison
      ### has p < 0.05 for the relevant contrast
      
      significant =
        .data[[paste0("gt", sigcon)]] < 0.05 |
        .data[[paste0(tissue, sigcon)]] < 0.05,
      
      point_shape = flybaseID %in% square_genes
      
    ) %>%
    
    dplyr::select(
      flybaseID,
      significant,
      point_shape,
      contains(con, ignore.case = TRUE) &
        (starts_with(tissue) | starts_with("gt"))
    ) %>%
    
    mutate(
      
      ### Adult gut is always the y-axis
      
      y = pick(
        matches("^gt.+LFC", ignore.case = TRUE)
      )[[1]],
      
      ### Comparison tissue is always the x-axis
      
      x = pick(
        matches(
          paste0("^", tissue, ".+LFC"),
          ignore.case = TRUE
        )
      )[[1]]
      
    ) %>%
    
    ### Remove rows lacking an LFC value
    ### (important after the left join)
    
    filter(!is.na(x), !is.na(y)) %>%
    
    ggplot(aes(x = x, y = y, fill = significant, shape=point_shape)) +
    
    geom_point(
      #shape = 21,
      colour = "black"
    ) +
    
    ### Use white rather than NA for cleaner legends
    scale_shape_manual(
      values = c("FALSE" = 21,
        "TRUE" = 22
      )
    )+
    scale_fill_manual(
      values = c(
        "TRUE" = "black",
        "FALSE" = "white"
      )
    ) +
    
    stat_cor(
      method = "pearson",
      aes(
        group = 1,
        label = after_stat(r.label)
      )
    ) +
    
    geom_smooth(
      aes(group = 1),
      method = "lm",
      formula = y ~ x,
      se = TRUE,
      level = 0.95,
      colour = "blue",
      fill = "blue",
      alpha = 0.35
    ) +
    
    theme_bw() +
    
    geom_vline(
      xintercept = 0,
      colour = "black",
      linewidth = 1
    ) +
    
    geom_hline(
      yintercept = 0,
      colour = "black",
      linewidth = 1
    )
  
  return(p)
}

categ<-cell_division_FBgn
p1<-corPlot(cons[1],tissues[1],categ,alldat)
p2<-corPlot(cons[2],tissues[1],categ,alldat)
p3<-corPlot(cons[3],tissues[1],categ,alldat)

p4<-corPlot(cons[1],tissues[2],categ,alldat)
p5<-corPlot(cons[2],tissues[2],categ,alldat)
p6<-corPlot(cons[3],tissues[2],categ,alldat)

p7<-corPlot(cons[1],tissues[3],categ,alldat)
p8<-corPlot(cons[2],tissues[3],categ,alldat)
p9<-corPlot(cons[3],tissues[3],categ,alldat)




#pdf('plots/cell_division_correlation.pdf')
wrap_plots(
  p1, p2, p3,
  p4, p5, p6,
  p7, p8, p9,
  ncol = 3,
  nrow = 3
) +
  plot_layout(guides = "collect") &
  #coord_cartesian(
   # xlim = c(-3, 3),
    #ylim = c(-3, 3)
  #) &
  theme(
    legend.position = "bottom"
  )
dev.off()

categ<-ribosome_biogenesis_FBgn
p1<-corPlot(cons[1],tissues[1],categ,alldat)
p2<-corPlot(cons[2],tissues[1],categ,alldat)
p3<-corPlot(cons[3],tissues[1],categ,alldat)

p4<-corPlot(cons[1],tissues[2],categ,alldat)
p5<-corPlot(cons[2],tissues[2],categ,alldat)
p6<-corPlot(cons[3],tissues[2],categ,alldat)

p7<-corPlot(cons[1],tissues[3],categ,alldat)
p8<-corPlot(cons[2],tissues[3],categ,alldat)
p9<-corPlot(cons[3],tissues[3],categ,alldat)


#pdf('plots/ribosome_biogenesis_correlation.pdf')
wrap_plots(
  p1, p2, p3,
  p4, p5, p6,
  p7, p8, p9,
  ncol = 3
) +
  plot_layout(guides = "collect") &
  #coord_cartesian(
   # xlim = c(-2.5, 2.5),
    #ylim = c(-2.5, 2.5)
  #) &
  theme(
    legend.position = "bottom"
  )
dev.off()


####hsps
categ <- hsp

p1 <- corPlot(cons[1], tissues[1], hsp, alldat, square_genes = hsp70)
p2 <- corPlot(cons[2], tissues[1], hsp, alldat, square_genes = hsp70)
p3 <- corPlot(cons[3], tissues[1], hsp, alldat, square_genes = hsp70)

p4 <- corPlot(cons[1], tissues[2], hsp, alldat, square_genes = hsp70)
p5 <- corPlot(cons[2], tissues[2], hsp, alldat, square_genes = hsp70)
p6 <- corPlot(cons[3], tissues[2], hsp, alldat, square_genes = hsp70)

p7 <- corPlot(cons[1], tissues[3], hsp, alldat, square_genes = hsp70)
p8 <- corPlot(cons[2], tissues[3], hsp, alldat, square_genes = hsp70)
p9 <- corPlot(cons[3], tissues[3], hsp, alldat, square_genes = hsp70)

#pdf("plots/hsp_correlation.pdf")

wrap_plots(
  p1, p2, p3,
  p4, p5, p6,
  p7, p8, p9,
  ncol = 3,
  nrow = 3
) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "bottom"
  )

dev.off()

##########

### just not much here, too few data points to make much of a lack of pattern
categ<-immune
p1<-corPlot(cons[1],tissues[1],categ,alldat)
p2<-corPlot(cons[2],tissues[1],categ,alldat)
p3<-corPlot(cons[3],tissues[1],categ,alldat)

p4<-corPlot(cons[1],tissues[2],categ,alldat)
p5<-corPlot(cons[2],tissues[2],categ,alldat)
p6<-corPlot(cons[3],tissues[2],categ,alldat)

p7<-corPlot(cons[1],tissues[3],categ,alldat)
p8<-corPlot(cons[2],tissues[3],categ,alldat)
p9<-corPlot(cons[3],tissues[3],categ,alldat)





wrap_plots(
  p1, p2, p3,
  p4, p5, p6,
  p7, p8, p9,
  ncol = 3,
  nrow = 3
) +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")


###GET GENES IN QUAD 1 of 0v7 adult gut and brain###
cell_Q1_0v7 <- alldat %>%
  filter(flybaseID %in% cell_division_FBgn) %>%
  filter(
    bt0v7LFC > .5,
    gt0v7LFC > .5
  ) %>%
  dplyr::select(
    flybaseID,
    bt0v7LFC,
    gt0v7LFC,
    bt0v7,
    gt0v7
  ) %>%
  left_join(
    cell_division_genes,
    by = c("flybaseID" = "DB_Object_ID")
  )

#######GET GENES IN QUAD 3 of 21Av0 adult gut and brain###
cell_Q3_21Av0 <- alldat %>%
  filter(flybaseID %in% cell_division_FBgn) %>%
  filter(
    bt21Av0LFC < -0.5,
    gt21Av0LFC < -0.5
  ) %>%
  dplyr::select(
    flybaseID,
    bt21Av0LFC,
    gt21Av0LFC,
    bt0v21A,
    gt0v21A
  ) %>%
  left_join(
    cell_division_genes,
    by = c("flybaseID" = "DB_Object_ID")
  )

length(cell_Q1_0v7$flybaseID) #45
length(cell_Q3_21Av0$flybaseID)#41

length(intersect(cell_Q1_0v7$flybaseID, cell_Q3_21Av0$flybaseID)) #38
View(shared_genes)
shared_genes <- intersect(
  cell_Q1_0v7$flybaseID,
  cell_Q3_21Av0$flybaseID
)

Q1_only <- setdiff(
  cell_Q1_0v7$flybaseID,
  cell_Q3_21Av0$flybaseID
)

Q3_only <- setdiff(
  cell_Q3_21Av0$flybaseID,
  cell_Q1_0v7$flybaseID
)

cell_plot_dat <- alldat %>%
  filter(flybaseID %in% cell_division_FBgn) %>%
  mutate(
    group = case_when(
      flybaseID %in% shared_genes ~ "Shared inversion",
      flybaseID %in% Q1_only ~ "Up 0v7 only",
      flybaseID %in% Q3_only ~ "down 21Av0 only",
      TRUE ~ "Other"
    )
  )

#pdf("plots/cellplot_0v7_gtvbr.pdf")

ggplot(
  cell_plot_dat,
  aes(
    bt0v7LFC,
    gt0v7LFC,
    color = group
  )
) +
  geom_point(size = 3) +
  scale_color_manual(
    values = c(
      "Shared inversion" = "red",
      "Up 0v7 only" = "blue",
      "down 21Av0 only" = "forestgreen",
      "Other" = "grey85"
    )
  ) +
  geom_vline(xintercept = 0) +
  geom_hline(yintercept = 0) +
  theme_bw()
dev.off()

#pdf("plots/cellplot_0v21R_gtvbr.pdf")

ggplot(
  cell_plot_dat,
  aes(
    bt21Av0LFC,
    gt21Av0LFC,
    color = group
  )
) +
  geom_point(size = 3) +
  scale_color_manual(
    values = c(
      "Shared inversion" = "red",
      "Up 0v7 only" = "blue",
      "down 21Av0 only" = "forestgreen",
      "Other" = "grey85"
    )
  ) +
  geom_vline(xintercept = 0) +
  geom_hline(yintercept = 0) +
  theme_bw()
dev.off()


##########Check extent this inversion is seen elsewhere
make_inversion_plot <- function(
    geneset,
    tissue,
    dat,
    title = NULL
) {
  
  q1_genes <- dat %>%
    filter(flybaseID %in% geneset) %>%
    filter(
      .data[[paste0(tissue, "0v7LFC")]] > 0.5,
      gt0v7LFC > 0.5
    ) %>%
    pull(flybaseID)
  
  q3_genes <- dat %>%
    filter(flybaseID %in% geneset) %>%
    filter(
      .data[[paste0(tissue, "21Av0LFC")]] < -0.5,
      gt21Av0LFC < -0.5
    ) %>%
    pull(flybaseID)
  
  shared_genes <- intersect(q1_genes, q3_genes)
  
  q1_only <- setdiff(q1_genes, q3_genes)
  
  q3_only <- setdiff(q3_genes, q1_genes)
  
  plot_dat <- dat %>%
    filter(flybaseID %in% geneset) %>%
    mutate(
      group = case_when(
        flybaseID %in% shared_genes ~ "Shared inversion",
        flybaseID %in% q1_only ~ "Up 0v7 only",
        flybaseID %in% q3_only ~ "Down 21Av0 only",
        TRUE ~ "Other"
      )
    )
  
  p1 <- ggplot(
    plot_dat,
    aes(
      .data[[paste0(tissue, "0v7LFC")]],
      gt0v7LFC,
      color = group
    )
  ) +
    geom_point(size = 3) +
    scale_color_manual(
      values = c(
        "Shared inversion" = "red",
        "Up 0v7 only" = "blue",
        "Down 21Av0 only" = "forestgreen",
        "Other" = "grey85"
      )
    ) +
    geom_vline(xintercept = 0) +
    geom_hline(yintercept = 0) +
    ggtitle(paste(title, "- 0v7")) +
    theme_bw()
  
  p2 <- ggplot(
    plot_dat,
    aes(
      .data[[paste0(tissue, "21Av0LFC")]],
      gt21Av0LFC,
      color = group
    )
  ) +
    geom_point(size = 3) +
    scale_color_manual(
      values = c(
        "Shared inversion" = "red",
        "Up 0v7 only" = "blue",
        "Down 21Av0 only" = "forestgreen",
        "Other" = "grey85"
      )
    ) +
    geom_vline(xintercept = 0) +
    geom_hline(yintercept = 0) +
    ggtitle(paste(title, "- 21Av0")) +
    theme_bw()
  
  list(
    p0v7 = p1,
    p21Av0 = p2,
    n_q1 = length(q1_genes),
    n_q3 = length(q3_genes),
    n_shared = length(shared_genes)
  )
  
}

cell_bt <- make_inversion_plot(
  cell_division_FBgn,
  "bt",
  alldat,
  "Cell division brain"
)

cell_ot <- make_inversion_plot(
  cell_division_FBgn,
  "ot",
  alldat,
  "Cell division ovary"
)

cell_lgt <- make_inversion_plot(
  cell_division_FBgn,
  "lgt",
  alldat,
  "Cell division larval gut"
)

ribo_bt <- make_inversion_plot(
  ribosome_biogenesis_FBgn,
  "bt",
  alldat,
  "Ribosome brain"
)

ribo_ot <- make_inversion_plot(
  ribosome_biogenesis_FBgn,
  "ot",
  alldat,
  "Ribosome ovary"
)

ribo_lgt <- make_inversion_plot(
  ribosome_biogenesis_FBgn,
  "lgt",
  alldat,
  "Ribosome larval gut"
)

cell_bt$n_shared#38
cell_ot$n_shared#2
cell_lgt$n_shared#15

ribo_bt$n_shared#5
ribo_ot$n_shared#0
ribo_lgt$n_shared#1

#####
get_quad <- function(x, y){
  
  case_when(
    x > 0 & y > 0 ~ "I",
    x < 0 & y > 0 ~ "II",
    x < 0 & y < 0 ~ "III",
    x > 0 & y < 0 ~ "IV",
    TRUE ~ NA_character_
  )
  
}

cell_transitions <- alldat %>%
  filter(flybaseID %in% cell_division_FBgn) %>%
  mutate(
    quad_0v7 = get_quad(
      bt0v7LFC,
      gt0v7LFC
    ),
    quad_21Av0 = get_quad(
      bt21Av0LFC,
      gt21Av0LFC
    )
  ) %>%
  dplyr::count(
    quad_0v7,
    quad_21Av0
  )

cell_transitions

###Hsp recovery STAR vs Salmon supplemental figure

###Add SALMON
adultSAL<-read.csv('AdultContrastsSALMON_pval_LFC.csv')
larvaSAL<-read.csv('LarvContrastsSALMON_pval_LFC.csv')
names(adultSAL)[1]<-'flybaseID'
names(larvaSAL)[1]<-'flybaseID'

alldatSAL<-merge(adultSAL,larvaSAL,by = "flybaseID", all.x = TRUE) # added by = "flybaseID", all.x = TRUE) to avoid losing genes in adult comparisons due to not being in larval gut


library(tidyverse)
library(ggpubr)

hsp_recovery <- bind_rows(
  
  ## STAR
  bind_rows(
    alldat %>%
      filter(flybaseID %in% hsp) %>%
      transmute(
        flybaseID,
        Method = "STAR",
        Tissue = "Adult brain",
        x = bt21Av0LFC,
        y = gt21Av0LFC,
        sig =
          bt0v21A < 0.05 |
          gt0v21A < 0.05,
        Hsp70 = flybaseID %in% hsp70
      ),
    
    alldat %>%
      filter(flybaseID %in% hsp) %>%
      transmute(
        flybaseID,
        Method = "STAR",
        Tissue = "Larval gut",
        x = lgt21Av0LFC,
        y = gt21Av0LFC,
        sig =
          lgt0v21A < 0.05 |
          gt0v21A < 0.05,
        Hsp70 = flybaseID %in% hsp70
      ),
    
    alldat %>%
      filter(flybaseID %in% hsp) %>%
      transmute(
        flybaseID,
        Method = "STAR",
        Tissue = "Adult ovary",
        x = ot21Av0LFC,
        y = gt21Av0LFC,
        sig =
          ot0v21A < 0.05 |
          gt0v21A < 0.05,
        Hsp70 = flybaseID %in% hsp70
      )
  ),
  
  ## SALMON
  bind_rows(
    alldatSAL %>%
      filter(flybaseID %in% hsp) %>%
      transmute(
        flybaseID,
        Method = "SAL",
        Tissue = "Adult brain",
        x = bt21Av0LFC,
        y = gt21Av0LFC,
        sig =
          bt0v21A < 0.05 |
          gt0v21A < 0.05,
        Hsp70 = flybaseID %in% hsp70
      ),
    
    alldatSAL %>%
      filter(flybaseID %in% hsp) %>%
      transmute(
        flybaseID,
        Method = "SAL",
        Tissue = "Larval gut",
        x = lgt21Av0LFC,
        y = gt21Av0LFC,
        sig =
          lgt0v21A < 0.05 |
          gt0v21A < 0.05,
        Hsp70 = flybaseID %in% hsp70
      ),
    
    alldatSAL %>%
      filter(flybaseID %in% hsp) %>%
      transmute(
        flybaseID,
        Method = "SAL",
        Tissue = "Adult ovary",
        x = ot21Av0LFC,
        y = gt21Av0LFC,
        sig =
          ot0v21A < 0.05 |
          gt0v21A < 0.05,
        Hsp70 = flybaseID %in% hsp70
      )
  )
)

hsp_recovery <- hsp_recovery %>%
  mutate(
    Method = factor(
      Method,
      levels = c("STAR", "SAL")
    ),
    Tissue = factor(
      Tissue,
      levels = c(
        "Adult brain",
        "Larval gut",
        "Adult ovary"
      )
    )
  )

panel_n <- hsp_recovery %>%
  group_by(Tissue, Method) %>%
  summarize(
    n = sum(!is.na(x) & !is.na(y)),
    .groups = "drop"
  )

#pdf('plots/HspCorPlotsCorrected.pdf')

ggplot(
  hsp_recovery,
  aes(
    x = x,
    y = y,
    fill = sig,
    shape = Hsp70
  )
) +
  
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = 2,
    colour = "grey50"
  ) +
  
  geom_vline(
    xintercept = 0,
    linewidth = 0.8
  ) +
  
  geom_hline(
    yintercept = 0,
    linewidth = 0.8
  ) +
  
  geom_point(
    colour = "black",
    size = 3
  ) +
  
  geom_smooth(
    aes(group = 1),
    method = "lm",
    formula = y ~ x,
    se = TRUE,
    colour = "blue",
    fill = "blue",
    alpha = 0.3
  ) +
  geom_text(
    data = panel_n,
    aes(
      x = -3.5,
      y = 5.5,
      label = paste0("n = ", n)
    ),
    inherit.aes = FALSE,
    size = 4
  )+
  stat_cor(
    aes(
      group = 1,
      label = after_stat(r.label)
    ),
    method = "pearson"
    ) +
  
  facet_grid(
    Tissue ~ Method
  ) +
  
  scale_fill_manual(
    values = c(
      "TRUE" = "black",
      "FALSE" = "white"
    ),
    labels = c(
      "FALSE" = "FDR >= 0.05 in both conditions",
      "TRUE"  = "FDR < 0.05 in either condition"
    ),
    name = "FDR"
  ) +
  
  scale_shape_manual(
    values = c(
      "FALSE" = 21,
      "TRUE"  = 22
    ),
    labels = c(
      "FALSE" = "Other Hsp genes",
      "TRUE"  = "Hsp70 genes"
    ),
    name = "Gene class"
  ) +
  
  coord_cartesian(
    xlim = c(-4, 9),
    ylim = c(-4, 6)
  ) +
  
  labs(
    x = "Comparison lfc",
    y = "Adult gut lfc"
  ) +
  
  theme_bw() +
  
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey90")
  )
dev.off()
