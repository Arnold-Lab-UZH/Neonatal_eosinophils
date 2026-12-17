########## This code applies DGE analysis between adult and neo P14 CO derived eosinophils ##########

##### link to libraries and functions
source("01.01.config.R")
source(file.path(base_dir,"01.03.Output_directory_output_folder_structure_generation.R"))
source(file.path(base_dir, "01.02.Packages.R"))
source(file.path(base_dir, "01.06.Functions_DEGs.R"))

### load objects 
obj <- readRDS(file.path(seurat_objects_dir,"Neo_P14_adult_eos_CO_SI_LT.rds"))

##### DEG analysis 
Idents(obj) <- "condition"

### colon CO 
DEG_to_csv_two_cond(obj,"NEO_P14_colon","adult_colon",FALSE,0.25,file.path(DEGs_tables_dir,"CO_eos_neoP14_vs_adult.csv"))

##### plot GOIs in volcano plot 
### CO
goi <- c("Cxcl2","Ccnl1","Vegfa","Adora2a","Il1r2","Ccl3","Wnt11","Cd274","Plac8","Thbs1",
                       "Cd300lf","Fth1","Mctp1","C5ar1","Cd300lb","Il5","Cfp","Aldoa","Itgb1","Lilra6",
                       "Alox5","Mmp9","C3ar1","Ccr3","Cd37","Siglece","S100a10","Ccl6","Alox5ap","Siglecf",
                       "Csf1r","Itgb2","S100a11","H2-D1","Adam8") 

volcano_DGE_showing_goi(file.path( DEGs_tables_dir,"CO_eos_neoP14_vs_adult.csv"),
                        0.1,0.05,"neo_colon","adult_colon",goi,
                        c("pink","lightblue","gray50"),c(-0.1,0.1) ,c(-5,5),
                       file.path(DEGs_plots_dir,"CO_eos_neoP14_vs_adult_volcano.svg") )

##### plot heatmap 
deg_df <- read.csv(file.path( DEGs_tables_dir,"CO_eos_neoP14_vs_adult.csv"))
genes_of_interest <- c("Siglecf","Lilra6","Clec12a","Siglece", "Cd300a","Cd300lb", # Inhibitory receptors (ITIM)
                       "Thbs1","Alox5ap","Alox5","Alox15","Pla2g7", #enzymes
                       "Vegfa","Ccl9","Il1rl1","Osm", "Ccl6", "Il5","Csf2ra","Cxcl2","Ccl3",#chemokines/cytokines
                       "Ccr1","Fgfr1","Ccr3","Cxcr4", #receptors 
                       "C3ar1","C5ar1", "Fcgr3", #complement and fc gamma 
                       "Adam8","Mmp9","Mmp25",  #MMPs 
                       "Nfkb1","Nfkb2","Nfkbie","Nfkbid","Nfkbib", #NFkb 
                       "Map2k4","Mapk3", #MapK
                       "Slc16a3","Acod1","Slc27a4","Slc7a11","Dgat1", #metabolic activity
                       "mt-Cytb","mt-Nd2","mt-Co1","mt-Nd5","mt-Nd1",#ATP synthesis 
                       "Arpc5","Arpc1b","Arpc2","Arpc4","Arpc3", #Actin dynamics
                       "Arf4","Rab2a","Rab11fip1","Arf1","Arf5" #Vesicular trafficking 
) 
gene_col <- "X"
lfc_col <- "avg_log2FC"
comparison_label <- "neo_vs_adult"
padj_col <- "p_val_adj"
value_limit <- 2

## Keep genes of interest and enforce the requested row order.
deg_df <- deg_df[match(genes_of_interest, deg_df[[gene_col]]), , drop = FALSE]
deg_df <- deg_df[!is.na(deg_df[[gene_col]]), , drop = FALSE]

## One column = one comparison.
mat <- matrix(deg_df[[lfc_col]],ncol = 1,dimnames = list(deg_df[[gene_col]], comparison_label))

## Significance stars from adjusted p-values:
## *** <= 0.001, ** <= 0.01, * <= 0.05.
padj <- deg_df[[padj_col]]
star <- rep("", nrow(deg_df))
star[!is.na(padj) & padj <= 0.001] <- "***"
star[!is.na(padj) & padj > 0.001 & padj <= 0.01] <- "**"
star[!is.na(padj) & padj > 0.01 & padj <= 0.05] <- "*"

## Symmetric colour scale around zero.
if (is.null(value_limit)) {
  value_limit <- max(abs(mat), na.rm = TRUE)
  if (!is.finite(value_limit) || value_limit == 0) value_limit <- 1
}
col_fun <- circlize::colorRamp2(
  c(-value_limit, 0, value_limit),
  c("#3B54A5","white","#F78E1E")
)

ht <- ComplexHeatmap::Heatmap(
  mat,
  name = "avg log2FC",
  col = col_fun,
  na_col = "white",
  rect_gp = grid::gpar(col = "grey85", lwd = 0.2),
  cluster_rows = FALSE,
  cluster_columns = FALSE,
  row_names_gp = grid::gpar(fontsize = 7),
  column_names_rot = 45,
  column_names_gp = grid::gpar(fontsize = 9),
  border = TRUE,
  heatmap_legend_param = list(
    title = "avg log2FC",
    legend_height = grid::unit(4, "cm")
  ),
  cell_fun = function(j, i, x, y, width, height, fill) {
    if (nzchar(star[i])) {
      grid::grid.text(star[i], x, y, gp = grid::gpar(fontsize = 7))
    }
  }
)
ComplexHeatmap::draw(ht)
