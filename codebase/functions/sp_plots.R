## 2024-01-24
## F12: find the optimum clustering resolution with clustree
## https://cran.r-project.org/web/packages/clustree/vignettes/clustree.html

fp12.clustree <- function(mult_clustObj,
                          prefix_str = "integrated_snn_res.",
                          str_title = "",
                          str_plt_nr = "01_",
                          outdir) {

  clust <- clustree(mult_clustObj,
                    prefix = prefix_str,
                    layout = "sugiyama"#,
                    #node_colour = "sc3_stability"#,
                    #node_label = "percent.mt",      # col with nr: percent.mt, nCount_SCT, nFeature_SCT
                    #node_label_aggr = "mean"#,        # e.g. "max"
                    #node_colour_aggr = "median",
                    #node_colour_aggr = "mean",
                    #node_colour = "S100a8"           # best with highly variable features (VariableFeatures(obj))
                    ) +
    ggtitle(str_title) +
    theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5))

  ggsave(filename = paste0(outdir,
                           str_plt_nr,
                           str_title,
                           #as.character(substitute(mult_clustObj)),
                           "_clustree.pdf"),
         plot = clust,
         device = "pdf",
         height = 10,
         width = 8)
  return(clust)
}
#------

fp12.clustree_overlay <- function(mult_clustObj,
                          prefix_str = "integrated_snn_res.",
                          str_title = "",
                          str_plt_nr = "01_",
                          outdir) {

  clust <- clustree_overlay(mult_clustObj,
                            "pca1",
                            "pca2",
                            red_dim = "pca",
                            assay = "SCT",
                            prefix = prefix_str,
                            layout = "sugiyama") +
    ggtitle(str_title) +
    xlim(-50, 25) +
    ylim(-10, 30) +
    theme(plot.title = element_text(size = 18, face = "bold", hjust = 0.5))

  ggsave(filename = paste0(outdir,
                           str_plt_nr,
                           str_title,
                           #as.character(substitute(mult_clustObj)),
                           "_clustree_overlay.pdf"),
         plot = clust,
         device = "pdf",
        height = 10,
        width = 10)
  return(clust)
}
#--------------------------------------

## 2024-03-04
## F13: plot the SpatialDimPlot
## for datasets that have a different point size
## the "spot.radius" option works for ver 5.0.0, not for 5.1.0
fp13alt.spDimPlot_2plots_difSizePoint <- function(sp_obj,
                                               group_by_metadata_col,
                                               outdir,
                                               str_title = "",
                                               str_plt_nr = "01_") {
  ds <- list()

  for (n in 1:length(sp_obj@images) ) {
    p2 <- SpatialDimPlot(sp_obj,
                         #images = n,
                         images = names(sp_obj@images)[n],
                         label = FALSE,
                         repel = TRUE,
                         label.size = 3,
                         pt.size.factor = 0.023/sp_obj@images[[n]]@spot.radius,
                         stroke = NA,
                         combine = FALSE,   # so theme works
                         group.by = group_by_metadata_col)
    ds[n] <- p2
  }

  p3 <- cowplot::plot_grid(plotlist = ds, ncol = 3, align = "hv")  +
  labs(title = str_title) +
  theme(plot.title = element_text(hjust = 0.5))

  # to save the file
  ggsave(filename = paste0(outdir,
                           str_plt_nr,
                           "SpDimPlot_",
                           str_title,
                           ".png"),
         bg='white',
         height = 7,
         width = 12)
 p3
}
#--------------------------------------

## FP15 - redoing of FP10 function
fp15alt.clust_mrg_all <- function(clustObj,
                               cluster_res_ID,
                               out_dir,
                               reduc_to_plot = "umap",
                               str_plt_nr = "01_",
                               str_title = "",
                               integr_method = "noIntegration"){
  dp <- DimPlot(clustObj,
                #combine = TRUE,
                reduction = reduc_to_plot,
                group.by=c("genotype",
                           "orig.ident",
                           cluster_res_ID )) +
    ggtitle(paste0(str_title, "_", integr_method) ) &
    theme(plot.title = element_text(size = 12, face = "bold", hjust = 0.5))

  ggsave(filename = paste0(out_dir,
                           str_plt_nr,
                           "DimPlot_",
                           str_title,
                           reduc_to_plot,
                           ".png"),
         plot = dp,
         height = 5,
         width = 14)
  print(dp)
}
#--------------------------------------

## 2024-04-23
## FP16 - redo of FP8 function
## fix the spot diameter problem
## the "spot.radius" option works for ver 5.0.0, not for 5.1.0

fp16.spatialplot <- function(sp_obj,
                        features = c("nFeature_Spatial", "nCount_Spatial", "percent.mt"),
                        scale = "feature",
                        combine = TRUE,
                        alpha = c(1,1),
                        image.alpha = 1,
                  		spot_edge = 0.25,
                  		out_dir,
                        str_plt_nr = "01_") {
  options(scipen = -3)
  for (n in 1:length(sp_obj@images) ) {
    sp <- SpatialFeaturePlot(sp_obj, images=names(sp_obj@images)[n],
                             features = c("nFeature_Spatial", "nCount_Spatial", "percent.mt"),
                             keep.scale = scale,
                             combine = combine,
                             pt.size.factor = 0.023/sp_obj@images[[n]]@spot.radius,
                             alpha = c(1,1),
                             image.alpha = 1,
                             stroke = spot_edge,
                             crop=TRUE) +
      patchwork::plot_annotation(
        title = paste0(names(sp_obj@images[n]) ) ) &
      guides(fill=guide_colourbar(title.position="top",
                                  title.hjust = 0.5)) &
      theme(legend.text = element_text(size=5),
            legend.title = element_text(size=7),
	          legend.key.width = unit(1, "cm"),
        	  legend.key.height = unit(0.5, "cm"),
    		    #legend.position = "bottom",
        	  plot.title = element_text(size=16, hjust = 0.5, vjust = 5) )

    ggsave(filename = paste0(out_dir,
                             str_plt_nr = "01_",
                             names(sp_obj@images[n]),
                             ".png"),
           bg='white', plot = sp, height = 7, width = 12)
	print(sp)
    }
}
#-----------------------------

## F18: spatial transcriptomics plots
## separate clusters in space, different colors
## corrects for spot size
## the "spot.radius" option works for ver 5.0.0, not for 5.1.0

fp18.spDimPlot_sepClustersCol_difSizePoint_onePerPage_nores <- function(intobj, group_by_metadata_col, outdir, str="") {
  Idents(intobj) <- group_by_metadata_col
  nr_idents <- levels(Idents(intobj))
  my_cols <- c( hue_pal()(length(nr_idents)))
  resol <- substring(group_by_metadata_col, nchar(group_by_metadata_col)-3+1)
  integration <- names(intobj@reductions)[length(intobj@reductions)]

  for (n in 1:length(intobj@images) ) {
    pdf(paste0(outdir,
               str,
               "SpDimPlot_ClustCol_res",
               gsub("^.*_", "_", integration),
               "_",
               names(intobj@images)[n],
               "_res", resol, ".pdf"))

   for (i in 1:length(nr_idents)) {
     p <- SpatialDimPlot(intobj,
                         images = names(intobj@images)[n],
                         cells.highlight = CellsByIdentities(object = intobj,
                                                             idents = c(as.character(i-1)) ),
                         pt.size.factor = 0.023/intobj@images[[n]]@spot.radius,
                         facet.highlight = T,
                         combine = F,
                         cols.highlight = c(my_cols[i], "grey"),
                         alpha = c(0.9),
                         image.alpha = 1)
     print(p)
     }
    dev.off()
  }
}
#-------------------------------

## 2024-06-14
## FP22

fp20.tst <- function(sp_obj, feat, sel_img, outdir) {
  ds <- list()
  options(scipen = -3)

  for (n in 1:length(sel_img) ) {
    p2 <- SpatialFeaturePlot(sp_obj,
                             images = sel_img[n],
                             features = feat,
                             alpha = c(0.1, 1),
                             pt.size.factor = 0.023/sp_obj@images[[n]]@spot.radius,
                             combine = FALSE)
    ds[n] <- p2

  }
  p3 <- cowplot::plot_grid(plotlist = ds, ncol = 3, align = "hv")

  title <- cowplot::ggdraw() + cowplot::draw_label(unique(gsub("\\_.*", "", sel_img[n])), fontface='bold')
  cowplot::plot_grid(title, p3, ncol=1, rel_heights=c(0.01, 1))

  ggsave(filename = paste0(outdir,
                   as.character(substitute(sp_obj)), "_SpDimPlot_", ".png"),
          bg='white', plot = p3, height = 7, width = 12)
  }
#----------

fp20.tst <- function(sp_obj, feat, sel_img, outdir) {
  ds <- list()
  options(scipen = -3)

  for (n in 1:length(sel_img) ) {
    p2 <- SpatialFeaturePlot(sp_obj,
                             images = sel_img[n],
                             features = feat,
                             alpha = c(0.1, 1),
                             pt.size.factor = 0.023/sp_obj@images[[n]]@spot.radius,
                             combine = FALSE)
    ds[n] <- p2
  }

  p3 <- cowplot::plot_grid(plotlist = ds, ncol = 3, align = "hv")
}
# ----

fp22.spFeaturePlotScaled_genes <- function(object,
                                     group,
                                     group.1,
                                     group.2,
                                     feature_of_interest,
                                     group.1.title,
                                     group.2.title,
                                     legend.title){
  # subset based on input group
  Idents(object) <- group
  object_sub1 <- subset(object, idents = group.1)
  object_sub2 <- subset(object, idents = group.2)

  # find max range for feature of interest in each subgroup
  sub1_max <- max(GetAssayData(object = object_sub1, layer = "data", assay = "Spatial")[feature_of_interest, ])
  sub2_max <- max(GetAssayData(object = object_sub2, layer = "data", assay = "Spatial")[feature_of_interest, ])


  # set colors
  replicants <- c(
    "#5E4FA2",
    "#388FBA",
    "#A7DBA4",
    "#E0F298",
    "#F5FBB0",
    "#FDD27F",
    "#F78850",
    "#D8434D",
    "#AB1044"
  )

  # switch default assay for plotting
  DefaultAssay(object) <- "Spatial"

  # plot
  sel_img1 <-  names(object_sub1@images)[grepl(group.1, names(object_sub1@images))]
  sel_img2 <-  names(object_sub2@images)[grepl(group.2, names(object_sub2@images))]
  print(sel_img1)

  a <- fp20.tst(object, feature_of_interest, sel_img1, output_dirs
                #, replicants, sub1_max, sub2_max
                ) +
    ggtitle(group.1.title) +
    theme(legend.position = "right",
          legend.title = element_text(face = "italic", size = 8),
          title = element_text(size = 8),
          legend.text=element_text(size=rel(0.5) ) ) &
    scale_fill_gradientn(colours = replicants,
                         name = feature_of_interest,
                         limits = c(0, max(c(sub1_max, sub2_max))),
                         labels = scales::label_number(scale=1000, suffix = "k") )

  b <- fp20.tst(object, feature_of_interest, sel_img2, output_dirs
                #, replicants, sub1_max, sub2_max
                ) +
    ggtitle(group.2.title) +
    theme(legend.position = "right",
          legend.title = element_text(face = "italic", size = 16),
          title = element_text(size = 16),
          legend.text=element_text(size=rel(0.5))) &
    scale_fill_gradientn(
      colours = replicants,
      name = feature_of_interest,
      limits = c(0, max(c(sub1_max, sub2_max))),
      labels = scales::label_number(scale=1000, suffix = "k") )

  print(a + b + plot_layout(nrow=2, guides = "collect"))
}
#----------------------------

fp22.spFeaturePlotScaled_counts <- function(object,
                                     group,
                                     group.1,
                                     group.2,
                                     feature_of_interest,
                                     group.1.title,
                                     group.2.title,
                                     legend.title){
  # subset based on input group
  Idents(object) <- group
  object_sub1 <- subset(object, idents = group.1)
  object_sub2 <- subset(object, idents = group.2)

  # find max range for feature of interest in each subgroup
  sub1_max <- max(object_sub1[[feature_of_interest]])
  sub2_max <- max(object_sub2[[feature_of_interest]])


  # set colors
  replicants <- c(
    "#5E4FA2",
    "#388FBA",
    "#A7DBA4",
    "#E0F298",
    "#F5FBB0",
    "#FDD27F",
    "#F78850",
    "#D8434D",
    "#AB1044"
  )

  # switch default assay for plotting
  DefaultAssay(object) <- "Spatial"

  # plot
  sel_img1 <-  names(object_sub1@images)[grepl(group.1, names(object_sub1@images))]
  sel_img2 <-  names(object_sub2@images)[grepl(group.2, names(object_sub2@images))]
  print(sel_img1)

  a <- fp20.tst(object, feature_of_interest, sel_img1, output_dirs
                #, replicants, sub1_max, sub2_max
                ) +
    ggtitle(group.1.title) +
    theme(legend.position = "right",
          legend.title = element_text(face = "italic", size = 8),
          title = element_text(size = 8),
          legend.text=element_text(size=rel(0.15) ),
          legend.key.size = unit(1,"pt") ) &
    scale_fill_gradientn(colours = replicants,
                         name = feature_of_interest,
                         limits = c(0, max(c(sub1_max, sub2_max)) ),
						 breaks = c(0, round(max(c(sub1_max, sub2_max))/2),  max(c(sub1_max, sub2_max)) ) )
                         #labels = scales::label_number(scale=1000, suffix = "k") )
                         #labels = scales::label_scientific() )


  b <- fp20.tst(object, feature_of_interest, sel_img2, output_dirs
                #, replicants, sub1_max, sub2_max
                ) +
    ggtitle(group.2.title) +
    theme(legend.position = "right",
          legend.title = element_text(face = "italic", size = 16),
          title = element_text(size = 16),
          legend.text=element_text(size=unit(1, "pt")),
          legend.key.size = unit(1,"pt") ) &
    scale_fill_gradientn(
      colours = replicants,
      name = feature_of_interest,
      limits = c(0, max(c(sub1_max, sub2_max))),
	  breaks = c(0, round(max(c(sub1_max, sub2_max))/2),  max(c(sub1_max, sub2_max)) ) )
      #labels = scales::label_number(scale=1000, suffix = "k") )
                         #labels = scales::label_scientific()

  print(a + b + plot_layout(nrow=2, guides = "collect"))
}
#----------------------------

## FP26 - volcano plot, initial function without the xlim
## because sometimes it removes the label of genes too close
## to the y-axis

# This produces a Volcano plot with statistically significant p < 0.01 genes
# colored red (up-regulated) and blue (down-regulated). The top 10 most
# statistically significant and top 10 most highly regulated genes
# with an absolute average log2  fold change above 0.25  are labeled with
# their gene symbol.

# Input data is a dataframe from the Seurat FindMarkers output (with extra
# column for regulation). Meant to be iterated over the identity variable,
# which will subset the dataframe from the cluster column. Works best if the
# DGE is done without a threshold, logfc.threshold = 0, then non-
# significantly regulated genes, yet still expressed, appear as grey dots.

## modif plot to include all the labels hindered by the xlim

fp26.volcanoPlot <- function(df, identity, title) {

  # subset each cluster, calc -log10(p-adj)
  deg <- df[df$cluster == identity, ]
  deg$neglog10p <- -(log10(deg$p_val_adj))

  # filter significantly upregulated genes
  deg_up <- deg[deg$regulation == "Up", ]
  deg_up_sig <- deg_up[deg_up$p_val_adj < 0.01, ]
  deg_up_sig_fc <- deg_up_sig[deg_up_sig$avg_log2FC > 0.25, ]
  deg_up_sig_fc_topsig <- deg_up_sig_fc %>% slice_min(p_val_adj, n = 10)
  deg_up_sig_fc_topfc <- deg_up_sig_fc %>% slice_max(avg_log2FC, n = 10)
  ## at max, display 2 x 10 genes; less if they are not unique
  deg_up_tops <- rbind(deg_up_sig_fc_topsig, deg_up_sig_fc_topfc)
  deg_up_tops <- distinct(deg_up_tops)
  deg_up_tops <- deg_up_tops %>%
    distinct()

  # filter significantly downregulated genes
  deg_down <- deg[deg$regulation == "Down", ]
  deg_down_sig <- deg_down[deg_down$p_val_adj < 0.01, ]
  deg_down_sig_fc <- deg_down_sig[deg_down_sig$avg_log2FC < -0.25, ]
  deg_down_sig_fc_topsig <- deg_down_sig_fc %>% slice_min(p_val_adj, n = 10)
  deg_down_sig_fc_topfc <- deg_down_sig_fc %>% slice_min(avg_log2FC, n = 10)
  ## at max, display 2 x 10 genes; less if they are not unique
  deg_down_tops <- rbind(deg_down_sig_fc_topsig, deg_down_sig_fc_topfc)
  deg_down_tops <- deg_down_tops %>% distinct()

  # volcano plot
  vp <- ggplot( deg, aes( x = avg_log2FC,
                          y = neglog10p ) )

  vc <- vp +
    geom_point( colour = "grey") +
    geom_point( data = deg_up_sig_fc,
                colour = "#eb2a0e" ) +
    geom_point( data = deg_down_sig_fc,
                colour = "#2664ad" ) +
    geom_label_repel( data = deg_up_tops,
                      aes(label = gene),
                      colour = "#eb2a0e",
                      #fill = "white",
                      fontface = "italic",
                      size = 6,
                      force = 2,
                      nudge_x = ((max(abs(deg$avg_log2FC)))/4),
                      nudge_y = 38,
                      segment.size = 0.1,
                      segment.alpha = 0.3,
                      max.overlaps = Inf) +
    geom_label_repel( data = deg_down_tops,
                      aes(label = gene),
                      colour = "#2664ad",
                      #fill = "white",
                      fontface = "italic",
                      size = 6,
                      force = 2,
                      nudge_x = (-(max(abs(deg$avg_log2FC)))/4),
                      nudge_y = 35,
                      segment.size = 0.1,
                      segment.alpha = 0.3,
                      max.overlaps = Inf) +

    xlab( expression("avg log"[2] * "(FC)")) +
    ylab( expression("-log"[10] * "(P"[adj] * ")")) +
    #xlim( -max(abs(deg$avg_log2FC)),
    #      max(abs(deg$avg_log2FC )) ) +
    geom_hline( yintercept = -log10(0.01),
                linetype = "dashed",
                color = "grey",
                size = 0.1) +
    geom_vline( xintercept = 0.25,
                linetype = "dashed",
                color = "grey",
                size = 0.1 ) +
    geom_vline( xintercept = -0.25,
                linetype = "dashed",
                color = "grey",
                size = 0.1 ) +
    theme_classic() +
    theme( panel.grid.major = element_blank(),
           panel.grid.minor = element_blank(),
           axis.title = element_text(size = 18),
           plot.title = element_text(size = 18) ) +
    ggtitle(title)

  print(vc)
}
#---------------------------------


fp27.ORA_down <- function (df, identity, detected_genes, title) {

  # rename variable
  i <- identity

  # subset each cluster, calc -log10(p-adj)
  deg <- df[df$cluster == i,]
  deg$neglog10p <- -(log10(deg$p_val_adj))

  # filter significant
  deg_up <- deg[deg$regulation == "Up",]
  deg_up_sig <- deg_up[deg_up$p_val_adj < 0.01,]
  deg_up_sig_fc <- deg_up_sig[deg_up_sig$avg_log2FC > 0.25,]
  deg_down <- deg[deg$regulation == "Down",]
  deg_down_sig <- deg_down[deg_down$p_val_adj < 0.01,]
  deg_down_sig_fc <- deg_down_sig[deg_down_sig$avg_log2FC < -0.25,]

  # ORA downregulated
  if  (length(deg_down_sig_fc$gene) > 5) {
    ORA_down <- enrichGO(gene =  deg_down_sig_fc$gene,
                         universe = detected_genes,
                         OrgDb = org.Mm.eg.db,
                         ont = "BP",
                         keyType = "SYMBOL",
                         pAdjustMethod = "bonferroni",
                         pvalueCutoff  = 0.05,
                         qvalueCutoff  = 0.05,
                         readable      = F)

    # breakdown top GOBP terms
    ORA_down_sub <- ORA_down
    row.names(ORA_down_sub@result) <- NULL
    top_GO_down <- head(ORA_down_sub@result[,c("Description", "geneID")], n=5)
    colnames(top_GO_down) <- c("GO term", "Genes")

    # plot ORA downregulated
  if (min(ORA_down@result$p.adjust) < 0.05){
    ora_down <- dotplot(ORA_down,
                        showCategory = 15,
                        label_format = 30,
                        orderBy = "x") +
      labs(title = title,
           subtitle = paste0("Niche: ", i)) +
      theme(legend.position = "right",
            legend.box = "vertical")
      print(ora_down)

      # create table of top GOBP terms with genes
      top_GO_down %>%
        kbl() %>%
        kable_styling(bootstrap_options = c("striped",
                                            "hover",
                                            "condensed",
                                            "responsive"),
                      font_size = 12)
   }
  } else {
    print(ggplot() +
            theme_void() +
            geom_text(aes(0,0, label = "No significant downregulation")))
  }
}
#---------------------------------------

fp28.ORA_up <- function (df, identity, detected_genes, title) {

  # rename variable
  i <- identity

  # subset each cluster, calc -log10(p-adj)
  deg <- df[df$cluster == i,]
  deg$neglog10p <- -(log10(deg$p_val_adj))

  # filter significant
  deg_up <- deg[deg$regulation == "Up",]
  deg_up_sig <- deg_up[deg_up$p_val_adj < 0.01,]
  deg_up_sig_fc <- deg_up_sig[deg_up_sig$avg_log2FC > 0.25,]

  deg_down <- deg[deg$regulation == "Down",]
  deg_down_sig <- deg_down[deg_down$p_val_adj < 0.01,]
  deg_down_sig_fc <- deg_down_sig[deg_down_sig$avg_log2FC < -0.25,]

  # ORA upregulated
  if (length(deg_up_sig_fc$gene) > 5){
    ORA_up <- enrichGO(gene =  deg_up_sig_fc$gene,
                       universe = detected_genes,
                       OrgDb = org.Mm.eg.db,
                       ont = "BP",
                       keyType = "SYMBOL",
                       pAdjustMethod = "bonferroni",
                       pvalueCutoff  = 0.05,
                       qvalueCutoff  = 0.05,
                       readable      = F)

    # breakdown top GOBP terms
    ORA_up_sub <- ORA_up
    row.names(ORA_up_sub@result) <- NULL
    top_GO_up <- head(ORA_up_sub@result[,c("Description", "geneID")], n=5)
    colnames(top_GO_up) <- c("GO term", "Genes")

  # plot ORA upregulated
    if (min(ORA_up@result$p.adjust) < 0.05){
      ora_up <- dotplot(ORA_up,
                        showCategory = 15,
                        label_format = 30,
                        orderBy = "x") +
        labs(title = title,
             subtitle = paste0("Niche: ", i)) +
        theme(legend.position = "right",
              legend.box = "vertical")
      print(ora_up)

      # create table of top GOBP terms with genes
      top_GO_up %>%
        kbl() %>%
        kable_styling(bootstrap_options = c("striped",
                                            "hover",
                                            "condensed",
                                            "responsive"),
                      font_size = 12)

    }
  } else {
    print(ggplot() +
            theme_void() +
            geom_text(aes(0,0, label = "No significant upregulation")))
  }
}
#---------------------------------

fp29.GOBP_fold_enrich <- function(background_genes, genes_of_interest, plot_title) {
  GO_BP_over_rep <- enrichGO(
    gene = genes_of_interest,
    universe = background_genes,
    OrgDb = org.Mm.eg.db,
    ont = "BP",
    keyType = "SYMBOL",
    pAdjustMethod = "bonferroni",
    pvalueCutoff = 0.01,
    qvalueCutoff = 0.05,
    readable = F
  )
  df <- GO_BP_over_rep@result
  df$mapped <- sub(".*/", "", df$GeneRatio)
  df$mapped <- as.numeric(df$mapped)
  df$GO_in_background <- sub("/.*", "", df$BgRatio)
  df$GO_in_background <- as.numeric(df$GO_in_background)
  df$background_mapped <- sub(".*/", "", df$BgRatio)
  df$background_mapped <- as.numeric(df$background_mapped)
  df$Fold_enrichment <- df$Count / (df$mapped * (df$GO_in_background / df$background_mapped))
  GO_BP_over_rep@result <- df
  p <- barplot(GO_BP_over_rep,
    showCategory = 10,
    x = "Fold_enrichment",
    color = "p.adjust",
    order = T,
    title = plot_title,
    font.size = 10
  ) +
    theme(plot.title = element_text(size = 10)) +
    xlab("Fold enrichment")
  print(p)
}
