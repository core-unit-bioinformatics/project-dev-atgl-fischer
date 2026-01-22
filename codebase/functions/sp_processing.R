## F5: dimensional reduction and clustering
## WITHOUT integration
## on a merged st object
## separated the plotting because
## otherwise I can't output the plots directly to quarto

fc5.clust_mrg <- function(st_mergedObj, res_range=seq(0.1, 1, by=0.1), in_red_name="pca", out_red_name="umap"){
  clustObj <- st_mergedObj %>%
    RunPCA(features=VariableFeatures(st_mergedObj)) %T>%
    { ElbowPlot(., n = 50, reduction = in_red_name) %>% print() } %>%
    FindNeighbors(reduction = in_red_name,
                  dims = 1:30,
                  features=VariableFeatures(st_mergedObj)) %>%
    FindClusters(res = res_range) %>%
    RunUMAP(reduction = in_red_name,
            dims = 1:30,
            reduction.name = out_red_name
            #features=VariableFeatures(st_mergedObj)
            )

  return(clustObj)
}
#-------------------------------------------

## F9: all LayerIntegration procedure

fc9.LayerIntegration <- function(st_mrgObj_dimRed, integr_method, orig_red = "pca", norm_meth = "SCT", res=seq(0.1, 1, by=0.1), outdir){
    new_red <- paste0("integr_", tolower(gsub("Integration", "", integr_method) ) )

    ## increase memory, otherwise it errors out
    options(future.globals.maxSize = 8000 * 1024^2)  # asking for approx 8 Gb
    integr_obj <- IntegrateLayers(st_mrgObj_dimRed, method = integr_method,
                 orig.reduction = orig_red, normalization.method = norm_meth,
                 new.reduction = new_red,
                 verbose = F)
    integr_obj_dimRed <- fc6.clust_mrg_integr(integr_obj, integr_method, res_range=seq(0.1, 1, by=0.1), out_red_name="umap")

    ## Normalizing and scaling Spatial assay for DEG testing
    DefaultAssay(integr_obj_dimRed) <- "Spatial"
    integr_obj_dimRed  <- NormalizeData(integr_obj_dimRed)
    all_genes <- rownames(integr_obj_dimRed)
    integr_obj_dimRed <- ScaleData(integr_obj_dimRed, features = all_genes)

    ## Join layers otherwise script 3 (FindMarkers) doesn't work
    integr_obj_dimRed[["Spatial"]] <- JoinLayers(integr_obj_dimRed[["Spatial"]])
    return(integr_obj_dimRed)
}
#----------------------------------

## 2024-04-23
## F10: redo F2

fc10.load_st <- function(str.spaceranger_dir, metadata_slice) {

  # Create the Seurat object
  obj <- Load10X_Spatial(
    data.dir = paste0(str.spaceranger_dir, metadata_slice$bmfz_sample, "/outs"),
    filename = "filtered_feature_bc_matrix.h5",
    assay = "Spatial",
    slice = paste0(metadata_slice$genotype, "_", metadata_slice$sample_id),
    filter.matrix = T)


  # Add to the object metadata and rename them on the go
  add_cols <- c("orig.ident", "bmfz_sample", "genotype", "replicates")
  in_meta <- c("sample_id", "bmfz_sample", "genotype", "replicates")
  tryCatch(
    sapply(1:length(add_cols), function(i) obj@meta.data[, add_cols[i] ] <<- metadata_slice[in_meta[i]] ),
    error = function(e){print("Custom WARNING: column names renaming failed")}
    )

  obj <- SetIdent(obj, value = metadata_slice$sample_id)
  obj <- RenameCells(obj, new.names = paste(sapply(strsplit(Cells(obj), split = "-"), "[[", 1), metadata_slice$sample_id, sep = "_"))

  # Add the mitochondrial content
  obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^mt-")
  obj@meta.data$percent.mt <- round(obj@meta.data$percent.mt, digits = 1)

  ## Make some obj columns factorial - helps with plotting
  fact_cols <- c("orig.ident", "bmfz_sample", "genotype", "replicates")
  obj[[fact_cols]] <- lapply(obj[[fact_cols]], factor)

  return(obj)
}
#-----------------
