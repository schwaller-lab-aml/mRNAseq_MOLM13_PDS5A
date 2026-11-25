###### command line to perform the differential expression analysis for the Pds5a mRNAseq dataset based on MOLM13 cells
# done by Jonathan Seguin, DBM, UKBB
# Thu Sep 24 10:54:43 2026
# use of EdgeR for the DEA analysis: https://bioconductor.org/packages/release/bioc/vignettes/edgeR/inst/doc/intro.html
#
# important, use the second version of the DEA


# prepare the working environment -----------------------------------------

## load the libraries -----------------------------------------
library(edgeR)
library(xlsx)
library(readxl)
library(writexl)
library(tidyverse)
library(pheatmap)
library(RColorBrewer)
library(ggVennDiagram)
library(ggrepel)
library(openxlsx)
library(pathview)
library(MetaboSignal)
library(ggpubr)
library(ggVennDiagram)
library(clusterProfiler)

## load the functions -----------------------------------------
source("Src/DE_functions.R")

# create the ORA analysis function 
getORA <- function(dge_DEG, tmp_dir, mart, fits){
  
  if(nrow(dge_DEG) > 0){
    id_dge <- dge_DEG %>% dplyr::select(GENEID)
    
    # perform the ORA
    EnrichmentTerm_Analysis(common = id_dge$GENEID, outputDir = tmp_dir, mart = mart, isMouse = F)
    
    # find the universe
    universe <- as.data.frame(topTags(fits[[name]], n = nrow(fits[[name]])))  %>% select(GENEID)
    
    # perform the ORA with Universe
    EnrichmentTerm_Analysis(common = id_dge$GENEID, outputDir = file.path(tmp_dir, "With_Universe"), mart = mart, universe = universe$GENEID, isMouse = F)
    
    
  } else{
    print(paste0(date(), "no significant genes for ", name))
  }
  
}


# create the GSEA analysis function 
getGSEA <- function(dge_samples_name, human_prot, tmp_dir, name, list_dbs){
  
  if(!is.null(dge_samples_name)){
    if(nrow(dge_samples_name) > 0){
      
      # add entrezID information to genes
      genes_table <- merge(x = dge_samples_name$genes, y = human_prot[, 1:2], by.x = "GENEID", by.y = "ensembl_gene_id",sort = F)
      
      # change the colnames
      #colnames(genes_table)[4] = "ENTREZID"
      
      # remove the duplicates
      genes_table = genes_table[!duplicated(genes_table$GENEID), ]
      genes_table = genes_table[!duplicated(genes_table$ENTREZID), ]
      
      # select fits with known genes
      dge_samples_name_sel = dge_samples_name[rownames(dge_samples_name) %in% genes_table$GENEID, ]
      
      # replace genes information
      dge_samples_name_sel$genes <- merge(x = dge_samples_name_sel$genes, y = genes_table[, c(1,4)], by = "GENEID" ,sort = F)
      
      # perform the GO analysis
      GSEA_GO(fit = dge_samples_name_sel, path = tmp_dir, filename = paste0(name, "GSEA_GO.xlsx"), OrgDb = org.Hs.eg.db)
      
      # perform the KEGG analysis
      GSEA_KEGG(fit = dge_samples_name_sel, path = tmp_dir, filename = paste0(name, "GSEA_KEGG.xlsx"), OrgDb = org.Hs.eg.db, organism = "hsa")
      
      # perform the Msig analysis
      GSEA_hallmark(fit = dge_samples_name_sel, path = tmp_dir, 
                    filename =  paste0(name, "GSEA_Msig.xlsx"), list_dbs = list_dbs)
      
      
    }
  } 
  
  
}


# create the GSEAresult object from fgsea result 
# adapted from DOSE:::GSEA_fgsea function
getGSEAResult <- function(fgseaRes){
  
  # convert to the gseaResult object
  p.adj <- fgseaRes$padj
  qvalues <- DOSE:::calculate_qvalue(fgseaRes$pval)
  # Description <- TERM2NAME(fgseaRes$pathway, USER_DATA)
  Description <- fgseaRes$pathway
  params <- list(pvalueCutoff = 0.05,  exponent = 1, 
                 minGSSize = 1, maxGSSize = length(geneList_GSEA)-1)
  res <- data.frame(ID = Description, Description = Description, 
                    setSize = fgseaRes$size, enrichmentScore = fgseaRes$ES, 
                    NES = fgseaRes$NES, pvalue = fgseaRes$pval, p.adjust = p.adj, 
                    qvalue = qvalues, stringsAsFactors = FALSE)
  res <- res[!is.na(res$pvalue), ]
  #res <- res[res$pvalue <= pvalueCutoff, ]
  #res <- res[res$p.adjust <= pvalueCutoff, ]
  idx <- order(res$p.adjust, -abs(res$NES), decreasing = FALSE)
  res <- res[idx, ]
  if (nrow(res) == 0) {
    message("no term enriched found!")
    return(new("gseaResult", result = res, geneSets = custom_pathways, 
               geneList = geneList_GSEA, params = params, readable = FALSE))
  } else{
    row.names(res) <- res$ID
    observed_info <- lapply(custom_pathways[res$Description], function(gs) DOSE:::gseaScores(geneSet = gs, 
                                                                                             geneList = geneList_GSEA, exponent = 1))
    ledge <- DOSE:::leading_edge(observed_info)
    res$rank <- ledge$rank
    res$leading_edge <- ledge$leading_edge
    res$core_enrichment <- sapply(ledge$core_enrichment, paste0, 
                                  collapse = "/")
    gseaResult_custom <- new("gseaResult", result = res, geneSets = custom_pathways, geneList = geneList_GSEA, 
                             params = params, readable = FALSE)
    
    # return the object
    return(gseaResult_custom)
  }
  
  
  
}


# perform the GSEA analyses for the custom pathways
getGSEA_custom <- function(custom_pathways, geneList_GSEA, Dir_custom, name){
  
  # perform the GSEA analysis
  #fgseaRes <- fgsea(pathways = custom_pathways, stats = geneList_GSEA,  nPermSimple = 5000)
  
  #test <- stack(custom_pathways)[, c(2, 1)]
  
  # get the corresponding gseaResult object
  #gseaResult_custom <- getGSEAResult(fgseaRes = fgseaRes)
  gseaResult_custom <- clusterProfiler::GSEA(geneList = geneList_GSEA, TERM2GENE = stack(custom_pathways)[, c(2, 1)],
                            method = "multilevel", eps = 0)
  
  # create the custom GSEA output dir
  plotDir_GSEA <- create_dir(path = file.path(Dir_custom, name))
  
  # plot the enrichment
  for(enrich in names(custom_pathways)){
    
    # message for the pathway analysis
    print(paste0(date(), ": Analysis of ", enrich, " in progress..."))
    
    # define the filename
    filename <- gsub(pattern = " ", replacement = "_", enrich)
    filename = paste0("GSEA_", filename, "_", name)
    
    # save the enrichment in the pdf
    saveFigures(fileName = filename, ggplot = plotEnrichment(custom_pathways[[enrich]], geneList_GSEA) + 
                  labs(title = enrich), dirPlot = plotDir_GSEA, A4 = T)
    
    # create the gseaplot2 figure
    gsea_plot2 <- gseaplot2(gseaResult_custom, geneSetID = enrich, title = enrich)
    
    # save the figure in files
    saveFigures(fileName = paste0("gseaplot2_", filename), ggplot = gsea_plot2, 
                dirPlot = plotDir_GSEA, A4 = T)
    
    print(paste0(date(), ": Analysis of ", enrich, " done."))
    
    
  }
  
  # save the fGSEA results in excel file
  write_xlsx(gseaResult_custom@result, path = file.path(plotDir_GSEA, paste0("GSEA_custom_result_", name, ".xlsx")))
  
  # return the fGSEA result 
  return(gseaResult_custom)
}



# create GSEAplot2 for the Federica's paper
saveGseaPlot2_paper <- function(gseaResult_custom, geneSetID, Dir_custom){
  
  # update the theme
  updated_theme <- theme(plot.title = element_text(hjust = 0.2, size = 30),
                         axis.title = element_text(size = 22),
                         axis.text = element_text(size = 20))
  
  # create the plot
  plot <- gseaplot2(x = gseaResult_custom, geneSetID = geneSetID, title = geneSetID)
  
  # update the plot
  plot[[1]] = plot[[1]] + updated_theme
  plot[[3]] = plot[[3]] + updated_theme
  
  # save the plot in the files
  saveFigures(fileName = paste0("gseaplot2_GSEA_", gsub(pattern = " ", replacement = "_", geneSetID), "_paper_fig"),
              ggplot = plot, dirPlot = Dir_custom, A4 = T)
  
}


######   function to draw the volcanoplot for the paper
#   dgeobject, DGELRT or dataframe object, contains the Differential expression analysis done by EdgeR
#   FC, numeric value, indicate a threshold for the FC (NULL by default, and not implemented yet)
#   FDR, numeric value, threshold to change the color according to the FDR (0.05 by default)
#   genes, vector of character, genes names (SYMBOL) to display on the volcanoplot (NULL by default, see addGenes parameters)
#   addGenes, boolean value, indicate if genes must be added (TRUE by default, add significant genes by default)
#   setAxis, boolean value, indicate if we want to set the FC axis to be symetrical (FALSE by defaults)
#   nbGenes, numeric value, indicate the number of significant genes to display (NULL by default)
#   yaxis, numeric values, vector object, must indicate the limit for the y-axis with 2 values (minimal and maximal), NULL by default
#####
getVolcanoplot_paper <-  function(dgeobject, FC = 0, FDR= 0.05, genes = NULL,  addGenes = T, setAxis = F, nbGenes = NULL, yaxis = NULL, title = NULL){
  
  #### check the parameters
  
  # check dgeobject
  if(class(dgeobject) == "DGELRT"){
    dge_DEG <- as.data.frame(topTags(dgeobject, n = nrow(dgeobject)))
  } else if(is.data.frame(dgeobject)){
    dge_DEG <- dgeobject
  } else stop("dgeobject is not a dataframe or a DGELRT object (see EdgeR package documentation for more details")
  
  # check FDR
  if(!is.numeric(FDR)) stop("FDR must be numeric")
  
  # check genes
  if(!is.logical(addGenes)) stop("addGenes must be boolean")
  if(addGenes & (!is.null(genes))){
    if(is.character(genes)){
      if(!is.vector(genes)) stop("genes must be a vector")
    } else stop("genes must contain character")
  }
  
  # check setAxis
  if(!is.logical(setAxis)) stop("setAxis must be boolean")
  
  # check the nbGenes
  if(addGenes & (!is.null(nbGenes))){
    if(!is.numeric(nbGenes)) stop("nbGenes must be numeric")
  }
  
  
  # add the colors
  dge_DEG$color <- "gray60"
  dge_DEG$color[(dge_DEG$FDR <= FDR) & (dge_DEG$logFC <= -FC)] <- "darkblue"
  dge_DEG$color[(dge_DEG$FDR <= FDR) & (dge_DEG$logFC >= FC)] <- "red"
  
  
  # count the DEG
  list_count_DEG <- list("Up" = nrow(filter(dge_DEG, color == "red")),
                         "Down" = nrow(filter(dge_DEG, color == "darkblue")))
  
  
  # select genes to display
  if(addGenes){
    
    # select the genes
    if(is.null(genes)){
      all_genes <- dge_DEG$SYMBOL[dge_DEG$FDR <= FDR]  
    }
    
    # select genes according to the count
    if(!is.null(nbGenes)){
      
      # select the dataframe according to the FDR
      tmp_data <- dge_DEG[dge_DEG$FDR <= FDR,]  
      
      # select the ordered genes
      tmp_genes <- tmp_data$SYMBOL[order(tmp_data$FDR)]
      
      # remove genes already selected
      if(!is.null(genes)) tmp_genes <- tmp_genes[!(tmp_genes %in% genes)]
      
      # select the genes according to the nbGenes
      if(nbGenes < length(tmp_genes)){
        tmp_genes <- head(tmp_genes, n= nbGenes)
      }
      
      # concatenate the genes
      if(!is.null(genes)){
        genes <- c(genes, tmp_genes)
      } else genes <- tmp_genes
    } else if(is.null(genes)) genes <- all_genes
  }
  
  # get limits to axis
  val_yaxis <- max(-log10(dge_DEG$FDR))
  
  volcano <- ggplot(dge_DEG, aes(x=logFC, y=-log10(FDR), color=color)) + 
    theme_bw() + geom_point(alpha=0.3, color=dge_DEG$color, size = 5) +
    geom_hline(yintercept = -log10(FDR)) + 
    #geom_text(x = min(dge_DEG$logFC), y = val_yaxis, label= paste0("# down = ", list_count_DEG$Down), color = "darkblue", hjust = 0, size = 8, family = "sans") +
    #geom_text(x = max(dge_DEG$logFC), y = val_yaxis, label= paste0("# up = ", list_count_DEG$Up), color = "red", hjust = 1, size = 8, family = "sans") +
    annotate(geom = "text", x = min(dge_DEG$logFC), y = val_yaxis, label= paste0("# down = ", list_count_DEG$Down), color = "darkblue", hjust = 0, size = 8, family = "sans") +
    annotate(geom = "text", x = max(dge_DEG$logFC), y = val_yaxis, label= paste0("# up = ", list_count_DEG$Up), color = "red", hjust = 1, size = 8, family = "sans") +
    theme(plot.title = element_text(hjust = 0.5, size = 30),
          axis.title = element_text(size = 22, colour = "black"),
          axis.text = element_text(size = 20, colour = "black"),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_blank(),
          panel.border = element_rect(colour = "black", linewidth = 1)) +
    xlab("log2 (FC)") + ylab("-log10 (FDR)")
  
  # add genes  
  if(addGenes){
    volcano <- volcano +
      geom_text_repel(data=subset(dge_DEG[dge_DEG$SYMBOL %in% genes,]), 
                      color="black", aes(label=SYMBOL), size = 8) + #, min.segment.length = Inf)
      geom_point(data = subset(dge_DEG[dge_DEG$SYMBOL %in% genes,]), 
                 aes(x = logFC, y = -log10(FDR)), shape = 21, fill = NA, 
                 colour = "black", size = 3, stroke = 0.8, inherit.aes = F)
  } 
  
  
  # set the x-axis
  if(setAxis){
    
    # get the max values
    max_x <- ceiling(max(na.omit(abs(dge_DEG$logFC))))
    volcano <- volcano + xlim(-max_x, max_x)
  }
  #volcano <- volcano + ggtitle(title)
  
  # set the y-axis
  if(!is.null(yaxis)){
    volcano <- volcano + ylim(yaxis)
  }
  
  # add the title
  if(!is.null(title)){
    volcano <- volcano + ggtitle(title)
  }
  
  # add lines according to the FC
  if(FC != 0){
    volcano <- volcano + geom_vline(xintercept = FC)
    volcano <- volcano + geom_vline(xintercept = -FC)
    
  } else {
    volcano <- volcano + geom_vline(xintercept = 0) 
    
  }
  
  
  # return the plot
  return(volcano)
}

# function to create the waterfall plot
getWaterfallPlot <- function(tmp.res, genes, ggtitle){
  
  # order it based on logFC
  tmp.res <- dplyr::arrange(tmp.res, desc(abs(logFC)))
  
  # add rank
  tmp.res$rank = 1:nrow(tmp.res)
  
  # add gene names
  tmp.res$text = rownames(tmp.res)
  
  # picked genes of interest
  tmp.res$picked= tmp.res$text %in% genes
  
  # set the colors
  tmp.res$color <- ifelse(tmp.res$picked, "red3", "black")
  table(tmp.res$picked)
  waterfall <- ggplot(as.data.frame(tmp.res),aes(x=rank,y=abs(logFC),label = text, color = color))+
    geom_point(size=3) + scale_color_identity() +
    theme_classic() + ylab("logFC") +
    geom_text_repel(data=tmp.res[tmp.res$picked,], # & tmp.res$rank <=20
                    max.overlaps = 50,
                    segment.color = 'grey50')+
    ggtitle(ggtitle)
  
  # return the waterfall plot
  return(waterfall)
  
}




## create the object -----------------------------------------

# create the output directory
out_dir <- create_dir("Output/DEA")

# create the output directory for the plot
out_dir_plot <- create_dir("Output/DEA/Plot")

# create the output directory for the RDS file
out_dir_rds <- create_dir("Output/DEA/Rds")

# load the dgeList object
dge <- readRDS(file = "../Snakemake/Any/ensdb112_dgel.rds")

# export the count table
write.table(dge$counts, file = "Rds/counts_RNAseq_MOLM13_sgPDS5A_hg38.txt", sep = "\t", quote = F, col.names = T, row.names = T)


# get human gene information
human_prot <- readRDS(file = "Rds/human_prot.rds") # issue

# Palette with 20 colors (+black and white) that do not conflict so much, adapted from https://sashat.me/2017/01/11/list-of-20-simple-distinct-colors/
myPalette2 <-  c('#e6194b', '#4363d8', '#3cb44b', '#984EA3', '#f58231', '#ffe119', '#F781BF', '#808080', '#98BFDB', '#bcf60c', '#008080', '#e6beff', '#E5C494', '#000075', '#CD00CD', '#aaffc3', '#808000', '#9a6324', '#fffac8', '#800000', '#000000', '#ffffff')

# initialize the mart object
mart <- biomaRt::useMart(biomart = "ENSEMBL_MART_ENSEMBL",
                         dataset = "mmusculus_gene_ensembl")

# select the gene names
master_list_Crispr <- c("Baz1a", "Cd300lb", "Cd37", "Cd63", "Chd9", "Cnbp", "Dgkg",
                        "Dsp", "Epha7", "Erlin1", "Esco2", "Fgr", "Gas7", "Gfi1",
                        "Hipk3", "Hoxa9", "Hpgd", "Igf2bp3", "Inppl1", 
                        "Meis1", "Nipbl", "Nrg4", "Nxt2", "Olfm4", "Pbx3", "Pde3b",
                        "Pds5a", "Pecam1", "Rev1", "Rnf220", "Sgk3", "Sh3kbp1", 
                        "Slc38a1", "Tln1", "Tm7sf3", "Tsc22d2", "Vcam1")


# prepare the DGEList object -----------------------------------------

# display the density plots
dt_density <- stack(as.data.frame(dge$counts))
density_plot <- ggplot(dt_density, aes(x = log(values), colour = ind)) + 
  geom_density() + theme_bw()
saveFigures(fileName = "density_beforeFiltering", ggplot = density_plot, 
            dirPlot = out_dir_plot, A4 = T)

# create a new dge list to have the group for the comparisons
dge2 <- DGEList(counts = dge$counts, samples = dge$samples, genes = dge$genes, group = dge$samples$SampleGroup)
dge2$samples = dge2$samples[, !grepl(pattern = ".1", colnames(dge2$samples), fixed = T)]

# filter the genes based on the 10 reads
keep <- rowSums(dge2$counts) > 10

# display the density plots
dt_density <- stack(as.data.frame(dge$counts)[keep,])
density_plot <- ggplot(dt_density, aes(x = log(values), colour = ind)) + 
  geom_density() + theme_bw()
saveFigures(fileName = "density_Filtering_10reads", ggplot = density_plot, 
            dirPlot = out_dir_plot, A4 = T)

# filter the genes
keep_filter <- filterByExpr(dge2)

# display the density plots
dt_density <- stack(as.data.frame(dge$counts)[keep_filter,])
density_plot <- ggplot(dt_density, aes(x = log(values), colour = ind)) + 
  geom_density() + theme_bw()
saveFigures(fileName = "density_Filtering_EdgeRfunction", ggplot = density_plot, 
            dirPlot = out_dir_plot, A4 = T)


# filter the genes based on the filtering function
dge2 <- dge2[keep_filter, ]

# check the genes in the dge2 object
table(dge2$genes$GENEID %in% c(human_prot$ensembl_gene_id[human_prot$external_gene_name %in% c("HOXA9", "MEIS1", "PDS5A", "PBX3", "MYC")], "MOLM13_KMT2A_MLLT3_1", "MOLM13_KMT2A_MLLT3_2"))
# FALSE  TRUE 
# 15514     6

# perform the normalization
dge2 <- normLibSizes(dge2)


# perform the data exploration -----------------------------------------

# calculate the logCpm
log2cpm <- cpm(dge2, log = T, prior.count = 8)
png(file.path(out_dir_plot, "densities.png"))
plotDensities(log2cpm, legend = "topright")
abline(v=2)
dev.off()

# perform the PCA
savePCA(dge2, plotDir = out_dir_plot)
savePCA(dge2, plotDir = out_dir_plot, theme_bw = T, extensionName = "_paper")

# perform the PCA based on density cutoff
savePCA(dge2[rowSums(log2cpm > 1) >= 2,], plotDir = out_dir_plot, extensionName = "_log2cpm")


## do the PCA only with treatment2 -----------------------------------------

# create the dgelist without the treatment1
dge2_woTreatment1 <- dge2[, !grepl(pattern = "Treatment1", colnames(dge2))]

# create the output directory
out_dir_plot_woTreatment1 <- create_dir(file.path(out_dir_plot, "WoTreatment1"))

# calculate the logCpm
log2cpm_woTreat1 <- cpm(dge2_woTreatment1, log = T, prior.count = 8)
png(file.path(out_dir_plot_woTreatment1, "densities.png"))
plotDensities(log2cpm, legend = "topright")
abline(v=2)
dev.off()

# perform the PCA
savePCA(dge2_woTreatment1, plotDir = out_dir_plot_woTreatment1)
savePCA(dge2_woTreatment1, plotDir = out_dir_plot_woTreatment1, theme_bw = T, extensionName = "_paper")

# perform the PCA based on density cutoff
savePCA(log2cpm_woTreat1[rowSums(log2cpm_woTreat1 > 1) >= 2,], plotDir = out_dir_plot_woTreatment1, extensionName = "_log2cpm")



# Perform the differential expression analysis ----------------------------

# create the model matrix
moma <- model.matrix(~ 0 + SampleGroup, data=dge2$samples) # ~ 0 + SampleGroup
colnames(moma) <- sub("SampleGroup", "", colnames(moma))

## filtering of lowly expressed genes                                                                                       
## based on the figures plotDensity above                                                                                               
#dge2 <- dge2[rowSums(log2cpm > 1) >= 2,]                                                                                     
dge2$samples$lib.size <- colSums(dge2$counts)                                                                                 
dge2 <- calcNormFactors(dge2)                                                                                                
dge2 <- estimateDisp(dge2, design=moma)   
saveRDS(dge2, file= file.path(out_dir_rds,"EnsemblGenes.DGEList.filtered.rds"))  

# estimating the dispersion
dge2$common.dispersion
png(file.path(out_dir_plot, "plotBCV_dispersion.png"))
plotBCV(dge2)
dev.off()


# prepare the contrasts
contrasts.matrix <- makeContrasts(
  
  # Treatment1 comparison
  Treatment1vsControl = Treatment1 - Control,
  
  # Treatment1 comparison
  Treatment2vsControl = Treatment2 - Control,
  
  # save the levels
  levels = moma
)

# save the contrast 
saveRDS(contrasts.matrix, file = "Output/DEA/Rds/contrasts.matrix.rds")


## based on glm test ----------------------------

# calculate the fit
fit <- glmQLFit(dge2, design = moma)

# save the fit 
saveRDS(fit, file = "Output/DEA/Rds/fit_glmQLFit_v2.rds")

# create the pdf 
pdf(file.path(out_dir_plot, "DE_analysis_glmQLFit_DEA.pdf"), width = 6, height = 6)

# prepare the variable
decideTestsDGE_glmQLFit = NULL
fits <- list()
for (i in 1:ncol(contrasts.matrix)) {
  
  # select the contrasts
  contr.name <- colnames(contrasts.matrix)[i]
  message("   Working on ... ", contr.name)
  ## Subset samples
  #dge.temp <- dge[, dge$samples$group %in% names(which(contrasts.matrix[,i] != 0))]
  
  ## Redo TMM normalization
  #dge.temp <- calcNormFactors(dge.temp) 
  ## After TMM normalization
  #log2cpm.temp <- edgeR::cpm(dge.temp, log=TRUE, normalized.lib.sizes=TRUE)
  
  # perform the differential expression test
  qlf <- glmQLFTest(fit, contrast = contrasts.matrix[, contr.name])
  
  # plot the MD
  plotMD(qlf)
  
  
  # DE genes
  print(table(de <- decideTests.DGELRT(qlf)))
  decideT =  table(de <- decideTests.DGELRT(qlf))
  
  if (length(decideT)!= 3) {
    if ('-1'%in%names(decideT)==F) {
      decideT['-1'] = 0
      
    } 
    
    if ('1'%in%names(decideT)==F) {
      decideT['1'] = 0
    } 
    
    decideT = decideT[c('-1','0','1')]
    
  }
  
  decideTestsDGE_glmQLFit = rbind(decideTestsDGE_glmQLFit, decideT)
  
  
  ## MA plot
  detags <- rownames(dge)[as.logical(de)]
  plotSmear(qlf, de.tags=detags, main=contr.name)
  abline(h=c(-1, 1), col=myPalette2[2])
  
  ## add results to list
  fits[[contr.name]] <- qlf
  rm(qlf)
  
  ## add info needed by Shiny app
  fits[[contr.name]]$contrasts <- contrasts.matrix[names(which(contrasts.matrix[,i] != 0)), i, drop=FALSE]
  
}
dev.off()

# save the fits
# Save for shiny-app
saveRDS(fits, file=file.path(out_dir_rds, "edgeR_fits_results_DEA_2.rds"))


## export DEA results in excel file ----------------------------

# initialize the lists
list_dt_result <- NULL
names_fit <- NULL

# do the fit for each comparison
for(name in names(fits)){
  
  # add the name
  names_fit = c(names_fit, name)
  
  # save the list of data.frame
  list_dt_result = c(list_dt_result, list(as.data.frame(topTags(fits[[name]], n=nrow(fits[[name]])))))
  
}

# add the names
names(list_dt_result) = names_fit

# save in excel files
write_xlsx(list_dt_result, path = file.path(out_dir_rds, "list_dt_result.xlsx"))

# save the treatment 2 dt
dt_treatment2 <- list_dt_result$Treatment2vsControl

# select the DEGs
list_DEG_treatment <- list("All" = dt_treatment2,
                           "Down" = as.data.frame(unique(dt_treatment2 %>% dplyr::filter(FDR <= 0.05) %>% dplyr::filter(logFC < 0) %>% dplyr::pull(SYMBOL))),
                           "Down, FC < -0.5" = as.data.frame(unique(dt_treatment2 %>% dplyr::filter(FDR <= 0.05) %>% dplyr::filter(logFC < -0.5) %>% dplyr::pull(SYMBOL))),
                           "Up" = as.data.frame(unique(dt_treatment2 %>% dplyr::filter(FDR <= 0.05) %>% dplyr::filter(logFC > 0) %>% dplyr::pull(SYMBOL))),
                           "Up, FC > 0.5" = as.data.frame(unique(dt_treatment2 %>% dplyr::filter(FDR <= 0.05) %>% dplyr::filter(logFC > 0.5) %>% dplyr::pull(SYMBOL))))

# save in excel file
write_xlsx(list_DEG_treatment, path = file.path(out_dir_rds, "list_DEG_treatment.xlsx"))

# perform the pathway analysis -------------------------------------------------

# load the fits
fits <- readRDS(file = file.path(out_dir_rds,"edgeR_fits_results_DEA_2.rds"))


## perform the GSEA -------------------------------------------------

# perform the GSEA analysis
outDir_GSEA <- create_dir(file.path(out_dir, "GSEA2"))

# create the list of dbs
list_dbs <- paste0("Hs.", c("H", paste0("c", 2:7)))

# save the DEG in excel files
for(name in names(fits)){
  
  # print the message
  print(paste0(date(), ": start GSEA for ", name))
  
  # create the tmp directory
  tmp_dir <- create_dir(file.path(outDir_GSEA, name))
  
  # select the dge_samples_list
  dge_samples_name <- fits[[name]]
  
  # do the GSEA analysis
  getGSEA(dge_samples_name = dge_samples_name, human_prot = human_prot,
          tmp_dir = tmp_dir, name = name, list_dbs = list_dbs)
  
  #GSEA_hallmark(fit = dge_samples_name, list_dbs = list_dbs, filename = , path = tmp_dir)
  
  # remove genes with unknown associated proteins (names starting with Gm) 
  kept_genes <- human_prot$ensembl_gene_id[grep(pattern = "^Gm", human_prot$external_gene_name, invert = T)]
  dge_samples_name = dge_samples_name[rownames(dge_samples_name) %in% kept_genes, ]
  
  # update the tmp_dir
  tmp_dir = paste0(tmp_dir, "_wo_Gm_genes")
  
  # do the GSEA analysis
  getGSEA(dge_samples_name = dge_samples_name, human_prot = human_prot,
          tmp_dir = tmp_dir, name = name, list_dbs = list_dbs)
  
  print(paste0(date(), ": end GSEA for ", name))
}


## perform the ORA -------------------------------------------------

# create the ORA pathways
outDir_ORA <- create_dir(file.path(out_dir, "ORA"))

# save the DEG in excel files
for(name in names(fits)){
  
  # print the message
  print(paste0(date(), ": start ORA for ", name))
  
  # create the tmp directory
  tmp_dir <- create_dir(file.path(outDir_ORA, name))
  
  
  # select the DEG ensembl ID
  dge_DEG <- as.data.frame(topTags(fits[[name]], n = nrow(fits[[name]]), p.value = 0.05))
  
  # perform the ORA
  getORA(dge_DEG = dge_DEG, tmp_dir = tmp_dir, mart = mart, fits = fits)
  
  # perform for the Down genes
  down_dge_DEG <- dge_DEG[dge_DEG$logFC < 0, ]  
  getORA(dge_DEG = down_dge_DEG, tmp_dir = create_dir(file.path(tmp_dir, "Down")), mart = mart, fits = fits)
  
  # perform for the Up genes
  up_dge_DEG <- dge_DEG[dge_DEG$logFC > 0, ]  
  getORA(dge_DEG = up_dge_DEG, tmp_dir = create_dir(file.path(tmp_dir, "Up")), mart = mart, fits = fits)
  
  
  # remove genes with unknown associated proteins (names starting with Gm)
  kept_genes <- human_prot$ensembl_gene_id[grep(pattern = "^Gm", human_prot$external_gene_name, invert = T)]
  dge_DEG = dge_DEG[dge_DEG$GENEID %in% kept_genes, ]
  
  
  # update the tmp_dir
  tmp_dir = paste0(tmp_dir, "_wo_Gm_genes")
  
  # perform the ORA
  getORA(dge_DEG = dge_DEG, tmp_dir = tmp_dir, mart = mart, fits = fits)
  
  # perform for the Down genes
  down_dge_DEG <- dge_DEG[dge_DEG$logFC < 0, ]  
  getORA(dge_DEG = down_dge_DEG, tmp_dir = create_dir(file.path(tmp_dir, "Down")), mart = mart, fits = fits)
  
  # perform for the Up genes
  up_dge_DEG <- dge_DEG[dge_DEG$logFC > 0, ]  
  getORA(dge_DEG = up_dge_DEG, tmp_dir = create_dir(file.path(tmp_dir, "Up")), mart = mart, fits = fits)
  
  # print the message
  print(paste0(date(), ": end ORA for ", name))
  
}   



## prepare the custom GSEA -------------------------------------------------

### prepare the custom GSEA from first list of paper -------------------------------------------------

# load the mouse ChIPseq
mm_Chip <- read_excel(path = "External_Data/Slany_paper/Hoxa9/ba025866-suppl2.xlsx")
gc()

## correct delay in the column by taking all ENSMUG id
# select columns with ENSEMBL Id
id_ens <- apply(mm_Chip, 2, function(x)length(grep(pattern = "ENSMUSG", x = x)) > 0)

# concatenate the gene
genes_mm_Chip <- as.vector(unlist(mm_Chip[, id_ens]))
# keep only the ensembl ID
genes_mm_Chip = unique(genes_mm_Chip[grep(pattern = "ENSMUSG", genes_mm_Chip)])

# load the human ChIPseq
#mm_Chip <- read.xlsx2(file = "External_Data/Slany_paper/ba025866-suppl2.xlsx", 
#                     sheetIndex = 1, header = T)
hs_Chip <- read_excel(path = "External_Data/Slany_paper/Hoxa9/ba025866-suppl3.xlsx")
gc()

## correct delay in the column by taking all ENSMUG id
# select columns with ENSEMBL Id
id_ens <- apply(hs_Chip, 2, function(x)length(grep(pattern = "ENSG", x = x)) > 0)

# concatenate the gene
genes_hs_Chip <- as.vector(unlist(hs_Chip[, id_ens]))
# keep only the ensembl ID
genes_hs_Chip = unique(genes_hs_Chip[grep(pattern = "ENSG", genes_hs_Chip)])
# find orthologous genes
ortho <-  readRDS("Rds/ortho.rds")

# select known orthologous genes
ortho_genes <-  ortho[ortho$ensembl_gene_id %in% genes_hs_Chip, ]

# select human genes close to the promoter
genes_hs_Chip_prom <- unique(hs_Chip$`Nearest Ensembl`[grep(pattern = "promoter", hs_Chip$Annotation)])
ortho_genes_prom <-  ortho[ortho$ensembl_gene_id %in% genes_hs_Chip_prom, ]

# load the RNAseq results
hoxa9_activated <- read_excel(path = "External_Data/Slany_paper/Hoxa9/ba025866-suppl4.xlsx", 
                              sheet = "Hoxa9_activated")
hoxa9_activated_ensID <- unique(ortho$ensembl_gene_id[toupper(ortho$mmusculus_homolog_associated_gene_name) %in% toupper(hoxa9_activated$gene_short_name)])
hoxa9_repressed <- read_excel(path = "External_Data/Slany_paper/Hoxa9/ba025866-suppl4.xlsx", 
                              sheet = "Hoxa9_repressed")
hoxa9_repressed_ensID <- unique(ortho$ensembl_gene_id[toupper(ortho$mmusculus_homolog_associated_gene_name) %in% toupper(hoxa9_repressed$gene_short_name)])



# load the RNAseq results for Meis1 from Slany's paper
Meis1_induced <- read_excel(path = "External_Data/Slany_paper/Meis1/Slany-Meis-HoxA9-Haematologica-2022-10643-Supplementary Files-79455-1-10-20221027.xlsx", 
                            sheet = "Meis_induced")
Meis1_induced_ensID <- unique(ortho$ensembl_gene_id[toupper(ortho$mmusculus_homolog_associated_gene_name) %in% toupper(unique(Meis1_induced$...5))])
Meis1_repressed <- read_excel(path = "External_Data/Slany_paper/Meis1/Slany-Meis-HoxA9-Haematologica-2022-10643-Supplementary Files-79455-1-10-20221027.xlsx", 
                              sheet = "Meis_repressed")
Meis1_repressed_ensID <- unique(ortho$ensembl_gene_id[toupper(ortho$mmusculus_homolog_associated_gene_name) %in% toupper(unique(Meis1_repressed$...5))])


# create the custom pathway for the common up genes for Meis1 and Hoxa9
Meis1_Hoxa9_up_comp <- read_excel(path = "External_Data/Slany_paper/Meis1/Slany-Meis-HoxA9-Haematologica-2022-10643-Supplementary Files-79455-1-10-20221027.xlsx", 
                                  sheet = "Meis_HoxA9_up_comparison")
Meis1_Hoxa9_up_comp = intersect(Meis1_Hoxa9_up_comp$Meis_genes_activated, Meis1_Hoxa9_up_comp$HoxA9_genes_activated)
Meis1_Hoxa9_up_comp_ensID <- unique(ortho$ensembl_gene_id[toupper(ortho$mmusculus_homolog_associated_gene_name) %in% toupper(Meis1_Hoxa9_up_comp)])

Meis1_Hoxa9_down_comp <- read_excel(path = "External_Data/Slany_paper/Meis1/Slany-Meis-HoxA9-Haematologica-2022-10643-Supplementary Files-79455-1-10-20221027.xlsx", 
                                    sheet = "Meis_HoxA9_down_comparison")
Meis1_Hoxa9_down_comp = intersect(Meis1_Hoxa9_down_comp$Meis_genes_repressed, Meis1_Hoxa9_down_comp$HoxA9_genes_repressed)
Meis1_Hoxa9_down_comp_ensID <- unique(ortho$ensembl_gene_id[toupper(ortho$mmusculus_homolog_associated_gene_name) %in% toupper(Meis1_Hoxa9_down_comp)])


# load the hallmark myc target list
H_MYC_v1_EnsID <- human_prot$ensembl_gene_id[human_prot$entrezgene_id %in% Hs.H$HALLMARK_MYC_TARGETS_V1]
H_MYC_v2_EnsID <- human_prot$ensembl_gene_id[human_prot$entrezgene_id %in% Hs.H$HALLMARK_MYC_TARGETS_V2]


# add the list of target gene from Ferraro's poster
Ferraro_MYC_target <- read_xlsx(path = "External_Data/Ferraro_poster_2026/SF-9-Mouse_Human_MYC_AML_signature.xlsx", sheet = 1, col_names = T)
Ferraro_MYC_target_human <- Ferraro_MYC_target$Human
Ferraro_MYC_target_human = sapply(Ferraro_MYC_target_human, function(x) strsplit(x, split = " (", fixed = T)[[1]][1])
Ferraro_MYC_target_human = na.omit(Ferraro_MYC_target_human)
Ferraro_MYC_target_human = as.vector(Ferraro_MYC_target_human)


# convert to ensID genes
Ferraro_MYC_target_human_ensID <- unique(human_prot$ensembl_gene_id[toupper(human_prot$external_gene_name) %in% toupper(unique(Ferraro_MYC_target_human))])


# create the custom pathways
custom_pathways <- list("Slany Hoxa9 activated" = hoxa9_activated_ensID,
                        "Slany Hoxa9 repressed" = hoxa9_repressed_ensID,
                        "Slany Meis1 induced" = Meis1_induced_ensID,
                        "Slany Meis1 repressed" = Meis1_repressed_ensID,
                        "Slany Meis1 Hoxa9 up comp" = Meis1_Hoxa9_up_comp_ensID,
                        "Slany Meis1 Hoxa9 down comp" = Meis1_Hoxa9_down_comp_ensID,
                        "Hallmark Myc target v1" = H_MYC_v1_EnsID,
                        "Hallmark Myc target v2" = H_MYC_v2_EnsID,
                        "Ferraro MYC" = Ferraro_MYC_target_human_ensID
)


# check the MEIS1/HOXA9 target gene lists
dt_treatment2$Meis1_induced = dt_treatment2$GENEID %in% Meis1_induced_ensID
dt_treatment2$Meis1_repressed = dt_treatment2$GENEID %in% Meis1_repressed_ensID
dt_treatment2$Hoxa9_activated = dt_treatment2$GENEID %in% hoxa9_activated_ensID
dt_treatment2$Hoxa9_repressed = dt_treatment2$GENEID %in% hoxa9_repressed_ensID


# select the DEGs
list_DEG_treatment <- list("All" = dt_treatment2,
                           "Down" = as.data.frame(unique(dt_treatment2 %>% dplyr::filter(FDR <= 0.05) %>% dplyr::filter(logFC < 0) %>% dplyr::pull(SYMBOL))),
                           "Down, FC < -0.5" = as.data.frame(unique(dt_treatment2 %>% dplyr::filter(FDR <= 0.05) %>% dplyr::filter(logFC < -0.5) %>% dplyr::pull(SYMBOL))),
                           "Up" = as.data.frame(unique(dt_treatment2 %>% dplyr::filter(FDR <= 0.05) %>% dplyr::filter(logFC > 0) %>% dplyr::pull(SYMBOL))),
                           "Up, FC > 0.5" = as.data.frame(unique(dt_treatment2 %>% dplyr::filter(FDR <= 0.05) %>% dplyr::filter(logFC > 0.5) %>% dplyr::pull(SYMBOL))))

# save in excel file
write_xlsx(list_DEG_treatment, path = file.path(out_dir_rds, "list_DEG_treatment.xlsx"))




### perform the custom GSEA -------------------------------------------------

for(name in names(fits)){
  
  # create the output directory for the custom GSEA
  Dir_custom <- create_dir(path = file.path("Output/DEA/GSEA_custom_v2", name)) # based on GSEA formula
  
  # get the tmp_fit
  tmp_fit <- fits[[name]]
  
  # create the list of genes for GSEA
  rank_val = tmp_fit$table$logFC / abs(tmp_fit$table$logFC) * -log10(tmp_fit$table$PValue)
  id_sort = order(rank_val, decreasing = T) #id_sort = order(fits[[name]]$table$logFC, decreasing = T)
  table_GSEA = fits[[name]]$table[id_sort,]
  geneList_GSEA = rank_val[id_sort] # geneList_GSEA = table_GSEA$logFC
  names(geneList_GSEA) = rownames(table_GSEA)
  
  # perform the custom GSEA
  gseaResult_custom <- getGSEA_custom(custom_pathways = custom_pathways, geneList_GSEA = geneList_GSEA,
                                 Dir_custom = Dir_custom, name = name)
  
  # save the fgsearesult in rds file
  saveRDS(gseaResult_custom, file = file.path(Dir_custom, "gseaResult_custom.rds"))
  
  # create customized plot for the Federica's paper
  #gseaResult_custom <- clusterProfiler::GSEA(geneList = geneList_GSEA, TERM2GENE = stack(custom_pathways)[, c(2, 1)],
    #                                         method = "multilevel", eps = 0)
  
  #gseaResult_custom <- getGSEAResult(fgseaRes = fgsea_result)
  list_path <- c("Slany Meis1 induced", "Slany Hoxa9 repressed", 
                 "Slany Meis1 repressed", "Slany Hoxa9 activated", "Ferraro MYC", 
                 "Hallmark Myc target v1", "Hallmark Myc target v2")
  sapply(list_path, function(x)saveGseaPlot2_paper(gseaResult_custom, geneSetID = x, Dir_custom = Dir_custom))
  
}

# do the volcanoplots -------------------------------------------------

# create the output directory for the volcanoplots
out_volc <- create_dir(path = "Output/DEA/Plot/Volcanoplot")

# do the volcanoplot
volc <- getVolcanoplot_paper(fits$Treatment1vsControl, genes = c("HOXA9", "MEIS1", "PDS5A", "PBX3", "PDS5B", "MYC", "MOLM13_KMT2A_MLLT3_1", "MOLM13_KMT2A_MLLT3_2"), title = "PDS5A_treat1 vs Renilla", FC = 0.5)
volc <- volc + theme_classic() + theme(plot.title = element_text(hjust = 0.5, size = 30),
                                       axis.title = element_text(size = 22),
                                       axis.text = element_text(size = 20))
saveFigures(fileName = "volcanoplot_final_paper_Pds5aTreat1vsRenilla_FDR0.05_FC0.5", ggplot = volc, dirPlot = out_volc)


# do the volcanoplot
volc <- getVolcanoplot_paper(fits$Treatment2vsControl, genes = c("HOXA9", "MEIS1", "PDS5A", "PBX3", "PDS5B", "MYC", "MOLM13_KMT2A_MLLT3_1", "MOLM13_KMT2A_MLLT3_2"), title = "PDS5A_treat2 vs Renilla", FC = 0.5)
volc <- volc + theme_classic() + theme(plot.title = element_text(hjust = 0.5, size = 30),
                                       axis.title = element_text(size = 22),
                                       axis.text = element_text(size = 20))
saveFigures(fileName = "volcanoplot_final_paper_Pds5aTreat2vsRenilla_FDR0.05_FC0.5", ggplot = volc, dirPlot = out_volc)


# do the volcanoplot for the paper 
gene_list_paper <- c("HOXA9", "MEIS1", "FLT3", "PDS5A", "ITGAM", "MYC", "PDS5B", "PBX3")
volc <- getVolcanoplot_paper(fits$Treatment2vsControl, genes = gene_list_paper, title = "PDS5A_treat2 vs Renilla", FC = 0.5)
volc <- volc + theme_classic() + theme(plot.title = element_text(hjust = 0.5, size = 30),
                                       axis.title = element_text(size = 22),
                                       axis.text = element_text(size = 20))
saveFigures(fileName = "volcanoplot_final_paper_Pds5aTreat2vsRenilla_FDR0.05_FC0.5_v2", ggplot = volc, dirPlot = out_volc)



# DEG comparisons -------------------------------------------------

# create the output directory for the scatterplots
out_scatter <- create_dir(path = "Output/DEA/Scatterplots")

# create the dataframe to save the comparison between the different DEA
dt_DEA_comp_tmp1 <- as.data.frame(topTags(fits$Treatment1vsControl, n = nrow(fits$Treatment1vsControl))) %>% dplyr::select(GENEID, SYMBOL, logFC, PValue, FDR)
dt_DEA_comp_tmp2 <- as.data.frame(topTags(fits$Treatment2vsControl, n = nrow(fits$Treatment1vsControl))) %>% dplyr::select(GENEID, SYMBOL, logFC, PValue, FDR)
dt_DEA_comp <- merge(x= dt_DEA_comp_tmp1, y =dt_DEA_comp_tmp2[, -2], by = "GENEID", suffixes = c("_treat1","_treat2"))

# read the fit files from the RN2 cell lines
fits_RN2 <- readRDS("Rds/edgeR_fits_results_DEA_2.rds")
# convert to data.frame
dt_RN2 <- as.data.frame(topTags(fits_RN2$Pds5avsRenilla, n = nrow(fits_RN2$Pds5avsRenilla))) %>% dplyr::select(GENEID, SYMBOL, logFC, PValue, FDR)
# add the orthologous name
dt_RN2 = merge(x = dt_RN2, rbind(unique(ortho[, c("ensembl_gene_id", "mmusculus_homolog_ensembl_gene")]), c("ENSG00000136997", "ENSMUSG00000022346")), by.x = "GENEID", by.y = "mmusculus_homolog_ensembl_gene", all.x =T, sort = F) # add missing orthologous MYC id
# update the colnames
colnames(dt_RN2)[2:5] = paste0(colnames(dt_RN2)[2:5], "_RN2")


# merge with the dt_DEA_comp
dt_DEA_comp <- merge(x= dt_DEA_comp, y =dt_RN2[, -1], by.x = "GENEID", by.y = "ensembl_gene_id", sort = F)

# add the significatifs columns
dt_DEA_comp$sign_treat1 = dt_DEA_comp$FDR_treat1 <= 0.05
dt_DEA_comp$sign_treat2 = dt_DEA_comp$FDR_treat2 <= 0.05
dt_DEA_comp$sign_RN2 = dt_DEA_comp$FDR_RN2 <= 0.05


# create the scatterplot
scatterplot <- ggplot(dt_DEA_comp, aes(x = logFC_treat1, y = logFC_treat2)) + geom_point() + 
  theme_bw() + geom_smooth(method = lm) + 
  stat_cor(label.x.npc = "middle", label.y.npc = "top") +
  xlab("FC Treatment 1 (log2)") + ylab("FC Treatment 2 (log2)") + 
  ggtitle("comparison treatment 1 vs treatment 2")

# save in the figures
saveFigures(fileName = "comp_Treat1VsTreat2", ggplot = scatterplot, dirPlot = out_scatter)


# select significatif DEGs
dt_DEA_comp_sign <- dt_DEA_comp %>% dplyr::filter(sign_treat1 | sign_treat2)

# create the scatterplot
scatterplot <- ggplot(dt_DEA_comp_sign, aes(x = logFC_treat1, y = logFC_treat2)) + geom_point() + 
  theme_bw() + geom_smooth(method = lm) + 
  stat_cor(label.x.npc = "middle", label.y.npc = "top") +
  xlab("FC Treatment 1 (log2)") + ylab("FC Treatment 2 (log2)") + 
  ggtitle("comparison treatment 1 vs treatment 2")

# save in the figures
saveFigures(fileName = "comp_Treat1VsTreat2_sign", ggplot = scatterplot, dirPlot = out_scatter)




# create the scatterplot
scatterplot <- ggplot(dt_DEA_comp, aes(x = logFC_treat1, y = logFC_RN2)) + geom_point() + 
  theme_bw() + geom_smooth(method = lm) + 
  stat_cor(label.x.npc = "middle", label.y.npc = "top") +
  xlab("FC Treatment 1 (log2)") + ylab("FC RN2 (log2)") + 
  ggtitle("comparison treatment 1 vs RN2")

# save in the figures
saveFigures(fileName = "comp_Treat1VsRN2", ggplot = scatterplot, dirPlot = out_scatter)

# select significatif DEGs
dt_DEA_comp_sign <- dt_DEA_comp %>% dplyr::filter(sign_treat1 | sign_RN2)

# create the scatterplot
scatterplot <- ggplot(dt_DEA_comp_sign, aes(x = logFC_treat1, y = logFC_RN2)) + geom_point() + 
  theme_bw() + geom_smooth(method = lm) + 
  stat_cor(label.x.npc = "middle", label.y.npc = "top") +
  xlab("FC Treatment 1 (log2)") + ylab("FC RN2 (log2)") + 
  ggtitle("comparison treatment 1 vs RN2")

# save in the figures
saveFigures(fileName = "comp_Treat1VsRN2_sign", ggplot = scatterplot, dirPlot = out_scatter)




# create the scatterplot
scatterplot <- ggplot(dt_DEA_comp, aes(x = logFC_treat2, y = logFC_RN2)) + geom_point() + 
  theme_bw() + geom_smooth(method = lm) + 
  stat_cor(label.x.npc = "middle", label.y.npc = "top") +
  xlab("FC Treatment 2 (log2)") + ylab("FC RN2 (log2)") + 
  ggtitle("comparison treatment 2 vs RN2")

# save in the figures
saveFigures(fileName = "comp_Treat2VsRN2", ggplot = scatterplot, dirPlot = out_scatter)


# select significatif DEGs
dt_DEA_comp_sign <- dt_DEA_comp %>% dplyr::filter(sign_treat2 | sign_RN2)

# create the scatterplot
scatterplot <- ggplot(dt_DEA_comp_sign, aes(x = logFC_treat2, y = logFC_RN2)) + geom_point() + 
  theme_bw() + geom_smooth(method = lm) + 
  stat_cor(label.x.npc = "middle", label.y.npc = "top") +
  xlab("FC Treatment 2 (log2)") + ylab("FC RN2 (log2)") + 
  ggtitle("comparison treatment 2 vs RN2")

# save in the figures
saveFigures(fileName = "comp_Treat2VsRN2_sign", ggplot = scatterplot, dirPlot = out_scatter)



# create the output directory for the Venn diagram
out_Venn <- create_dir(path = "Output/DEA/VennDiagram")

# do the venn diagram for the DEG comparisons between MOLM-13 and RN2
venn_down <- ggVennDiagram(list("treat 1" = dt_DEA_comp %>% dplyr::filter(sign_treat1 & logFC_treat1 < 0) %>% dplyr::pull(GENEID),
                           "treat 2" = dt_DEA_comp %>% dplyr::filter(sign_treat2 & logFC_treat2 < 0) %>% dplyr::pull(GENEID),
                           "RN2" = dt_DEA_comp %>% dplyr::filter(sign_RN2 & logFC_RN2 < 0) %>% dplyr::pull(GENEID)), label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
saveFigures("Venn_diagram_all_down", ggplot = venn_down, dirPlot = out_Venn)


# do the venn diagram for the DEG comparisons between MOLM-13 and RN2
venn_up <- ggVennDiagram(list("treat 1" = dt_DEA_comp %>% dplyr::filter(sign_treat1 & logFC_treat1 > 0) %>% dplyr::pull(GENEID),
                                "treat 2" = dt_DEA_comp %>% dplyr::filter(sign_treat2 & logFC_treat2 > 0) %>% dplyr::pull(GENEID),
                                "RN2" = dt_DEA_comp %>% dplyr::filter(sign_RN2 & logFC_RN2 > 0) %>% dplyr::pull(GENEID)), label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
saveFigures("Venn_diagram_all_up", ggplot = venn_up, dirPlot = out_Venn)

# do the venn diagram for the DEG comparisons between MOLM-13 and RN2
venn_all <- ggVennDiagram(list("treat 1" = dt_DEA_comp %>% dplyr::filter(sign_treat1) %>% dplyr::pull(GENEID),
                              "treat 2" = dt_DEA_comp %>% dplyr::filter(sign_treat2) %>% dplyr::pull(GENEID),
                              "RN2" = dt_DEA_comp %>% dplyr::filter(sign_RN2) %>% dplyr::pull(GENEID)), label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
saveFigures("Venn_diagram_all", ggplot = venn_all, dirPlot = out_Venn)


# do the venn diagram for the DEG comparisons between MOLM-13 and RN2
venn_down <- ggVennDiagram(list("treat 1" = dt_DEA_comp %>% dplyr::filter(sign_treat1 & logFC_treat1 < 0) %>% dplyr::pull(GENEID),
                                "RN2" = dt_DEA_comp %>% dplyr::filter(sign_RN2 & logFC_RN2 < 0) %>% dplyr::pull(GENEID)), label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
saveFigures("Venn_diagram_treat1_down", ggplot = venn_down, dirPlot = out_Venn)


# do the venn diagram for the DEG comparisons between MOLM-13 and RN2
venn_up <- ggVennDiagram(list("treat 1" = dt_DEA_comp %>% dplyr::filter(sign_treat1 & logFC_treat1 > 0) %>% dplyr::pull(GENEID),
                              "RN2" = dt_DEA_comp %>% dplyr::filter(sign_RN2 & logFC_RN2 > 0) %>% dplyr::pull(GENEID)), label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
saveFigures("Venn_diagram_treat1_up", ggplot = venn_up, dirPlot = out_Venn)

# do the venn diagram for the DEG comparisons between MOLM-13 and RN2
venn_all <- ggVennDiagram(list("treat 1" = dt_DEA_comp %>% dplyr::filter(sign_treat1) %>% dplyr::pull(GENEID),
                               "RN2" = dt_DEA_comp %>% dplyr::filter(sign_RN2) %>% dplyr::pull(GENEID)), label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
saveFigures("Venn_diagram_treat1", ggplot = venn_all, dirPlot = out_Venn)



# do the venn diagram for the DEG comparisons between MOLM-13 and RN2
venn_down <- ggVennDiagram(list("treat 1" = dt_DEA_comp %>% dplyr::filter(sign_treat1 & logFC_treat1 < -0.5) %>% dplyr::pull(GENEID),
                                "RN2" = dt_DEA_comp %>% dplyr::filter(sign_RN2 & logFC_RN2 < -0.5) %>% dplyr::pull(GENEID)), label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
saveFigures("Venn_diagram_treat1_down_FC0.5", ggplot = venn_down, dirPlot = out_Venn)


# do the venn diagram for the DEG comparisons between MOLM-13 and RN2
venn_up <- ggVennDiagram(list("treat 1" = dt_DEA_comp %>% dplyr::filter(sign_treat1 & logFC_treat1 > 0.5) %>% dplyr::pull(GENEID),
                              "RN2" = dt_DEA_comp %>% dplyr::filter(sign_RN2 & logFC_RN2 > 0.5) %>% dplyr::pull(GENEID)), label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
saveFigures("Venn_diagram_treat1_up_FC0.5", ggplot = venn_up, dirPlot = out_Venn)

# do the venn diagram for the DEG comparisons between MOLM-13 and RN2
venn_all <- ggVennDiagram(list("treat 1" = dt_DEA_comp %>% dplyr::filter(sign_treat1 & abs(logFC_treat1) > 0.5) %>% dplyr::pull(GENEID),
                               "RN2" = dt_DEA_comp %>% dplyr::filter(sign_RN2 & abs(logFC_RN2) > 0.5) %>% dplyr::pull(GENEID)), label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
saveFigures("Venn_diagram_treat1_FC0.5", ggplot = venn_all, dirPlot = out_Venn)




# do the venn diagram for the DEG comparisons between MOLM-13 and RN2
venn_down <- ggVennDiagram(list("treat 2" = dt_DEA_comp %>% dplyr::filter(sign_treat2 & logFC_treat2 < -0.5) %>% dplyr::pull(GENEID),
                                "RN2" = dt_DEA_comp %>% dplyr::filter(sign_RN2 & logFC_RN2 < -0.5) %>% dplyr::pull(GENEID)), label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
saveFigures("Venn_diagram_treat2_down_FC0.5", ggplot = venn_down, dirPlot = out_Venn)


# do the venn diagram for the DEG comparisons between MOLM-13 and RN2
venn_up <- ggVennDiagram(list("treat 2" = dt_DEA_comp %>% dplyr::filter(sign_treat2 & logFC_treat2 > 0.5) %>% dplyr::pull(GENEID),
                              "RN2" = dt_DEA_comp %>% dplyr::filter(sign_RN2 & logFC_RN2 > 0.5) %>% dplyr::pull(GENEID)), label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
saveFigures("Venn_diagram_treat2_up_FC0.5", ggplot = venn_up, dirPlot = out_Venn)

# do the venn diagram for the DEG comparisons between MOLM-13 and RN2
venn_all <- ggVennDiagram(list("treat 2" = dt_DEA_comp %>% dplyr::filter(sign_treat2 & abs(logFC_treat2) > 0.5) %>% dplyr::pull(GENEID),
                               "RN2" = dt_DEA_comp %>% dplyr::filter(sign_RN2 & abs(logFC_RN2) > 0.5) %>% dplyr::pull(GENEID)), label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
saveFigures("Venn_diagram_treat2_FC0.5", ggplot = venn_all, dirPlot = out_Venn)



# do the venn diagram for the DEG comparisons between MOLM-13 and RN2
venn_down <- ggVennDiagram(list("treat 2" = dt_DEA_comp %>% dplyr::filter(sign_treat2 & logFC_treat2 < 0) %>% dplyr::pull(GENEID),
                                "RN2" = dt_DEA_comp %>% dplyr::filter(sign_RN2 & logFC_RN2 < 0) %>% dplyr::pull(GENEID)), label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
saveFigures("Venn_diagram_treat2_down", ggplot = venn_down, dirPlot = out_Venn)


# do the venn diagram for the DEG comparisons between MOLM-13 and RN2
venn_up <- ggVennDiagram(list("treat 2" = dt_DEA_comp %>% dplyr::filter(sign_treat2 & logFC_treat2 > 0) %>% dplyr::pull(GENEID),
                              "RN2" = dt_DEA_comp %>% dplyr::filter(sign_RN2 & logFC_RN2 > 0) %>% dplyr::pull(GENEID)), label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
saveFigures("Venn_diagram_treat2_up", ggplot = venn_up, dirPlot = out_Venn)

# do the venn diagram for the DEG comparisons between MOLM-13 and RN2
venn_all <- ggVennDiagram(list("treat 2" = dt_DEA_comp %>% dplyr::filter(sign_treat2) %>% dplyr::pull(GENEID),
                               "RN2" = dt_DEA_comp %>% dplyr::filter(sign_RN2) %>% dplyr::pull(GENEID)), label_alpha = 0, label = "count") +
  theme(legend.position = "none") + scale_fill_gradient(low="grey90",high = "red")
saveFigures("Venn_diagram_treat2", ggplot = venn_all, dirPlot = out_Venn)


## do the scatterplot based on pathways -------------------------------------------------

# function to create scatterplot based on custom pathways
saveScatterPathway <- function(output, dt_DEA_comp, pathway, name){
  
  # select significatif DEGs
  dt_DEA_comp_path <- dt_DEA_comp %>% dplyr::filter(GENEID %in% pathway)
  
  # get list of Down_DEG
  down_RN2_treat1 <- dt_DEA_comp_path %>% dplyr::filter(sign_RN2 & sign_treat1 & (logFC_RN2 < 0 & logFC_treat1 < 0)) %>% dplyr::pull(GENEID)
  up_RN2_treat1 <- dt_DEA_comp_path %>% dplyr::filter(sign_RN2 & sign_treat1 & (logFC_RN2 > 0 & logFC_treat1 > 0)) %>% dplyr::pull(GENEID)
  down_RN2_treat2 <- dt_DEA_comp_path %>% dplyr::filter(sign_RN2 & sign_treat2 & (logFC_RN2 < 0 & logFC_treat2 < 0)) %>% dplyr::pull(GENEID)
  up_RN2_treat2 <- dt_DEA_comp_path %>% dplyr::filter(sign_RN2 & sign_treat2 & (logFC_RN2 > 0 & logFC_treat2 > 0)) %>% dplyr::pull(GENEID)
  
  
  # add column for DEG
  dt_DEA_comp_path$colorSignTreat2 = "undysregulated"
  #dt_DEA_comp_path$colorSignTreat2[dt_DEA_comp_path$sign_RN2] = "DEG in RN2"
  #dt_DEA_comp_path$colorSignTreat2[dt_DEA_comp_path$sign_treat2] = "DEG in treat2"
  #dt_DEA_comp_path$colorSignTreat2[dt_DEA_comp_path$sign_RN2 & dt_DEA_comp_path$sign_treat2] = "DEG in all (bad)"
  dt_DEA_comp_path$colorSignTreat2[dt_DEA_comp_path$GENEID %in% c(down_RN2_treat2, up_RN2_treat2)] = "similar DEG"
  
  
  dt_DEA_comp_path$colorSignTreat1 = "undysregulated"
  #dt_DEA_comp_path$colorSignTreat1[dt_DEA_comp_path$sign_RN2] = "DEG in RN2"
  #dt_DEA_comp_path$colorSignTreat1[dt_DEA_comp_path$sign_treat1] = "DEG in treat1"
  #dt_DEA_comp_path$colorSignTreat1[dt_DEA_comp_path$sign_RN2 & dt_DEA_comp_path$sign_treat1] = "DEG in all (bad)"
  dt_DEA_comp_path$colorSignTreat1[dt_DEA_comp_path$GENEID %in% c(down_RN2_treat1, up_RN2_treat1)] = "similar DEG"
  
  
  dt_DEA_comp_path$colorSignTreats = "undysregulated"
  #dt_DEA_comp_path$colorSignTreats[dt_DEA_comp_path$sign_treat2] = "DEG in treat2"
  #dt_DEA_comp_path$colorSignTreats[dt_DEA_comp_path$sign_treat1] = "DEG in treat1"
  dt_DEA_comp_path$colorSignTreats[dt_DEA_comp_path$sign_treat1 & dt_DEA_comp_path$sign_treat2] = "similar DEG"
  
  
  # create the scatterplot
  scatterplot <- ggplot(dt_DEA_comp_path, aes(x = logFC_treat2, y = logFC_RN2, colour = colorSignTreat2)) + geom_point() + 
    theme_bw() + geom_smooth(method = lm, se = F) + 
    #scale_colour_manual(values = c("undysregulated" = "black",  "DEG in RN2" = "red", "DEG in treat2" = "darkgreen", "DEG in all" = "blue", "DEG in all (bad)" = "cyan3")) + 
    scale_colour_manual(values = c("undysregulated" = "black",  "similar DEG" = "red")) + 
    stat_cor(label.x.npc = "middle", label.y.npc = "top") +
    xlab("FC Treatment 2 (log2)") + ylab("FC RN2 (log2)") +
    xlim(-max(abs(dt_DEA_comp_path$logFC_treat2)), max(abs(dt_DEA_comp_path$logFC_treat2))) +
    ylim(-max(abs(dt_DEA_comp_path$logFC_RN2)), max(abs(dt_DEA_comp_path$logFC_RN2))) +
    ggtitle(paste0("comparison ", name,"'s pathway "))
  
  # save in the figures
  saveFigures(fileName = paste0("comp_", name, "_Treat2VsRN2"), ggplot = scatterplot, dirPlot = output)
  
  
  # create the scatterplot
  scatterplot <- ggplot(dt_DEA_comp_path, aes(x = logFC_treat1, y = logFC_RN2, colour = colorSignTreat1)) + geom_point() + 
    theme_bw() + geom_smooth(method = lm,  se = F) + 
    #scale_colour_manual(values = c("undysregulated" = "black", "DEG in RN2" = "red", "DEG in treat1" = "purple", "DEG in all" = "blue", "DEG in all (bad)" = "cyan3")) + 
    scale_colour_manual(values = c("undysregulated" = "black",  "similar DEG" = "red")) + 
    stat_cor(label.x.npc = "middle", label.y.npc = "top") +
    xlab("FC Treatment 1 (log2)") + ylab("FC RN2 (log2)")  +
    xlim(-max(abs(dt_DEA_comp_path$logFC_treat1)), max(abs(dt_DEA_comp_path$logFC_treat1))) +
    ylim(-max(abs(dt_DEA_comp_path$logFC_RN2)), max(abs(dt_DEA_comp_path$logFC_RN2))) + 
    ggtitle(paste0("comparison ", name,"'s pathway "))
  
  # save in the figures
  saveFigures(fileName = paste0("comp_", name, "_Treat1VsRN2"), ggplot = scatterplot, dirPlot = output)
  
  
  # create the scatterplot
  scatterplot <- ggplot(dt_DEA_comp_path, aes(x = logFC_treat1, y = logFC_treat2, colour = colorSignTreats)) + geom_point() + 
    theme_bw() + geom_smooth(method = lm,  se = F) + 
    #scale_colour_manual(values = c("undysregulated" = "black", "DEG in treat1" = "purple", "DEG in treat2" = "darkgreen", "DEG in all" = "blue")) + 
    scale_colour_manual(values = c("undysregulated" = "black",  "similar DEG" = "red")) + 
    stat_cor(label.x.npc = "middle", label.y.npc = "top") +
    xlab("FC Treatment 1 (log2)") + ylab("FC Treatment 2 (log2)")  +
    xlim(-max(abs(dt_DEA_comp_path$logFC_treat1)), max(abs(dt_DEA_comp_path$logFC_treat1))) +
    ylim(-max(abs(dt_DEA_comp_path$logFC_treat2)), max(abs(dt_DEA_comp_path$logFC_treat2))) + 
    ggtitle(paste0("comparison ", name,"'s pathway "))
  
  # save in the figures
  saveFigures(fileName = paste0("comp_", name, "_Treat1VsTreat2"), ggplot = scatterplot, dirPlot = output)
  
  
}


# create the output directory based on the pathway analysis
out_scatter_path <- create_dir(path = file.path(out_scatter, "Pathway"))

# save for the Ferraro's pathway
saveScatterPathway(output = out_scatter_path, dt_DEA_comp = dt_DEA_comp, pathway = Ferraro_MYC_target_human_ensID, name = "Ferraro")

# save for the Hallmark MYC's pathway
saveScatterPathway(output = out_scatter_path, dt_DEA_comp = dt_DEA_comp, pathway = H_MYC_v1_EnsID, name = "Hallmark_MYC_1")

# save for the Hallmark MYC's pathway
saveScatterPathway(output = out_scatter_path, dt_DEA_comp = dt_DEA_comp, pathway = H_MYC_v2_EnsID, name = "Hallmark_MYC_2")


### perform the ORA for the common DEGs -------------------------------------------------

# get the list of DEG per comparison (FDR <= 5%)
dt_DEA_comp$DEG_RN2 <- ifelse(dt_DEA_comp$sign_RN2, ifelse(dt_DEA_comp$logFC_RN2 < 0, "Down", "Up"), NA) 
dt_DEA_comp$DEG_treat1 <- ifelse(dt_DEA_comp$sign_treat1, ifelse(dt_DEA_comp$logFC_treat1 < 0, "Down", "Up"), NA) 
dt_DEA_comp$DEG_treat2 <- ifelse(dt_DEA_comp$sign_treat2, ifelse(dt_DEA_comp$logFC_treat2 < 0, "Down", "Up"), NA) 

# get the list of similar DEG RN2 and treat1 from Ferraro's list
Ferraro_DEG_RN2_treat1 <- dt_DEA_comp %>% dplyr::filter(GENEID %in% Ferraro_MYC_target_human_ensID & !is.na(DEG_RN2) & !is.na(DEG_treat1)) %>% dplyr::pull(GENEID)
Ferraro_DEG_RN2_treat2 <- dt_DEA_comp %>% dplyr::filter(GENEID %in% Ferraro_MYC_target_human_ensID & !is.na(DEG_RN2) & !is.na(DEG_treat2)) %>% dplyr::pull(GENEID)

# perform the ORA
EnrichmentTerm_Analysis(common = Ferraro_DEG_RN2_treat1, 
                        outputDir = "Output/DEA/Scatterplots/Pathway/ORA/Ferraro_RN2_treat1/Universe",
                        universe = dt_DEA_comp$GENEID)
EnrichmentTerm_Analysis(common = Ferraro_DEG_RN2_treat1, 
                        outputDir = "Output/DEA/Scatterplots/Pathway/ORA/Ferraro_RN2_treat1")
EnrichmentTerm_Analysis(common = Ferraro_DEG_RN2_treat2, 
                        outputDir = "Output/DEA/Scatterplots/Pathway/ORA/Ferraro_RN2_treat2/Universe",
                        universe = dt_DEA_comp$GENEID)
EnrichmentTerm_Analysis(common = Ferraro_DEG_RN2_treat2, 
                        outputDir = "Output/DEA/Scatterplots/Pathway/ORA/Ferraro_RN2_treat2")




# do the waterfall plot for the paper -------------------------------------------------

# create the output directory for the waterfall directory
out_waterfall_dir <- create_dir(path = file.path(out_dir_plot, "Waterfall"))

# create the dataframe for the waterfall plot
dt_water <- dt_DEA_comp_tmp2 %>% dplyr::filter((GENEID %in% Ferraro_MYC_target_human_ensID) & FDR <= 0.05) %>% 
  dplyr::arrange(logFC) %>% dplyr::slice_head(n = 60)

# change the rownames
rownames(dt_water) = dt_water$SYMBOL

# get the top 10 genes list 
genes <- dt_water %>% dplyr::slice_head(n = 10) %>% dplyr::pull(SYMBOL)

# get the waterfall plot for down Hoxa9
waterfall <- getWaterfallPlot(tmp.res = dt_water,
                              genes = unique(genes),
                              ggtitle = "top 60 down-DEGs (Ferraro's list)")
# save the waterfall plot in files
saveFigures(fileName = "waterfall_down_Ferraro", ggplot = waterfall, dirPlot = out_waterfall_dir, A4 = F)



# do the GSEA plot for the paper -------------------------------------------------


## perform the GSEA -------------------------------------------------

# perform the GSEA analysis
outDir_GSEA <- create_dir(file.path(out_dir, "GSEA2_paper"))

# create the list of dbs
list_dbs <- paste0("Hs.", c("H", paste0("c", 2:7)))

# get the name
name <- names(fits)[2]

# print the message
print(paste0(date(), ": start GSEA for ", name))

# create the tmp directory
tmp_dir <- create_dir(file.path(outDir_GSEA, name))

# select the dge_samples_list
dge_samples_name <- fits[[name]]

# add entrezID information to genes
genes_table <- merge(x = dge_samples_name$genes, y = human_prot[, 1:2], by.x = "GENEID", by.y = "ensembl_gene_id",sort = F)
genes_table = unique(genes_table)

# remove the duplicates
genes_table = genes_table[!duplicated(genes_table$GENEID), ]
genes_table = genes_table[!duplicated(genes_table$ENTREZID), ]

# select fits with known genes
dge_samples_name_sel = dge_samples_name[rownames(dge_samples_name) %in% genes_table$GENEID, ]

# replace genes information
dge_samples_name_sel$genes <- merge(x = dge_samples_name_sel$genes, y = genes_table[, c(1,4)], by = "GENEID" ,sort = F)

# find the FC
FC <- getGeneListforGSEA(fit = dge_samples_name_sel) 


# calculate the total size for all geneSets
list_total_genes <- NULL
for(name in list_dbs){
  
  # count the total number of genes
  dt_total <- data.frame("pathways" = names(get(name)), 
                         "total" = unlist(lapply(get(name), length)))
  
  # write the name
  list_total_genes <- c(list_total_genes, list(dt_total))
  
}
names(list_total_genes) = list_dbs

# analyze in a loop
list_fGSEA_results <- NULL

  # write the message
  print(paste0(date(), "; GSEA for ", db, " in progress..."))
  
  # run the fGSEA
  fGSEA_Res <- fgsea(get(db), FC)
  print("GSEA")
  # select the significant GSEA
  fGSEA_Res <- as_tibble(fGSEA_Res)
  fGSEA_Res = dplyr::arrange(fGSEA_Res, pval) %>% filter(padj <= 0.05)
  
  # merge with the list
  tmp_total <- list_total_genes[[db]]
  fGSEA_Res <- merge(x = fGSEA_Res, 
                     y = tmp_total, 
                     by.x = "pathway", 
                     by.y = "pathways")
  
  # get the dotplot
  dotplot <- dotplot_GSEAMsig(dt = fGSEA_Res)
  
  
  # conveert to tibble object
  dt <- as_tibble(dt)
  
  # calculate the Generatio
  dt$GeneRatio <- dt$size / dt$total
  
  # reordder the data
  if(nrow(dt) < 11){
    dt <- arrange(dt, padj) %>% arrange(desc(GeneRatio))
  } else {
    dt <- arrange(dt, padj) %>% dplyr::slice(1:10) %>% dplyr::arrange(desc(GeneRatio))
  }
  
  # reorder the pathways
  idx <- order(dt$GeneRatio, decreasing = T)
  dt$pathway <- factor(dt$pathway, levels = rev(unique(dt$pathway[idx])))
  
  # create the figure
  dotplot <- ggplot(dt, aes(x = GeneRatio, y = pathway, color = padj, size = size)) + 
    geom_point() +
    scale_colour_viridis_c(direction = -1)+ 
    #scale_color_continuous(low="red", high="blue",
     #                      guide=guide_colorbar(reverse=TRUE)) +
    ylab(NULL) +
    scale_size(range=c(3, 8)) +
    guides(size  = guide_legend(order = 1),
           color = guide_colorbar(order = 2)) +
    theme_bw()
  
  
  # replace db
  db <- gsub(pattern = ".", replacement = "-", x = db, fixed = T)
  
  # save the corresponding gseaplot
  saveFigures(fileName = paste0("GSEA_MSIG-", db, "_dotplot"), 
              ggplot = dotplot, 
              dirPlot = outDir_GSEA)
  