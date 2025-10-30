library(Seurat)
library(cowplot)
library(patchwork)
library(BiocManager)
library(multtest)
library(metap)
library(dplyr)
library(ggplot2)
library(future)
library(dittoSeq)
library(DropletUtils)
library(scCustomize)
library(future)
wt <- Read_CellBender_h5_Mat("D:/app-thc/data/WT_Veh.h5")
app <- Read_CellBender_h5_Mat("D:/app-thc/data/TG_Veh.h5")
app_thc <- Read_CellBender_h5_Mat("D:/app-thc/data/TG_THC.h5")
app_cele <- Read_CellBender_h5_Mat("D:/app-thc/data/TG_Cele.h5")
app_cele_thc <- Read_CellBender_h5_Mat("D:/app-thc/data/TG_Cele_THC.h5")

###CREATE SEURAT OBJECTS
WT <- CreateSeuratObject(counts = wt, min.cells = 10, min.features = 400, project = "WT")
WT$sample <- "WT"
WT[["percent.mt"]] <- PercentageFeatureSet(WT, pattern = "^mt-")
WT[["percent.hb"]] <- PercentageFeatureSet(WT, pattern = "^Hb[^(p)]")
VlnPlot(WT, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb", "percent.hb"))
WT <- subset(WT, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 30 & nCount_RNA < 35000& nCount_RNA > 500)
VlnPlot(WT, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb", "percent.hb"))
APP <- CreateSeuratObject(counts = app, min.cells = 10, min.features = 400, project = "APP_TG")
APP$sample <- "APP_TG"
APP[["percent.mt"]] <- PercentageFeatureSet(APP, pattern = "^mt-")
APP[["percent.hb"]] <- PercentageFeatureSet(APP, pattern = "^Hb[^(p)]")
VlnPlot(APP, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb", "percent.hb"))
APP <- subset(APP, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 30 & nCount_RNA < 35000& nCount_RNA > 500)
VlnPlot(APP, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb", "percent.hb"))
APP_THC <- CreateSeuratObject(counts = app_thc, min.cells = 10, min.features = 400, project = "APP_APP_THC")
APP_THC$sample <- "APP_THC"
APP_THC[["percent.mt"]] <- PercentageFeatureSet(APP_THC, pattern = "^mt-")
APP_THC[["percent.hb"]] <- PercentageFeatureSet(APP_THC, pattern = "^Hb[^(p)]")
VlnPlot(APP_THC, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb", "percent.hb"))
APP_THC <- subset(APP_THC, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 30 & nCount_RNA < 35000& nCount_RNA > 500)
VlnPlot(APP_THC, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb", "percent.hb"))
APP_Cele <- CreateSeuratObject(counts = app_cele, min.cells = 10, min.features = 400, project = "APP_APP_Cele")
APP_Cele$sample <- "APP_Cele"
APP_Cele[["percent.mt"]] <- PercentageFeatureSet(APP_Cele, pattern = "^mt-")
APP_Cele[["percent.hb"]] <- PercentageFeatureSet(APP_Cele, pattern = "^Hb[^(p)]")
VlnPlot(APP_Cele, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb", "percent.hb"))
APP_Cele <- subset(APP_Cele, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 30 & nCount_RNA < 35000& nCount_RNA > 500)
VlnPlot(APP_Cele, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb", "percent.hb"))
APP_Cele_THC <- CreateSeuratObject(counts = app_cele_thc, min.cells = 10, min.features = 400, project = "APP_APP_Cele_THC")
APP_Cele_THC$sample <- "APP_Cele_THC"
APP_Cele_THC[["percent.mt"]] <- PercentageFeatureSet(APP_Cele_THC, pattern = "^mt-")
APP_Cele_THC[["percent.hb"]] <- PercentageFeatureSet(APP_Cele_THC, pattern = "^Hb[^(p)]")
VlnPlot(APP_Cele_THC, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb", "percent.hb"))
APP_Cele_THC <- subset(APP_Cele_THC, subset = nFeature_RNA > 200 & nFeature_RNA < 6000 & percent.mt < 30 & nCount_RNA < 35000& nCount_RNA > 500)
VlnPlot(APP_Cele_THC, features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.rb", "percent.hb"))


ifnb.list=list(WT, APP, APP_Cele_THC, APP_THC, APP_Cele)
ifnb.list <- lapply(X = ifnb.list, FUN = function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 3000)
})

# select features that are repeatedly variable across datasets for integration run PCA on each
# dataset using these features
features <- SelectIntegrationFeatures(object.list = ifnb.list)
ifnb.list <- lapply(X = ifnb.list, FUN = function(x) {
  x <- ScaleData(x, features = features, verbose = FALSE)
  x <- RunPCA(x, features = features, verbose = FALSE)
})
immune.anchors <- FindIntegrationAnchors(object.list = ifnb.list, anchor.features = features, reduction = "rpca")

# this command creates an 'integrated' data assay
appTHC <- IntegrateData(anchorset = immune.anchors)
saveRDS(appTHC,"D:/app-thc/appthc1.RDS")
appTHC=readRDS("D:/app-thc/appthc1.RDS")
DefaultAssay(appTHC) <- "integrated"
appTHC <- ScaleData(appTHC, verbose = FALSE)
appTHC <- RunPCA(appTHC, npcs = 30, verbose = FALSE)
future::plan("multisession", workers = 10)
options(future.globals.maxSize = 70 * 1024^3) # Set to 3.5 GiB
pbmc <- JackStraw(appTHC, num.replicate = 100)
pbmc <- ScoreJackStraw(pbmc, dims = 1:20)
ElbowPlot(pbmc, ndims = 50)
appTHC <- FindNeighbors(appTHC, reduction = "pca", dims = 1:20)
appTHC <- FindClusters(appTHC, resolution = 2)
appTHC <- RunTSNE(appTHC, dims = 1:10)
factor(appTHC$sample)
saveRDS(appTHC, "D:/app-thc/sn-appTHC3.rds")
appTHC =readRDS("D:/app-thc/sn-appTHC2.rds")
############DEGs of total cells
appTHC$sample2="Cells"
appTHC$celltype.sample <- paste(appTHC$sample2,appTHC$sample, sep = "_")
appTHC$celltype <- Idents(appTHC)
Idents(appTHC) <- "celltype.sample"
DimPlot(appTHC,reduction = "tsne", label = TRUE)
DefaultAssay(appTHC) = "RNA"
appTHC=JoinLayers(appTHC) 
APP_TGvsWT_degs = FindMarkers(appTHC, ident.1 = c("Cells_APP_TG"), ident.2 = c("Cells_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(APP_TGvsWT_degs,"D:/app-thc/DEGs/Cells/cells_APP_TGvsWT_DEGs.csv")
APP_THCvsTG_degs = FindMarkers(appTHC, ident.1 = c("Cells_APP_THC"), ident.2 = c("Cells_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(APP_THCvsTG_degs,"D:/app-thc/DEGs/Cells/cells_APP_THCvsTG_DEGs.csv")
APP_CelevsTG_degs = FindMarkers(appTHC, ident.1 = c("Cells_APP_Cele"), ident.2 = c("Cells_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(APP_CelevsTG_degs,"D:/app-thc/DEGs/Cells/cellss_APP_CelevsTG_DEGs.csv")
APP_THCCelevsTG_degs = FindMarkers(appTHC, ident.1 = c("Cells_APP_Cele_THC"), ident.2 = c("Cells_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(APP_THCCelevsTG_degs,"D:/app-thc/DEGs/Cells/cells_THCCelevsTG_DEGs.csv")

APP_THCvsWT_degs = FindMarkers(appTHC, ident.1 = c("Cells_APP_THC"), ident.2 = c("Cells_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(APP_THCvsWT_degs,"D:/app-thc/DEGs/Cells/cells_APP_THCvsWT_DEGs.csv")
APP_CelevsWT_degs = FindMarkers(appTHC, ident.1 = c("Cells_APP_Cele"), ident.2 = c("Cells_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(APP_CelevsWT_degs,"D:/app-thc/DEGs/Cells/cells_APP_CelevsWT_DEGs.csv")
APP_THCCelevsWT_degs = FindMarkers(appTHC, ident.1 = c("Cells_APP_Cele_THC"), ident.2 = c("Cells_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(APP_THCCelevsWT_degs,"D:/app-thc/DEGs/Cells/cells_THCCelevsWT_DEGs.csv")

### representative DEGs of total cells
appTHC$sample=factor(appTHC$sample, levels = c("APP_Cele","APP_THC","APP_Cele_THC","APP_TG","WT"))

tt=jjgene[-3]

jjDotPlot(object=appTHC,      xtree = F,ytree=F,dot.col=c("white", "#B53289"),legend.position="right",
          rescale = T, 
          rescale.min = 0,
          rescale.max = 1,
          point.geom = F,textSize=36,
          tile.geom = T,
          gene=c("Cntn2", "Pid1",  "Tyro3", "Fmnl2", "Dlg3"),id="sample") +
  theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=30), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),aspect.ratio = 1.1,
        legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
        legend.title = element_text(size = 14)   # Change the size of the legend title 
  )
ggsave("D:representative-genes-heatmap-glia.png",dpi=300,height = 15,width = 30, units = "cm")


genes =c("App","Stat1","Apoe","Sema7a", "Psmb4","Pik3cd","Myo1c")
for (i in genes){
  dittoPlot(appTHC, i, group.by = "ident", boxplot.width = 0.6,min=0,
            plots = c("vlnplot"))+theme(legend.position = "upper", axis.title.x = element_blank(), axis.text.y = element_text(size = 70),
                                        axis.title.y = element_text(size = rel(6), hjust=0.5), axis.text.x = element_text(angle = 50, size = 50), aspect.ratio = 2,
                                        plot.title = element_text(size = rel(8), vjust = 6, hjust = 0.4), axis.ticks.x = element_blank())+stat_summary(fun.y = mean, geom='point', size = 40, shape = 95)+ ylab("log2(UMI)")+scale_x_discrete(labels=c("Inh_WT"="WT", "Inh_APP_TG"="APP_TG","Inh_APP_APP_Cele_THC"="APP_APP_Cele_THC", "Inh_APP_APP_Cele"="APP_APP_Cele", "Inh_APP_APP_THC"="APP_APP_THC"))
  
  ggsave(paste0("D:/app-thc/DEGs/", i,"-inh.png"),dpi=300, height = 40, width = 18, units = "cm")
  
}
FeaturePlot(appTHC,  features = c("Hmgb1"), min.cutoff =0,pt.size = 2, split.by = "sample")


##################################################################################################
################################################################################################### marker genes of appTHC
###################################################################################################
appTHC$sample=factor(appTHC$sample,levels = c("WT","APP_TG","APP_THC","APP_Cele","APP_Cele_THC"))
DimPlot(appTHC, reduction = "tsne", label = FALSE,split.by = "sample")
ggsave("D:/app-thc/tsne-sample.png",dpi=600, height = 10, width = 35,units = "cm")
table(Idents(appTHC))

DefaultAssay(appTHC) <- "RNA"

FeaturePlot(appTHC,  features = c("Syt1", "Syp","Gad1","Gad2","Aqp4",  "Gja1", "C1qa", "Csf1r","Plp1","Mog", "Pdgfra", "Cldn5"), min.cutoff =0)
FeaturePlot(appTHC,  features = c("Syt1","Rbfox3","Slc17a7", "Nrgn","Gad1","Gad2", "Gja1","Aqp4", "Csf1r","Cx3cr1","Plp1","Mog", "Pdgfra", "Olig2"), min.cutoff =0)
ggsave("D:/app-thc/tsne-marker.png",dpi=600, height = 40, width = 50,units = "cm")
p1=FeaturePlot(appTHC, features = c("Syt1"), cols =c("lightgrey","blue"),pt.size = 0.1)+xlab("tsne_1")+ylab("tsne_2")
p2=FeaturePlot(appTHC, features = c("Rbfox3"), cols =c("lightgrey","blue"),pt.size = 0.1)+xlab("tsne_1")+ylab("tsne_2")
p1 + p2 + plot_layout(ncol = 2)
ggsave("D:/app-thc/neuron-marker.png", dpi=300,  width = 20,height =  9, units = "cm")

p1=FeaturePlot(appTHC, features = c("Nrgn"), cols =c("lightgrey","red"),pt.size = 0.1)+xlab("tsne_1")+ylab("tsne_2")
p2=FeaturePlot(appTHC, features = c("Slc17a7"), cols =c("lightgrey","red"),pt.size = 0.1)+xlab("tsne_1")+ylab("tsne_2")
p1 + p2 + plot_layout(ncol = 2)
ggsave("D:/app-thc/excitatory-neuron-marker.png", dpi=300,  width = 20,height =  9, units = "cm")

p1=FeaturePlot(appTHC, features = c("Gad1"), cols =c("lightgrey","orange"),pt.size = 0.1)+xlab("tsne_1")+ylab("tsne_2")
p2=FeaturePlot(appTHC, features = c("Gad2"), cols =c("lightgrey","orange"),pt.size = 0.1)+xlab("tsne_1")+ylab("tsne_2")
p1 + p2 + plot_layout(ncol = 2)
ggsave("D:/app-thc/inhibitory-neuron-marker.png", dpi=300,  width = 20,height =  9, units = "cm")

p1=FeaturePlot(appTHC, features = c("Slc1a2"), cols =c("lightgrey","green"),pt.size = 0.1)+xlab("tsne_1")+ylab("tsne_2")
p2=FeaturePlot(appTHC, features = c("Ntsr2"), cols =c("lightgrey","green"),pt.size = 0.1)+xlab("tsne_1")+ylab("tsne_2")
p1 + p2 + plot_layout(ncol = 2)
ggsave("D:/app-thc/astrocyte-marker.png", dpi=300,  width = 20,height =  9, units = "cm")

p1=FeaturePlot(appTHC, features = c("Csf1r"), cols =c("lightgrey","purple"),pt.size = 0.1)+xlab("tsne_1")+ylab("tsne_2")
p2=FeaturePlot(appTHC, features = c("Cx3cr1"), cols =c("lightgrey","purple"),pt.size = 0.1)+xlab("tsne_1")+ylab("tsne_2")
p1 + p2 + plot_layout(ncol = 2)
ggsave("D:/app-thc/mic-marker.png", dpi=300,  width = 20,height =  9, units = "cm")

p1=FeaturePlot(appTHC, features = c("Mog"), cols =c("lightgrey","brown"),pt.size = 0.1)+xlab("tsne_1")+ylab("tsne_2")
p2=FeaturePlot(appTHC, features = c("Plp1"), cols =c("lightgrey","brown"),pt.size = 0.1)+xlab("tsne_1")+ylab("tsne_2")
p1 + p2 + plot_layout(ncol = 2)
ggsave("D:/app-thc/olig-marker.png", dpi=300,  width = 20,height =  9, units = "cm")

p1=FeaturePlot(appTHC, features = c("Pdgfra"), cols =c("lightgrey","#40E0D0"),pt.size = 0.1)+xlab("tsne_1")+ylab("tsne_2")
p2=FeaturePlot(appTHC, features = c("Cspg4"), cols =c("lightgrey","#40E0D0"),pt.size = 0.1)+xlab("tsne_1")+ylab("tsne_2")
p1 + p2 + plot_layout(ncol = 2)
ggsave("D:/app-thc/opc-marker.png", dpi=300,  width = 20,height =  9, units = "cm")

p1=FeaturePlot(appTHC, features = c("Dcx"), cols =c("lightgrey","#6B8E23") )+xlab("tsne_1")+ylab("tsne_2")
p2=FeaturePlot(appTHC, features = c("Prox1"), cols =c("lightgrey","#6B8E23") )+xlab("tsne_1")+ylab("tsne_2")
p1 + p2 + plot_layout(ncol = 2)
ggsave("D:/app-thc/immature-neuron-marker.png", dpi=300,  width = 20,height =  9, units = "cm")


appTHC$sample=factor(appTHC$sample,levels = c("WT", "APP_TG","APP_THC","APP_Cele","APP_Cele_THC"))
DimPlot(appTHC,reduction = "tsne",label = F, split.by = "sample", label.size = 15)+theme(legend.text = element_text(size = 10), axis.title.y = element_text(size = 22), axis.title.x = element_text(size = 22), 
                                                                                                     axis.text.x = element_text(size = 20),axis.text.y = element_text(size = 20),aspect.ratio = 1,strip.text.x = element_text(size = 30, face = "bold"),
                                                                                                     plot.subtitle = element_text(size = rel(18), vjust = 6, hjust = 0.4),legend.title = element_text(size = 12) ) +  guides(color = guide_legend(override.aes = list(size=4)) )+xlab("tsne_1")+ylab("tsne_2")
ggsave("D:/app-thc/5-tsne-cells-subset.png", dpi=900, height = 17, width = 50, units = "cm")
DimPlot(appTHC,reduction = "tsne",label = T,label.size = 6)
ggsave("D:/app-thc/tsne-thc1.png", dpi=300, height = 17, width = 20, units = "cm")

appTHC2 <- RenameIdents(appTHC,`1` = "Ext",`2` = "Ext",`19` = "Ext",`38` = "Ext",`50` = "Ext",`39` = "Ext",`45` = "Ext",`25` = "Ext",`44` = "Ext",`37` = "Ext",`18` = "Ext",`14` = "Ext",
                        `24` = "Ext",`27` = "Ext",`28` = "Ext",`48` = "Ext",`3` = "Ext",`16` = "Ext",`10` = "Ext",`29` = "Ext",`41` = "Ext",`53` = "Ext",`30` = "Ext",`47` = "Ext",
                        `55` = "Ext",`43` = "Ext",`5` = "Ext",`6` = "Ext",`34` = "Ext",`13` = "Ext",`35` = "Ext",`9` = "Ext",`3` = "Ext",`12` = "Ext",`15` = "Ext",`49` = "Inh",`21` = "Inh",
                        `20` = "Inh",`26` = "Inh",`33` = "Inh",`23` = "Inh",`40` = "Ast",`0` = "Ast",`11` = "Ast",`8` = "Mic",`31` = "Mic",`4` = "Olig",`7` = "Olig",`17` = "OPC")
DimPlot(appTHC2,reduction = "tsne",label = T)+NoLegend()
appTHC3=subset(appTHC2,idents=c("Ext","Inh","Olig","Ast","Mic","OPC"))
custom_colors <- c("#F8766D", "#027CFE", "#8402FE", "#00BF7D", "orange","#FC1116")
DimPlot(appTHC3,reduction = "tsne",label = F, label.size = 15, cols = custom_colors)+theme(aspect.ratio = 1,legend.text = element_text(size = 10),  # Adjust the size as needed
                                                                                                      legend.title = element_text(size = 12) ) +  guides(color = guide_legend(override.aes = list(size=4), ncol=1) )
ggsave("D:/app-thc/tsne-cells2.png", dpi=600, height = 20, width = 20, units = "cm")

FeaturePlot(appTHC3,features=c("Serpina3n","C4b","Cd83"))
### subtype of excitatory neurons

Exc=subset(appTHC3,idents=c("Ext"))


DefaultAssay(Exc) <- "integrated"
Exc <- ScaleData(Exc, verbose = FALSE)
Exc <- RunPCA(Exc, npcs = 30, verbose = FALSE)
future::plan("multisession", workers = 10)
options(future.globals.maxSize = 70 * 1024^3) # Set to 3.5 GiB
pbmc <- JackStraw(Exc, num.replicate = 100)
pbmc <- ScoreJackStraw(pbmc, dims = 1:20)
ElbowPlot(pbmc, ndims = 50)
Exc <- FindNeighbors(Exc, reduction = "pca", dims = 1:25)
Exc <- FindClusters(Exc, resolution = 2)
Exc <- RunTSNE(Exc, dims = 1:10)
DefaultAssay(Exc)="RNA"
FeaturePlot(Exc,c("Pex5l","Arhgap12","Fibcd1","Cpne4","Stxbp6","Prox1","Dkk3","Mpped1","Cdh24","Slc17a6","Nts","Cbln2"))
ggsave("D:/app-thc/neuron-marker2.png", dpi=300, width = 50, height = 30, units = "cm")
DefaultAssay(appTHC)="RNA"
DimPlot(Exc,reduction = "tsne", label=T,label.size = 12)
FeaturePlot(Exc,c("Pex5l","Arhgap12","Fibcd1","Cpne4","Stxbp6","Prox1","Dkk3","Mpped1","Cdh24","Slc17a6","Slc13a4","Mgp"))

ggsave("D:/app-thc/neuron-marker.png", dpi=300, width = 50, height = 30, units = "cm")
Exc2 <- RenameIdents(Exc,`4` = "DG GCs",`5` = "DG GCs",`14` = "DG GCs",`0` = "DG GCs",`27` = "DG GCs",`6` = "DG GCs",`13` = "DG GCs",`7` = "DG GCs",`3` = "DG GCs",'8' = "CA1 PNs",`9` = "CA1 PNs",`11` = "CA1 PNs",`1` = "CA1 PNs",`26` = "CA1 PNs",`20` = "CA1 PNs",'28'= "CA1 PNs",`25` = "CA1 PNs",`39` = "CA1 PNs",`16` = "CA1 PNs",`40` = "CA1 PNs",`38` = "CA1 PNs",`22` = "CA1 PNs",`19` = "CA1 PNs",`17` = "CA1 PNs",`35` = "CA1 PNs",`29` = "CA1 PNs",`15` = "CA1 PNs",`32` = "CA1 PNs",`37` = "CA1 PNs",`23` = "CA3 PNs",`34` = "CA3 PNs",`10` = "CA3 PNs",`12` = "CA3 PNs",`21` = "CA3 PNs",`36` = "CA3 PNs",`33` = "CA3 PNs")
DimPlot(Exc2,reduction = "tsne",label = T, label.size = 12)
####tsne plot of data
appTHC3$ident2=Idents(appTHC3)
appTHC3$cell_cluster <- as.character(Idents(appTHC3))
appTHC3$cell_cluster[Cells(Exc2)] <- paste(Idents(Exc2))
Idents(appTHC3)=appTHC3$cell_cluster
DimPlot(appTHC3, label = TRUE, reduction = "tsne")
DefaultAssay(appTHC3)="RNA"
FeaturePlot(appTHC3, "Ptgs2",split.by = "sample")

appTHC4=subset(appTHC3, idents=c("Mic","Ast","DG GCs","CA3 PNs","CA1 PNs","OPC","Olig","Inh"))
custom_colors <- c("#FF7400","#027CFE","#8402FE", "#00B578", "#4c4f54","red","#fe6cb7","#935735")

DimPlot(appTHC4,reduction = "tsne",label = F, label.size = 15,cols=custom_colors)+NoLegend()
ggsave("D:/app-thc/tsne_plot.png", dpi=300, height = 20, width = 24, units = "cm")
DimPlot(appTHC4,reduction = "tsne",label = T, label.size = 15,cols=custom_colors)+NoLegend()
ggsave("D:/app-thc/tsne_plo2.png", dpi=300, height = 20, width = 24, units = "cm")
Idents(appTHC4) =factor(Idents(appTHC4),levels = c("Ast","Mic","Olig","OPC","Inh Neu","CA1 PNs","CA3 PNs","DG GCs"))
appTHC4$orig.ident
custom_colors2 <- c("#8402FE","#8402FE","#00B578", "#00B578","#027CFE", "#027CFE", "#FF7400","#FF7400","#DBC816","#DBC816","#935735","#935735","red","red","#fe6cb7", "#fe6cb7", "#4c4f54","#4c4f54")
genemakers2=c("Gja1","Ntsr2","Csf1r","Cx3cr1","Mog","Plp1","Pdgfra","Cspg4","Syt1","Snap25","Gad1","Gad2","Hcn1","Mpped1","Dkk3","Cpne4","Fam163b","Prox1")
VlnPlot(appTHC4, features=genemakers2,cols=custom_colors2,stack = T,flip = T) +
  theme(legend.position = "none",axis.title.x = element_text(size=24),axis.text.x = element_text(size=26),axis.title.y = element_text(size=24),axis.text.y = element_text(size=24)) + ggtitle("Gene Markers")
ss=table(appTHC7$celltype.sample)
write.csv(ss,"D:/app-thc/cell_num.csv")


################Dotplot for gene markers################Dotplot for gene maFALSErkers
DotPlot(appTHC4,features=c("Syt1","Rbfox3","Gad1","Gad2","Cpne4","Cdh24","Arhgap12","Mppe1","Stxbp6","Prox1","C1qa","Cx3cr1","Gjb6","Gja1","Mog","Plp1","Pdgfra","Cspg4"))
appTHC4$sample
Idents(appTHC4)
appTHC4$celltype.sample2 <- Idents(appTHC4)
##restore these informations
appTHC4$celltype.sample3<- Idents(appTHC4)
appTHC4$celltype.sample2 <- gsub("Inh", "Inh Neu", appTHC4$celltype.sample2)

appTHC4$celltype.sample2=factor(appTHC4$celltype.sample2,levels=c("OPC","Olig","Ast","Mic","DG GCs","CA1 PNs","CA3 PNs","Inh Neu"))

Idents(appTHC4)=appTHC4$celltype.sample2
appTHC7=subset(appTHC4,idents=c("CA1 PNs","CA3 PNs","DG GCs","Inh Neu","OPC","Olig","Mic","Ast"))
appTHC7$celltype.sample2=factor(appTHC7$celltype.sample2,levels=c("OPC","Olig","Ast","Mic","Inh Neu","DG GCs","CA1 PNs","CA3 PNs"))
Idents(appTHC7)=appTHC7$celltype.sample2

DotPlot(appTHC7,features=c("Syt1","Slc17a7","Cpne4","Dkk3","Mpped1","Arhgap12","Stxbp6","Prox1","Gad1","Gad2","C1qa","Cx3cr1","Slc1a2","Ntsr2","Mog","Plp1","Pdgfra","Cspg4"),
        cols = c("lightgrey","red"))+theme_bw()+theme(axis.text.x = element_text(angle = 50,vjust=0.5,size=16),axis.text.y= element_text(size=22))
ggsave("D:/app-thc/dot_markers.png", dpi=300, height = 20, width = 24, units = "cm")

saveRDS(appTHC7, "D:/app-thc/appTHC4.RDS")
appTHC7=readRDS("D:/app-thc/appTHC4.RDS")
appTHC7$celltype.sample <- paste(Idents(appTHC7), appTHC7$sample, sep = "_")
appTHC7$celltype <- Idents(appTHC7)
Idents(appTHC7) <- "celltype.sample"
DefaultAssay(appTHC7) = "RNA"
appTHC7=JoinLayers(appTHC7)
DimPlot(appTHC7,reduction = "tsne",label = T, label.size = 15)
FeaturePlot(appTHC7,  features = c("Cdkn2a","Cdkn2d"), cols =c("lightgrey","red"),split.by ="sample")
neu=subset(appTHC7,idents=c("CA1 PNs","CA3 PNs","DG GCs","Inh Neu"))
FeaturePlot(neu,  features = c("Cdkn2a","Cdkn2d"), cols =c("lightgrey","red"),split.by ="sample")

# DEGs from exc neurons
Ext_APP_TGvsWT_degs = FindMarkers(appTHC7, ident.1 = c("Ext_APP_TG"), ident.2 = c("Ext_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Ext_APP_TGvsWT_degs,"D:/app-thc/Ext_APP_TGvsWT_DEGs.csv")
Ext_APP_THCvsTG_degs = FindMarkers(appTHC7, ident.1 = c("Ext_APP_THC"), ident.2 = c("Ext_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Ext_APP_THCvsTG_degs,"D:/app-thc/Ext_APP_THCvsTG_DEGs.csv")
Ext_APP_CelevsTG_degs = FindMarkers(appTHC7, ident.1 = c("Ext_APP_Cele"), ident.2 = c("Ext_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Ext_APP_CelevsTG_degs,"D:/app-thc/Ext_APP_CelevsTG_DEGs.csv")
Ext_APP_THCCelevsTG_degs = FindMarkers(appTHC7, ident.1 = c("Ext_APP_Cele_THC"), ident.2 = c("Ext_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Ext_APP_THCCelevsTG_degs,"D:/app-thc/Ext_APP_THCCelevsTG_DEGs.csv")

Ext_APP_THCvsWT_degs = FindMarkers(appTHC7, ident.1 = c("Ext_APP_THC"), ident.2 = c("Ext_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Ext_APP_THCvsWT_degs,"D:/app-thc/Ext_APP_THCvsWT_DEGs.csv")
Ext_APP_CelevsWT_degs = FindMarkers(appTHC7, ident.1 = c("Ext_APP_Cele"), ident.2 = c("Ext_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Ext_APP_CelevsWT_degs,"D:/app-thc/Ext_APP_CelevsWT_DEGs.csv")
Ext_APP_THCCelevsWT_degs = FindMarkers(appTHC7, ident.1 = c("Ext_APP_Cele_THC"), ident.2 = c("Ext_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Ext_APP_THCCelevsWT_degs,"D:/app-thc/Ext_APP_THCCelevsWT_DEGs.csv")


# DEGs from Inh Neu neurons
Inh_TGvsWT_degs = FindMarkers(appTHC7, ident.1 = c("Inh Neu_APP_TG"), ident.2 = c("Inh Neu_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Inh_TGvsWT_degs,"D:/app-thc/Inh Neu_APP_TGvsWT_DEGs.csv")
Inh_THCvsTG_degs = FindMarkers(appTHC7, ident.1 = c("Inh Neu_APP_THC"), ident.2 = c("Inh Neu_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Inh_THCvsTG_degs,"D:/app-thc/Inh Neu_APP_THCvsTG_DEGs.csv")
Inh_CelevsTG_degs = FindMarkers(appTHC7, ident.1 = c("Inh Neu_APP_Cele"), ident.2 = c("Inh Neu_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Inh_CelevsTG_degs,"D:/app-thc/Inh Neu_APP_CelevsTG_DEGs.csv")
Inh_THCCelevsTG_degs = FindMarkers(appTHC7, ident.1 = c("Inh Neu_APP_Cele_THC"), ident.2 = c("Inh Neu_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Inh_THCCelevsTG_degs,"D:/app-thc/Inh Neu_APP_THCCelevsTG_DEGs.csv")

Inh_THCvsWT_degs = FindMarkers(appTHC7, ident.1 = c("Inh Neu_APP_THC"), ident.2 = c("Inh Neu_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Inh_THCvsWT_degs,"D:/app-thc/DEGs/Inh/Inh_APP_THCvsWT_DEGs.csv")
Inh_CelevsWT_degs = FindMarkers(appTHC7, ident.1 = c("Inh Neu_APP_Cele"), ident.2 = c("Inh Neu_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Inh_CelevsWT_degs,"D:/app-thc/DEGs/Inh/Inh_APP_CelevsWT_DEGs.csv")
Inh_THCCelevsWT_degs = FindMarkers(appTHC7, ident.1 = c("Inh Neu_APP_Cele_THC"), ident.2 = c("Inh Neu_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Inh_THCCelevsWT_degs,"D:/app-thc/DEGs/Inh/Inh_APP_THCCelevsWT_DEGs.csv")


# DEGs from Ast
Ast_APP_TGvsWT_degs = FindMarkers(appTHC7, ident.1 = c("Ast_APP_TG"), ident.2 = c("Ast_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Ast_APP_TGvsWT_degs,"D:/app-thc/Ast_APP_TGvsWT_DEGs.csv")
Ast_APP_THCvsTG_degs = FindMarkers(appTHC7, ident.1 = c("Ast_APP_THC"), ident.2 = c("Ast_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Ast_APP_THCvsTG_degs,"D:/app-thc/Ast_APP_THCvsTG_DEGs.csv")
Ast_APP_CelevsTG_degs = FindMarkers(appTHC7, ident.1 = c("Ast_APP_Cele"), ident.2 = c("Ast_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Ast_APP_CelevsTG_degs,"D:/app-thc/Ast_APP_CelevsTG_DEGs.csv")
Ast_APP_THCCelevsTG_degs = FindMarkers(appTHC7, ident.1 = c("Ast_APP_Cele_THC"), ident.2 = c("Ast_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Ast_APP_THCCelevsTG_degs,"D:/app-thc/Ast_APP_THCCelevsTG_DEGs.csv")

Ast_APP_THCvsWT_degs = FindMarkers(appTHC7, ident.1 = c("Ast_APP_THC"), ident.2 = c("Ast_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Ast_APP_THCvsWT_degs,"D:/app-thc/DEGs/Ast/Ast_APP_THCvsWT_DEGs.csv")
Ast_APP_CelevsWT_degs = FindMarkers(appTHC7, ident.1 = c("Ast_APP_Cele"), ident.2 = c("Ast_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Ast_APP_CelevsWT_degs,"D:/app-thc/DEGs/Ast/Ast_APP_CelevsWT_DEGs.csv")
Ast_APP_THCCelevsWT_degs = FindMarkers(appTHC7, ident.1 = c("Ast_APP_Cele_THC"), ident.2 = c("Ast_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Ast_APP_THCCelevsWT_degs,"D:/app-thc/DEGs/Ast/Ast_APP_THCCelevsWT_DEGs.csv")

# DEGs from Mic
Mic_APP_TGvsWT_degs = FindMarkers(appTHC7, ident.1 = c("Mic_APP_TG"), ident.2 = c("Mic_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Mic_APP_TGvsWT_degs,"D:/app-thc/Mic_APP_TGvsWT_DEGs.csv")
Mic_APP_THCvsTG_degs = FindMarkers(appTHC7, ident.1 = c("Mic_APP_THC"), ident.2 = c("Mic_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Mic_APP_THCvsTG_degs,"D:/app-thc/Mic_APP_THCvsTG_DEGs.csv")
Mic_APP_CelevsTG_degs = FindMarkers(appTHC7, ident.1 = c("Mic_APP_Cele"), ident.2 = c("Mic_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Mic_APP_CelevsTG_degs,"D:/app-thc/Mic_APP_CelevsTG_DEGs.csv")
Mic_APP_THCCelevsTG_degs = FindMarkers(appTHC7, ident.1 = c("Mic_APP_Cele_THC"), ident.2 = c("Mic_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Mic_APP_THCCelevsTG_degs,"D:/app-thc/Mic_APP_THCCelevsTG_DEGs.csv")

Mic_APP_THCvsWT_degs = FindMarkers(appTHC7, ident.1 = c("Mic_APP_THC"), ident.2 = c("Mic_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Mic_APP_THCvsWT_degs,"D:/app-thc/DEGs/Mic/Mic_APP_THCvsWT_DEGs.csv")
Mic_APP_CelevsWT_degs = FindMarkers(appTHC7, ident.1 = c("Mic_APP_Cele"), ident.2 = c("Mic_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Mic_APP_CelevsWT_degs,"D:/app-thc/DEGs/Mic/Mic_APP_CelevsWT_DEGs.csv")
Mic_APP_THCCelevsWT_degs = FindMarkers(appTHC7, ident.1 = c("Mic_APP_Cele_THC"), ident.2 = c("Mic_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Mic_APP_THCCelevsWT_degs,"D:/app-thc/DEGs/Mic/Mic_APP_THCCelevsWT_DEGs.csv")

# DEGs from Olig
Olig_APP_TGvsWT_degs = FindMarkers(appTHC7, ident.1 = c("Olig_APP_TG"), ident.2 = c("Olig_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Olig_APP_TGvsWT_degs,"D:/app-thc/Olig_APP_TGvsWT_DEGs.csv")
Olig_APP_THCvsTG_degs = FindMarkers(appTHC7, ident.1 = c("Olig_APP_THC"), ident.2 = c("Olig_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Olig_APP_THCvsTG_degs,"D:/app-thc/Olig_APP_THCvsTG_DEGs.csv")
Olig_APP_CelevsTG_degs = FindMarkers(appTHC7, ident.1 = c("Olig_APP_Cele"), ident.2 = c("Olig_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Olig_APP_CelevsTG_degs,"D:/app-thc/Olig_APP_CelevsTG_DEGs.csv")
Olig_APP_THCCelevsTG_degs = FindMarkers(appTHC7, ident.1 = c("Olig_APP_Cele_THC"), ident.2 = c("Olig_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Olig_APP_THCCelevsTG_degs,"D:/app-thc/Olig_APP_THCCelevsTG_DEGs.csv")

Olig_APP_THCvsWT_degs = FindMarkers(appTHC7, ident.1 = c("Olig_APP_THC"), ident.2 = c("Olig_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Olig_APP_THCvsWT_degs,"D:/app-thc/DEGs/Olig/Olig_APP_THCvsWT_DEGs.csv")
Olig_APP_CelevsWT_degs = FindMarkers(appTHC7, ident.1 = c("Olig_APP_Cele"), ident.2 = c("Olig_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Olig_APP_CelevsWT_degs,"D:/app-thc/DEGs/Olig/Olig_APP_CelevsWT_DEGs.csv")
Olig_APP_THCCelevsWT_degs = FindMarkers(appTHC7, ident.1 = c("Olig_APP_Cele_THC"), ident.2 = c("Olig_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(Olig_APP_THCCelevsWT_degs,"D:/app-thc/DEGs/Olig/Olig_APP_THCCelevsWT_DEGs.csv")

# DEGs from CA1 PNs
CA1_APP_TGvsWT_degs = FindMarkers(appTHC7, ident.1 = c("CA1 PNs_APP_TG"), ident.2 = c("CA1 PNs_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(CA1_APP_TGvsWT_degs,"D:/app-thc/DEGs/CA1/CA1_APP_TGvsWT_DEGs.csv")
CA1_APP_THCvsTG_degs = FindMarkers(appTHC7, ident.1 = c("CA1 PNs_APP_THC"), ident.2 = c("CA1 PNs_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(CA1_APP_THCvsTG_degs,"D:/app-thc/DEGs/CA1_APP_THCvsTG_DEGs.csv")
CA1_APP_CelevsTG_degs = FindMarkers(appTHC7, ident.1 = c("CA1 PNs_APP_Cele"), ident.2 = c("CA1 PNs_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(CA1_APP_CelevsTG_degs,"D:/app-thc/DEGs/CA1_APP_CelevsTG_DEGs.csv")
CA1_APP_THCCelevsTG_degs = FindMarkers(appTHC7, ident.1 = c("CA1 PNs_APP_Cele_THC"), ident.2 = c("CA1 PNs_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(CA1_APP_THCCelevsTG_degs,"D:/app-thc/DEGs/CA1_APP_THCCelevsTG_DEGs.csv")

CA1_APP_THCvsWT_degs = FindMarkers(appTHC7, ident.1 = c("CA1 PNs_APP_THC"), ident.2 = c("CA1 PNs_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(CA1_APP_THCvsWT_degs,"D:/app-thc/DEGs/CA1/CA1_APP_THCvsWT_DEGs.csv")
CA1_APP_CelevsWT_degs = FindMarkers(appTHC7, ident.1 = c("CA1 PNs_APP_Cele"), ident.2 = c("CA1 PNs_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(CA1_APP_CelevsWT_degs,"D:/app-thc/DEGs/CA1/CA1_APP_CelevsWT_DEGs.csv")
CA1_APP_THCCelevsWT_degs = FindMarkers(appTHC7, ident.1 = c("CA1 PNs_APP_Cele_THC"), ident.2 = c("CA1 PNs_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(CA1_APP_THCCelevsWT_degs,"D:/app-thc/DEGs/CA1/CA1_APP_THCCelevsWT_DEGs.csv")
##### DEGs from DG GCs
DG_APP_TGvsWT_degs = FindMarkers(appTHC7, ident.1 = c("DG GCs_APP_TG"), ident.2 = c("DG GCs_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(DG_APP_TGvsWT_degs,"D:/app-thc/DG_APP_TGvsWT_DEGs.csv")
DG_APP_THCvsTG_degs = FindMarkers(appTHC7, ident.1 = c("DG GCs_APP_THC"), ident.2 = c("DG GCs_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(DG_APP_THCvsTG_degs,"D:/app-thc/DG_APP_THCvsTG_DEGs.csv")
DG_APP_CelevsTG_degs = FindMarkers(appTHC7, ident.1 = c("DG GCs_APP_Cele"), ident.2 = c("DG GCs_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(DG_APP_CelevsTG_degs,"D:/app-thc/DG_APP_CelevsTG_DEGs.csv")
DG_APP_THCCelevsTG_degs = FindMarkers(appTHC7, ident.1 = c("DG GCs_APP_Cele_THC"), ident.2 = c("DG GCs_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(DG_APP_THCCelevsTG_degs,"D:/app-thc/DG_APP_THCCelevsTG_DEGs.csv")

DG_APP_THCvsWT_degs = FindMarkers(appTHC7, ident.1 = c("DG GCs_APP_THC"), ident.2 = c("DG GCs_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(DG_APP_THCvsWT_degs,"D:/app-thc/DEGs/DG/DG_APP_THCvsWT_DEGs.csv")
DG_APP_CelevsWT_degs = FindMarkers(appTHC7, ident.1 = c("DG GCs_APP_Cele"), ident.2 = c("DG GCs_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(DG_APP_CelevsWT_degs,"D:/app-thc/DEGs/DG/DG_APP_CelevsWT_DEGs.csv")
DG_APP_THCCelevsWT_degs = FindMarkers(appTHC7, ident.1 = c("DG GCs_APP_Cele_THC"), ident.2 = c("DG GCs_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(DG_APP_THCCelevsWT_degs,"D:/app-thc/DEGs/DG/DG_APP_THCCelevsWT_DEGs.csv")

#### DEGs from CA3 PNs
CA3_APP_TGvsWT_degs = FindMarkers(appTHC7, ident.1 = c("CA3 PNs_APP_TG"), ident.2 = c("CA3 PNs_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(CA3_APP_TGvsWT_degs,"D:/app-thc/CA3_APP_TGvsWT_DEGs.csv")
CA3_APP_THCvsTG_degs = FindMarkers(appTHC7, ident.1 = c("CA3 PNs_APP_THC"), ident.2 = c("CA3 PNs_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(CA3_APP_THCvsTG_degs,"D:/app-thc/CA3_APP_THCvsTG_DEGs.csv")
CA3_APP_CelevsTG_degs = FindMarkers(appTHC7, ident.1 = c("CA3 PNs_APP_Cele"), ident.2 = c("CA3 PNs_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(CA3_APP_CelevsTG_degs,"D:/app-thc/CA3_APP_CelevsTG_DEGs.csv")
CA3_APP_THCCelevsTG_degs = FindMarkers(appTHC7, ident.1 = c("CA3 PNs_APP_Cele_THC"), ident.2 = c("CA3 PNs_APP_TG"), min.pct = 0.1, logfc.threshold = 0)
write.csv(CA3_APP_THCCelevsTG_degs,"D:/app-thc/CA3_APP_THCCelevsTG_DEGs.csv")

CA3_APP_THCvsWT_degs = FindMarkers(appTHC7, ident.1 = c("CA3 PNs_APP_THC"), ident.2 = c("CA3 PNs_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(CA3_APP_THCvsWT_degs,"D:/app-thc/DEGs/CA3/CA3_APP_THCvsWT_DEGs.csv")
CA3_APP_CelevsWT_degs = FindMarkers(appTHC7, ident.1 = c("CA3 PNs_APP_Cele"), ident.2 = c("CA3 PNs_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(CA3_APP_CelevsWT_degs,"D:/app-thc/DEGs/CA3/CA3_APP_CelevsWT_DEGs.csv")
CA3_APP_THCCelevsWT_degs = FindMarkers(appTHC7, ident.1 = c("CA3 PNs_APP_Cele_THC"), ident.2 = c("CA3 PNs_WT"), min.pct = 0.1, logfc.threshold = 0)
write.csv(CA3_APP_THCCelevsWT_degs,"D:/app-thc/DEGs/CA3/CA3_APP_THCCelevsWT_DEGs.csv")

######################################################################
#############          representative DEGs           #################
######################################################################
appTHC5=readRDS("D:/app-thc/appTHC4.RDS")
DimPlot(appTHC5, reduction = "tsne",label = F)
appTHC5$celltype.sample <- paste(Idents(appTHC5), appTHC5$sample, sep = "_")
appTHC5$celltype <- Idents(appTHC5)
Idents(appTHC5) <- "celltype.sample"
DefaultAssay(appTHC5) = "RNA"
appTHC5=JoinLayers(appTHC5)
DimPlot(appTHC5, reduction = "tsne",label = F,split.by = "celltype.sample")

appca1=subset(appTHC5,idents=c("CA1 PNs_WT","CA1 PNs_APP_TG","CA1 PNs_APP_Cele_THC","CA1 PNs_APP_THC","CA1 PNs_APP_Cele"))
appca3=subset(appTHC5,idents=c("CA3_WT","CA3_APP_TG","CA3_APP_APP_Cele_THC","CA3_APP_APP_THC","CA3_APP_APP_Cele"))
DG=subset(appTHC5,idents=c("DG_WT","DG_APP_TG","DG_APP_APP_Cele_THC","DG_APP_APP_THC","DG_APP_APP_Cele"))
appca1$celltype.sample=factor(appca1$celltype.sample, levels = c("CA1_WT","CA1_APP_TG","CA1_APP_APP_Cele_THC","CA1_APP_APP_THC","CA1_APP_APP_Cele"))
appca3$celltype.sample=factor(appca3$celltype.sample, levels = c("CA3_WT","CA3_APP_TG","CA3_APP_APP_Cele_THC","CA3_APP_APP_THC","CA3_APP_APP_Cele"))
DG$celltype.sample=factor(DG$celltype.sample, levels = c("DG_WT","DG_APP_TG","DG_APP_APP_Cele_THC","DG_APP_APP_THC","DG_APP_APP_Cele"))

genes =c("Lyn","Zfp943","Btf3l4","Rab5b","Zfp945","Napb","Cnih2","Taok2","Ppp2rla","Rtn4r")

library(scRNAtoolVis)

appca1$celltype.sample=factor(appca1$celltype.sample, levels = c("CA1 PNs_APP_Cele_THC","CA1 PNs_APP_Cele","CA1 PNs_APP_THC","CA1 PNs_APP_TG","CA1 PNs_WT"))
jjDotPlot(object=appca1, xtree = F,ytree=F,dot.col=c("white", "red"),legend.position="right",
          rescale = T, 
          rescale.min = 0,
          rescale.max = 1,
          point.geom = F,textSize=36,
          tile.geom = T,
          gene=c("Lyn","Zfp943","Btf3l4","Rab5b","Zfp945","Napb","Cnih2","Taok2","Ppp2r1a","Rtn4r"),id="celltype.sample") +
  theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=40), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),aspect.ratio = 0.5,
        legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
        legend.title = element_text(size = 14)   # Change the size of the legend title 
  )
ggsave("D:/app-thc/DEGs/CA1/representative-genes-heatmap-ca1.png",dpi=300,height = 20,width = 40, units = "cm")

appCA3=subset(appTHC5,idents=c("CA3 PNs_APP_Cele_THC","CA3 PNs_APP_Cele","CA3 PNs_APP_THC","CA3 PNs_APP_TG","CA3 PNs_WT"))
appCA3$celltype.sample=factor(appCA3$celltype.sample, levels = c("CA3 PNs_APP_Cele_THC","CA3 PNs_APP_Cele","CA3 PNs_APP_THC","CA3 PNs_APP_TG","CA3 PNs_WT"))
jjDotPlot(object=appCA3, xtree = F,ytree=F,dot.col=c("white", "red"),legend.position="right",
          rescale = T, 
          rescale.min = 0,
          rescale.max = 1,
          point.geom = F,textSize=36,
          tile.geom = T,
          gene=c("Ftl1","Lyn","Nrg1","Pak6","Rtn4r"),id="celltype.sample") +
  theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=40), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),aspect.ratio = 1,
        legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
        legend.title = element_text(size = 14)   # Change the size of the legend title 
  )
ggsave("D:/app-thc/DEGs/CA3/representative-genes-heatmap-CA3.png",dpi=300,height = 20,width = 40, units = "cm")



#####################################################
##human hpc degs for app thc project#########
######################################################

# Replace 'your_file.tsv' with the actual path to your TSV file
data <- read.table("D:/hongjun_ad/exprMatrix.tsv.gz", header = TRUE, sep = "\t", row.names = 1)
head(data)

seurat_object <- CreateSeuratObject(counts = data)

metadata <- read.table("D:/hongjun_ad/meta.tsv", header = TRUE, sep = "\t", row.names = 1)

# Ensure the row names in metadata match the cell barcodes in the Seurat object
seurat_object <- AddMetaData(object = seurat_object, metadata = metadata)
saveRDS(seurat_object,"D:/app-thc/AD_hpc_human/AD1.RDS")

pbmc=seurat_object
pbmc <- NormalizeData(pbmc, normalization.method = "LogNormalize", scale.factor = 10000)

pbmc <- FindVariableFeatures(pbmc, selection.method = "vst", nfeatures = 2000)
all.genes <- rownames(pbmc)
pbmc <- ScaleData(pbmc, features = all.genes)
pbmc <- RunPCA(pbmc, features = VariableFeatures(object = pbmc))
future::plan("multisession", workers = 10)
options(future.globals.maxSize = 70 * 1024^3) # Set to 3.5 GiB
pbmc <- JackStraw(pbmc, num.replicate = 100)
pbmc <- ScoreJackStraw(pbmc, dims = 1:20)
ElbowPlot(pbmc, ndims = 50)
pbmc <- FindNeighbors(pbmc, dims = 1:20)
pbmc <- FindClusters(pbmc, resolution = 2)
# Extract PCA embeddings for the desired dimensions
pca_embeddings <- pbmc@reductions$pca@cell.embeddings[, 1:10]

# Check for duplicate rows
duplicates <- duplicated(pca_embeddings)
num_duplicates <- sum(duplicates)

if (num_duplicates > 0) {
  message("Found ", num_duplicates, " duplicate cells. Proceeding to remove them.")
} else {
  message("No duplicates found. Check other potential issues.")
}
# Get cell names of non-duplicate cells
cells_to_keep <- colnames(pbmc)[!duplicates]

# Subset the Seurat object to remove duplicates
pbmc_filtered <- subset(pbmc, cells = cells_to_keep)
pbmc_filtered <- RunTSNE(pbmc_filtered , dims = 1:10)
pbmc=pbmc_filtered
#save the data
saveRDS(pbmc,"D:/app-thc/AD_hpc_human/AD2.RDS")
pbmc=readRDS("D:/app-thc/AD_hpc_human/AD2.RDS")
pbmc$MainTypes
DimPlot(pbmc, reduction = "tsne",label = T)

DimPlot(pbmc, reduction = "tsne",split.by = "MainTypes")
DimPlot(pbmc, reduction = "tsne",split.by = "Condition", label = T)
pbmc=readRDS("D:/app-thc/AD_hpc_human/AD2.RDS")

FeaturePlot(pbmc,features=c("SYT1","PROX1","STXBP6","PEX5L","MPPED1","CPNE4","PRKCB","GAD1","GAD2","AQP4","SLC1A2","CSF1R","CD74","PLP1","MBP","PDGFRA"))
ggsave("D:/app-thc/AD_hpc_human/markers.png",height=40,width=40,dpi=300,unit="cm")


DimPlot(pbmc, reduction = "tsne",label = T,label.size=15)
ggsave("D:/app-thc/AD_hpc_human/tsne1.png",height=40,width=40,dpi=300,unit="cm")
DimPlot(pbmc, reduction = "tsne",label = F)
ggsave("D:/app-thc/AD_hpc_human/tsne2.png",height=40,width=40,dpi=300,unit="cm")

# DEGs from cells
pbmc$celltype.sample <- paste(pbmc$MainTypes, pbmc$Condition, sep = "_")
pbmc$celltype <- Idents(pbmc)
Idents(pbmc) <- "celltype.sample"
DefaultAssay(pbmc) = "RNA"
factor(pbmc$celltype.sample)
pbmc=JoinLayers(pbmc)
###DEGs of total cells

pbmc$sample2="Cells"
pbmc$celltype.sample <- paste(pbmc$sample2,pbmc$Condition, sep = "_")
pbmc$celltype <- Idents(pbmc)
Idents(pbmc) <- "celltype.sample"
pbmc=JoinLayers(pbmc)
DefaultAssay(pbmc) = "RNA"
DimPlot(pbmc, reduction="tsne")
ggsave("D:/app-thc/AD_hpc_human/tsne3.png",height=40,width=40,dpi=300,unit="cm")

ad_degs = FindMarkers(pbmc, ident.1 = c("Cells_AD"), ident.2 = c("Cells_Ctrl"), min.pct = 0.1, logfc.threshold = 0)
write.csv(ad_degs,"D:/app-thc/AD_hpc_human/cells_degs_AD_vs_Ctrl.csv")


###annotate cell clusters
pbmc2 <- RenameIdents(pbmc,`26` = "CA1 PNs",`34` = "CA1 PNs",`27` = "CA1 PNs",`8` = "CA1 PNs",`24` = "CA1 PNs",`7` = "CA1 PNs",`22` = "CA1 PNs",`24` = "CA1 PNs",`5` = "CA1 PNs",
                      `35` = "CA1 PNs",`38` = "CA1 PNs",`6` = "CA1 PNs",`39` = "CA1 PNs",`14` = "CA1 PNs",`30` = "CA3 PNs",`21` = "CA3 PNs",`1` = "DG GCs",`33` = "DG GCs",`44` = "DG GCs",`29` = "DG GCs",`15` = "DG GCs",'37' = "AST",'23' = "AST",'12' = "AST",'13' = "AST",'20' = "MIC",
                      '0' = "OLIG",'11' = "OLIG",'2' = "OLIG",'4' = "OPC",'31' = "INH NEU",'9' = "INH NEU",'17' = "INH NEU",'25' = "INH NEU",'16' = "INH NEU")
saveRDS(pbmc2,"D:/app-thc/AD_hpc_human/AD3.RDS")
pbmc2=readRDS("D:/app-thc/AD_hpc_human/AD3.RDS")
DimPlot(pbmc2, reduction = "tsne",label = T,label.size=15)

pbmc3=subset(pbmc2, idents=c("MIC","AST","DG GCs","CA3 PNs","CA1 PNs","OPC","OLIG","INH NEU"))
custom_colors <- c("#FF7400", "#027CFE", "#8402FE", "#00B578", "#4c4f54","red","#fe6cb7","#935735")

DimPlot(pbmc3,reduction = "tsne",label = T, label.size = 15,cols=custom_colors)+NoLegend()
ggsave("D:/app-thc/AD_hpc_human/tsne_plot2.png", dpi=300, height = 20, width = 24, units = "cm")



pbmc3$Sample
pbmc3$sample=Idents(pbmc3)
pbmc3$celltype.sample <- paste(pbmc3$sample,pbmc3$Condition, sep = "_")
pbmc3$celltype <- Idents(pbmc3)
Idents(pbmc3) <- "celltype.sample"
DimPlot(pbmc3,reduction = "tsne",label = T, label.size = 15)+NoLegend()

pbmc3=JoinLayers(pbmc3)
DefaultAssay(pbmc3) = "RNA"


#DEGs from celltype
appCA1=subset(pbmc3,idents=c("CA1 PNs_AD","CA1 PNs_Ctrl"))
appCA1$sample=factor(appCA1$sample, levels = c("APP_Cele_THC","APP_Cele","APP_THC","APP_TG","WT"))
jjDotPlot(object=appCA1,      xtree = F,ytree=F,dot.col=c("white", "orange"),legend.position="right",
          rescale = T, 
          rescale.min = 0,
          rescale.max = 1,
          point.geom = F,textSize=36,
          tile.geom = T, out.csv.file = "D:/app-thc/AD_hpc_human/AD_CA1_shared_DEGs_normalizedData.csv",
          gene=c("WIPI2","LRP1","APC2"),id="celltype.sample") +
  theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=40), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),aspect.ratio = 0.3,
        legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
        legend.title = element_text(size = 14)   # Change the size of the legend title 
  )
appinh=subset(pbmc3,idents=c("INH NEU_AD","INH NEU_Ctrl"))
appCA1$sample=factor(appCA1$sample, levels = c("APP_Cele_THC","APP_Cele","APP_THC","APP_TG","WT"))
jjDotPlot(object=appCA1,      xtree = F,ytree=F,dot.col=c("white", "orange"),legend.position="right",
          rescale = T, 
          rescale.min = 0,
          rescale.max = 1,
          point.geom = F,textSize=36,
          tile.geom = T, out.csv.file = "D:/app-thc/AD_hpc_human/AD_inh_shared_DEGs_normalizedData.csv",
          gene=c("IDE","KIF5A"),id="celltype.sample") +
  theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=40), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),aspect.ratio = 0.3,
        legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
        legend.title = element_text(size = 14)   # Change the size of the legend title 
  )
dittoPlot(appCA1, "APP", group.by = "celltype.sample", boxplot.width = 0.6,min=0,jitter.width = 2,jitter.size = 0.6,
          plots = c("vlnplot","jitter"))+theme(legend.position = "upper", axis.title.x = element_blank(), axis.text.y = element_text(size = 70),
                                               axis.title.y = element_text(size = rel(6), hjust=0.5), axis.text.x = element_text(angle = 50, size = 70), aspect.ratio = 2,
                                               plot.title = element_text(size = rel(8), vjust = 6, hjust = 0.4), axis.ticks.x = element_blank())+stat_summary(fun.y = mean, geom='point', size = 40, shape = 95)+ ylab("log2(UMI)")+scale_x_discrete(labels=c( "glia_tKO"="tKO", "glia_WT"="WT", "glia_nKO"="nKO", "glia_aKO"="aKO"))

inh_degs=FindMarkers(pbmc3, ident.1="INH NEU_AD", ident.2 = "INH NEU_Ctrl",, min.pct = 0.1, logfc.threshold = 0)
write.csv(inh_degs,"D:/app-thc/AD_hpc_human/inh_degs_human_ad.csv")

ast_degs=FindMarkers(pbmc3, ident.1="AST_AD", ident.2 = "AST_Ctrl",, min.pct = 0.1, logfc.threshold = 0)
write.csv(inh_degs,"D:/app-thc/AD_hpc_human/ast_degs_human_ad.csv")

mic_degs=FindMarkers(pbmc3, ident.1="MIC_AD", ident.2 = "MIC_Ctrl",, min.pct = 0.1, logfc.threshold = 0)
write.csv(mic_degs,"D:/app-thc/AD_hpc_human/mic_degs_human_ad.csv")

olig_degs=FindMarkers(pbmc3, ident.1="OLIG_AD", ident.2 = "OLIG_Ctrl",, min.pct = 0.1, logfc.threshold = 0)
write.csv(olig_degs,"D:/app-thc/AD_hpc_human/olig_degs_human_ad.csv")

ca1_degs=FindMarkers(pbmc3, ident.1="CA1 PNs_AD", ident.2 = "CA1 PNs_Ctrl",, min.pct = 0.1, logfc.threshold = 0)
write.csv(ca1_degs,"D:/app-thc/ca1_degs_human_ad.csv")

ca3_degs=FindMarkers(pbmc3, ident.1="CA3 PNs_AD", ident.2 = "CA3 PNs_Ctrl",, min.pct = 0.1, logfc.threshold = 0)
write.csv(ca3_degs,"D:/app-thc/ca3_degs_human_ad.csv")

dg_degs=FindMarkers(pbmc3, ident.1="DG GCs_AD", ident.2 = "DG GCs_Ctrl",, min.pct = 0.1, logfc.threshold = 0)
write.csv(dg_degs,"D:/app-thc/dg_degs_human_ad.csv")

#################################################################################################
##original codes for normalized expression levels in app thc project#########
##################################################################################################



jjDotPlot <- function(
    object = NULL,
    assay = NULL,
    slot = "data",
    id = "seurat_clusters",
    split.by = NULL,
    split.by.aesGroup = FALSE,
    gene = NULL,
    markerGene = NULL,
    gene.order = NULL,
    cluster.order = NULL,
    point.geom = TRUE,
    point.shape = 21,
    tile.geom = FALSE,
    dot.col = c("white", "#990000"),
    midpoint = 0.5,
    scale = TRUE,
    col.min = -2.5,
    col.max = 2.5,
    rescale = FALSE,
    rescale.min = 0,
    rescale.max = 1,
    dot.min = 1,
    dot.max = 6,
    base_size = 14,
    x.text.angle = 90,
    x.text.hjust = 1,
    x.text.vjust = 0,
    ytree = TRUE,
    xtree = FALSE,
    tree.pos = NULL,
    same.pos.label = FALSE,
    size.width = 0.3,
    bar.width = 4.5,
    plot.margin = c(1, 1, 1, 1),
    anno = FALSE,
    anno_y_position = NULL,
    aesGroName = "cluster",
    segWidth = 0.8,
    lwd = 3,
    textRot = 90,
    textSize = 14,
    hjust = 0,
    legend.position = "right",
    bar.legendTitle = "Mean expression \n in group",
    point.legendTitle = "Fraction of cells \n in group (%)",
    # -----------------------------
    # New argument to export data
    # -----------------------------
    out.csv.file = NULL,
    ...
) {
  # set assays
  assay <- assay %||% Seurat::DefaultAssay(object = object)
  Seurat::DefaultAssay(object = object) <- assay
  
  # get gene expression
  if (is.null(gene) && !is.null(markerGene)) {
    geneExp <- Seurat::FetchData(
      object = object,
      vars = unique(markerGene$gene),
      slot = slot
    )
  } else if (!is.null(gene) && is.null(markerGene)) {
    geneExp <- Seurat::FetchData(
      object = object,
      vars = gene,
      slot = slot
    )
  } else {
    print("Please supply  one option!")
  }
  
  # get cluster number or celltype
  if (is.null(split.by)) {
    if (id %in% colnames(object@meta.data)) {
      geneExp$id <- object@meta.data[[id]]
    } else {
      geneExp$id <- Seurat::Idents(object)
    }
  } else {
    if (id %in% colnames(object@meta.data)) {
      geneExp$id <- paste(
        object@meta.data[[id]],
        " (", object@meta.data[[split.by]], ")",
        sep = ""
      )
    } else {
      geneExp$id <- paste(
        Seurat::Idents(object),
        " (", object@meta.data[[split.by]], ")",
        sep = ""
      )
    }
  }
  
  # calculate mean expressions and percent expression
  data.plot <- lapply(
    X = unique(x = geneExp$id),
    FUN = function(ident) {
      data.use <- geneExp[geneExp$id == ident, 1:(ncol(x = geneExp) - 1), drop = FALSE]
      avg.exp <- apply(
        X = data.use,
        MARGIN = 2,
        FUN = function(x) {
          return(mean(x = expm1(x = x)))
        }
      )
      pct.exp <- apply(X = data.use, MARGIN = 2, FUN = PercentAbove, threshold = 0)
      
      res <- data.frame(id = ident, avg.exp = avg.exp, pct.exp = pct.exp * 100)
      res$gene <- rownames(res)
      return(res)
    }
  ) %>%
    do.call("rbind", .) %>%
    data.frame()
  
  # scale mean expressions
  if (scale == TRUE) {
    data.plot <- purrr::map_df(unique(data.plot$gene), function(x) {
      tmp <- data.plot %>%
        dplyr::filter(gene == x)
      
      if (rescale == TRUE) {
        avg.exp.scale <- tmp %>%
          dplyr::select(avg.exp) %>%
          scale(.) %>%
          scales::rescale(., to = c(rescale.min, rescale.max))
      } else {
        avg.exp.scale <- tmp %>%
          dplyr::select(avg.exp) %>%
          scale(.) %>%
          Seurat::MinMax(., min = col.min, max = col.max)
      }
      
      tmp$avg.exp.scaled <- as.numeric(avg.exp.scale)
      return(tmp)
    })
  } else {
    data.plot$avg.exp.scaled <- log1p(data.plot$avg.exp)
  }
  
  # handle markerGene to define celltype
  if (!is.null(markerGene)) {
    celltype_info <- markerGene
    
    data.plot.res <- purrr::map_df(seq_len(nrow(data.plot)), function(x) {
      tmp <- data.plot[x, ]
      tmp$celltype <- celltype_info[which(celltype_info$gene == tmp$gene), aesGroName][[1]]
      return(tmp)
    })
    
    data.plot.res <- data.plot.res %>%
      dplyr::arrange(celltype)
  } else {
    data.plot.res <- data.plot
  }
  
  # gene order
  if (is.null(gene.order)) {
    data.plot.res$gene <- factor(data.plot.res$gene, levels = unique(data.plot.res$gene))
  } else {
    data.plot.res$gene <- factor(data.plot.res$gene, levels = unique(gene.order))
  }
  
  # cluster order
  if (!is.null(cluster.order)) {
    data.plot.res$id <- factor(data.plot.res$id, levels = unique(cluster.order))
  }
  
  # add group info if split.by
  if (!is.null(split.by)) {
    data.plot.res$group <- sapply(
      strsplit(as.character(data.plot.res$id), split = "\\(|\\)"),
      "[",
      2
    )
  }
  
  # ==========================
  # Build the wide matrix
  # ==========================
  plot.matrix <- data.plot.res %>%
    reshape2::dcast(id ~ gene, value.var = "avg.exp.scaled")
  
  rownames(plot.matrix) <- plot.matrix$id
  plot.matrix <- plot.matrix %>% dplyr::select(-id)
  
  # ---------------------------------------------------------------
  # OPTIONAL: Export this matrix to CSV if out.csv.file is provided
  # ---------------------------------------------------------------
  if (!is.null(out.csv.file)) {
    message("Writing heatmap matrix to: ", out.csv.file)
    write.csv(plot.matrix, file = out.csv.file, row.names = TRUE)
  }
  
  # ===========================
  # Start building the ggplot
  # ===========================
  pmain <- ggplot2::ggplot(
    data.plot.res,
    ggplot2::aes(x = gene, y = id)
  ) +
    ggplot2::theme_bw(base_size = base_size) +
    ggplot2::xlab("") +
    ggplot2::ylab("") +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::theme(
      plot.margin = ggplot2::margin(
        t = plot.margin[1], r = plot.margin[2],
        b = plot.margin[3], l = plot.margin[4],
        unit = "cm"
      ),
      axis.text = ggplot2::element_text(color = "black"),
      legend.direction = "horizontal",
      axis.text.x = ggplot2::element_text(
        angle = x.text.angle,
        hjust = x.text.hjust,
        vjust = x.text.vjust
      ),
      legend.position = legend.position
    )
  
  # colorbar layer
  colorbar.layer <- ggplot2::guides(
    fill = ggplot2::guide_colorbar(
      title = bar.legendTitle,
      title.position = "top",
      title.hjust = 0.5,
      barwidth = unit(bar.width, "cm"),
      frame.colour = "black",
      frame.linewidth = 0.8,
      ticks.colour = "black"
    )
  )
  
  # point size layer
  point.layer <- ggplot2::guides(
    size = ggplot2::guide_legend(
      title = point.legendTitle,
      title.position = "top",
      title.hjust = 0.5,
      label.position = "bottom",
      override.aes = list(
        color = "black",
        fill = "grey50"
      ),
      keywidth = ggplot2::unit(size.width, "cm")
    )
  )
  
  # handle fill colors
  if (is.null(split.by)) {
    if (length(dot.col) == 2) {
      pmain <- pmain +
        ggplot2::scale_fill_gradient(low = dot.col[1], high = dot.col[2])
    } else {
      pmain <- pmain +
        ggplot2::scale_fill_gradient2(
          low = dot.col[1],
          mid = dot.col[2],
          high = dot.col[3],
          midpoint = midpoint
        )
    }
  } else {
    if (split.by.aesGroup == FALSE) {
      pmain <- pmain +
        ggplot2::scale_fill_manual(values = dot.col)
    } else {
      if (length(dot.col) == 2) {
        pmain <- pmain +
          ggplot2::scale_fill_gradient(low = dot.col[1], high = dot.col[2])
      } else {
        pmain <- pmain +
          ggplot2::scale_fill_gradient2(
            low = dot.col[1],
            mid = dot.col[2],
            high = dot.col[3],
            midpoint = midpoint
          )
      }
    }
  }
  
  # point or tile geometry
  if (point.geom) {
    if (is.null(split.by)) {
      pmain <- pmain +
        ggplot2::geom_point(
          ggplot2::aes(fill = avg.exp.scaled, size = pct.exp),
          color = "black", shape = point.shape
        ) +
        colorbar.layer +
        point.layer +
        ggplot2::scale_size(range = c(dot.min, dot.max))
    } else {
      if (!split.by.aesGroup) {
        pmain <- pmain +
          ggplot2::geom_point(
            ggplot2::aes(fill = group, size = pct.exp),
            color = "black", shape = point.shape
          ) +
          point.layer +
          ggplot2::scale_size(range = c(dot.min, dot.max))
      } else {
        pmain <- pmain +
          ggplot2::geom_point(
            ggplot2::aes(fill = avg.exp.scaled, size = pct.exp),
            color = "black", shape = point.shape
          ) +
          colorbar.layer +
          point.layer +
          ggplot2::scale_size(range = c(dot.min, dot.max))
      }
    }
  } else if (tile.geom) {
    if (is.null(split.by)) {
      pmain <- pmain +
        ggplot2::geom_tile(
          ggplot2::aes(fill = avg.exp.scaled),
          color = "black"
        ) +
        colorbar.layer
    } else {
      if (!split.by.aesGroup) {
        pmain <- pmain +
          ggplot2::geom_tile(
            ggplot2::aes(fill = group),
            color = "black"
          ) +
          colorbar.layer
      } else {
        pmain <- pmain +
          ggplot2::geom_tile(
            ggplot2::aes(fill = avg.exp.scaled),
            color = "black"
          ) +
          colorbar.layer
      }
    }
  }
  
  # -----------------------
  # Build dendrograms
  # -----------------------
  # define label position
  if (is.null(tree.pos)) {
    if (ytree && !xtree) {
      tree.pos <- c("right", "right")
    } else if (!ytree && xtree) {
      tree.pos <- c("top", "top")
    } else {
      tree.pos <- c("right", "top")
    }
  }
  
  # Add ytree
  if (ytree) {
    if (!same.pos.label) {
      pytree <- pmain +
        ggh4x::scale_y_dendrogram(
          hclust = stats::hclust(stats::dist(plot.matrix)),
          position = tree.pos[1],
          labels = NULL
        ) +
        ggplot2::guides(y.sec = ggh4x::guide_axis_manual(labels = function(x) x))
    } else {
      pytree <- pmain +
        ggh4x::scale_y_dendrogram(
          hclust = stats::hclust(stats::dist(plot.matrix)),
          position = tree.pos[1]
        )
    }
  } else {
    pytree <- pmain
  }
  
  # Add xtree
  if (xtree) {
    if (!same.pos.label) {
      pxtree <- pytree +
        ggh4x::scale_x_dendrogram(
          hclust = stats::hclust(stats::dist(t(plot.matrix))),
          position = tree.pos[2],
          labels = NULL
        ) +
        ggplot2::guides(x.sec = ggh4x::guide_axis_manual(labels = function(x) x))
    } else {
      pxtree <- pytree +
        ggh4x::scale_x_dendrogram(
          hclust = stats::hclust(stats::dist(t(plot.matrix))),
          position = tree.pos[2]
        )
    }
  } else {
    pxtree <- pytree
  }
  
  # optionally add anno
  if (!is.null(markerGene) && anno) {
    panno <- jjAnno::annoSegment(
      object       = pxtree,
      annoPos      = "top",
      yPosition    = anno_y_position,
      aesGroup     = TRUE,
      aesGroName   = "celltype",
      segWidth     = segWidth,
      lwd          = lwd,
      addBranch    = TRUE,
      branDirection= -1,
      pCol         = rep("black", length(unique(celltype_info$cluster))),
      addText      = TRUE,
      textRot      = textRot,
      textCol      = rep("black", length(unique(celltype_info$cluster))),
      textSize     = textSize,
      hjust        = hjust,
      ...
    )
  } else {
    panno <- pxtree
  }
  
  return(panno)
}
appTHC7=readRDS("D:/app-thc/appTHC4.RDS")

syn=read.csv("D:/app-thc/DEGs/cells/thc_vs_tg/syn_DEG_filter.csv",sep=",")
ign=read.csv("D:/app-mgll/immune_genes.csv",sep=",")
ads=read.csv("D:/app-mgll/ad_gene.csv",sep=",")

appTHC7$celltype.sample <- paste(Idents(appTHC7), appTHC7$sample, sep = "_")
appTHC7$celltype <- Idents(appTHC7)
Idents(appTHC7) <- "celltype.sample"
DefaultAssay(appTHC7) = "RNA"
appTHC7=JoinLayers(appTHC7)
appTHC=appTHC7
appTHC$sample2="Cells"
appTHC$celltype.sample <- paste(appTHC$sample2,appTHC$sample, sep = "_")
appTHC$celltype <- Idents(appTHC)
Idents(appTHC) <- "celltype.sample"
DimPlot(appTHC,reduction = "tsne", label = TRUE)
DefaultAssay(appTHC) = "RNA"
appTHC=JoinLayers(appTHC) 




appCA1=subset(appTHC7,idents=c("CA1 PNs_WT","CA1 PNs_APP_TG","CA1 PNs_APP_THC","CA1 PNs_APP_Cele","CA1 PNs_APP_Cele_THC"))
appCA1$sample=factor(appCA1$sample, levels = c("APP_Cele_THC","APP_Cele","APP_THC","APP_TG","WT"))
jjDotPlot(object=appCA1,      xtree = F,ytree=F,dot.col=c("white", "orange"),legend.position="right",
          rescale = T, 
          rescale.min = 0,
          rescale.max = 1,
          point.geom = F,textSize=36,
          tile.geom = T, out.csv.file = "D:/app-thc/DEGs/CA1/ads_normalizedData.csv",
          gene=c("Wipi2","Lrp1","Apc2"),id="sample") +
  theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=40), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),aspect.ratio = 0.3,
        legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
        legend.title = element_text(size = 14)   # Change the size of the legend title 
  )
appcells=subset(appTHC,idents=c("Cells_WT","Cells_APP_TG","Cells_APP_THC","Cells_APP_Cele","Cells_APP_Cele_THC"))
appcells$sample=factor(appcells$sample, levels = c("APP_Cele_THC","APP_Cele","APP_THC","APP_TG","WT"))
jjDotPlot(object=appcells,      xtree = F,ytree=F,dot.col=c("white", "orange"),legend.position="right",
             rescale = T, 
            rescale.min = 0,
            rescale.max = 1,
             point.geom = F,textSize=36,
             tile.geom = T, out.csv.file = "D:/app-thc/DEGs/cells/ads_normalizedData.csv",
            gene=c("Wipi2","Lrp1","Apc2"),id="sample") +
 theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=40), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
            panel.grid.minor = element_blank(),aspect.ratio = 0.1,
           legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
            legend.title = element_text(size = 14))

appCA3 =subset(appTHC7,idents=c("CA3 PNs_WT","CA3 PNs_APP_TG","CA3 PNs_APP_THC","CA3 PNs_APP_Cele","CA3 PNs_APP_Cele_THC"))
appCA3$sample=factor(appCA3$sample, levels = c("APP_Cele_THC","APP_Cele","APP_THC","APP_TG","WT"))
jjDotPlot(object=appCA3,      xtree = F,ytree=F,dot.col=c("white", "orange"),legend.position="right",
          rescale = T, 
          rescale.min = 0,
          rescale.max = 1,
          point.geom = F,textSize=36,
          tile.geom = T, out.csv.file = "D:/app-thc/DEGs/CA3/syn_normalizedData.csv",
          gene=c("Ftl1","Lyn","Nrg1","Pak6","Rtn4r"),id="sample") +
  theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=40), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),aspect.ratio = 0.3,
        legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
        legend.title = element_text(size = 14)   # Change the size of the legend title 
  )


appDG=subset(appTHC7,idents=c("DG GCs_WT","DG GCs_APP_TG","DG GCs_APP_THC","DG GCs_APP_Cele","DG GCs_APP_Cele_THC"))
appDG$sample=factor(appDG$sample, levels = c("APP_Cele_THC","APP_Cele","APP_THC","APP_TG","WT"))
jjDotPlot(object=appDG,      xtree = F,ytree=F,dot.col=c("white", "orange"),legend.position="right",
          rescale = T, 
          rescale.min = 0,
          rescale.max = 1,
          point.geom = F,textSize=36,
          tile.geom = T, out.csv.file = "D:/app-thc/DEGs/DG/syn_normalizedData.csv",
          gene=syn[,1],id="sample") +
  theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=40), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),aspect.ratio = 0.3,
        legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
        legend.title = element_text(size = 14)   # Change the size of the legend title 
  )

appInh=subset(appTHC7,idents=c("Inh Neu_WT","Inh Neu_APP_TG","Inh Neu_APP_THC","Inh Neu_APP_Cele","Inh Neu_APP_Cele_THC"))
appInh$sample=factor(appInh$sample, levels = c("APP_Cele_THC","APP_Cele","APP_THC","APP_TG","WT"))
jjDotPlot(object=appInh,      xtree = F,ytree=F,dot.col=c("white", "orange"),legend.position="right",
          rescale = T, 
          rescale.min = 0,
          rescale.max = 1,
          point.geom = F,textSize=36,
          tile.geom = T, out.csv.file = "D:/app-thc/DEGs/Inh/ads_normalizedData.csv",
          gene=c("Ide","Kif5a"),id="sample") +
  theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=40), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),aspect.ratio = 0.3,
        legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
        legend.title = element_text(size = 14)   # Change the size of the legend title 
  )

appOlig=subset(appTHC7,idents=c("Olig_WT","Olig_APP_TG","Olig_APP_THC","Olig_APP_Cele","Olig_APP_Cele_THC"))
appOlig$sample=factor(appOlig$sample, levels = c("APP_Cele_THC","APP_Cele","APP_THC","APP_TG","WT"))
jjDotPlot(object=appOlig,      xtree = F,ytree=F,dot.col=c("white", "orange"),legend.position="right",
          rescale = T, 
          rescale.min = 0,
          rescale.max = 1,
          point.geom = F,textSize=36,
          tile.geom = T, out.csv.file = "D:/app-thc/DEGs/Olig/syn_normalizedData.csv",
          gene=c("Chd4","Ralbp1","Cpeb1","Pcdh15","Nr3c2","Dicer1","Ywhae","Akap7","Adam10"),id="sample") +
  theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=40), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),aspect.ratio = 0.3,
        legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
        legend.title = element_text(size = 14)   # Change the size of the legend title 
  )
jjDotPlot(object=appOlig,      xtree = F,ytree=F,dot.col=c("white", "orange"),legend.position="right",
          rescale = T, 
          rescale.min = 0,
          rescale.max = 1,
          point.geom = F,textSize=36,
          tile.geom = T, out.csv.file = "D:/app-thc/DEGs/Olig/ign_normalizedData.csv",
          gene=c("Pspc1","Nod1","Sppl3","Prkcb","Ndfip1","Xrcc4","Ankrd17","Kmt5b","Dicer1"),id="sample") +
  theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=40), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),aspect.ratio = 0.3,
        legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
        legend.title = element_text(size = 14)   # Change the size of the legend title 
  )


appMic=subset(appTHC7,idents=c("Mic_WT","Mic_APP_TG","Mic_APP_THC","Mic_APP_Cele","Mic_APP_Cele_THC"))
appMic$sample=factor(appMic$sample, levels = c("APP_Cele_THC","APP_Cele","APP_THC","APP_TG","WT"))
jjDotPlot(object=appMic,      xtree = F,ytree=F,dot.col=c("white", "orange"),legend.position="right",
          rescale = T, 
          rescale.min = 0,
          rescale.max = 1,
          point.geom = F,textSize=36,
          tile.geom = T, out.csv.file = "D:/app-thc/DEGs/Mic/ign_normalizedData.csv",
          gene=ign[,1],id="sample") +
  theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=40), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),aspect.ratio = 0.3,
        legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
        legend.title = element_text(size = 14)   # Change the size of the legend title 
  )
jjDotPlot(object=appMic,      xtree = F,ytree=F,dot.col=c("white", "orange"),legend.position="right",
          rescale = T, 
          rescale.min = 0,
          rescale.max = 1,
          point.geom = F,textSize=36,
          tile.geom = T, out.csv.file = "D:/app-thc/DEGs/Mic/ign_normalizedData.csv",
          gene=c("Tyrobp","H2-D1","H2-K1","Pspc1", "Rps6kb1","Usp15","Rps6ka3","Nrros"),id="sample") +
  theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=40), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),aspect.ratio = 0.3,
        legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
        legend.title = element_text(size = 14)   # Change the size of the legend title 
  )


appAst=subset(appTHC7,idents=c("Ast_WT","Ast_APP_TG","Ast_APP_THC","Ast_APP_Cele","Ast_APP_Cele_THC"))
appAst$sample=factor(appAst$sample, levels = c("APP_Cele_THC","APP_Cele","APP_THC","APP_TG","WT"))
jjDotPlot(object=appAst,      xtree = F,ytree=F,dot.col=c("white", "orange"),legend.position="right",
          rescale = T, 
          rescale.min = 0,
          rescale.max = 1,
          point.geom = F,textSize=36,
          tile.geom = T, out.csv.file = "D:/app-thc/DEGs/Ast/syn_normalizedData.csv",
          gene=c("Cttnbp2","Stau2","Exoc2","Kcnj3", "Trio","Sacm1l","Atp2b2","Zbtb4"),id="sample") +
  theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=40), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),aspect.ratio = 0.3,
        legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
        legend.title = element_text(size = 14)   # Change the size of the legend title 
  )

jjDotPlot(object=appAst,      xtree = F,ytree=F,dot.col=c("white", "orange"),legend.position="right",
          rescale = T, 
          rescale.min = 0,
          rescale.max = 1,
          point.geom = F,textSize=36,
          tile.geom = T, out.csv.file = "D:/app-thc/DEGs/Ast/ign_normalizedData.csv",
          gene=c("Rbpj","Rps6ka3","Adcy8","Nr3c1", "Ldlr","Foxp1","Lrp8","Lgals8"),id="sample") +
  theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=40), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),aspect.ratio = 0.3,
        legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
        legend.title = element_text(size = 14)   # Change the size of the legend title 
  )






appCA1=subset(appTHC7,idents=c("CA1 PNs_WT","CA1 PNs_APP_TG","CA1 PNs_APP_THC","CA1 PNs_APP_Cele","CA1 PNs_APP_Cele_THC"))
appCA1$sample=factor(appCA1$sample, levels = c("APP_Cele_THC","APP_Cele","APP_THC","APP_TG","WT"))

        
        
jjDotPlot(object=appCA1,      xtree = F,ytree=F,dot.col=c("white", "orange"),legend.position="right",
                  rescale = T, 
                  rescale.min = 0,
                  rescale.max = 1,
                  point.geom = F,textSize=36,
                  tile.geom = T, out.csv.file = "D:/app-thc/CellChat/cellchat_ca1_normalizedData.csv",
                  gene=c("Slitrk3"),id="sample") +
          theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=40), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
                panel.grid.minor = element_blank(),aspect.ratio = 0.1,
                legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
                legend.title = element_text(size = 14))

appcells=subset(appTHC,idents=c("Cells_WT","Cells_APP_TG","Cells_APP_THC","Cells_APP_Cele","Cells_APP_Cele_THC"))
appcells$sample=factor(appcells$sample, levels = c("APP_Cele_THC","APP_Cele","APP_THC","APP_TG","WT"))
jjDotPlot(object=appcells,      xtree = F,ytree=F,dot.col=c("white", "orange"),legend.position="right",
          rescale = T, 
          rescale.min = 0,
          rescale.max = 1,
          point.geom = F,textSize=36,
          tile.geom = T, out.csv.file = "D:/app-thc/DEGs/cells/ign_normalizedData.csv",
          gene=ads[,1],id="sample") +
  theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=40), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),aspect.ratio = 0.1,
        legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
        legend.title = element_text(size = 14))

appCA3 =subset(appTHC7,idents=c("CA3 PNs_WT","CA3 PNs_APP_TG","CA3 PNs_APP_THC","CA3 PNs_APP_Cele","CA3 PNs_APP_Cele_THC"))
appCA3$sample=factor(appCA3$sample, levels = c("APP_Cele_THC","APP_Cele","APP_THC","APP_TG","WT"))
jjDotPlot(object=appCA3,      xtree = F,ytree=F,dot.col=c("white", "orange"),legend.position="right",
          rescale = T, 
          rescale.min = 0,
          rescale.max = 1,
          point.geom = F,textSize=36,
          tile.geom = T, out.csv.file = "D:/app-thc/DEGs/CA3/ads_normalizedData.csv",
          gene=c("Fgf13","Fgf12"),id="sample") +
  theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=40), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),aspect.ratio = 0.3,
        legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
        legend.title = element_text(size = 14)   # Change the size of the legend title 
  )


appDG=subset(appTHC7,idents=c("DG GCs_WT","DG GCs_APP_TG","DG GCs_APP_THC","DG GCs_APP_Cele","DG GCs_APP_Cele_THC"))
appDG$sample=factor(appDG$sample, levels = c("APP_Cele_THC","APP_Cele","APP_THC","APP_TG","WT"))
jjDotPlot(object=appDG,      xtree = F,ytree=F,dot.col=c("white", "orange"),legend.position="right",
          rescale = T, 
          rescale.min = 0,
          rescale.max = 1,
          point.geom = F,textSize=36,
          tile.geom = T, out.csv.file = "D:/app-thc/CellChat/cellchat_dg_normalizedData.csv",
          gene=c("Psap","Ntrk2","Slit2"),id="sample") +
  theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=40), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),aspect.ratio = 0.3,
        legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
        legend.title = element_text(size = 14)   # Change the size of the legend title 
  )

appInh=subset(appTHC7,idents=c("Inh Neu_WT","Inh Neu_APP_TG","Inh Neu_APP_THC","Inh Neu_APP_Cele","Inh Neu_APP_Cele_THC"))
appInh$sample=factor(appInh$sample, levels = c("APP_Cele_THC","APP_Cele","APP_THC","APP_TG","WT"))
jjDotPlot(object=appInh,      xtree = F,ytree=F,dot.col=c("white", "orange"),legend.position="right",
          rescale = T, 
          rescale.min = 0,
          rescale.max = 1,
          point.geom = F,textSize=36,
          tile.geom = T, out.csv.file = "D:/app-thc/CellChat/cell_inh_normalizedData.csv",
          gene=c("Slit2","Ptprj"),id="sample") +
  theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=40), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),aspect.ratio = 0.3,
        legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
        legend.title = element_text(size = 14)   # Change the size of the legend title 
  )

appOlig=subset(appTHC7,idents=c("Olig_WT","Olig_APP_TG","Olig_APP_THC","Olig_APP_Cele","Olig_APP_Cele_THC"))
appOlig$sample=factor(appOlig$sample, levels = c("APP_Cele_THC","APP_Cele","APP_THC","APP_TG","WT"))
jjDotPlot(object=appOlig,      xtree = F,ytree=F,dot.col=c("white", "orange"),legend.position="right",
          rescale = T, 
          rescale.min = 0,
          rescale.max = 1,
          point.geom = F,textSize=36,
          tile.geom = T, out.csv.file = "D:/app-thc/CellChat/cellchat_oligo_normalizedData.csv",
          gene=c("Robo1","Fgfr2"),id="sample") +
  theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=40), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),aspect.ratio = 0.3,
        legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
        legend.title = element_text(size = 14)   # Change the size of the legend title 
  )



appMic=subset(appTHC7,idents=c("Mic_WT","Mic_APP_TG","Mic_APP_THC","Mic_APP_Cele","Mic_APP_Cele_THC"))
appMic$sample=factor(appMic$sample, levels = c("APP_Cele_THC","APP_Cele","APP_THC","APP_TG","WT"))
jjDotPlot(object=appMic,      xtree = F,ytree=F,dot.col=c("white", "orange"),legend.position="right",
          rescale = T, 
          rescale.min = 0,
          rescale.max = 1,
          point.geom = F,textSize=36,
          tile.geom = T, out.csv.file = "D:/app-thc/DEGs/Mic/ads_normalizedData.csv",
          gene=ads[,1],id="sample") +
  theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=40), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),aspect.ratio = 0.3,
        legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
        legend.title = element_text(size = 14)   # Change the size of the legend title 
  )



appAst=subset(appTHC7,idents=c("Ast_WT","Ast_APP_TG","Ast_APP_THC","Ast_APP_Cele","Ast_APP_Cele_THC"))
appAst$sample=factor(appAst$sample, levels = c("APP_Cele_THC","APP_Cele","APP_THC","APP_TG","WT"))
jjDotPlot(object=appAst,      xtree = F,ytree=F,dot.col=c("white", "orange"),legend.position="right",
          rescale = T, 
          rescale.min = 0,
          rescale.max = 1,
          point.geom = F,textSize=36,
          tile.geom = T, out.csv.file = "D:/app-thc/DEGs/Ast/ads_normalizedData.csv",
          gene=c("Csnk2a1","Csf1","Pik3r1"),id="sample") +
  theme(axis.text.x=element_text(size=32,vjust=0.5),axis.text.y=element_text(size=40), panel.border = element_blank(),  axis.ticks = element_blank(),panel.grid.major = element_blank(),  # Remove major grid lines
        panel.grid.minor = element_blank(),aspect.ratio = 0.3,
        legend.text = element_text(size = 18,angle = -90),   # Change the size of the legend text
        legend.title = element_text(size = 14)   # Change the size of the legend title 
  )




# 1) Read CSV into a new data frame called df
df <- read.csv("D:/app-mgll/DEGs/Olig/ignMyHeatmapData.csv", sep = ",")
df=as.data.frame(t(df))
colnames(df)=df[1,]
df=df[-1,]
head(df)
# 2) Create an empty data frame to store the rows that pass your conditions
filtered_rows <- data.frame()
df[2,]
df[1:3,5]
# 3) Loop over each row of df
df <- as.data.frame(lapply(df, as.numeric), row.names = rownames(df))

anyNA(df)
# Remove rows with NA values
df <- na.omit(df)

for(i in seq_len(nrow(df))) {
  
  # Calculate differences
  value1 <- df[i, 4] - df[i, 5]  # tg_degs - wt
  value2 <- df[i, 2] - df[i, 4]  # app_ako - TG
  value3 <- df[i, 1] - df[i, 5]  # app_nko - wt
  value4 <- df[i, 1] - df[i, 2]  # app_nko-app_ako
  # Check if all absolute differences exceed 0.4
  if (abs(value1) > 0.3 &&((value1>= 0&&value4>= 0&&value3>= 0&&value2<= 0)|(value1<= 0&&value3<= 0&&value4<= 0&&value2>= 0))&&
      abs(value2) > 0.3 &&
      abs(value4) > 0.2) {
    
    # Temporarily store the original row
    row_data <- df[i, ]
    
    # Add our calculated values as new columns
    row_data$value1 <- value1
    row_data$value2 <- value2
    row_data$value3 <- value3
    
    # Append to the filtered_rows data frame
    filtered_rows <- rbind(filtered_rows, row_data)
  }
}
head(filtered_rows)
# Inspect the filtered rows
degscom=read.csv("D:/app-mgll/DEGs/Olig/mgll_vs_tg/degs_combined.csv",sep=",")
head(degscom)
degscom[,1]
degscom=degscom %>% filter(degscom$p_val_Olig_degs_APP_TG_vs_WT.csv<=0.05|degscom$p_val_Olig_degs_APP_aKO_vs_TG.csv<0.05)
filtered_rows=filtered_rows %>% subset(rownames(filtered_rows)%in%degscom[,1])
head(filtered_rows)
write.csv(filtered_rows,"D:/app-mgll/DEGs/cells/ign-all-normalized-heatmap.csv")
######filter AD risk genes in combined DEGs csv files
degscom=read.csv("D:/app-thc/DEGs/cells/thc_vs_tg/degs_combined.csv",sep=",")
ads=read.csv("D:/app-mgll/ad_gene.csv",sep=",")
filtered_rows=degscom %>% subset(degscom[,2]%in%ads[,1])
write.csv(filtered_rows,"D:/app-thc/DEGs/cells/ADs_combined_DEGs.csv")










library(Seurat)
library(SeuratData)
library(SeuratDisk)
library(Seurat)
library(SeuratObject)
library(sceasy)  # For direct conversion to AnnData
appTHC <- readRDS("D:/app-thc/appTHC4.rds")
#加载所需要的
appTHC$celltype.sample <- paste(Idents(appTHC), appTHC$sample, sep = "_")
appTHC$celltype <- Idents(appTHC)
Idents(appTHC) <- "celltype.sample"
DefaultAssay(appTHC) = "RNA"
appTHC=JoinLayers(appTHC)
DimPlot(appTHC,reduction = "tsne",label = T, label.size = 15)
DimPlot(appTHC,reduction = "tsne",label=T)
#设置工作路径
getwd()
setwd("D:/app-thc/scenic/ast/cele/")
#读取自己的某一亚群的单细胞数据
scRNA<-subset(appTHC,idents=c("Inh Neu_APP_Cele_THC"))
#将counts数据提取出来
exprMat <- as.matrix(GetAssayData(scRNA,slot = "counts"))
# output matrix
write.csv(t(exprMat),file="Inhcelethcscenic.csv")

scRNA<-subset(appTHC,idents=c("Inh Neu_APP_TG"))
#将counts数据提取出来
exprMat <- as.matrix(GetAssayData(scRNA,slot = "counts"))
# output matrix
write.csv(t(exprMat),file="Inhappscenic.csv")

scRNA<-subset(appTHC,idents=c("Inh Neu_APP_Cele"))
#将counts数据提取出来
exprMat <- as.matrix(GetAssayData(scRNA,slot = "counts"))
# output matrix
write.csv(t(exprMat),file="Inhcelescenic.csv")

scRNA<-subset(appTHC,idents=c("Inh Neu_APP_THC"))
#将counts数据提取出来
exprMat <- as.matrix(GetAssayData(scRNA,slot = "counts"))
# output matrix
write.csv(t(exprMat),file="Inhthcscenic.csv")

scRNA<-subset(appTHC,idents=c("Inh Neu_WT"))
#将counts数据提取出来
exprMat <- as.matrix(GetAssayData(scRNA,slot = "counts"))
# output matrix
write.csv(t(exprMat),file="Inhwtscenic.csv")







