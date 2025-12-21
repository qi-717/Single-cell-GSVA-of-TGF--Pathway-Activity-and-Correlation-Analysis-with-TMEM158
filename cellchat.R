library(Seurat)
library(dplyr)
library(magrittr)
library(CellChat)
library(patchwork)
library(tidydr)

rm(list = ls())
gc()


load("D:/R/scRNA/Class2/seurat_object.rdata")


 
case.object = subset(seurat_object, group == "tumor")
case.object=readRDS("TMEM158+ osteoblastic OS cell.rds")
case.object <- seurat_object
 
case.data = GetAssayData(case.object, assay = "RNA", layer = "data")
# 提取部分meta.data,主要是cell.types
case.meta = case.object@meta.data[,c("celltype", "TumorGroup")]

 
case.cellchat = createCellChat(object = case.data)
case.cellchat = addMeta(case.cellchat, meta = case.meta)
case.cellchat = setIdent(case.cellchat, ident.use = "TumorGroup")
 
levels(case.cellchat@idents)

 
showDatabaseCategory(CellChatDB.human)
case.cellchat@DB = CellChatDB.human# 小鼠导入CellChatDB.mouse
# CellChatDB.use = subsetDB(CellChatDB.human, search = "Secreted Signaling", key = "annotation")
# case.cellchat@DB = CellChatDB.use

 
case.cellchat = subsetData(case.cellchat)  
options(future.globals.maxSize = 5 * 1024^3)   
future::plan("multisession", workers = 4)  
case.cellchat = identifyOverExpressedGenes(case.cellchat)  
case.cellchat = identifyOverExpressedInteractions(case.cellchat)  
case.cellchat = projectData(case.cellchat, PPI.human)  
# case.cellchat = smoothData(case.cellchat, adj = PPI.human)  

case.cellchat = computeCommunProb(case.cellchat, raw.use = T)  
case.cellchat = filterCommunication(case.cellchat, min.cells = 10)  
case.cellchat = computeCommunProbPathway(case.cellchat)  
case.cellchat = aggregateNet(case.cellchat)  
case.cellchat = netAnalysis_computeCentrality(case.cellchat, slot.name = "netP")  

 
Case.net = subsetCommunication(case.cellchat)
save(case.cellchat, file = "TMEM158.rdata")
