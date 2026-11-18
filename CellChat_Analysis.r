

##################### CellChat for Dead or Alive #####################
library(CellChat)
library(patchwork)
library(Seurat,lib.loc="~/.Rlib")
set.seed(1234)
options(future.globals.maxSize = 50 * 1e9)

######################## Alive Week 1 ##########################
readRDS("../../260201_COVID_Single.Cell/260202_COVID_PBMC.only.azimuth.annt.rds") -> pbmc

barcodes <- colnames(pbmc@assays$RNA)[pbmc$dead_or_alive =="Alive"& pbmc$Visit == "week1"]
cellData <- subset(pbmc, cells= barcodes)
rm(pbmc)
data.input <- cellData[["RNA"]]$data # normalized data matrix
labels <- cellData$monaco.broad
meta <- data.frame(labels = labels,row.names = barcodes, samples = as.factor(cellData$Sample.ID)) # create a dataframe of the cell labels
cellchat <- createCellChat(object = data.input, meta = meta, group.by = "labels")
rm(cellData)

CellChatDB <- CellChatDB.human # use CellChatDB.mouse if running on mouse data
CellChatDB.use <- subsetDB(CellChatDB)
cellchat@DB <- CellChatDB.use

# subset the expression data of signaling genes for saving computation cost
cellchat <- subsetData(cellchat) # This step is necessary even if using the whole database

cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

######## Part II: Inference of cell-cell communication network
# do parallel
future::plan("multisession", workers = 11) 
cellchat <- computeCommunProb(cellchat, type = "triMean", population.size = TRUE) ##, population.size = TRUE
# cellchat <- filterCommunication(cellchat, min.cells = 10)
# When analyzing unsorted single-cell transcriptomes, under the assumption that abundant cell populations tend to 
# send collectively stronger signals than the rare cell populations, CellChat can also consider the effect of cell 
# proportion in each cell group in the probability calculation. USER can set population.size = TRUE.

## returns a data frame consisting of all the inferred cell-cell communications at the level of ligands/receptors. 
## Set slot.name = "netP" to access the the inferred communications at the level of signaling pathways
df.net <- subsetCommunication(cellchat) 

## gives the inferred cell-cell communications sending from cell groups 1 and 2 to cell groups 4 and 5.
# df.net <- subsetCommunication(cellchat, sources.use = c(1,2), targets.use = c(4,5)) 
## gives the inferred cell-cell communications mediated by signaling WNT and TGFb.
# df.net <- subsetCommunication(cellchat, signaling = c("WNT", "TGFb")) 

## Infer the cell-cell communication at a signaling pathway level
cellchat <- computeCommunProbPathway(cellchat)
## Calculate the aggregated cell-cell communication network
cellchat <- aggregateNet(cellchat)
save(cellchat, file="PBMC.Alive_week1.cellchat.RData")

######################## Dead Week 1 ##########################
readRDS("../../260201_COVID_Single.Cell/260202_COVID_PBMC.only.azimuth.annt.rds") -> pbmc

barcodes <- colnames(pbmc@assays$RNA)[pbmc$dead_or_alive =="Dead"& pbmc$Visit == "week1"]
cellData <- subset(pbmc, cells= barcodes)
rm(pbmc)
data.input <- cellData[["RNA"]]$data # normalized data matrix
labels <- cellData$monaco.broad
meta <- data.frame(labels = labels,row.names = barcodes, samples = as.factor(cellData$Sample.ID)) # create a dataframe of the cell labels
cellchat <- createCellChat(object = data.input, meta = meta, group.by = "labels")
rm(cellData)

CellChatDB <- CellChatDB.human # use CellChatDB.mouse if running on mouse data
CellChatDB.use <- subsetDB(CellChatDB)
cellchat@DB <- CellChatDB.use

# subset the expression data of signaling genes for saving computation cost
cellchat <- subsetData(cellchat) # This step is necessary even if using the whole database

cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

######## Part II: Inference of cell-cell communication network
# do parallel
future::plan("multisession", workers = 11) 
cellchat <- computeCommunProb(cellchat, type = "triMean")
# cellchat <- filterCommunication(cellchat, min.cells = 10)


## returns a data frame consisting of all the inferred cell-cell communications at the level of ligands/receptors. 
## Set slot.name = "netP" to access the the inferred communications at the level of signaling pathways
df.net <- subsetCommunication(cellchat) 

## gives the inferred cell-cell communications sending from cell groups 1 and 2 to cell groups 4 and 5.
# df.net <- subsetCommunication(cellchat, sources.use = c(1,2), targets.use = c(4,5)) 
## gives the inferred cell-cell communications mediated by signaling WNT and TGFb.
# df.net <- subsetCommunication(cellchat, signaling = c("WNT", "TGFb")) 

## Infer the cell-cell communication at a signaling pathway level
cellchat <- computeCommunProbPathway(cellchat)
## Calculate the aggregated cell-cell communication network
cellchat <- aggregateNet(cellchat)
save(cellchat, file="PBMC.Dead_week1.cellchat.RData")



######################## Alive Week 2 ##########################
readRDS("../../260201_COVID_Single.Cell/260202_COVID_PBMC.only.azimuth.annt.rds") -> pbmc

barcodes <- colnames(pbmc@assays$RNA)[pbmc$dead_or_alive =="Alive"& pbmc$Visit == "week2"]
cellData <- subset(pbmc, cells= barcodes)
rm(pbmc)
data.input <- cellData[["RNA"]]$data # normalized data matrix
labels <- cellData$monaco.broad
meta <- data.frame(labels = labels,row.names = barcodes, samples = as.factor(cellData$Sample.ID)) # create a dataframe of the cell labels
cellchat <- createCellChat(object = data.input, meta = meta, group.by = "labels")
rm(cellData)

CellChatDB <- CellChatDB.human # use CellChatDB.mouse if running on mouse data
CellChatDB.use <- subsetDB(CellChatDB)
cellchat@DB <- CellChatDB.use

# subset the expression data of signaling genes for saving computation cost
cellchat <- subsetData(cellchat) # This step is necessary even if using the whole database

cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

######## Part II: Inference of cell-cell communication network
# do parallel
future::plan("multisession", workers = 11) 
cellchat <- computeCommunProb(cellchat, type = "triMean")
# cellchat <- filterCommunication(cellchat, min.cells = 10)


## returns a data frame consisting of all the inferred cell-cell communications at the level of ligands/receptors. 
## Set slot.name = "netP" to access the the inferred communications at the level of signaling pathways
df.net <- subsetCommunication(cellchat) 

## gives the inferred cell-cell communications sending from cell groups 1 and 2 to cell groups 4 and 5.
# df.net <- subsetCommunication(cellchat, sources.use = c(1,2), targets.use = c(4,5)) 
## gives the inferred cell-cell communications mediated by signaling WNT and TGFb.
# df.net <- subsetCommunication(cellchat, signaling = c("WNT", "TGFb")) 

## Infer the cell-cell communication at a signaling pathway level
cellchat <- computeCommunProbPathway(cellchat)
## Calculate the aggregated cell-cell communication network
cellchat <- aggregateNet(cellchat)
save(cellchat, file="PBMC.Alive_week2.cellchat.RData")

######################## Dead Week 2 ##########################
readRDS("../../260201_COVID_Single.Cell/260202_COVID_PBMC.only.azimuth.annt.rds") -> pbmc

barcodes <- colnames(pbmc@assays$RNA)[pbmc$dead_or_alive =="Dead"& pbmc$Visit == "week2"]
cellData <- subset(pbmc, cells= barcodes)
rm(pbmc)
data.input <- cellData[["RNA"]]$data # normalized data matrix
labels <- cellData$monaco.broad
meta <- data.frame(labels = labels,row.names = barcodes, samples = as.factor(cellData$Sample.ID)) # create a dataframe of the cell labels
cellchat <- createCellChat(object = data.input, meta = meta, group.by = "labels")
rm(cellData)

CellChatDB <- CellChatDB.human # use CellChatDB.mouse if running on mouse data
CellChatDB.use <- subsetDB(CellChatDB)
cellchat@DB <- CellChatDB.use

# subset the expression data of signaling genes for saving computation cost
cellchat <- subsetData(cellchat) # This step is necessary even if using the whole database

cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)

######## Part II: Inference of cell-cell communication network
# do parallel
future::plan("multisession", workers = 11) 
cellchat <- computeCommunProb(cellchat, type = "triMean")
# cellchat <- filterCommunication(cellchat, min.cells = 10)


## returns a data frame consisting of all the inferred cell-cell communications at the level of ligands/receptors. 
## Set slot.name = "netP" to access the the inferred communications at the level of signaling pathways
df.net <- subsetCommunication(cellchat) 

## gives the inferred cell-cell communications sending from cell groups 1 and 2 to cell groups 4 and 5.
# df.net <- subsetCommunication(cellchat, sources.use = c(1,2), targets.use = c(4,5)) 
## gives the inferred cell-cell communications mediated by signaling WNT and TGFb.
# df.net <- subsetCommunication(cellchat, signaling = c("WNT", "TGFb")) 

## Infer the cell-cell communication at a signaling pathway level
cellchat <- computeCommunProbPathway(cellchat)
## Calculate the aggregated cell-cell communication network
cellchat <- aggregateNet(cellchat)
save(cellchat, file="PBMC.Dead_week2.cellchat.RData")


################ Run differential cell chat communication

DiffTargetProb <- function(DeadCellChat, AliveCellChat, pathway=TRUE) {

if(pathway){
as.data.frame(t(as.matrix(as.data.frame(DeadCellChat@netP$prob)))) -> Dead
as.data.frame(t(as.matrix(as.data.frame(AliveCellChat@netP$prob)))) -> Alive
} else {
as.data.frame(t(as.matrix(as.data.frame(DeadCellChat@net$prob)))) -> Dead
as.data.frame(t(as.matrix(as.data.frame(AliveCellChat@net$prob)))) -> Alive
}

colnames(Dead) <- paste(colnames(Dead),"Dead",sep=".")
colnames(Alive) <- paste(colnames(Alive),"Alive",sep=".")

Dead$ID <- rownames(Dead)
Alive$ID <- rownames(Alive)
merge(Alive, Dead, by="ID") -> aa
aa$t <- apply(as.matrix(aa[,2:21]), 1, function(row) {
  Dead <- row[11:20]
  Alive <- row[1:10]
  t.test(Dead, Alive, paired=TRUE)$statistic[[1]]
})

aa$p_values <- apply(as.matrix(aa[,2:21]), 1, function(row) {
  Dead <- row[11:20]
  Alive <- row[1:10]
  t.test(Dead, Alive, paired=TRUE)$p.value
})
p.adjust(aa$p_values,"BH") -> aa$adj.p
return(aa)
}


DiffSourceProb <- function(DeadCellChat, AliveCellChat, pathway=TRUE) {

if(pathway){
as.data.frame(t(as.matrix(as.data.frame(aperm(DeadCellChat@netP$prob, c(2,1,3)))))) -> Dead
as.data.frame(t(as.matrix(as.data.frame(aperm(AliveCellChat@netP$prob, c(2,1,3)))))) -> Alive
} else {
as.data.frame(t(as.matrix(as.data.frame(aperm(DeadCellChat@net$prob, c(2,1,3)))))) -> Dead
as.data.frame(t(as.matrix(as.data.frame(aperm(AliveCellChat@net$prob, c(2,1,3)))))) -> Alive
}

colnames(Dead) <- paste(colnames(Dead),"Dead",sep=".")
colnames(Alive) <- paste(colnames(Alive),"Alive",sep=".")

Dead$ID <- rownames(Dead)
Alive$ID <- rownames(Alive)
merge(Alive, Dead, by="ID") -> aa
aa$t <- apply(as.matrix(aa[,2:21]), 1, function(row) {
  Dead <- row[11:20]
  Alive <- row[1:10]
  t.test(Dead, Alive, paired=TRUE)$statistic[[1]]
})

aa$p_values <- apply(as.matrix(aa[,2:21]), 1, function(row) {
  Dead <- row[11:20]
  Alive <- row[1:10]
  t.test(Dead, Alive, paired=TRUE)$p.value
})
p.adjust(aa$p_values,"BH") -> aa$adj.p
return(aa)
}


load("PBMC.Dead_week1.cellchat.RData")
cellchat -> DeadCellChat
rm(cellchat)
load("PBMC.Alive_week1.cellchat.RData")
cellchat -> AliveCellChat
rm(cellchat)
DiffSourceProb(DeadCellChat, AliveCellChat, pathway=TRUE) -> wk1Diff
write.table(wk1Diff, file="Week1_DiffSource_Pathway.txt",sep="\t", row.names=F, quote=F)
DiffSourceProb(DeadCellChat, AliveCellChat, pathway=FALSE) -> wk1Diff
write.table(wk1Diff, file="Week1_DiffSource_LRs.txt",sep="\t", row.names=F, quote=F)

DiffTargetProb(DeadCellChat, AliveCellChat, pathway=TRUE) -> wk1Diff
write.table(wk1Diff, file="Week1_DiffTarget_Pathway.txt",sep="\t", row.names=F, quote=F)
DiffTargetProb(DeadCellChat, AliveCellChat, pathway=FALSE) -> wk1Diff
write.table(wk1Diff, file="Week1_DiffTarget_LRs.txt",sep="\t", row.names=F, quote=F)


rm(DeadCellChat,AliveCellChat)
load("PBMC.Dead_week2.cellchat.RData")
cellchat -> DeadCellChat
rm(cellchat)
load("PBMC.Alive_week2.cellchat.RData")
cellchat -> AliveCellChat
rm(cellchat)
DiffSourceProb(DeadCellChat, AliveCellChat, pathway=TRUE) -> wk1Diff
write.table(wk1Diff, file="Week2_DiffSource_Pathway.txt",sep="\t", row.names=F, quote=F)
DiffSourceProb(DeadCellChat, AliveCellChat, pathway=FALSE) -> wk1Diff
write.table(wk1Diff, file="Week2_DiffSource_LRs.txt",sep="\t", row.names=F, quote=F)

DiffTargetProb(DeadCellChat, AliveCellChat, pathway=TRUE) -> wk2Diff
write.table(wk2Diff, file="Week2_DiffTarget_Pathway.txt",sep="\t", row.names=F, quote=F)
DiffTargetProb(DeadCellChat, AliveCellChat, pathway=FALSE) -> wk2Diff
write.table(wk2Diff, file="Week2_DiffTarget_LRs.txt",sep="\t", row.names=F, quote=F)


####################### Identify signals contributing the most to outgoing or incoming signaling of certain cell groups ####################
load("PBMC.Alive_week1.cellchat.RData")
cellchat -> AliveWk1
load("PBMC.Dead_week1.cellchat.RData")
cellchat -> DeadWk1

library(CellChat)
library(patchwork)
object.list <- list(Dead = DeadWk1, Alive = AliveWk1)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))
save(cellchat, file = "cellchat_merged_PBMC_Alive_Dead.RData")

gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2))
gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight")
pdf("AliveDead_Week1_Interactions.pdf",height = 5,width= 6)
gg1 + gg2
dev.off()

cellGroup <- c("B cells", "CD4+ T cells", "CD8+ T cells", "Monocytes", "Neutrophils", "NK cells", "T cells")
gg1 <- netVisual_heatmap(cellchat,row.show=cellGroup,col.show=cellGroup)
#> Do heatmap based on a merged object
gg2 <- netVisual_heatmap(cellchat,row.show=cellGroup,col.show=cellGroup, measure = "weight")
#> Do heatmap based on a merged object
pdf("AliveDead_Week1_DifferentialInteractions.pdf",height = 3,width= 6)
gg1 + gg2
dev.off()


AliveWk1 <- netAnalysis_computeCentrality(AliveWk1, slot.name = "netP")
DeadWk1 <- netAnalysis_computeCentrality(DeadWk1, slot.name = "netP")

pathway.union <- union(AliveWk1@netP$pathways, DeadWk1@netP$pathways)
ht1 = netAnalysis_signalingRole_heatmap(AliveWk1, pattern = "outgoing", signaling = pathway.union, title = "Alive", width = 5, height = 10)
ht2 = netAnalysis_signalingRole_heatmap(DeadWk1, pattern = "outgoing", signaling = pathway.union, title = "Deceased", width = 5, height = 10)
pdf("AliveDead_Week1_Pathways_outgoing.pdf",height = 6,width= 6.3)
ht1 + ht2
dev.off()

ht1 = netAnalysis_signalingRole_heatmap(AliveWk1, pattern = "incoming", signaling = pathway.union, title = "Alive", width = 5, height = 10)
ht2 = netAnalysis_signalingRole_heatmap(DeadWk1, pattern = "incoming", signaling = pathway.union, title = "Deceased", width = 5, height = 10)
pdf("AliveDead_Week1_Pathways_incoming.pdf",height = 6,width= 6.3)
ht1 + ht2
dev.off()


ht1 = netAnalysis_signalingRole_heatmap(AliveWk1, pattern = "all", signaling = pathway.union, title = "Alive", width = 5, height = 10)
ht2 = netAnalysis_signalingRole_heatmap(DeadWk1, pattern = "all", signaling = pathway.union, title = "Deceased", width = 5, height = 10)
pdf("AliveDead_Week1_Pathways_All.pdf",height = 6,width= 6.3)
ht1 + ht2
dev.off()


################ Week 2  ################
load("PBMC.Alive_week2.cellchat.RData")
cellchat -> AliveWk2
load("PBMC.Dead_week2.cellchat.RData")
cellchat -> DeadWk2

object.list <- list(Alive = AliveWk2, Dead = DeadWk2)
cellchat <- mergeCellChat(object.list, add.names = names(object.list))
save(cellchat, file = "cellchat_merged_PBMC_Week2_Alive_Dead.RData")

gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2))
gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight")
pdf("AliveDead_Week2_Interactions.pdf",height = 5,width= 6)
gg1 + gg2
dev.off()

cellGroup <- c("B cells", "CD4+ T cells", "CD8+ T cells", "Monocytes", "Neutrophils", "NK cells", "T cells")
gg1 <- netVisual_heatmap(cellchat,row.show=cellGroup,col.show=cellGroup)
#> Do heatmap based on a merged object
gg2 <- netVisual_heatmap(cellchat,row.show=cellGroup,col.show=cellGroup, measure = "weight")
#> Do heatmap based on a merged object
pdf("AliveDead_Week2_DifferentialInteractions.pdf",height = 3,width= 6)
gg1 + gg2
dev.off()


AliveWk2 <- netAnalysis_computeCentrality(AliveWk2, slot.name = "netP")
DeadWk2 <- netAnalysis_computeCentrality(DeadWk2, slot.name = "netP")

pathway.union <- union(AliveWk2@netP$pathways, DeadWk2@netP$pathways)
ht1 = netAnalysis_signalingRole_heatmap(AliveWk2, pattern = "outgoing", signaling = pathway.union, title = "Alive", width = 5, height = 10)
ht2 = netAnalysis_signalingRole_heatmap(DeadWk2, pattern = "outgoing", signaling = pathway.union, title = "Deceased", width = 5, height = 10)
pdf("AliveDead_Week2_Pathways_outgoing.pdf",height = 6,width= 6.3)
ht1 + ht2
dev.off()

ht1 = netAnalysis_signalingRole_heatmap(AliveWk2, pattern = "incoming", signaling = pathway.union, title = "Alive", width = 5, height = 10)
ht2 = netAnalysis_signalingRole_heatmap(DeadWk2, pattern = "incoming", signaling = pathway.union, title = "Deceased", width = 5, height = 10)
pdf("AliveDead_Week2_Pathways_incoming.pdf",height = 6,width= 6.3)
ht1 + ht2
dev.off()

ht1 = netAnalysis_signalingRole_heatmap(AliveWk2, pattern = "all", signaling = pathway.union, title = "Alive", width = 5, height = 10)
ht2 = netAnalysis_signalingRole_heatmap(DeadWk2, pattern = "all", signaling = pathway.union, title = "Deceased", width = 5, height = 10)
pdf("AliveDead_Week2_Pathways_All.pdf",height = 6,width= 6.3)
ht1 + ht2
dev.off()















