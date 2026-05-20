# List the packages
used.packages <- c("readxl",
                   "tidyverse", # a
                   "reshape2", #
                   "reshape", #
                   "ggrepel", # 
                   "vegan" #
)
################
lapply(used.packages, library, character.only = TRUE)
setwd("~/Desktop/EF")
Raw_data <- read_xlsx("ED-10-EF.xlsx",
                      sheet = 1, col_names = T)

Data_Guilds <- subset(Raw_data, Example==1)#######
PPMRopt <- log10(100) #
PPMRwidth <- 1 #
Protection <- 1 #
Omnivory <- 0.2 #
Predation <- 0.5 #
resources <- which(Data_Guilds$BroadCategory=="Resource")
consumers <- which(Data_Guilds$BroadCategory!="Resource")
omnivoreselection <- apply(Data_Guilds[,c("P","L","S","B","F")], 1, function(x) any(x==1,na.rm = T))
omnivores <- which(omnivoreselection==T&Data_Guilds$Fa==1)
attr(omnivores, "names") <- NULL
matrix_Resources <- t(Data_Guilds[,c('P','L','S','B','F','Fa')])
#
if(Omnivory=="identity"){ #
  matrix_Resources2 <- matrix_Resources
}else{ # 
  matrix_Resources[matrix_Resources==0.5] <- Omnivory #
  #
  matrix_Resources2 <- scale(matrix_Resources, center = FALSE,
                             scale = colSums(matrix_Resources,na.rm = T))
  #
  matrix_Resources2['Fa',omnivores] <- Predation
  matrix_Resources2[seq(length(resources)),omnivores] <-
    (1-Predation)*scale(matrix_Resources[seq(length(resources)),omnivores], center = FALSE,
                        scale = colSums(matrix_Resources[seq(length(resources)),omnivores],na.rm = T))
}
colSums(matrix_Resources2,na.rm = T)
#
for(i in 7:length(Data_Guilds$Group)){
  matrix_Resources2 <- rbind(matrix_Resources2,matrix_Resources2[6,])}
rownames(matrix_Resources2) <- colnames(matrix_Resources2) <- Data_Guilds$Group
#
rm(list=c("matrix_Resources"))
#
Data_Guilds$PPMRoptCorrected <- Data_Guilds$PPMRopt*PPMRopt
Data_Guilds$PPMRwidthCorrected <- Data_Guilds$PPMRwidth*PPMRwidth
#
Data_Guilds$PreyMean <- Data_Guilds$MassMean-Data_Guilds$PPMRoptCorrected
Data_Guilds$PreySD <- Data_Guilds$MassSD*Data_Guilds$PPMRwidthCorrected
#
min.f1f2 <- function(x, mu1, mu2, sd1, sd2) {
  f1 <- dnorm(x, mean=mu1, sd=sd1)
  f2 <- dnorm(x, mean=mu2, sd=sd2)
  pmin(f1, f2)
}
#
matrix_SizeOverlap <- matrix(nrow = length(Data_Guilds$Group), ncol = length(Data_Guilds$Group))
rownames(matrix_SizeOverlap) <- colnames(matrix_SizeOverlap) <- Data_Guilds$Group
#
for(r in seq(nrow(matrix_SizeOverlap))){
  for(c in seq(ncol(matrix_SizeOverlap))){
    if(is.na(Data_Guilds$MassMean[r])==F&is.na(Data_Guilds$MassMean[c])==F){
      overlap <- integrate(min.f1f2, -Inf, Inf, mu1=Data_Guilds$MassMean[r], sd1=Data_Guilds$MassSD[r],
                           mu2=Data_Guilds$PreyMean[c], sd2=Data_Guilds$PreySD[c])
      matrix_SizeOverlap[[r, c]] <- round(overlap$value,3)
    } }
}
matrix_SizeOverlap[is.na(matrix_SizeOverlap)] <- 1 #
hist(matrix_SizeOverlap[matrix_SizeOverlap<1&matrix_SizeOverlap>0],
     main="Size distribution overlaps", xlab="Overlap, proportion") #
#
Data_Guilds$Protection <- Data_Guilds$Carnivore*Data_Guilds$Agility*Data_Guilds$PhysicalProtection*Data_Guilds$Metabolites
#
matrix_Protection <- matrix(1, nrow = length(Data_Guilds$Group), ncol = length(Data_Guilds$Group))
rownames(matrix_Protection) <- colnames(matrix_Protection) <- Data_Guilds$Group
#
matrix_Protection <- matrix_Protection*Data_Guilds$Protection #
matrix_Protection <- matrix_Protection*Protection #
hist(matrix_Protection,
     main="Protection distribution",
     xlab="Protection (lower values reflect higher protection)") #
#
matrix_Spatial2 <- Data_Guilds[,c('above','epi','hemi','eu')]
matrix_Spatial <- as.matrix(vegdist(matrix_Spatial2,method="bray",na.rm = T))
matrix_Spatial <- 1-matrix_Spatial
rownames(matrix_Spatial) <- colnames(matrix_Spatial) <- Data_Guilds$Group
####################################
####################################
####################################
####################################
write.csv(matrix_Spatial,"matrix_Spatial-NG-10.csv")
####################################
####################################
#
rm(list=c("matrix_Spatial2"))
#
matrix_Adjacency <- matrix_SizeOverlap*matrix_Spatial*matrix_Protection
# 
matrix_Adjacency[(length(resources)+1):length(matrix_Adjacency[,1]),] <-
  scale(matrix_Adjacency[(length(resources)+1):length(matrix_Adjacency[,1]),],
        center = FALSE,
        scale = colSums(matrix_Adjacency[(length(resources)+1):length(matrix_Adjacency[,1]),],na.rm = T))
#
matrix_Adjacency[(length(resources)+1):length(matrix_Adjacency[,1]),] <-
  t(t(matrix_Adjacency[(length(resources)+1):length(matrix_Adjacency[,1]),])*
      matrix_Resources2[(length(resources)+1),]) #
#
cbind(colSums(matrix_Adjacency[(length(resources)+1):length(matrix_Adjacency[,1]),]),
      matrix_Resources2[(length(resources)+1),])
#
matrix_Adjacency[resources,] <- matrix_Resources2[resources,]
#
colSums(matrix_Adjacency)
#
matrix_Adjacency <- round(matrix_Adjacency,5)
# 
matrix_Adjacency[is.na(matrix_Adjacency)==T] <- 0
#
hist(log10(matrix_Adjacency), main = "Distribution of feeding preferences",xlab = "Feeding preference, log10-tran
sformed")
#
#
#
pairwiseLinks <- reshape2::melt(cbind(
  V1=rownames(matrix_Adjacency),
  as.data.frame(matrix_Adjacency))
)
names(pairwiseLinks) <- c("Prey","Predator","Interaction")
pairwiseLinks <- pairwiseLinks[pairwiseLinks$Interaction>0,]
TL <- function(LL)
{
  LL <- t(LL)
  nn <- rowSums(LL); nn[nn==0] <- 1
  ww <- diag(1/nn)
  L1 <- ww %*% LL
  L2 <- L1 - diag(rep(1,length(nn)))
  b <- -1*rep(1,length(nn))
  Tro.lev <- solve(L2) %*% b
  return(Tro.lev)
}
#
pairwiseLinks_nodes <- Data_Guilds %>%
  select(Group,BroadCategory,Abbreviation,MassMean)
#
pairwiseLinks_nodes$TL <- as.numeric(TL(matrix_Adjacency))
#
pairwiseLinks_nodes$MassMean[resources] <- c(-1,-3,1,3,5,3,-2)
# 
pairwiseLinks_nodes$TL[pairwiseLinks_nodes$BroadCategory!="Resource"] <-
  jitter(pairwiseLinks_nodes$TL[pairwiseLinks_nodes$BroadCategory!="Resource"], amount=0.25)
#
pairwiseLinks_nodes$MassMean[pairwiseLinks_nodes$BroadCategory!="Resource"] <-
  jitter(pairwiseLinks_nodes$MassMean[pairwiseLinks_nodes$BroadCategory!="Resource"], amount=0.25)
#
pairwiseLinks_nodes_merge <-
  pairwiseLinks_nodes[,c("Group","Abbreviation","BroadCategory","MassMean","TL")]
names(pairwiseLinks_nodes_merge) <- paste("Prey",names(pairwiseLinks_nodes_merge),sep=".")
pairwiseLinks_labels <- merge(pairwiseLinks,pairwiseLinks_nodes_merge,by.x = "Prey",by.y = "Prey.Group")
# 
pairwiseLinks_nodes_merge <-
  pairwiseLinks_nodes[,c("Group","Abbreviation","BroadCategory","MassMean","TL")]
names(pairwiseLinks_nodes_merge) <- paste("Predator",names(pairwiseLinks_nodes_merge),sep=".")
pairwiseLinks <- merge(pairwiseLinks_labels,pairwiseLinks_nodes_merge,by.x = "Predator",by.y = "Predator.Group")
# 
ggplot(pairwiseLinks_nodes, aes(MassMean,TL))+
  geom_curve(data=subset(pairwiseLinks, Interaction>0.02&Prey!=Predator), # 
             aes(x=Prey.MassMean, xend=Predator.MassMean,
                 y=Prey.TL, yend=Predator.TL,
                 size=Interaction,alpha=Interaction),
             curvature = 0.1, arrow = arrow(length = unit(0.01, "npc"),ends = "last", type = "closed"),
             lineend = 'butt')+
  geom_point(data=subset(pairwiseLinks_nodes, BroadCategory!="Resource"),
             aes(fill=BroadCategory),shape=21, size=4, alpha=1)+
  geom_label_repel(data=subset(pairwiseLinks_nodes, BroadCategory!="Resource"),
                   aes(label=Abbreviation,fill=BroadCategory))+
  geom_label(data=subset(pairwiseLinks_nodes, BroadCategory=="Resource"),aes(label=Abbreviation),
             color="white",fill="black",size=5)+
  scale_size_continuous(range=c(.5,2))+
  scale_fill_manual(values=c('#c1d2b7','#d9e6b5','#fcdbbf','#ffb2ad','#b3b7de','#acbed2',"#dfdfdf"))+
  theme_minimal(base_size = 18)+
  ylab("Trophic level")+
  xlab("")+
  theme(panel.grid.major=element_blank(),
        panel.grid.minor=element_blank())
library(fluxweb)
biomasses <- Data_Guilds$Biomass # 
metabolic.rates <- Data_Guilds$Metabolism_perBiomass # 
Logit_ea <- 0.471*(Data_Guilds$PropN*100) - 2.097 # 
efficiencies <- round(exp(Logit_ea)/(1+exp(Logit_ea)),2)
Data_Fluxes <- fluxing(mat=matrix_Adjacency,biomasses=biomasses,
                       losses = metabolic.rates,
                       efficiencies=efficiencies,
                       bioms.prefs = F, bioms.losses = T, ef.level = "prey")####
Data_Fluxes[,c(6,7)] <- 0 # 
# 
Data_Fluxes_sums <- data.frame(Group=rownames(Data_Fluxes),Flux=rowSums(Data_Fluxes))
Data_Fluxes_sums$Function <- Data_Fluxes_sums$Group
Data_Fluxes_sums$Function[consumers] <- "Predation"
Data_Fluxes_sums <- aggregate(Flux~Function,Data_Fluxes_sums,sum) # 
sum(Data_Fluxes_sums$Flux) # 
Data_Fluxes_sums
####################################
##################################
####################################
##################################
####################################
##################################
################
#
pairwiseLinks <- reshape2::melt(cbind(
  V1=rownames(Data_Fluxes),
  as.data.frame(Data_Fluxes))
)
names(pairwiseLinks) <- c("Prey","Predator","Interaction")
pairwiseLinks <- pairwiseLinks[pairwiseLinks$Interaction>0,]
TL <- function(LL)
{
  LL <- t(LL)
  nn <- rowSums(LL); nn[nn==0] <- 1
  ww <- diag(1/nn)
  L1 <- ww %*% LL
  L2 <- L1 - diag(rep(1,length(nn)))
  b <- -1*rep(1,length(nn))
  Tro.lev <- solve(L2) %*% b
  return(Tro.lev)
}
# 
pairwiseLinks_nodes <- Data_Guilds %>%
  select(Group,BroadCategory,Abbreviation,MassMean,Biomass)
# 
pairwiseLinks_nodes$TL <- as.numeric(TL(matrix_Adjacency))
# 
pairwiseLinks_nodes$MassMean[resources] <- c(-0.5,0,0.5,1,1.5,2,2.5)
# 
pairwiseLinks_nodes$TL[pairwiseLinks_nodes$BroadCategory!="Resource"] <-
  jitter(pairwiseLinks_nodes$TL[pairwiseLinks_nodes$BroadCategory!="Resource"], amount=0.25)
# 
pairwiseLinks_nodes$MassMean[pairwiseLinks_nodes$BroadCategory!="Resource"] <-
  jitter(pairwiseLinks_nodes$MassMean[pairwiseLinks_nodes$BroadCategory!="Resource"], amount=0.25)
# 
pairwiseLinks_nodes_merge <-
  pairwiseLinks_nodes[,c("Group","Abbreviation","BroadCategory","MassMean","TL")]
names(pairwiseLinks_nodes_merge) <- paste("Prey",names(pairwiseLinks_nodes_merge),sep=".")
pairwiseLinks_labels <- merge(pairwiseLinks,pairwiseLinks_nodes_merge,by.x = "Prey",by.y = "Prey.Group")
# 
pairwiseLinks_nodes_merge <-
  pairwiseLinks_nodes[,c("Group","Abbreviation","BroadCategory","MassMean","TL")]
names(pairwiseLinks_nodes_merge) <- paste("Predator",names(pairwiseLinks_nodes_merge),sep=".")
pairwiseLinks <- merge(pairwiseLinks_labels,pairwiseLinks_nodes_merge,by.x = "Predator",by.y = "Predator.Group")
# 
ggplot(pairwiseLinks_nodes, aes(MassMean,TL))+
  geom_curve(data=subset(pairwiseLinks, Prey!=Predator), # 
             aes(x=Prey.MassMean, xend=Predator.MassMean,
                 y=Prey.TL, yend=Predator.TL,
                 size=Interaction,alpha=Interaction,color=Predator.BroadCategory),
             curvature = 0.1, arrow = arrow(length = unit(0.01, "npc"),ends = "last", type = "closed"),
             lineend = 'butt')+
  scale_alpha_continuous(range=c(0.5,1))+
  scale_color_manual(values=c('#c1d2b7','#FF9933','orange','#ffb2ad','#b3b7de','#acbed2',"#dfdfdf"))+
  geom_point(data=subset(pairwiseLinks_nodes, BroadCategory!="Resource"),
             aes(fill=BroadCategory),shape=21, size=4)+
  geom_label_repel(data=subset(pairwiseLinks_nodes, BroadCategory!="Resource"),
                   aes(label=Abbreviation,fill=BroadCategory))+
  geom_label(data=subset(pairwiseLinks_nodes, BroadCategory=="Resource"),aes(label=Abbreviation),
             color="white",fill="black",size=5)+
  scale_size_continuous(range=c(0.5,2))+
  scale_fill_manual(values=c('#c1d2b7','white','#FF9933','#ffb2ad','#b3b7de','#acbed2',"#dfdfdf"))+
  theme_minimal(base_size = 18)+
  ylab("Trophic level")+
  xlab("")+
  theme(panel.grid.major=element_blank(),
        panel.grid.minor=element_blank())
##############################
##############################
############################
# 
library(dplyr)
library(readr)
library(readxl)
setwd("~/Desktop/EF")
# 
nodes_data <- read_csv("pairwiseLinks_nodes-t.csv")

# 
predator_prey_data <- read_excel("pairwiseLinks-ED-4.xlsx", sheet = "Sheet 1")

# 
merged_data <- predator_prey_data %>%
  left_join(nodes_data %>% select(Group, Vertical), by = c("Predator" = "Group")) %>%
  rename_with(~ "Predator.Vertical", .cols = "Vertical") %>%
  left_join(nodes_data %>% select(Group, Vertical), by = c("Prey" = "Group")) %>%
  rename_with(~ "Prey.Vertical", .cols = "Vertical")

# 
print(merged_data)
setwd("~/Desktop/EF/Vertical")
write.xlsx(merged_data,"pairwiseLinks-ED-4-Vertical.xlsx")

# 
library(dplyr)
library(readr)
setwd("~/Desktop/EF")
# 
nodes_ng_data <- read_csv("pairwiseLinks_nodes-t.csv")
nodes_ag_data <- read_csv("pairwiseLinks_nodes-ED-4.csv")

# 
merged_data <- nodes_ag_data %>%
  left_join(nodes_ng_data %>% select(Group, Vertical), by = "Group")

# 
print(merged_data)
setwd("~/Desktop/EF/Vertical")
write.csv(merged_data,"pairwiseLinks_nodes-ED-4-Vertical.csv")

########## 
setwd("~/Desktop/EF/Vertical")
data <- read_xlsx("~/Desktop/EF/Vertical/pairwiseLinks-NG-9-Vertical.xlsx")
data_nodes <- read.csv("~/Desktop/EF/Vertical/pairwiseLinks_nodes-NG-9-Vertical.csv")
ggplot(data_nodes, aes(TL, Vertical)) +
  geom_curve(
    data = subset(data, Prey != Predator), # 
    aes(
      x = Prey.TL, xend = Predator.TL,
      y = Prey.Vertical, yend = Predator.Vertical,
      size = Interaction,        # 
      alpha = Interaction,       # 
      linetype = ifelse(Interaction < 0.3, "dashed", "solid") # 
    ),
    curvature = 0.1, 
    color = "black",
    arrow = arrow(
      length = unit(0.01, "npc"),
      ends = "last", type = "closed"
    ),
    lineend = 'butt'
  ) +
  # 
  scale_size_continuous(
    range = c(0.5, 3),         # 
    breaks = c(0, 1, 2, 3)       # 
  ) +
  # 
  scale_alpha_continuous(
    range = c(0.3, 1.0),         # 
    breaks = c(0, 1, 2, 3)       # 
  ) +
  # 
  scale_linetype_identity() +     # 
  geom_label(
    data = subset(data_nodes, BroadCategory == "Resource"),
    aes(label = Abbreviation),
    color = "white", fill = "black", size = 5
  ) +
  scale_color_manual(
    values = c('#c1d2b7', '#FF9933', 'orange', '#ffb2ad', '#b3b7de', '#acbed2', "#dfdfdf")
  ) +
  geom_point(
    data = subset(data_nodes, BroadCategory != "Resource"),
    aes(fill = BroadCategory),
    shape = 21, size = 4
  ) +
  geom_label(
    data = subset(data_nodes, BroadCategory == "Resource"),
    aes(label = Abbreviation),
    color = "white", fill = "black", size = 5
  ) +
  geom_label_repel(
    data = subset(data_nodes, BroadCategory != "Resource"),
    aes(label = Abbreviation, fill = BroadCategory)
  ) +
  scale_fill_manual(
    values = c('#c1d2b7', '#FF9933', '#FF9933', '#ffb2ad', '#b3b7de', '#acbed2', "#dfdfdf")
  ) +
  theme_minimal(base_size = 18) +
  ylab("Vertical position") +
  xlab("Trophic level") +
  theme(
    legend.position = "right",    # 
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )