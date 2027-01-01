#Don't forget to set your working directory! I recommend setting it to the directory where you have your STRUCTURE results files and NOTHING ELSE.

#install.packages(c("devtools","ggplot2","gridExtra","gtable","label.switching","tidyr"),dependencies=T)

library(pophelper)
library(gridExtra)

# STRUCTURE files (do not use this command to read local files)
sfiles <- list.files(path='STRUCTURE/main_analysis/results/', full.names=T) # <-- Look carefully here! You must put in the path where you have put the results files. No other files can be in that directory!

# basic usage
slist <- readQ(files=sfiles)
attributes(slist[[1]])
readQ(files=sfiles,filetype="structure")

sr1 <- summariseQ(tabulateQ(slist))
write.csv(evannoMethodStructure(sr1), "STRUCTURE/main_analysis/evannoMethodStructure.csv", na = "") 

p <- evannoMethodStructure(data=sr1,exportplot=F,returnplot=T,returndata=F,basesize=12,linesize=0.7)
grid.arrange(p)
# K = 13 is optimal

#labels.df <- read.table('STRUCTURE/main_analysis/labels.tsv')
labels.df <- read.table('STRUCTURE/labels.csv', header=TRUE)
labels <- labels.df$x

# Meta
meta <- read.csv("data/meta/meta_all.csv", header = T)
meta <- meta[2:length(colnames(meta))]

merged_labels <- merge(meta, labels.df, by.x="Strain", by.y="x", all.y = T)

#merged_labels$Strain == labels

merged_labels <- merged_labels[, c('Strain', 'Host', 'Site', 'CHR_haplotype')]


head(merged_labels)
# add labels as rownames to qlist
list1 <- slist[16]
list2 <- slist[17]
list3 <- slist[18]

rownames(slist[16][[1]]) <- labels
rownames(slist[17][[1]]) <- labels
rownames(slist[18][[1]]) <- labels


plotQ(slist[16], returnplot = T, exportplot=F, showlegend = T,  
      showindlab = T, sharedindlab=FALSE, indlabangle=45, useindlab = TRUE)

plotQ(slist[16], returnplot = T, exportplot=F, showlegend = T,  
      showindlab = T, sharedindlab=FALSE, indlabangle=45, ordergrp = T, sortind="all", useindlab = TRUE)

slist13 <- alignK(slist[c(16,17,18)])


plotQ(slist13, imgoutput="join", returnplot = T, exportplot=F, showlegend = T,  
      showindlab = T, sharedindlab=FALSE, indlabangle=45, ordergrp = T, sortind="all", useindlab = TRUE)

# With group label
host <- merged_labels[,2, drop=FALSE]
site <- merged_labels[,3, drop=FALSE]
chr <- merged_labels[,4, drop=FALSE]
chr_host <- merged_labels[,c(4,2), drop=FALSE]

p1 <- plotQ(slist[16], returnplot=T, exportplot = F, showlegend = T, 
            grplab=chr_host, grplabsize = 3.5, linesize = 0.8, pointsize=3, grplabangle = 45, 
            showindlab=T, useindlab = T, ordergrp = T, sortind = 'all')

plot(p1$plot[[1]])


head(slist[[18]])

