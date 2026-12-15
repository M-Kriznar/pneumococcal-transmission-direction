myoutput_patStats<-read.csv("myoutput_patStats.csv", header=TRUE)

## Get the rows that are not equal to 0 or 1
myoutput_patStats_1 <- myoutput_patStats[myoutput_patStats$tips > 1,]

## turn them into a vector/list (i just learned a list is not a vector, whoops) CHANGE ,1 to ,2 for Tree ID
myoutput_patStats_2 <- as.vector(myoutput_patStats_1[,2])

## get a printout of the duplicated values (so the Letters that have two Numbers not equal to 0 or 1)
list <- unique(myoutput_patStats_2[duplicated(myoutput_patStats_2)])

list_clean<-paste0("RAxML_bestTree.InWindow_",list,".tree")

lapply(list_clean, write, "list_min2tips.txt", append=TRUE, ncolumns=1000)
