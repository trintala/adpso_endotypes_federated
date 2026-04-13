p<-c(
	"COPS", "ANF", "AnnotationDbi", "BiocParallel", "biomaRt", "caret", "circlize", "cluster", "ClusterR", "ComplexHeatmap", "cowplot", "CVXR", "data.table", "dnet", "doParallel", "dplyr", "FactoMineR", "fgsea", "flashClust", "foreach", "ggplot2", "gridExtra", "GSVA", "httr", "iClusterPlus", "igraph", "IntNMF", "jsonlite", "kBET", "Matrix", "mclust", "MOFA2", "msigdbr", "org.Hs.eg.db", "pals", "parallel", "plyr", "scales", "RColorBrewer", "reshape2", "reticulate", "ROntoTools", "Rtsne", "STRINGdb", "survival", "uwot"
)
for(i in p){
	print(sprintf("%s: %s", i, packageVersion(pkg=i)))
}
