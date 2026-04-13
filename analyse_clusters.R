library(ggplot2)

## Section 1: Input configuration section
# Input files, adjust file names as needed
# May be set to NULL to skip
les_ad_expression_filename <- NULL # e.g., "input/les_ad_expression.csv.gz"
les_pso_expression_filename <- NULL # e.g., "input/les_pso_expression.csv.gz"

les_ad_pheno_filename <- NULL # e.g., "input/les_ad_pheno.csv"
les_pso_pheno_filename <- NULL # e.g., "input/les_pso_pheno.csv"

normalize_expression <- TRUE # if input is unnormalized counts
log2_transform <- TRUE # if input is not already log2 scale

phenodata_summaries <- TRUE # Output summary statistics tables 
phenodata_means_freqs <- TRUE # Include mean and frequency in summary stats

## Section 2: COPS paramaters
PARALLEL = 10 # number of threads to run on
NRUNS = 2 # number of repeats CV for stability analysis
NFOLDS = 5 # number of folds CV for stability analysis

## Section 3: Output location
output_dir <- "output"
if (!dir.exists(output_dir)) dir.create(output_dir)

## Section 4: Common setup and function definition
# Data from prior analysis
# List of genes expressed in all cohorts
exploratory_geneset <- readLines("data/common_genes.txt")
# Disease gene list from DEA of lesional vs. non-lesional
ad_gene_file <- "data/ad_genes.txt"
pso_gene_file <- "data/pso_genes.txt"
# DEGs, for comparison
ad_deg_file <- "data/ad_degs_inter_cluster.csv"
pso_deg_file <- "data/pso_degs_inter_cluster.csv"

# Normalization method
edger_normalize <- function(x, group = NULL, tpm = FALSE, gene_lengths = NULL) {
  out <- edgeR::DGEList(counts = x, group = group)
  out <- edgeR::calcNormFactors(out, method = "TMM")
  if (tpm) {
    if (is.null(gene_lengths)) stop("Please provide gene lengths for TPM.")
    out <- edgeR::rpkm(out, gene.length = gene_lengths[rownames(x)])
  }
  out <- edgeR::cpm(out)
  return(out)
}

# DEA functions
limma_model <- function(
    expr, 
    group, 
    max_cut = 3, 
    raw_counts = TRUE
) {
  colnames(expr) <- gsub("-", ".", colnames(expr))
  
  model <- model.matrix(~ 0 + group)
  if (raw_counts) {
    edger_obj <- edgeR::DGEList(counts = expr)
    edger_obj <- edgeR::calcNormFactors(edger_obj, method = "TMM")
    
    low_counts <- which(apply(edgeR::cpm(edger_obj), 1, max) < max_cut)
    if (length(low_counts) > 0) {
      expression_edger_filtered <- edger_obj[-low_counts,]
    } else {
      expression_edger_filtered <- edger_obj
    }
    expression_voom <- limma::voom(expression_edger_filtered, model, plot = FALSE)
    
    fit <- limma::lmFit(expression_voom, model)
  } else {
    low_expr <- which(apply(expr, 1, max) < log2(max_cut+1))
    if (length(low_expr) > 0) {
      expr_filtered <- expr[-low_expr,]
    } else {
      expr_filtered <- expr
    }
    fit <- limma::lmFit(expr_filtered, model)
  }
  
  return(fit)
}

limma_dea <- function(
    model,
    contrast
) {
  tmp <- limma::contrasts.fit(model, contrast)
  tmp <- limma::eBayes(tmp)
  degs <- limma::topTable(tmp, sort.by = "P", n = Inf, confint = TRUE)
  
  return(degs)
}

# Define datasets
data_list <- list(
  ad = list(
    label = "ad_", 
    exp_file = les_ad_expression_filename, 
    pheno_file = les_ad_pheno_filename, 
    deg_file = ad_deg_file, 
    gene_file = ad_gene_file, 
    method_selector = data.frame(drname = "pca4", k = 2)
  ), 
  pso = list(
    label = "pso_", 
    exp_file = les_pso_expression_filename, 
    pheno_file = les_pso_pheno_filename,
    deg_file = pso_deg_file, 
    gene_file = pso_gene_file, 
    method_selector = data.frame(drname = "pca2", k = 2)
  )
)

## Section 5: Read datasets, process and QC
dataset_list <- list()
for (dataset in data_list) {
  if (!is.null(dataset[["exp_file"]])) {
    
    # Load data
    dataset[["expression"]] <- read.csv(
      dataset[["exp_file"]], 
      row.names = 1, header = TRUE)
    if (!is.null(dataset[["pheno_file"]])) {
		dataset[["phenodata"]] <- read.csv(
			dataset[["pheno_file"]], 
			row.names = 1, header = TRUE
        )
		if(ncol(dataset[["phenodata"]])==0){
			dataset[["phenodata"]] <- NULL
		}
    } else {
      dataset[["phenodata"]] <- NULL
    }
    dataset[["degs_old"]] <- read.csv(
      dataset[["deg_file"]], 
      row.names = 1, header = TRUE)
    dataset[["clust_genes"]] <- readLines(dataset[["gene_file"]])
    
    # Normalization
    if (normalize_expression) {
      dataset[["expression"]] <- edger_normalize(dataset[["expression"]])
    }
    if (log2_transform) {
      dataset[["expression"]] <- log2(dataset[["expression"]] + 1)
    }
    
    # Gene filter
    dataset[["genes"]] <- intersect(
      rownames(dataset[["expression"]]), 
      exploratory_geneset)
    
    # Diagnostics
    exp_mat <- t(dataset[["expression"]][dataset[["genes"]],])
    
    hist_plot <- ggplot(data.frame(exp = as.vector(exp_mat)), aes(x = exp)) + 
      geom_histogram(bins = 45) + 
      theme_bw()
    png(paste0(output_dir, "/", dataset[["label"]], "histogram.png"), 
        width = 4, height = 3, units = "in", res = 300)
    print(hist_plot)
    dev.off()
    
    pcs <- FactoMineR::PCA(
      exp_mat, 
      scale.unit = FALSE, 
      ncp = 2, 
      graph = FALSE)
    png(paste0(output_dir, "/", dataset[["label"]], "pca.png"), 
        width = 4, height = 3, units = "in", res = 300)
    print(plot(pcs, label = "none"))
    dev.off()
    
    # Append to analysis list
    dataset[["exp_mat"]] <- exp_mat
    dataset_list <- c(dataset_list, list(dataset))
  }
}

## Section 6: Clustering analysis
for (dataset in dataset_list) {
  if (FALSE) {
    # DEGs between BIOMAP endotype candidates
    degs <- dataset[["degs_old"]]
    clust_genes <- degs[
      degs[["adj.P.Val"]] < 0.05 & 
        abs(degs[["logFC"]]) > log2(1.5), 
      "gene"]
    clust_genes <- unique(clust_genes)
  } else {
    # DEGs between lesional and non-lesional
    clust_genes <- dataset[["clust_genes"]]
  }
  clust_genes<-clust_genes[clust_genes%in%colnames(dataset[["exp_mat"]])]

  set.seed(0) # affects CV and kmeans initialization
  res <- COPS::COPS(
    dat = t(dataset[["exp_mat"]][,clust_genes]), 
    association_data = dataset[["phenodata"]],
    parallel = PARALLEL, 
    nruns = NRUNS, 
    nfolds = NFOLDS, 
    dimred_methods = "pca",
    pca_dims = 2:10,
    cluster_methods = "kmeans",
    kmeans_num_init = 100, 
    n_clusters = 2:6)
  
  method_selector <- data.frame(
    dataset[["method_selector"]], 
    fold = NFOLDS + 1, # Reference "fold" i.e. full dataset
    run = 1) # Any run is fine
  
  scores <- COPS::clusteval_scoring(res, wsum = 1, summarise = FALSE)
  method_cols <- c("Approach", "Embedding", "Transform", "Clustering", "k")
  method_col_ind <- which(colnames(scores$all) %in% method_cols)
  column_selector <- c(method_cols, colnames(scores$all)[-method_col_ind])
  
  full_score_file <- paste0(output_dir, "/", dataset[["label"]], "scores_full.csv")
  write.csv(scores$all[,column_selector], full_score_file)
  
  score_selected <- merge(method_selector, scores$all)
  score_file <- paste0(output_dir, "/", dataset[["label"]], "scores.csv")
  write.csv(score_selected[, column_selector], score_file)
  
  # Select 2-cluster result from cluster table
  clust <- merge(method_selector, res$clusters)
  clust_file <- paste0(output_dir, "/", dataset[["label"]], "cluster_membership.csv")
  write.csv(clust[,c("id", "cluster")], clust_file)
  
  clusters <- clust[["cluster"]]
  names(clusters) <- clust[["id"]]
  
  # Differential expression analysis
  limma_mod <- limma_model(
    expr = dataset[["expression"]][,names(clusters)], 
    group = factor(clusters), 
    max_cut = 3, 
    raw_counts = FALSE
  )
  
  contrast <- limma::makeContrasts(
    group1 - group2, 
    levels = colnames(coef(limma_mod))
  )
  
  limma_degs <- limma_dea(limma_mod, contrast)
  
  deg_file <- paste0(output_dir, "/", dataset[["label"]], "degs.csv")
  write.csv(limma_degs, deg_file)
  
  # Compare to old DEGs
  degs_old <- dataset[["degs_old"]]
  if ("contrast" %in% colnames(degs_old)) {
    degs_old <- degs_old[degs_old[["contrast"]] == "cluster1 - (cluster2) / 1",]
  }
  rownames(degs_old) <- degs_old[["gene"]]
  
  common_genes <- intersect(rownames(limma_degs), rownames(degs_old))
  
  deg_cor <- cor(
    limma_degs[common_genes, "logFC"], 
    degs_old[common_genes, "logFC"], 
    method = "spearman")
  
  comparison_df <- data.frame(
    new = limma_degs[common_genes, "logFC"], 
    old = degs_old[common_genes, "logFC"])
  
  plot <- ggplot(comparison_df, aes(old, new)) + 
    geom_point(shape = "+", size = 3) + 
    theme_bw() + 
    annotate(geom="text", x = sign(deg_cor) * 0.5, y = -1.5, size = 3, 
             label = paste("Spearman correlation:", 
                           round(deg_cor, digits = 3)))
  png(paste0(output_dir, "/", dataset[["label"]], "deg_comparison.png"), 
      width = 4, height = 3, units = "in", res = 300)
  print(ggExtra::ggMarginal(plot, type = "densigram"))
  dev.off()
  
  # Phenodata tables
  # NOTE: needs to be adjusted if analysing more than 2 clusters
  if (phenodata_summaries) {
    endotype_phenotable <- dataset[["phenodata"]]
    endotype_phenotable[["cluster"]] <- clusters[rownames(endotype_phenotable)]
    
    # Use column name as indicator of variable type (detected by COPS)
    chisq_cols <- grep("\\.chisq\\.p$", colnames(score_selected))
    aov_cols <- grep("\\.aov\\.p$", colnames(score_selected))
    kruskal_cols <- grep("\\.kruskal\\.p$", colnames(score_selected))
    
    # Re-test with appropriate 2-group test if relevant
    test_types <- list(
      chisq = list(
        test_fun = NULL, # No need to redo test
        test_name = "chisq.test", 
        cols = chisq_cols, 
        categorical = TRUE
      ), 
      aov = list(
        test_fun = t.test, # for 2 groups, should yield equal p to AOV
        test_name = "t.test", 
        cols = aov_cols, 
        categorical = FALSE
      ), 
      kruskal = list(
        test_fun = wilcox.test, # for 2 groups, should yield equal p to KW 
        test_name = "wilcox.test", 
        cols = kruskal_cols, 
        categorical = FALSE
      )
    )
    
    for (i in names(test_types)) {
      test_cols <- test_types[[i]][["cols"]]
      if(length(test_cols) == 0) next
      phenocols <- gsub(
        paste0("\\.",i, "\\.p$"), 
        "", 
        colnames(score_selected)[test_cols]
      )
      if (!is.null(test_types[[i]][["test_fun"]])) {
        phenodata_split <- lapply(
          endotype_phenotable[phenocols], 
          split, 
          f = endotype_phenotable[["cluster"]]
        )
        test_res <- lapply(
          phenodata_split, 
          function(x) tryCatch(
            base::do.call(
              test_types[[i]][["test_fun"]], 
              args = list(x = x[[1]], y = x[[2]])
            ), 
            error = function(x) list(p.value = NA)
          )
        )
        test_res <- sapply(test_res, function(x) x$p.value)
      } else {
        test_res <- unlist(score_selected[test_cols])
        names(test_res) <- phenocols
      }
      if (test_types[[i]][["categorical"]]) {
        # Cluster-wise counts
        pheno_count <- lapply(
          endotype_phenotable[phenocols], 
          function(x) table(
            pheno = x, 
            cluster = endotype_phenotable[["cluster"]]
          )
        )
        # Cluster-wise fractions
        pheno_mean <- lapply(
          pheno_count, 
          function(x) sweep(x, 2, Matrix::colSums(x), "/")
        )
        for (j in phenocols) {
          count_j <- data.frame(
            variable = j, 
            value = rownames(pheno_count[[j]]), 
            Reduce(data.frame, apply(pheno_count[[j]], 2, list)), 
            p.value = test_res[j]
          )
          colnames(count_j)[2+1:ncol(pheno_count[[j]])] <- paste0(
            "endotype", 
            colnames(pheno_count[[j]]), 
            "_count"
          )
          pheno_count[[j]] <- count_j
          mean_j <- data.frame(
            variable = j, 
            value = rownames(pheno_mean[[j]]), 
            Reduce(data.frame, apply(pheno_mean[[j]], 2, list))
          )
          colnames(mean_j)[2+1:ncol(pheno_mean[[j]])] <- paste0(
            "endotype", 
            colnames(pheno_mean[[j]]), 
            "_fraction"
          )
          pheno_mean[[j]] <- mean_j
        }
        pheno_count <- Reduce(rbind, pheno_count)
        rownames(pheno_count) <- 1:nrow(pheno_count)
        pheno_mean <- Reduce(rbind, pheno_mean)
        rownames(pheno_mean) <- 1:nrow(pheno_mean)
        pheno_table <- plyr::join(
          pheno_count, 
          pheno_mean, 
          type = "left", 
          by = c("variable", "value")
        )
      } else {
        pheno_mean <- lapply(
          phenodata_split, 
          function(x) sapply(x, mean, na.rm = TRUE)
        )
        pheno_sd <- lapply(
          phenodata_split, 
          function(x) sapply(x, sd, na.rm = TRUE)
        )
        pheno_mean <- Reduce(rbind, pheno_mean)
        pheno_sd <- Reduce(rbind, pheno_sd)
        if(length(phenocols)==1){
          pheno_mean<-t(as.data.frame(pheno_mean))
          pheno_sd<-t(as.data.frame(pheno_sd))
        }
        colnames(pheno_mean) <- paste0("endotype", colnames(pheno_mean), "_mean")
        colnames(pheno_sd) <- paste0("endotype", colnames(pheno_sd), "_sd")
        rownames(pheno_mean) <- rownames(pheno_sd) <- phenocols
        pheno_table <- data.frame(cbind(pheno_mean, pheno_sd))
        pheno_table[["p.value"]] <- test_res
      }
      if (!phenodata_means_freqs) {
        non_p_cols <- grep("_mean$|_sd$|_count$|_fraction", colnames(pheno_table))
        pheno_table <- pheno_table[,-non_p_cols, drop = FALSE]
      }
      test_file <- paste0(
        output_dir, 
        "/", 
        dataset[["label"]], 
        "phenodata_summary_", 
        test_types[[i]][["test_name"]], 
        ".csv"
      )
      write.csv(pheno_table, test_file)
    }
  }
}
