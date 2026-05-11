#Step1b-merging cluster
#' Step1b-merging cluster
#' @param Name Name of Run
#' @param obj Seurat Object return by Step1A
#' @param Outdir Output Directory of scCLINIC Results
#' @param resol Step1A: FindClusters resolution for initial clustering in Step1, default using Seurat FindClusters default resolution: 0.8
#' @param xSDList Step1B: The different SD to try in Step1B
STEP1B_MergingCluster_V2 <- function(obj, Outdir, Name, resol = 0.8, xSDList = c(1,1.2,1.25,1.5,2.0,2.5,3.0), SCT = FALSE){
  message("Step1B started.")
  folder_path_Step1 <- paste0(Outdir,Name,"_Step1/")

  if(SCT){
    res <- paste0("SCT_snn_res.",resol)
  } else {
    res <- paste0("RNA_snn_res.",resol)
  }

  #Global.markers <- readRDS(paste0(folder_path_Step1,"1a_resol_",resol,"_Global_Marker.rds"))
  Global.markers <- read.table(paste0(folder_path_Step1,"1a_resol_",resol,"_Global_Marker.csv"), sep= ",", header = T, row.names = 1)
  Global.markers <- Global.markers[Global.markers$avg_log2FC > 0,]
  #26#Normalize ES score
  Global.markers <- Global.markers[Global.markers$pct.1 > Global.markers$pct.2,]
  Global.markers$DPE <- Global.markers$pct.1-Global.markers$pct.2
  u_avg_Log2FC <- mean(Global.markers$avg_log2FC)
  o_avg_Log2FC <- sd(Global.markers$avg_log2FC)
  u_DPE <- mean(Global.markers$DPE)
  o_DPE <- sd(Global.markers$DPE)
  Global.markers$z_avg_Log2FC <- pnorm((Global.markers$avg_log2FC-u_avg_Log2FC)/o_avg_Log2FC)
  Global.markers$z_DPE <- pnorm((Global.markers$DPE-u_DPE)/o_DPE)

  Global.markers$ES <- Global.markers$z_avg_Log2FC * Global.markers$z_DPE
  Global.markers <- Global.markers[order(Global.markers$ES, decreasing = TRUE), ]

  #26#
  es <- sort(Global.markers$ES, decreasing = TRUE)
  es <- as.numeric(unlist(es))   # if cs is already numeric vector, this is fine
  fit <- Mclust(es, G = 2)       # 2-component Gaussian mixture
  # Extract params
  mu <- fit$parameters$mean
  sd <- sqrt(fit$parameters$variance$sigmasq)
  pi <- fit$parameters$pro
  # Order components by mean (mu1 < mu2)
  ord <- order(mu)
  mu <- mu[ord]; sd <- sd[ord]; pi <- pi[ord]
  # Solve intersection: pi1*N(x|mu1,sd1) = pi2*N(x|mu2,sd2)
  f <- function(x) pi[1]*dnorm(x, mu[1], sd[1]) - pi[2]*dnorm(x, mu[2], sd[2])
  # Intersection between the means (biologically meaningful one)
  es_thres <- uniroot(f, lower = mu[1], upper = mu[2])$root
  #gene_n <- which.min(abs(cs - es_thres))

  Global_TopN <- Global.markers %>%
    filter(ES > es_thres)
  # kneedle_kstar <- function(es) {
  #   es <- sort(es, decreasing = TRUE)
  #   n <- length(es)
  #   x01 <- (seq_len(n) - 1) / (n - 1)
  #   y01 <- (es - min(es)) / (max(es) - min(es) + 1e-12)
  #   d <- y01 - (1 - x01)
  #   k_star <- which.max(d)
  #   list(k_star = k_star, ES_cutoff = es[k_star])
  # }
  #
  # knee <- kneedle_kstar(es)
  # ES_cutoff_global <- knee$ES_cutoff
  #
  # second_derivative_kstar <- function(es, min_k = 80, smooth_k = 5) {
  #   es <- sort(es, decreasing = TRUE)
  #   es <- es[es > 0]
  #
  #   es_s <- rollmean(es, k = smooth_k, fill = NA, align = "center")
  #   d2 <- diff(diff(es_s))
  #
  #   # valid indices correspond to es[2:(n-1)]
  #   idx <- seq_along(d2) + 1
  #
  #   # only consider later region
  #   valid <- idx >= min_k
  #   k_star <- idx[valid][ which.max(abs(d2[valid])) ]
  #
  #   list(
  #     k_star = k_star,
  #     ES_cutoff = es[k_star]
  #   )
  # }
  # res <- second_derivative_kstar(Global.markers$ES, min_k = 80)
  # res$k_star
  # res$ES_cutoff
  # #marker gene selection
  # es <- sort(Global.markers$ES, decreasing = TRUE)
  #
  # if (length(es) < 150) {
  #   k_star <- min(length(es), 150)
  # } else {
  #   es_s <- rollmean(es, k = 5, fill = NA)
  #   d2 <- diff(diff(es_s))
  #   k_star <- which.max(abs(d2))
  #
  #   ord <- order(abs(d2), decreasing = TRUE, na.last = NA)
  #
  # }
  # plot(es, type = "l", lwd = 2,
  #      xlab = "Gene rank",
  #      ylab = "ES")
  # ES_cutoff <- es[k_star]
  #
  # Global_TopN <- Global.markers %>%
  #   filter(ES >= ES_cutoff)
  #
  # k_smooth <- 5
  # min_n_for_elbow <- 150
  # fallback_top_n <- 150
  # min_k <- 20
  #
  # cutoffs <- Global.markers %>%
  #   group_by(cluster) %>%
  #   summarise(
  #     ES_cutoff = {
  #       es <- sort(ES, decreasing = TRUE)
  #
  #       if (length(es) < min_n_for_elbow) {
  #         es[min(length(es), fallback_top_n)]
  #       } else {
  #         es_s <- zoo::rollmean(es, k = k_smooth, fill = NA, align = "center")
  #         d2 <- diff(diff(es_s))
  #         k_star <- which.max(abs(d2))
  #         k_star <- max(k_star, min_k)
  #         es[k_star]
  #       }
  #     },
  #     .groups = "drop"
  #   )
  #
  # Global_TopN <- Global.markers %>%
  #   left_join(cutoffs, by = "cluster") %>%
  #   filter(ES >= ES_cutoff)

  for (xSD_curr in xSDList){
    message(paste0("Merging clusters for Overlap Ratio ",xSD_curr))

    # Build marker sets per cluster
    marker_sets <- Global_TopN %>%
      group_by(cluster) %>%
      summarise(genes = list(unique(gene)), .groups = "drop")

    clusters <- marker_sets$cluster

    gene_freq <- table(unlist(marker_sets$genes))
    w <- setNames(1 / as.numeric(gene_freq), names(gene_freq))  # simple inverse-frequency

    wjaccard <- function(Mi, Mj, w) {
      Mi <- unique(Mi); Mj <- unique(Mj)
      inter <- intersect(Mi, Mj)
      uni   <- union(Mi, Mj)
      wi <- sum(w[inter], na.rm = TRUE)
      wu <- sum(w[uni],   na.rm = TRUE)
      if (wu == 0) 0 else wi / wu
    }

    pairwise <- expand.grid(i = clusters, j = clusters, stringsAsFactors = FALSE) %>%
      filter(as.integer(i) < as.integer(j)) %>%
      rowwise() %>%
      mutate(
        Mi = list(marker_sets$genes[[which(marker_sets$cluster == i)]]),
        Mj = list(marker_sets$genes[[which(marker_sets$cluster == j)]]),
        jaccard = wjaccard(Mi, Mj, w)
      ) %>%
      ungroup() %>%
      select(i, j, jaccard)

    # # V1 Compute pairwise Jaccard overlaps
    # pairwise <- expand.grid(i = clusters, j = clusters, stringsAsFactors = FALSE) %>%
    #   dplyr::filter(as.integer(i) < as.integer(j)) %>%
    #   rowwise() %>%
    #   mutate(
    #     Mi = list(marker_sets$genes[[which(marker_sets$cluster == i)]]),
    #     Mj = list(marker_sets$genes[[which(marker_sets$cluster == j)]]),
    #     inter = length(intersect(Mi, Mj)),
    #     uni   = length(union(Mi, Mj)),
    #     jaccard = inter / min(length(Mi), length(Mj)) #uni
    #   ) %>%
    #   ungroup() %>%
    #   select(i, j, jaccard)


    # Adaptive threshold (median + 1*SD)
    t_overlap <- median(pairwise$jaccard, na.rm = TRUE) + xSD_curr*sd(pairwise$jaccard, na.rm = TRUE)

    message(sprintf("Adaptive t_overlap = %.3f", t_overlap))

    # for each cluster i, list all j with jaccard(i,j) > t_overlap
    adj_list <- lapply(clusters, function(ci) {
      hits1 <- pairwise %>% filter(i == ci, jaccard > t_overlap) %>% pull(j)
      hits2 <- pairwise %>% filter(j == ci, jaccard > t_overlap) %>% pull(i)
      sort(unique(c(ci, hits1, hits2)))
    })

    clusterpair <- data.frame(cluster = clusters, stringsAsFactors = FALSE)
    clusterpair$network <- adj_list

    network <- unique(sapply(clusterpair$network, function(x) {
      unique(unlist(clusterpair$network[sapply(clusterpair$network, function(y) {
        any(x %in% y)
      })]))
    }))
    network <- lapply(network, sort)

    #Replace seurat resolution with scCLINIC resolution (merging resolution): eg. 1, 3, 5, 11 will now only become one cluster (Major Cluster 1)
    obj$HighRes <- obj@meta.data[res]
    xSD <- paste0("xSD_",xSD_curr)
    obj@meta.data[,xSD] <- obj$HighRes
    for (net in network){
      obj@meta.data[rownames(obj@meta.data[obj@meta.data$HighRes %in% net, ]),][,xSD] <- net[1]#took the first major cluster in the merging list to represent the list of merged major clusters
    }

    #Reassign major cluster ID
    overlap_table <- table(obj@meta.data[xSD])
    # Remove the entries with a count of zero
    non_zero_overlap <- overlap_table[overlap_table != 0]
    # Get the original values and their counts
    original_values <- as.numeric(names(non_zero_overlap))
    counts <- as.numeric(non_zero_overlap)
    # Create a mapping from original values to new values starting from 1
    new_values <- seq_along(original_values)
    # Create a named vector for the mapping
    value_mapping <- setNames(new_values, original_values)
    # Reassign the major cluster ID based on the mapping
    obj@meta.data[,xSD] <- value_mapping[as.character(obj@meta.data[,xSD])]

    p1 <- DimPlot(obj, reduction = "umap",group.by = xSD,raster=FALSE, pt.size = 0.25, sizes.highlight = 0.25)
    p2 <- VlnPlot(obj,features = "nCount_RNA",group.by = xSD)
    ggsave(filename = paste0(folder_path_Step1,"1b_OverlapInfo_","resol_",resol,"_",xSD,".png"), p1+p2, height = 10, width = 20, dpi = 300)
    message(paste0("Overlap Ratio ",xSD_curr," merging completed."))
  }

  saveRDS(obj, paste0(folder_path_Step1,"1b_","resol_",resol,".rds"))
  return(obj)
  message("Step1b completed.")
}
