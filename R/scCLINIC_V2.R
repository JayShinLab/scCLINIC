#' This function allows you to run scCLINIC in one step.
#' @param Name Name of Run
#' @param Input Input Directory of Seurat Object, or seurat object
#' @param Outdir Output Directory of scCLINIC Results
#' @param resol Step1A: FindClusters resolution for initial clustering in Step1, default using Seurat FindClusters default resolution: 0.8
#' @param xSDList Step1B: The different SD to try in Step1B
#' @param xSD Step1B: The SD to carry forward to Step1C, default using 2, decrease to have coarse resolution. User manual annotation metadata colname, if CELLANNOTATION = TRUE,
#' @param ISThreshold Step1C: The threshold for Identity Score (IS) to classify low quality cells
#' @param CELLANNOTATION default is FALSE, TRUE if using user cluster annotation
#' @param rm_tmp default is FALSE, TRUE to remove temporary files
#' @keywords scCLINIC automated all in one function
#' @export
#' @examples
#' scCLINIC_Main_Function("kidney",obj,"~/user/output/")
#' scCLINIC_Main_Function("kidney","~/user/kidney.rds","~/user/output/")
#' scCLINIC_Main_Function("kidney","~/user/kidney.rds","~/user/output/", OverlapRatio = "CT.Park",CELLANNOTATION = TRUE)
scCLINIC_V2 <-function(Name,Input,Output,resol=0.8,xSDList = c(1,1.2,1.25,1.5,2.0,2.5,3.0),xSD=2,ISThreshold=0,CELLANNOTATION = FALSE,rm_tmp = FALSE, SCT = FALSE){

 if (CELLANNOTATION){
    if (is.character(Input) && grepl("\\.RDS$", Input, ignore.case = TRUE)) {
      # Load the .RDS file
      message("Read data started.")
      obj <- readRDS(Input)
    } else {
      obj <- Input
    }
    obj <- STEP1C_RecalculateGlobalMarkers_IdentityScore_V2(obj,Output,Name,resol="Manual",OverlapRatio,CELLANNOTATION = TRUE)
    obj <- STEP1D_FilterLowISCluster_V2(obj,Output,Name,resol="Manual",OverlapRatio,ISThreshold,CELLANNOTATION = TRUE)
    saveRDS(obj,paste0(data_path,"/step1d.rds"))
    STEP2A_Subcluster_V2(obj,Output,Name,resol="Manual",OverlapRatio,CELLANNOTATION = TRUE)
    obj <- STEP2B_ContaminationScore_V2(obj,Output,Name,resol="Manual",OverlapRatio,CELLANNOTATION = TRUE)
    PlotContaminationPattern_V2(obj,Output,Name,OverlapRatio,CELLANNOTATION = TRUE)

  }else{
    obj <- STEP1A_GlobalMarkers(Input,Output,Name,resol, SCT = SCT)
    obj <- STEP1B_MergingCluster_V2(obj,Output,Name,resol, SCT = SCT)
    obj <- STEP1C_RecalculateGlobalMarkers_IdentityScore_V2(obj,Output,Name,resol,OverlapRatio, SCT = SCT)
    obj <- STEP1D_FilterLowISCluster_V2(obj,Output,Name,resol,OverlapRatio,ISThreshold, SCT = SCT)
    saveRDS(obj, paste0(data_path,"/step1d.rds"))
    STEP2A_Subcluster_V2(obj,Output,Name,resol,OverlapRatio, SCT = SCT)
    obj <- STEP2B_ContaminationScore_V2(obj,Output,Name,resol,OverlapRatio, SCT = SCT)
    PlotContaminationPattern_V2(obj,Output,Name,OverlapRatio)
  }
  if (CELLANNOTATION){
    OverlapRatio <- "annotation_index" #User manual cellannotation
  }else{
    OverlapRatio <- paste0("Overlap_Ratio_",OverlapRatio)
  }
  if(rm_tmp){
    dir_delete(paste0(Output,Name,"_Step1"))
    dir_delete(paste0(Output,Name,"_Step2/",OverlapRatio,"_recluster"))
  }
}
