library(ggrepel)
library("ggplot2")
library(dplyr)
library(ggalt)
library(hrbrthemes)
library(ggbreak)
library(ggpubr)
library(lubridate)
library(cowplot)
library(patchwork)
library(DOSE)
library(ComplexUpset)
library(UpSetR)
library(fgsea)
library(clusterProfiler)
library(msigdbr)
library(edgeR)
library("RColorBrewer")
library(stringr)
'%!in%' <- function(x,y)!('%in%'(x,y))
library(rstatix)
library(tidyverse)

pvalr <- function(pv, sig.limit = 0.001, digits = 2L, scientific = FALSE,
                  html = FALSE, show.p = FALSE, ...) {
  stopifnot(
    sig.limit > 0,
    sig.limit < 1
  )
  
  pstr <- c('', 'p ')[show.p + 1L]
  high <- 1 - 1 / 10 ^ digits
  
  sapply(pv, function(x) {
    if (is.na(x) | !nzchar(x) | !is.numeric(x))
      NA
    else if (x > high)
      paste0(pstr, c('> ', '&gt; ')[html + 1L], high)
    else if (x < sig.limit)
      paste0(pstr, c('< ', '&lt; ')[html + 1L],
             format.pval(sig.limit, scientific = scientific))
    else paste0(c('', 'p = ')[show.p + 1L], signif2(x, digits))
  })
}

geom_vpline <- function(mapping = NULL, data = NULL,
                        stat = "identity", position = "identity",
                        ...,
                        na.rm = FALSE,
                        show.legend = NA,
                        inherit.aes = TRUE) {
  layer(
    data = data,
    mapping = mapping,
    stat = stat,
    geom = GeomVpline,
    position = position,
    show.legend = show.legend,
    inherit.aes = inherit.aes,
    params = list(
      na.rm = na.rm,
      ...
    )
  )
}
GeomVpline <- ggproto("GeomVpline", GeomSegment,
  required_aes = c("x", "y"),
  non_missing_aes = c("linewidth", "colour", "linetype", "height"),
  default_aes = aes(
    height = 0.5, colour = "black", linewidth = 2, linetype = 1,
    alpha = NA
  ),

  draw_panel = function(self, data, panel_params, coord, arrow = NULL, arrow.fill = NULL,
                        lineend = "butt", linejoin = "round", na.rm = FALSE) {
    data <- mutate(data, y = y - height/2, yend = y + height, xend = x)
    ggproto_parent(GeomSegment, self)$draw_panel(
      data, panel_params, coord, arrow = arrow, arrow.fill = arrow.fill,
      lineend = lineend, linejoin = linejoin, na.rm = na.rm
    )
  }
)
modify_labels_formodules_nolib <- function(x){
  x<- str_to_lower(x)
  x <- str_replace_all(x, "gobp_", "")  # Remove underscores
  x <- str_replace_all(x, "reactome_", "")  # Remove underscores
  x <- str_replace_all(x, "wp_", "")  # Remove underscores
  x <- str_replace_all(x, "kegg_", "")  # Remove underscores
  x <- str_replace_all(x, "pid_", "")  # Remove underscores
  x <- str_replace_all(x, "biocarta_", "")  # Remove underscores
  x <- gsub(" (go)", "",x,ignore.case=TRUE,fixed=TRUE) 
  x <- gsub(" (cp)", "",x,ignore.case=TRUE,fixed=TRUE) 
  x <- str_to_title(x)
  x<-gsub("smdt1", "SMDT1", x,ignore.case=TRUE,fixed=TRUE)
  x<-gsub("il8", "IL8", x,ignore.case=TRUE,fixed=TRUE)
  x<-gsub("Hepatitis_b_infection (CP)", "Hepatitis B infection (CP)", x,ignore.case=TRUE,fixed=TRUE)
  x<-gsub("Cxcr", "CXCR", x,ignore.case=TRUE,fixed=TRUE)
  x<-gsub("Epo", "EPO", x,fixed=TRUE)
  x<-gsub("Egfegfr", "EGF-EGFR", x,fixed=TRUE)
  x <- str_replace_all(x, "_", " ")  # Remove underscores
  return(x)
}


capitalize_first <- function(string) {
  paste0(toupper(substring(string, 1, 1)), substring(string, 2))
}

modify_labels_forgeomtext <- function(x){
  x<- str_to_lower(x)
  x <- str_replace_all(x, "gobp_", "")  # Remove underscores
  x <- str_replace_all(x, "reactome_", "")  # Remove underscores
  x <- str_replace_all(x, "wp_", "")  # Remove underscores
  x <- str_replace_all(x, "kegg_", "")  # Remove underscores
  x <- str_replace_all(x, "pid_", "")  # Remove underscores
  x <- str_replace_all(x, "biocarta_", "")  # Remove underscores

  x <- str_replace_all(x, "_", " ")  # Remove underscores
  x <- str_to_sentence(x)
  #   # x <- str_to_title(x)
  x <- gsub("Rna", "RNA",x)    
  x <- gsub("Dna", "DNA",x)    
  x <- gsub("polymerase ii", "polymerase II",x)
  x <- gsub("Myd88 dependent toll like receptor signaling pathway (go)", "MyD88 dependent TLR signaling pathway (go)",x,ignore.case=TRUE,fixed=TRUE)
  x <- gsub("Positive t cell selection (go)", "Positive T cell selection (go)",x,ignore.case=TRUE,fixed=TRUE)
  x <- gsub("Thymic stromal lymphopoietin tslp signaling pathway (cp)", "TSLP signaling pathway (cp)",x, fixed=TRUE)    
  print(x)
  x <- gsub("(go)", "(GO)",x,fixed=TRUE)    
  x <- gsub("(cp)", "(CP)",x,fixed=TRUE)    
  return(x) 
}


write_label <- function(library, pthwy){
  pthwy <- str_to_lower(pthwy)  # Convert to lowercase
  pthwy <- str_replace_all(pthwy, "hallmark_", "")  # Remove "hallmark"
  pthwy <- str_replace_all(pthwy, "reactome_", "")  # Remove "hallmark"
  pthwy <- str_replace_all(pthwy, "_", " ")  # Remove underscores
  if(library=="GO:BP"){
    paste0("GO:BP: ",pthwy)
  }
  else if(library=="Hallmark"){
    paste0("HALLMARK: ", str_replace_all(pthwy, "Hallmark ", ""))
  }else if(library=="Reactome"){
    paste0("REACTOME: ", str_replace_all(pthwy, "Reactome ", ""))
  }else if(library=="IPA"){
    paste0("IPA: ", str_replace_all(pthwy, "Ipa ", ""))
  }
}

modify_labels_all <- function(x) {
  x <- str_to_lower(x)  # Convert to lowercase
  x <- str_replace_all(x, "hallmark_", "")  # Remove "hallmark"
  x <- str_replace_all(x, "reactome_", "")  # Remove "hallmark"
  x <- str_replace_all(x, "_", " ")  # Remove underscores
  x <- str_to_sentence(x)
  x <- gsub("cxcr4", "CXCR4",x,ignore.case=TRUE)  
  x <- gsub("il-8", "IL-8",x,ignore.case=TRUE)  
  x <- gsub("of pkr", "of PKR",x,ignore.case=TRUE)  
  x <- gsub("e2f", "E2F",x,ignore.case=TRUE)  
  x <- gsub("myc", "MYC",x,ignore.case=TRUE)  
  x <- gsub("tnfa", "TNF-alpha",x,ignore.case=TRUE)  
  x <- gsub("il6 jak stat3", "IL-6/JAK/STAT3",x,ignore.case=TRUE)  
  x <- gsub("g2m", "G2/M",x,ignore.case=TRUE)  
  x <- gsub("nfkb", "NF-kB", x, ignore.case = TRUE)
  x <- gsub("il6", "IL-6",x,ignore.case=TRUE)  
  x <- gsub("p53", "p53",x,ignore.case=TRUE)  
  x <- gsub("tgf", "TGF",x,ignore.case=TRUE)  
  x <- gsub("il2", "IL-2",x,ignore.case=TRUE)  
  x <- gsub("il-27", "IL-27",x,ignore.case=TRUE)  
  x <- gsub("jak", "JAK",x,ignore.case=TRUE)  
  x <- gsub("stat3", "STAT3",x,ignore.case=TRUE)  
  x <- gsub("stat5", "STAT5",x,ignore.case=TRUE)  
  x <- gsub("kras", "KRAS",x,ignore.case=TRUE)  
  x <- gsub("mtor", "mTOR",x,ignore.case=TRUE)  
  x <- gsub("dna", "DNA",x,ignore.case=TRUE)  
  x <- gsub("mapk", "MAPK",x,ignore.case=TRUE)  
  x <- gsub("Nlrp3", "NLRP3",x,ignore.case=TRUE)  
  x <- gsub("fc receptor", "Fc receptor",x,ignore.case=TRUE)  
  x <- gsub("rrna", "rRNA",x,ignore.case=TRUE)  
  x <- gsub("Rrna", "rRNA",x,ignore.case=TRUE)  
  x <- gsub("ncrna", "ncRNA",x,ignore.case=TRUE)  
  x <- gsub("scf-kit", "SCF-KIT",x,ignore.case=TRUE)  
  x <- gsub("flt3", "FLT3",x,ignore.case=TRUE)  
  x <- gsub("Flt3", "FLT3",x,ignore.case=TRUE)  
  x <- gsub("rrna", "rRNA",x,ignore.case=TRUE)  
  x <- gsub("mtorc1", "mTORC1",x,ignore.case=TRUE)  
  x <- gsub("trna", "tRNA",x,ignore.case=TRUE)  
  x <- gsub("mda-5", "MDA-5",x,ignore.case=TRUE)  
  x <- gsub("rna", "RNA",x,ignore.case=TRUE)  
  x <- gsub('Antimicrobial Humoral Immune Response Mediated By Antimicrobial Peptide', "Antimicrobial Humoral Immune Response",x,ignore.case=TRUE)  
  x <- gsub("C-type lectin receptors (clrs)","C-type lectin receptors",x,fixed=TRUE)
  x <- gsub("Nonsense-mediated decay (nmd)","Nonsense-mediated decay",x,fixed=TRUE)
      x <- gsub("Signaling by csf3 (g-csf)","Signaling by G-CSF",x,fixed=TRUE)
      x <- gsub("Regulation of fc receptor mediated stimulatory signaling pathway","Regulation of Fc receptor mediated stimulatory signaling pathway",x,fixed=TRUE,ignore.case=TRUE)
    x <- gsub("C-type lectin receptors (CLRs)","C-type lectin receptors",x,ignore.case=TRUE)
    x <- gsub("Interleukin-3# Interleukin-5 and GM-CSF signaling","IL-3, IL-5 and GM-CSF signaling",x,ignore.case=TRUE)
    x <- gsub("Major pathway of rRNA processing in the nucleolus and cytosol","Major pathway of rRNA processing in nucleolus+cytosol",x,ignore.case=TRUE)
    x <- gsub("Response of eif2ak4 (gcn2) to amino acid deficiency","Response of EIF2AK4 to amino acid deficiency",x,ignore.case=TRUE,fixed=TRUE)
    x <- gsub("SRP-dependent cotranslational protein targeting to membrane","SRP-dependent cotransl. protein targeting to membrane",x,ignore.case=TRUE)
    x <- gsub("Adenylate cyclase-activating g protein-coupled receptor signaling pathway","Adenylate cyclase−activating GPCR signaling pathway",x,ignore.case=TRUE,fixed=TRUE)
      x <- gsub("type i interferon","type I interferon",x,ignore.case=TRUE)
      x<-gsub("regulation of adaptive immune response based on somatic recombination of immune receptors built from immunoglobulin superfamily domains","regulation of adaptive immune response",x,ignore.case=TRUE)

      x <- gsub("inos signaling","iNOS Signaling",x,ignore.case=TRUE)
      x <- gsub("response to type ii interferon","response to type II interferon",x,ignore.case=TRUE)
      x <- gsub("regulation of t-helper 2 cell differentiation","regulation of T-helper 2 cell differentiation",x,ignore.case=TRUE)
      x <- gsub("isgylation","ISGylation", x,ignore.case=TRUE)
      x<-capitalize_first(x)

      x <- gsub("inos signaling","iNOS Signaling",x,ignore.case=TRUE)

      x <- gsub("il−6−type","iL−6−type",x,ignore.case=TRUE)
      x <- gsub("fmlp signaling in neutrophils","fMLP signaling in neutrophils",x,ignore.case=TRUE)
      x <- gsub("role of PKR in interferon induction and antiviral response","Role of PKR in IFN induction/antiviral response",x,ignore.case=TRUE)
      x <- gsub("Production of Nitric Oxide and Reactive Oxygen Species in Macrophages","Production of NO and ROS in macrophages",x,ignore.case=TRUE)
      x <- gsub("Role of Pattern Recognition Receptors in Recognition of Bacteria and Viruses","Role of PRRs in recognition of bacteria/viruses",x,ignore.case=TRUE)

      x <- gsub("Signaling by the b cell receptor (bcr)","Signaling by B cell receptor",x,fixed=TRUE)
      x <- gsub("cd28 family","CD28 family",x,ignore.case=TRUE)
      x <- gsub("immunoregulatory interactions between a Lymphoid and a non-Lymphoid cell","Immunoregulatory interactions between lymphoid and non-lymphoid cell",x,ignore.case=TRUE)
      x <- gsub("ABC-family proteins mediated transport","ABC-family proteins mediated transport",x,ignore.case=TRUE)
      x <- gsub("Ires-dependent viral translational initiation","IRES-dependent viral translational initiation",x,ignore.case=TRUE)
      x <- gsub("Estrogen-mediated s-phase entry","Estrogen-mediated S-phase entry",x,ignore.case=TRUE)
      x <- gsub("il-6-type cytokine signaling","IL-6-type cytokine signaling",x,ignore.case=TRUE)
      x <- gsub("Trem1 signaling","TREM1 signaling",x,ignore.case=TRUE)
      x <- gsub("il-17f","IL-17F",x,ignore.case=TRUE)
      x <- gsub(" t cell"," T cell",x,ignore.case=TRUE)
      x <- gsub("t-helper","T-helper",x,ignore.case=TRUE)
      x <- gsub("Mhc class ii antigen", "MHC Class II antigen",x,ignore.case=TRUE)  
      x <- gsub("au-rich","AU-rich",x,ignore.case=TRUE)
      x <- gsub("Fc epsilon receptor (fceri)","Fc epsilon receptor ",x,fixed=TRUE)

      x <- gsub("Cellular response to exteRNAl stimulus","Cellular response to external stimulus",x,ignore.case=FALSE)
      x <- gsub("Nucleotide-binding oligomerization domain containing 2 signaling pathway","NOD2 signaling pathway",x,ignore.case=FALSE)
      x <- gsub("Positive regulation of d-glucose import","Positive regulation of D-glucose import",x,ignore.case=FALSE)
      x <- gsub("Negative regulation of interleukin-1 production","Negative regulation of IL-1 production",x,ignore.case=TRUE)

      x <- gsub("Gene and protein expression by JAK-stat signaling after il-12 stimulation","Gene and protein expression by JAK-STAT signaling after IL-12 stimulation",x,ignore.case=TRUE)

      x <- gsub("SnRNA transcription by RNA polymerase ii","SnRNA transcription by RNA polymerase II",x,ignore.case=TRUE)
      x <- gsub("Ppar signaling","PPAR signaling",x,ignore.case=TRUE)
      x <- gsub("Pten signaling","PTEN signaling",x,ignore.case=TRUE)
      x <- gsub("Rhogdi signaling","RhoGDI signaling",x,ignore.case=TRUE)
      x <- gsub("Rho gtpase cycle","RHO GTPase cycle",x,ignore.case=TRUE)
      x <- gsub("Maturation of lsu-rRNA","Maturation of LSU-rRNA",x)

      x <- gsub("csf3 g csf","CSF3 (G-CSF)",x,ignore.case=TRUE)
      x <- gsub("Irak4 deficiency tlr2 4","IRAK4 deficiency (TLR2/4)",x,ignore.case=TRUE)
      x <- gsub("Response to eif2ak4 gcn2 to amino acid deficiency","Response to EIF2AK4 (GCN2) to amino acid deficiency",x)
      x <- gsub("Eph ephrin signaling","EPH-Ephrin signaling",x,ignore.case=TRUE)
      x <- gsub("Ephb mediated forward signaling","EPHB-mediated forward signaling",x,ignore.case=TRUE)
      x <- gsub("Activation of atr in response to replication stress","Activation of ATR in response to replication stress",x,ignore.case=TRUE)
      x <- gsub("Gene and protein expression by JAK-stat signaling after interleukin-12 stimulation","Gene+protein expression by JAK-STAT after IL-12 stim",x,ignore.case=TRUE)
      x <- gsub("Interleukin-4 and interleukin-13 signaling", "IL-4 and IL-13 signaling", x, ignore.case=TRUE)
      
      x <- gsub("Cd22", "CD22", x, ignore.case=TRUE)
      x <- gsub("lat2 ntal lab", "LAT2/NTAL/LAB", x, ignore.case=TRUE)
      x <- gsub("Fcgr", "FCGR", x, ignore.case=TRUE)
      x <- gsub("Eph-ephrin", "EPH-Ephrin", x, ignore.case=TRUE)

      x <- gsub("eif2ak4 gcn2", "EIF2AK4 (GCN2)", x, ignore.case=TRUE)

      x=str_remove(x,"wp\\d+$")
      x <- str_remove(x, "homo sapiens.*$")
      x<-str_trim(x,side = "right")



      return(x)
}

fixup_labels <- function(x) {
  x <- trimws(x)
  x<-gsub("REACTOME: activation of the mrna upon binding of the cap binding complex and eifs and subsequent binding to 43s","REACTOME: cap-dependent translation initiation*",x,ignore.case=TRUE)
  x<-gsub("GO:BP: biological process involved in interspecies interaction between organisms","GO:BP: interspecies interaction**",x,ignore.case=TRUE)
  x<-gsub("\\bdna\\b", "DNA", x)
  x<-gsub("\\brrna\\b", "rRNA", x)
  x<-gsub("\\bsrp\\b", "SRP", x)
  x<-gsub("\\brna\\b", "RNA", x)
  x<-gsub("\\be2f\\b", "E2F", x)
  x<-gsub("\\be2f\\b", "E2F", x)
  x<-gsub("\\bmyc\\b", "MYC", x)
  x<-gsub("\\btnfa\\b", "TNF-alpha", x)
  x<-gsub("\\bil6\\b", "IL-6", x)
  x<-gsub("\\beif2ak4 gcn2\\b", "EIF2AK4 (GCN2)", x)
  x<-gsub("\\bjak\\b", "JAK", x)
  x<-gsub("\\bstat\\b", "STAT", x)
  x<-gsub("\\bnfkb\\b", "NF-kB", x)
  x<-gsub("\\bstat3\\b", "STAT3", x)
  x<-gsub("\\bg2m\\b", "G2M", x)
  x<-gsub("\\batr\\b", "ATR", x)
  # x <- gsub("Response to eif2ak4 gcn2 to amino acid deficiency","Response to EIF2AK4 (GCN2) to amino acid deficiency",x)
      

  print(x)
  return(x)
}

modify_labels_formodules <- function(x){
  x<- str_to_lower(x)
  x <- str_replace_all(x, "gobp_", "")  # Remove underscores
  x <- str_replace_all(x, "reactome_", "")  # Remove underscores
  x <- str_replace_all(x, "wp_", "")  # Remove underscores
  x <- str_replace_all(x, "kegg_", "")  # Remove underscores
  x <- str_replace_all(x, "pid_", "")  # Remove underscores
  x <- str_replace_all(x, "biocarta_", "")  # Remove underscores
  x <- str_replace_all(x, "b_", "")  # Remove underscores

  x <- str_to_title(x)
 x <- str_replace_all(x, "_", " ")  # Remove underscores

  x <- gsub("(Go)", "(GO)",x,fixed=TRUE) 
  x <- gsub("(Reactome)", "(R)",x,fixed=TRUE) 
  x <- gsub("(Cp)", "(CP)",x,fixed=TRUE)   
  x <- gsub("(Kegg)", "(KEGG)",x,fixed=TRUE) 
  x <- gsub("(Wp)", "(WP)",x,fixed=TRUE) 
  x <- gsub("(Pid)", "(PID)",x,fixed=TRUE) 
  x<-gsub("smdt1", "SMDT1", x,ignore.case=TRUE,fixed=TRUE)
  x<-gsub("il8", "IL8", x,ignore.case=TRUE,fixed=TRUE)
  x<-gsub("Hepatitis_b_infection", "Hepatitis B infection", x,ignore.case=TRUE,fixed=TRUE)
  x<-gsub("Hepatitis b infection", "Hepatitis B infection", x,ignore.case=TRUE,fixed=TRUE)
  x<-gsub("Cxcr", "CXCR", x,ignore.case=TRUE,fixed=TRUE)
  x<-gsub("Epo", "EPO", x,fixed=TRUE)
  x<-gsub("Egfegfr", "EGF-EGFR", x,fixed=TRUE)
  x<-gsub("il8 cxcr2", "IL8 CXCR2", x,ignore.case=TRUE,fixed=TRUE)
  x<-gsub("Rna polymerase ii", "RNA polymerase II", x,fixed=TRUE)
   x<-gsub("mapk", "MAPK", x,fixed=TRUE)
   x<-gsub("Dna", "DNA", x,fixed=TRUE)
   x<-gsub("tslp", "TSLP", x,fixed=TRUE)
   x<-gsub("Hepatits b", "Hepatitis B", x,fixed=TRUE)
   x<-gsub("Interferon_type_i", "Interferon type I", x,fixed=TRUE)
   x<-gsub("Interferon type i", "Interferon type I", x,fixed=TRUE)
   x<-gsub("Il1r", "IL1R", x,fixed=TRUE)

   x<-gsub("Irak4 deficiency tlr2 4", "IRAK4 deficiency (TLR2/4)", x,fixed=TRUE)
   x<-gsub("Tcell", "T-Cell", x,fixed=TRUE)
   x<-gsub("Tcr", "TCR", x,fixed=TRUE)
   x<-gsub("Il12 2pathway", "IL12 2pathway", x,fixed=TRUE)
   x<-gsub("Cd8 tcr", "CD8 TCR", x,fixed=TRUE)
   x<-gsub("Rrna", "RRNA", x,fixed=TRUE)
   x<-gsub("Ncrna", "nc-RNA", x,fixed=TRUE)
   x<-gsub("Nod like", "NOD-like", x,fixed=TRUE)

   x<-gsub("Ctla4", "CTLA-4", x,fixed=TRUE)

   x<-gsub("sarscov2", "SARS-CoV-2", x,fixed=TRUE)
   x<-gsub("nsp9nsp10", "nsp9-nsp10", x,fixed=TRUE)




  return(x)
}

assign_lib <- function(x, lib) {
  case_when(
    startsWith(x, "PID_")       ~ "P",
    startsWith(x, "BIOCARTA_")  ~ "B",
    startsWith(x, "REACTOME_")  ~ "R",
    startsWith(x, "KEGG_")  ~ "K",
    startsWith(x, "HALLMARK_")  ~ "H",
    TRUE                        ~ lib  # default: keep original lib value
  )
}
up_df <- up_df %>% mutate(lib = assign_lib(LibandPathway, lib))


fixup_pthwy_labels <- function(x, lib){
  # x <- str_to_lower(x)
  x <- str_replace_all(x, "HALLMARK_", "")  # Remove underscores
  # x <- str_to_title(x)
  # x <- str_replace_all(x, "_", " ")  # Remove underscores
  x <- str_replace_all(x, " WP69","")
  x <- str_replace_all(x, " WP5130","")
  x <- str_replace_all(x, " WP5072","")
  x <- str_replace_all(x, " WP4884","")

  x <- gsub(" SARS CoV 2 WP5098","",x,fixed=TRUE)
  x <- str_replace_all(x, " Homo sapiens h ctla4Pathway","")
  x <- str_replace_all(x, " Homo sapiens h mef2dPathway","")

  x <- str_replace_all(x, " Homo sapiens h tcraPathway","")


  x<-gsub("SARS CoV 2", "SARS-CoV-2", x,fixed=TRUE)
  x<-gsub("Nsp9 Nsp10", "Nsp9-Nsp10", x,fixed=TRUE)
  x<-gsub("T cell", "T-cell", x,fixed=TRUE)
  x<-gsub("PI3K Akt", "PI3K/Akt", x,fixed=TRUE)

  if(lib=="wikipathways"){
    lib="WP"
  }else if(lib=="reactome"){
    lib='R'
  }else if(lib=="biocarta"){
    lib='BC'
  }else if(lib=="kegg"){
    lib='K'
  }else if(lib=="pid"){
    lib='P'
  }else if(lib=="hallmark"){
    lib='H'
  }
 
  return(paste0(x," (",lib,")"))
}



calculate_qvalue <- function(pvals) {
    if (length(pvals) == 0)
        return(numeric(0))

    qobj <- tryCatch(qvalue(pvals, lambda=0.05, pi0.method="bootstrap"), error=function(e) NULL)

    if (class(qobj) == "qvalue") {
        qvalues <- qobj$qvalues
    } else {
        qvalues <- NA
    }
    return(qvalues)
}
leading_edge <- function(observed_info) {
    core_enrichment <- lapply(observed_info, function(x) {
        runningES <- x$runningES
        runningES <- runningES[runningES$position == 1,]
        ES <- x$ES
        if (ES >= 0) {
            i <- which.max(runningES$runningScore)
            leading_gene <- runningES$gene[1:i]
        } else {
            i <- which.min(runningES$runningScore)
            leading_gene <- runningES$gene[-c(1:(i-1))]
        }
        return(leading_gene)
    })

    rank <- sapply(observed_info, function(x) {
        runningES <- x$runningES
        ES <- x$ES
        if (ES >= 0) {
            rr <- which.max(runningES$runningScore)
        } else {
            i <- which.min(runningES$runningScore)
            rr <- nrow(runningES) - i + 1
        }
        return(rr)
    })

    tags <- sapply(observed_info, function(x) {
        runningES <- x$runningES
        runningES <- runningES[runningES$position == 1,]
        ES <- x$ES
        if (ES >= 0) {
            i <- which.max(runningES$runningScore)
            res <- i/nrow(runningES)
        } else {
            i <- which.min(runningES$runningScore)
            res <- (nrow(runningES) - i + 1)/nrow(runningES)
        }
        return(res)
    })

    ll <- sapply(observed_info, function(x) {
        runningES <- x$runningES
        ES <- x$ES
        if (ES >= 0) {
            i <- which.max(runningES$runningScore)
            res <- i/nrow(runningES)
        } else {
            i <- which.min(runningES$runningScore)
            res <- (nrow(runningES) - i + 1)/nrow(runningES)
        }
        return(res)
    })

    N <- nrow(observed_info[[1]]$runningES)
    setSize <- sapply(observed_info, function(x) sum(x$runningES$position))
    signal <- tags * (1-ll) * (N / (N - setSize))

    tags <- paste0(round(tags * 100), "%")
    ll <- paste0(round(ll * 100), "%")
    signal <- paste0(round(signal * 100), "%")
    leading_edge <- paste0('tags=', tags, ", list=", ll, ", signal=", signal)

    res <- list(rank = rank,
                tags = tags,
                list = ll,
                signal = signal,
                leading_edge = leading_edge,
                core_enrichment = core_enrichment)
    return(res)
}

gseaScores <- function(geneList, geneSet, exponent=1, fortify=FALSE) {
    ###################################################################
    ##    geneList                                                   ##
    ##                                                               ##
    ## 1. Rank order the N genes in D to form L = { g_1, ... , g_N}  ##
    ##    according to the correlation, r(g_j)=r_j,                  ##
    ##    of their expression profiles with C.                       ##
    ##                                                               ##
    ###################################################################

    ###################################################################
    ##    exponent                                                   ##
    ##                                                               ##
    ## An exponent p to control the weight of the step.              ##
    ##   When p = 0, Enrichment Score ( ES(S) ) reduces to           ##
    ##   the standard Kolmogorov-Smirnov statistic.                  ##
    ##   When p = 1, we are weighting the genes in S                 ##
    ##   by their correlation with C normalized                      ##
    ##   by the sum of the correlations over all of the genes in S.  ##
    ##                                                               ##
    ###################################################################

    ## genes defined in geneSet should appear in geneList.
    ## this is a must, see https://github.com/GuangchuangYu/DOSE/issues/23
    geneSet <- intersect(geneSet, names(geneList))

    N <- length(geneList)
    Nh <- length(geneSet)

    Phit <- Pmiss <- numeric(N)
    hits <- names(geneList) %in% geneSet ## logical

    Phit[hits] <- abs(geneList[hits])^exponent
    NR <- sum(Phit)
    Phit <- cumsum(Phit/NR)

    Pmiss[!hits] <-  1/(N-Nh)
    Pmiss <- cumsum(Pmiss)

    runningES <- Phit - Pmiss

    ## ES is the maximum deviation from zero of Phit-Pmiss
    max.ES <- max(runningES)
    min.ES <- min(runningES)
    if( abs(max.ES) > abs(min.ES) ) {
        ES <- max.ES
    } else {
        ES <- min.ES
    }

    df <- data.frame(x=seq_along(runningES),
                     runningScore=runningES,
                     position=as.integer(hits)
                     )

    if(fortify==TRUE) {
        return(df)
    }

    df$gene = names(geneList)
    res <- list(ES=ES, runningES = df)
    return(res)
}


makeLeadingEdgePlot <- function(rankedgenes_df,validation_df,outputfile_filename,visit_categ_option,geneSetID,title){
  #Adapted from Yu G (2025). enrichplot: Visualization of Functional Enrichment Result. doi:10.18129/B9.bioc.enrichplot, R package version 1.30.4, https://bioconductor.org/packages/enrichplot.

  #Create Gene Ranking file
  rankedgenes_df<-rankedgenes_df %>% dplyr::filter(visit_categ==visit_categ_option)
  rankedgenes_df$ranking <- sign(rankedgenes_df$logFC)*(-log10(rankedgenes_df$pvalue)) #Add the ranking metric, as mentioned above we use the following
  rankedgenes_df$Name <- rankedgenes_df$Gene.symbol
  res2<-rankedgenes_df %>% select(Name,ranking) #Select gene name and ranking metric
  res2_ordered <- res2[order(as.numeric(res2$ranking),decreasing = TRUE),] #Must order your ranking file
  ranks <- deframe(res2_ordered) #THis is the final input to fgsea

  #Create gene list file
  validation_df <- validation_df %>% filter(visit_categ==visit_categ_option)
  validation_df$Name <- validation_df$Gene.symbol

  #For gene set, only include SIGNIFICANT genes, defined here by adj.P.Val <= 0.2
  validation_df <- validation_df %>% filter(adj.P.Val<=0.2)
  gmt.file<-c()
  gmt.file$GenesetUp <- (validation_df %>% filter(logFC > 0))$Name
  gmt.file$GenesetDown <- (validation_df %>% filter(logFC < 0))$Name

  ### RUN GSEA ###
  fgseaRes <- fgsea(gmt.file,ranks,nperm=10000)
  gsea <- as.data.frame(fgseaRes)
  gsea$leadingedge_count <- sapply(strsplit(as.character(gsea$leadingEdge), ","), length)
  gsea$GeneRatio <- gsea$leadingedge_count/gsea$size
  exponent=1
  minGSSize = 10
  maxGSSize = 500
  pvalueCutoff=0.05
  pAdjustMethod="BH"
  rel_heights = c(1.5,.5,1)
  subplots=1:2 #1:3
  color="green"
  base_size=14
  pvalue_table=TRUE
  ES_geom="line"
  p.adj <- p.adjust(fgseaRes$pval,method=pAdjustMethod)
  qvalues <- calculate_qvalue(fgseaRes$pval)
  params <- list(pvalueCutoff = pvalueCutoff,
                     nPerm = 100000,
                     pAdjustMethod = pAdjustMethod,
                     exponent = exponent,
                     minGSSize = minGSSize,
                     maxGSSize = maxGSSize
                 )
  res <- data.frame(
      ID = as.character(fgseaRes$pathway),
      Description = geneSetID,
      setSize = fgseaRes$size,
      enrichmentScore = fgseaRes$ES,
      NES = fgseaRes$NES,
      pvalue = fgseaRes$pval,
      p.adjust = p.adj,
      qvalue = qvalues,
      stringsAsFactors = FALSE
  )
  res <- res[!is.na(res$pvalue),]
  res <- res[ res$pvalue <= pvalueCutoff, ]
  res <- res[ res$p.adjust <= pvalueCutoff, ]
  idx <- order(res$p.adjust, -abs(res$NES), decreasing = FALSE)
  res <- res[idx, ]
  row.names(res) <- res$ID
  geneSets <- gmt.file
  geneList<-ranks
  observed_info <- lapply(geneSets[res$ID], function(gs)
      gseaScores(geneSet=gs,
                 geneList=geneList,
                 exponent=exponent)
      )
  ledge <- leading_edge(observed_info)
  res$rank <- ledge$rank
  res$leading_edge <- ledge$leading_edge
  res$core_enrichment <- sapply(ledge$core_enrichment, paste0, collapse='/')
  geneSet <- geneSets[[geneSetID]]
  exponent <- 1
  df <- gseaScores(geneList, geneSet, exponent, fortify=TRUE)
  df$ymin <- 0
  df$ymax <- 0
  pos <- df$position == 1
  h <- diff(range(df$runningScore))/20
  df$ymin[pos] <- -h
  df$ymax[pos] <- h
  df$geneList <- geneList
  df$Description <- geneSetID
  gsdata<-df
  p <- ggplot(gsdata, aes_(x = ~x)) + xlab(NULL) +
      theme_classic(base_size) +
      theme(panel.grid.major = element_line(colour = "grey92"),
            panel.grid.minor = element_line(colour = "grey92"),
            panel.grid.major.y = element_blank(),
            panel.grid.minor.y = element_blank()) +
      scale_x_continuous(expand=c(0,0))
  ES_geom<-"line"
  if (ES_geom == "line") {
      es_layer <- geom_line(aes_(y = ~runningScore, color= ~Description),
                            size=1)
  } else {
      es_layer <- geom_point(aes_(y = ~runningScore, color= ~Description),
                             size=1, data = subset(gsdata, position == 1))
  }
  p.res <- p + es_layer +
      theme(legend.position = c(.8, .8), legend.title = element_blank(),
            legend.background = element_rect(fill = "transparent"))

  p.res <- p.res + ylab("Running Enrichment Score") +
      theme(axis.text.x=element_blank(),
            axis.ticks.x=element_blank(),
            axis.line.x=element_blank(),
            plot.margin=margin(t=.2, r = .2, b=0, l=.2, unit="cm"))
  i <- 0
  for (term in unique(gsdata$Description)) {
      idx <- which(gsdata$ymin != 0 & gsdata$Description == term)
      gsdata[idx, "ymin"] <- i
      gsdata[idx, "ymax"] <- i + 1
      i <- i + 1
  }
  p2 <- ggplot(gsdata, aes_(x = ~x)) +
      geom_linerange(aes_(ymin=~ymin, ymax=~ymax, color=~Description)) +
      xlab(NULL) + ylab(NULL) + theme_classic(base_size) +
      theme(legend.position = "none",
            plot.margin = margin(t=-.1, b=0,unit="cm"),
            axis.ticks = element_blank(),
            axis.text = element_blank(),
            axis.line.x = element_blank()) +
      scale_x_continuous(expand=c(0,0)) +
      scale_y_continuous(expand=c(0,0))
    v <- seq(1, sum(gsdata$position), length.out=9)
    inv <- findInterval(rev(cumsum(gsdata$position)), v)
    if (min(inv) == 0) inv <- inv + 1
    col <- c(rev(brewer.pal(5, "Blues")), brewer.pal(5, "Reds"))
    ymin <- min(p2$data$ymin)
    yy <- max(p2$data$ymax - p2$data$ymin) * .3
    xmin <- which(!duplicated(inv))
    xmax <- xmin + as.numeric(table(inv)[as.character(unique(inv))])
    d <- data.frame(ymin = ymin, ymax = yy,
                    xmin = xmin,
                    xmax = xmax,
                    col = col[unique(inv)])
    p2 <- p2 + geom_rect(
                   aes_(xmin=~xmin,
                        xmax=~xmax,
                        ymin=~ymin,
                        ymax=~ymax,
                        fill=~I(col)),
                   data=d,
                   alpha=.9,
                   inherit.aes=FALSE)
  df2 <- p$data #data.frame(x = which(p$data$position == 1))
  df2$y <- p$data$geneList[df2$x]
  p.pos <- p + geom_segment(data=df2, aes_(x=~x, xend=~x, y=~y, yend=0),
                            color="grey")
  p.pos <- p.pos + ylab("Ranked List Metric") +
      xlab("Rank in Ordered Dataset") +
      theme(plot.margin=margin(t = -.1, r = .2, b=.2, l=.2, unit="cm"))
  if (!is.null(title) && !is.na(title) && title != "")
      p.res <- p.res + ggtitle(title)+theme(plot.title = element_text(size = base_size+2))
  if (length(color) == length(geneSetID)) {
      p.res <- p.res + scale_color_manual(values=color)
      if (length(color) == 1) {
          p.res <- p.res + theme(legend.position = "none")
          p2 <- p2 + scale_color_manual(values = "black")
      } else {
          p2 <- p2 + scale_color_manual(values = color)
      }
  }
  if (pvalue_table) {
      pd <- fgseaRes[pathway==geneSetID,c("pval", "padj")]
      rownames(pd) <- geneSetID
      pd <- pd[,-1]
      pd <- round(pd, 4)
      tmp_txt<- geom_text(label=paste0("FDR=",signif(fgseaRes[pathway==geneSetID,]$padj,digits=2)),x=quantile(p.res$data$x, .75),y=quantile(p.res$data$runningScore, .75),aes(fontface="plain",size=base_size+2))
      p.res <- p.res+tmp_txt
  }
  plotlist <- list(p.res, p2, p.pos)[subplots]
  n <- length(plotlist)
  plotlist[[n]] <- plotlist[[n]] +
      theme(axis.line.x = element_line(),
            axis.ticks.x=element_line(),
            axis.text.x = element_text())
  if (length(subplots) == 1)
      return(plotlist[[1]] + theme(plot.margin=margin(t=.2, r = .2, b=.2,
                                                      l=.2, unit="cm")))
  rel_heights=c(1.5, .25, 1)
  if (length(rel_heights) > length(subplots))
      rel_heights <- rel_heights[subplots]
  ggsave(filename=paste0(outputfile_filename,"_plotEnrichment_",geneSetID,".png"),
  plot_grid(plotlist = plotlist, ncol=1, align="v", rel_heights=rel_heights),
  height=5,width=8)
}

nyuvsvalid_bloodsfile_create <- function(metadatafile_filename, nyu_or_validation,limit_cutoff,output_filename,height){
  dat <- read.csv(metadatafile_filename)
  if(nyu_or_validation=="nyu"){
    dat <- dat %>% filter(cohort=='nyu')
  }else if(nyu_or_validation=="validation"){
    dat <- dat %>% filter(cohort != "nyu")
  }else if(nyu_or_validation=="all"){
    dat <- dat
  }
  df <- dat %>% select('subject_id','study_id','cohort','date_osh_adm','date_hosp_adm','sxs_onset_date','date_first_icu_adm','icu_LOS','intubation_date','vent_days','hospital_LOS','discharge_date','dead_or_alive','collection_date','min_possible_vent_days','icuadm_to_sample_days','intub_to_sample_days','osh_adm_to_sample_days','adm_to_sample_days','osh_to_studysite_days','osh_to_icuadm_days','icuadm_to_intub_days')
  wide_df <- df
  wide_df2 <- wide_df %>%group_by(study_id) %>%mutate(is_first_sample = if_else(adm_to_sample_days == min(adm_to_sample_days), 'Y', 'N'))%>%ungroup()
  datetime_formats <- c("%Y-%m-%d %H:%M:%S", "%m/%d/%y %H:%M", "%m/%d/%y","%Y-%m-%d")
  wide_df2$date_hosp_adm <- format(parse_date_time(wide_df2$date_hosp_adm, orders = datetime_formats),"%Y-%m-%d")
  wide_df2$date_osh_adm <- format(parse_date_time(wide_df2$date_osh_adm, orders = datetime_formats),"%Y-%m-%d")
  wide_df2$date_first_icu_adm <- format(parse_date_time(wide_df2$date_first_icu_adm, orders = datetime_formats),"%Y-%m-%d")
  wide_df2$intubation_date <- format(parse_date_time(wide_df2$intubation_date, orders = datetime_formats),"%Y-%m-%d")
  wide_df2$collection_date <- format(parse_date_time(wide_df2$collection_date, orders = datetime_formats),"%Y-%m-%d")
  wide_df2$discharge_date <- format(parse_date_time(wide_df2$discharge_date, orders = datetime_formats),"%Y-%m-%d")
  wide_df2$date_icu_dc <- as.Date(wide_df2$date_first_icu_adm) + (wide_df2$icu_LOS-1)
  wide_df2$date_extubation <- as.Date(wide_df2$intubation_date) + (wide_df2$min_possible_vent_days-1)
  wide_df2$adm_to_osh_days <- as.Date(wide_df2$date_osh_adm)-as.Date(wide_df2$date_hosp_adm)
  wide_df2$adm_to_icu_days <- as.Date(wide_df2$date_first_icu_adm)-as.Date(wide_df2$date_hosp_adm)
  wide_df2$adm_to_intub_days <- as.Date(wide_df2$intubation_date)-as.Date(wide_df2$date_hosp_adm)
  wide_df2$adm_to_sample_days <- as.Date(wide_df2$collection_date)-as.Date(wide_df2$date_hosp_adm)
  wide_df2$adm_to_dc_days <- as.Date(wide_df2$discharge_date)-as.Date(wide_df2$date_hosp_adm)
  wide_df2$adm_to_icudc_days <- as.Date(wide_df2$date_icu_dc)-as.Date(wide_df2$date_hosp_adm)
  wide_df2$adm_to_extub_days <- as.Date(wide_df2$date_extubation)-as.Date(wide_df2$date_hosp_adm)
  wide_df2 <- wide_df2 %>% mutate(coll_before_during_after_intub=case_when(
      collection_date < intubation_date ~ 'before',
      collection_date > date_extubation ~ 'after',
      TRUE ~ 'during'
    ))
  #Now only want to show X days after intubation
  wide_df2$limit_adm_to_dc_days<-ifelse(wide_df2$adm_to_dc_days>limit_cutoff,limit_cutoff,wide_df2$adm_to_dc_days)
  wide_df2$limit_adm_to_icudc_days<-ifelse(wide_df2$adm_to_icudc_days>limit_cutoff,limit_cutoff,wide_df2$adm_to_icudc_days)
  wide_df2$limit_adm_to_extub_days<-ifelse(wide_df2$adm_to_extub_days>limit_cutoff,limit_cutoff,wide_df2$adm_to_extub_days)
  wide_df2$intub_to_osh_days <- as.Date(wide_df2$date_osh_adm)-as.Date(wide_df2$intubation_date)
  wide_df2$intub_to_icu_days <- as.Date(wide_df2$date_first_icu_adm)-as.Date(wide_df2$intubation_date)
  wide_df2$intub_to_admit_days <- as.Date(wide_df2$date_hosp_adm)-as.Date(wide_df2$intubation_date)
  wide_df2$intub_to_sample_days <- as.Date(wide_df2$collection_date)-as.Date(wide_df2$intubation_date)
  wide_df2$intub_to_dc_days <- as.Date(wide_df2$discharge_date)-as.Date(wide_df2$intubation_date)
  wide_df2$intub_to_icudc_days <- as.Date(wide_df2$date_icu_dc)-as.Date(wide_df2$intubation_date)
  wide_df2$intub_to_extub_days <- as.Date(wide_df2$date_extubation)-as.Date(wide_df2$intubation_date)
  #Now only want to show 60 days after intubation
  wide_df2$limit_intub_to_dc_days<-ifelse(wide_df2$intub_to_dc_days>limit_cutoff,limit_cutoff,wide_df2$intub_to_dc_days)
  wide_df2$limit_intub_to_icudc_days<-ifelse(wide_df2$intub_to_icudc_days>limit_cutoff,limit_cutoff,wide_df2$intub_to_icudc_days)
  wide_df2$limit_intub_to_extub_days<-ifelse(wide_df2$intub_to_extub_days>limit_cutoff,limit_cutoff,wide_df2$intub_to_extub_days)
  wide_df2$limit_intub_to_minpossextub_days<-ifelse(wide_df2$min_possible_vent_days>limit_cutoff,limit_cutoff,(wide_df2$min_possible_vent_days-1))
  df_onepersubj <- wide_df2 %>% filter(is_first_sample == 'Y') %>% arrange(adm_to_dc_days)%>% mutate(study_id=factor(study_id, levels=study_id))
  df_onepersubj_new<-df_onepersubj %>% ungroup() %>% select(-subject_id)
  df_onepersubj_new <- df_onepersubj_new %>% mutate(study_id=factor(study_id,levels=study_id))
  df_onepersubj <- x[[1]]
  df_onepersubj_new <- x[[2]]
  wide_df2 <- x[[3]]
  makeFigureForBloodsPaper(output_filename, wide_df2,df_onepersubj_new,df_onepersubj,height)
}

makeFigureForBloodsPaper <- function(output_filename, wide_df2,df_onepersubj_new,df_onepersubj,what_height){
  df_onepersubj$intub_to_icu_days <- as.numeric(df_onepersubj$intub_to_icu_days)
  df_onepersubj$intub_to_icu_days <- ifelse(df_onepersubj$intub_to_icu_days==1,0,df_onepersubj$intub_to_icu_days)
  df_onepersubj_new <- df_onepersubj_new %>% arrange(intub_to_osh_days,intub_to_icu_days)%>% mutate(study_id=factor(study_id, levels=study_id))
  ggsave(filename=paste0(output_filename,"_startday0.png"),
  ggplot()+
  geom_hline(yintercept=6, linetype='dashed',color="gray", alpha=0.5)+geom_hline(yintercept=13, linetype='dashed',color="gray", alpha=0.5)+
  geom_segment(data=df_onepersubj_new,aes(x=study_id, xend=study_id, y=0.1, yend=limit_intub_to_dc_days), color="gray") +
  geom_vpline(data=df_onepersubj, aes(x=study_id, y=0),height=0.15,size=4,color="#4D4D4D")+
  geom_point(data=wide_df2 %>% filter(intub_to_sample_days< 7), aes(x=study_id, y=intub_to_sample_days),color="#E69F00", size=5)+#gold2
  geom_point(data=wide_df2 %>% filter(intub_to_sample_days< 14,intub_to_sample_days>6), aes(x=study_id, y=intub_to_sample_days),color="#56B4E9", size=5)+#deepskyblue2
  coord_flip()+ylab("Days post intubation")+ xlab("Subjects")+theme_classic()+
  geom_segment(data = df_onepersubj_new %>% filter(intub_to_dc_days >= 14, dead_or_alive == 'Dead'),aes(x = study_id, xend = study_id, y = 14, yend = 14.25),size = 1.0,colour = "red",arrow = arrow(length = unit(0.1, "inches"),type = "closed",angle = 15,ends = "last"), arrow.fill = "red")+
  geom_segment(data = df_onepersubj_new %>% filter(intub_to_dc_days >= 14, dead_or_alive == 'Alive'),aes(x = study_id, xend = study_id, y = 14, yend = 14.25),size = 1.0,colour = "grey",arrow = arrow(length = unit(0.1, "inches"),type = "closed",angle = 15,ends = "last"), arrow.fill = "grey")+
  geom_point(data=df_onepersubj_new %>% filter(dead_or_alive=="Alive",intub_to_dc_days < 14), aes(x=study_id, y=limit_intub_to_dc_days),color="gray", size=4,shape=15)+
  geom_point(data=df_onepersubj_new %>% filter(dead_or_alive=="Dead",intub_to_dc_days < 14), aes(x=study_id, y=limit_intub_to_dc_days),shape=4,stroke=1.5,color="red", size=3)+
  scale_y_continuous(expand=c(0.03,0),breaks = c(0, 6, 13), limits=c(0,14.5))+   
  facet_grid(dead_or_alive~.,scales="free",space="free",labeller = as_labeller(c("Alive" = "Survivors", "Dead" = "Deceased")))+
  theme(axis.text.y=element_blank(),axis.text.x=element_blank(),axis.title.y=element_text(size=40,margin=margin(r=20,t=20)))+
  theme(axis.title.x=element_text(size=40,margin=margin(r=10,t=80)))+#axis.text.x=element_text(size=30,margin=margin(t=10))
  theme(strip.background = element_rect(fill = "gray90", color = NA),strip.text.y = element_text(face = "bold", color = "black", size = 40))+
  theme( legend.position = "none", panel.grid.minor=element_line(color="gray98")),
  height=what_height, width=20)  
}

makeBarplotSingleCohortSingleWeekOneDirectionsAtATimeSeveralLibraries <- function(file_ipa, file_gsea,output_filename,num_pathways_touse){
  significant_level1 <- 0.7 #p value 0.05 is -logpvalue 1.3, and 0.2 is 0.6
  significant_level2 <- 0.2
  significant_level3 <- 0.2
  significant_level4<-0.2
  file_ipa$z.score <- as.numeric(file_ipa$z.score)
  file_ipa$sig_value <- as.numeric(file_ipa$NegLog.p.value)
  file_ipa$dir_value <- file_ipa$z.score
  file_ipa$pathway <- file_ipa$Pathways
  file_ipa$type <- "IPA"
  file_gsea$NES <- as.numeric(file_gsea$NES)
  file_gsea$pvalue <- as.numeric(file_gsea$pvalue)
  file_gsea$sig_value <- file_gsea$pvalue
  file_gsea$dir_value <- file_gsea$NES
  file_gsea$pathway <- file_gsea$Description
  
  file_gsea_sig <- file_gsea %>% filter(((sig_value > significant_level1) & (!is.na(dir_value) & (dir_value != 0))))

  dat_df1_sig <- file_ipa %>% filter(pathway %!in% c('FcŒ≥ Receptor-mediated Phagocytosis in Macrophages and Monocytes','Cholecystokinin/Gastrin-mediated Signaling'))
  dat_df1_sig_up <- dat_df1_sig %>% filter(dir_value>0) %>% arrange(desc(dir_value))
  dat_df1_sig_up <- dat_df1_sig_up %>% dplyr::slice(1:num_pathways_touse)
  
  dat_df2_sig_up <- file_gsea %>% filter(type=="Hallmark") %>% filter(dir_value>0) %>% arrange(desc(dir_value))
  dat_df2_sig_up <- dat_df2_sig_up %>% dplyr::slice(1:num_pathways_touse)
  dat_df3_sig_up <- file_gsea  %>% filter(type=="GO:BP")%>% filter(dir_value>0) %>% arrange(desc(dir_value))
  dat_df3_sig_up <- dat_df3_sig_up %>% dplyr::slice(1:num_pathways_touse)
  dat_df4_sig_up <- file_gsea  %>% filter(type=="Reatome") %>% filter(dir_value>0) %>% arrange(desc(dir_value))
  dat_df4_sig_up <- dat_df4_sig_up %>% dplyr::slice(1:num_pathways_touse)
  
  dat_df1_sig_down <- file_ipa %>% filter(dir_value<0) %>% arrange(dir_value)
  dat_df1_sig_down <- dat_df1_sig_down %>% dplyr::slice(1:num_pathways_touse)
  dat_df2_sig_down <- file_gsea  %>% filter(type=="Hallmark") %>% filter(dir_value<0) %>% arrange(dir_value)
  dat_df2_sig_down <- dat_df2_sig_down %>% dplyr::slice(1:num_pathways_touse)
  dat_df3_sig_down <- file_gsea  %>% filter(type=="GO:BP") %>% filter(dir_value<0) %>% arrange(dir_value)
  dat_df3_sig_down <- dat_df3_sig_down %>% dplyr::slice(1:num_pathways_touse)
  dat_df4_sig_down <- file_gsea %>% filter(type=="Reatome") %>% filter(dir_value<0) %>% arrange(dir_value)
  dat_df4_sig_down <- dat_df4_sig_down %>% dplyr::slice(1:num_pathways_touse)
  
  dat_dfall_sig_up <- rbind(dat_df1_sig_up %>% dplyr::select(pathway,dir_value,sig_value,type), dat_df2_sig_up %>% dplyr::select(pathway,dir_value,sig_value,type),dat_df3_sig_up %>% dplyr::select(pathway,dir_value,sig_value,type),dat_df4_sig_up %>% dplyr::select(pathway,dir_value,sig_value,type))  
  dat_dfall_sig_down <- rbind(dat_df1_sig_down %>% dplyr::select(pathway,dir_value,sig_value,type), dat_df2_sig_down %>% dplyr::select(pathway,dir_value,sig_value,type),dat_df3_sig_down %>% dplyr::select(pathway,dir_value,sig_value,type),dat_df4_sig_down %>% dplyr::select(pathway,dir_value,sig_value,type))
  dat_dfall_sig_up$pathway <- factor(dat_dfall_sig_up$pathway, levels=rev(dat_dfall_sig_up$pathway))
  dat_dfall_sig_down$pathway <- factor(dat_dfall_sig_down$pathway, levels=rev(dat_dfall_sig_down$pathway))
  
  dat_dfall_sig_up$plot_label <- mapply(write_label,dat_dfall_sig_up$type,dat_dfall_sig_up$pathway)
  dat_dfall_sig_down$plot_label <- mapply(write_label,dat_dfall_sig_down$type,dat_dfall_sig_down$pathway)
  dat_dfall_sig_up$type <- factor(dat_dfall_sig_up$type, levels = c("Hallmark","GO:BP","Reactome","IPA"), 
                  labels = c("Hallmark","GO:BP","Reactome","IPA"))
  dat_dfall_sig_down$type <- factor(dat_dfall_sig_down$type, levels = c("Hallmark","GO:BP","Reactome","IPA"), 
                  labels = c("Hallmark","GO:BP","Reactome","IPA"))

  if(nrow(dat_dfall_sig_up %>% filter(type=='Hallmark')) < 3){
    dat_dfall_sig_up$type <- factor(dat_dfall_sig_up$type, levels = c("Hallmark","GO:BP","Reactome","IPA"), 
                    labels = c("H","GO:BP","Reactome","IPA"))  
  }

  #This is faceted by library
  p1<-ggplot(dat_dfall_sig_up,aes(x=abs(dir_value),y=pathway,fill=type))+
      geom_bar(stat = "identity", width = 0.6,fill="#FB9937")+
       labs(x="LogFC or NES",y="")+
       theme_pubr()+
       facet_grid(type ~ ., scales = "free_y", space = "free_y") +
      theme(legend.position="none")+
      scale_y_discrete(labels = modify_labels_all)+
    theme(strip.background=element_blank(),strip.text=element_text(face="bold",size=26),strip.position="right")+
    theme(axis.ticks.y=element_blank(),axis.line.y=element_blank(),axis.text.y=element_text(margin=margin(r=-10),size = 30),axis.text.x=element_text(size = 18),axis.title.x=element_text(size=20))

 #This is faceted by library
  p2<-    ggplot(dat_dfall_sig_down,aes(x=abs(dir_value),y=pathway))+
      geom_bar(stat = "identity", width = 0.6,fill="#1432f6")+
       labs(x="absolute val(LogFC or NES)",y="")+
       theme_pubr()+
        facet_grid(type ~ ., scales = "free_y", space = "free_y") +
      theme(legend.position="none")+
      scale_y_discrete(labels = modify_labels_all)+
    theme(strip.background=element_blank(),strip.text=element_text(face="bold",size=26),strip.position="right")+
    theme(axis.ticks.y=element_blank(),axis.line.y=element_blank(),axis.text.y=element_text(margin=margin(r=-10),size = 30),axis.text.x=element_text(size = 18),axis.title.x=element_text(size=20))

  height_touse <- 17.5
  height_touse2 <- 9
  ggsave(filename=paste0(output_filename,"_up_barplot.png"),
    p1,
  height=height_touse2,width=16)
  ggsave(filename=paste0(output_filename,"_down_barplot.png"),
    p2,
  height=height_touse2,width=16)

  ggsave(filename=paste0(output_filename,"_upanddown_barplot.png"),
    plot_grid(p1, p2, ncol=1, align="v"),
  height=height_touse,width=21) #if reactome
}

getPlotForSingleModuleSingleCohort <- function(df,output_filename_start, module,min_overlap_size,breaks_list){
  #Pick impt ones
  df <- df %>% filter(module_id==module)

  #Only keep pathways if meet certain criteria ,FE > 3
  df <- df %>% filter(module_padjust < 0.2,pthwy_overlapsize > min_overlap_size)
  df<-df %>%mutate(lib_tmp = if_else(lib == "GO", "GO", "non_GO"))

  if(nrow(df %>% filter(lib_tmp=='non_GO'))<5){
    df <- df %>%arrange(pthwy_padjusted) %>%slice_head(n = 10)%>%select(-lib_tmp)
  }else{
    df <- df %>%group_by(lib_tmp) %>%arrange(pthwy_padjusted, .by_group = TRUE) %>%slice_head(n = 10) %>%ungroup() %>%select(-lib_tmp)
  }
  df_top <- df %>% arrange(FE) %>%  mutate(pthwy_name_withlib = factor(pthwy_name_withlib, levels = unique(.$pthwy_name_withlib)))

  height_touse=4#should be 3 but looks weird in panel
  p<-ggplot(df_top, aes(x = FE,y = pthwy_name_withlib,size =pthwy_padjusted,color = dir)) +
      geom_point(alpha = 0.7) +
      scale_size_continuous(
      trans = "log10",
      breaks = breaks_list,
      labels = scales::label_scientific(digits = 0))+
      labs(    title = NULL,
        x = "Fold Enrichment (FE)",
        y = NULL,
        size = "p-adjusted",
        color = "Fold Enrichment"
      ) + scale_color_manual(values=c("UP"="#FB9937","DN"="#1432F6"))+
      theme_dose(12)+
      theme(axis.text.y = element_text(size = 18))+  scale_y_discrete(labels=modify_labels_formodules)
     ggsave(filename=paste0(output_filename_start,"_",module,"_forLegendOnly.png"),p+theme(legend.position = "bottom", legend.direction="horizontal",legend.text=element_text(size=14,margin = margin(l = 0))),height=height_touse,width=13)
     ggsave(filename=paste0(output_filename_start,"_",module,".png"),p+theme(legend.position='none'),height=height_touse,width=9)


}
getPlotForTopPathwayForTopModulesSingleCohort <- function(df,min_overlap_size, output_filename_start,up_breaks,down_breaks,xaxistile_width){
  df <- df %>% filter(module_padjust < 0.2,pthwy_overlapsize > min_overlap_size)
  df_tippytop <-  df %>% group_by(module_id) %>%arrange(pthwy_padjusted, .by_group = TRUE) %>%slice_head(n = 1) %>%ungroup()
  df_tippytop$FE_withdir <- ifelse(df_tippytop$dir=="UP",df_tippytop$FE,-df_tippytop$FE)
  df_tippytop$display_name <- paste0(df_tippytop$module_id,": ",modify_labels_forgeomtext(df_tippytop$pthwy_name_withlib))
  output_filename_inner_end="_withTipTopSigpthwyPadj"
  df_tippytop <- df_tippytop %>% arrange(dir, desc(module_padjust)) %>% mutate(display_name=factor(display_name, levels=unique(.$display_name)))
  df_tippytop <- df_tippytop %>% arrange(module_padjust) %>% slice_head(n=10) 
  df_tippytop <- df_tippytop %>% arrange(FE_withdir) %>% mutate(display_name=factor(display_name, levels=unique(.$display_name)))
  u<-ggplot(data = df_tippytop %>% filter(dir=="UP"), mapping = aes(x = timepoint,y = display_name,fill = FE_withdir)) +
          geom_tile(color="black",lwd=0.5) + 
           scale_fill_gradient2(
              low = "#1432F6", mid = "white", high = "#FB9937",
              breaks = up_breaks,
              midpoint = 0, name = "FE"
            )+
          scale_y_discrete(position = "right")+theme_pubr()+labs(x = NULL, y = NULL,title=NULL) + theme(axis.title.x=element_blank(),axis.title.y=element_blank(),axis.line=element_blank(),axis.text.x=element_blank(),axis.ticks=element_blank(),axis.line.x = element_blank())+theme(plot.margin = unit(c(0.2, 0.2, 0.2, 0.2),"inches"))
  u_notlegend <- u+theme(legend.position="none")
  u_forlegend<- u+theme(legend.position="right",legend.direction="horizontal",legend.key.width=unit(0.4,"cm"))
  d<-ggplot(data = df_tippytop %>% filter(dir=="DN"), mapping = aes(x = timepoint,y = display_name,fill = FE_withdir)) +
        geom_tile(color="black",lwd=0.5) + 
          geom_tile(color="black",lwd=0.5) + 
           scale_fill_gradient2(
              low = "#1432F6", mid = "white", high = "#FB9937",
              breaks = down_breaks,
              midpoint = 0, name = "FE"
            )+
          scale_y_discrete(position = "right")+theme_pubr()+labs(x = NULL, y = NULL,title=NULL) + theme(axis.title.x=element_blank(),axis.title.y=element_blank(),axis.line=element_blank(),axis.text.x=element_blank(),axis.ticks=element_blank(),axis.line.x = element_blank())+theme(plot.margin = unit(c(0.2, 0.2, 0.2, 0.2),"inches"))
  d_notlegend <- d+theme(legend.position="none")
  d_forlegend<- d+theme(legend.position="right",legend.direction="horizontal")#,legend.key.width=unit(0.4,"cm"))

  final <- wrap_plots(u_notlegend,d_notlegend, ncol = 1, heights = c(nrow(df_tippytop %>% filter(dir=="UP")), nrow(df_tippytop %>% filter(dir=="DN"))))
  final_forlegend <- wrap_plots(u_forlegend,d_forlegend, ncol = 1, heights = c(nrow(df_tippytop %>% filter(dir=="UP")), nrow(df_tippytop %>% filter(dir=="DN"))))

  ggsave(paste0(output_filename_start,"_top10sigmodules",output_filename_inner_end,".png"), final, width = xaxistile_width, height = 3.5, dpi = 300)
  ggsave(paste0(output_filename_start,"_top10sigmodules",output_filename_inner_end,"_justforlegend.png"), 
    final_forlegend,
     # wrap_plots(u,d+theme(legend.position="bottom"), ncol = 1, heights = c(nrow(df_tippytop %>% filter(dir=="UP")), nrow(df_tippytop %>% filter(dir=="DN")))),
    width = xaxistile_width+5, height = 3.5, dpi = 300)
}

getPlotForTopPathwasyForSpecificModulesSingleCohortSingleWeek<-function(df,output_filename_start,min_overlap_size,modules_to_show,whichone){
  df <- df %>% filter(pthwy_overlapsize > min_overlap_size) %>% filter(module_id %in% modules_to_show)

  df_top <- df %>%mutate(lib_tmp = if_else(lib == "GO", "GO", "non_GO")) %>%group_by(module_id, lib_tmp) %>%arrange(pthwy_padjusted, .by_group = TRUE) %>%slice_head(n = 3) %>%ungroup() %>%select(-lib_tmp)

  #For top modules, put pathways along bottom and modules on left
  df_top <- df_top %>%mutate(module_id = factor(module_id, levels = modules_to_show)) %>%droplevels()



  plots <- df_top %>% split(.$module_id) %>% lapply(function(subdf){
      ggplot(subdf, aes(x=FE,y=pthwy_name_withlib,color=dir,size=3))+#size=P.adj
      geom_point()+#size=-log10(pvalue)
      scale_color_manual(values=c("UP"="#FB9937","DN"="#1432F6"))+
      # scale_color_continuous(low="#1432F6", high="#FB9937", name = "FE",guide=guide_colorbar(reverse=TRUE))+
      scale_y_discrete(labels = modify_labels_formodules) +
      labs(y=unique(subdf$module_id),x="Fold enrichment")+
      theme_dose(12)+
      theme(axis.title.y=element_text(size=14,face="bold"),axis.title.x=element_text(size=13))+
      theme(legend.position='none')
    })
    plots <- lapply(seq_along(plots), function(i) {
      p <- plots[[i]]
      if (i != length(plots)) {
        p <- p + theme(axis.title.x = element_blank())
      }
      p
    })
    if(whichone=='nyuw1'){
      ggsave(filename=paste0(output_filename_start,"_top10modulepathways_bypadj_cherrypicked.png"),
      wrap_plots(plots, ncol = 1, heights=c(2,2,1.75,1.75,2,1.75,2,1,1,2,2,2,1.75)),#NYUW1
      height=15,width=8)    
    }
    else if(whichone=='nyuw2'){
      ggsave(filename=paste0(output_filename_start,"_top10modulepathways_bypadj_cherrypicked.png"),
      wrap_plots(plots, ncol = 1, heights=c(2,2,2,1.5,2,1,2,1.75,1,1)),#NYUW2
      height=15,width=8)    
    }
    else if(whichone=='validw1'){
        ggsave(filename=paste0(output_filename_start,"_top10modulepathways_bypadj_cherrypicked.png"),
        wrap_plots(plots, ncol = 1,heights=c(2,2,2,1,2,2,1.5,2,2,2)), #ValidW1
        height=15,width=8)    
    }
    else if(whichone=='validw2'){
      ggsave(filename=paste0(output_filename_start,"_top10modulepathways_bypadj_cherrypicked.png"),
      wrap_plots(plots, ncol = 1,heights=c(2,1.75,2,1,2,2,2,2,2,2)),#ValidW2
      height=15,width=8)    
    }

}

makeDotPlotFOrOverlappingPathwaysByWeek <- function(file_gsea, thisweek,output_filename,significant_level1){
  file_gsea$NES <- as.numeric(file_gsea$NES)
  file_gsea$pvalue <- as.numeric(file_gsea$pvalue)
  file_gsea$sig_value <- file_gsea$pvalue
  file_gsea$dir_value <- file_gsea$NES
  file_gsea$pathway <- file_gsea$Description
  df<-file_gsea
  #Only look at pathways where padjusted < 0.2
  df <- df %>% filter(p.adjust<significant_level1)
  df$which_dir <- ifelse(df$NES < 0, 'down','up')

 #Look at overlapping pathways
  top_n <- 20
  overlapping_pathways <- df %>% group_by(Description) %>% summarize(cohorts = n_distinct(cohort),directions = n_distinct(which_dir)) %>%filter(cohorts == 2,directions == 1) %>%pull(Description)
  overlapping_df <- df %>% filter(Description %in% overlapping_pathways)
  top_pathways_nyu_neg <- overlapping_df %>% filter(cohort=="NYU",NES < 0) %>% arrange(p.adjust) %>% filter(row_number()<=top_n)
  top_pathways_nyu_pos <- overlapping_df %>% filter(cohort=="NYU",NES > 0) %>% arrange(p.adjust) %>% filter(row_number()<=top_n)
  top_pathways <- c(top_pathways_nyu_neg$Description,top_pathways_nyu_pos$Description)
  df_top <- df %>% filter(Description %in% top_pathways)

  df_top$plot_label <- mapply(write_label,df_top$type,df_top$Description)

  df_top <- df_top %>% arrange(NES) %>%  mutate(plot_label = factor(plot_label, levels = unique(.$plot_label)))

  df_top <- df_top %>%  mutate(cohort = factor(cohort, levels = c('NYU','External'), labels=c('NYU','External')))


  if(nrow(df_top) > 15){
 height_touse=8
    }else{
      height_touse=5
    }
  #Dot plot with cohorts on the bottom
  ggsave(filename=paste0(output_filename),
    ggplot(df_top, aes(x=cohort,y=plot_label,color=NES,size=p.adjust))+
    geom_point()+
    scale_color_continuous(low="#1432F6", high="#FB9937", name = "NES",guide=guide_colorbar(reverse=TRUE))+
    scale_y_discrete(labels = fixup_labels) +
    # facet_grid(.~which_dir,scales="fixed")+
    ylab(NULL) + xlab(NULL)+ 
    theme_dose(12) +
    scale_size(range=c(3, 8)),
  height=height_touse, width=9) #for overlapping if < 20

}
getFluCovidUpsetPlot <- function(output_filename_start,df){
  new_df <- df %>% filter(Intersections %in% c('flu.up','flu.dn','COVID.w1.up','COVID.w1.dn')) %>% select(Intersections, Elements)
  new_df <- new_df %>% filter(Elements != "")
  new_df <- rename(new_df, elements=Elements)
  new_df <- rename(new_df, membership=Intersections)
  new_df_wide <- new_df %>%
    separate_rows(elements, sep = ",") %>%       # one row per element per set
    mutate(elements = str_trim(elements),
           value = TRUE) %>%
    pivot_wider(names_from = membership,
                values_from = value,
                values_fill = FALSE)

  new_df_wide2 <- new_df_wide %>%
  group_by(elements) %>%
  summarise(
    Flu_up   = as.integer(any(flu.up == 1)),
    Flu_dn   = as.integer(any(flu.dn == 1)),
    COVID_up = as.integer(any(COVID.w1.up == 1)),
    COVID_dn = as.integer(any(COVID.w1.dn == 1)),
  ) %>% ungroup()
  
  new_df_wide2$IntersectionType <- apply(new_df_wide2[c('Flu_up','Flu_dn','COVID_up','COVID_dn')], 1, function(row) {
    if(row['COVID_up']==1 & row['Flu_up'] == 1){
      return("Bothup")
    }else if(row['COVID_dn'] == 1 & row['Flu_dn']==1){
      return("Bothdown")
    }else{
      return('Individual')
    }
  })

  upset_plot<- ComplexUpset::upset(new_df_wide2, c('Flu_dn','Flu_up','COVID_dn','COVID_up'),sort_sets=FALSE, 
  intersections=list('COVID_up','COVID_dn','Flu_up','Flu_dn',c('COVID_up','Flu_up'),c('COVID_dn','Flu_dn')),
  sort_intersections=FALSE,
  base_annotations = list(
      'Intersection size' = intersection_size(counts=TRUE,bar_number_threshold=6000,width=0.6,mapping = aes(fill = IntersectionType),
        text=list(fontface="plain",color="gray20"),#this would like make the number on top of bar plot diagonal
        text_mapping=list(fontface="plain"))+
        scale_fill_manual(values = c('Individual' = '#404040', 'Bothup' = '#FB9937','Bothdown'="#1432F6"), guide="none")+
        theme(panel.grid.minor=element_blank(),panel.grid.major=element_blank(),axis.ticks.y=element_line(),axis.line.y=element_line(),axis.line.x=element_line())+
        theme(axis.text.y=element_text(size=10),axis.title.y=element_text(size=12,vjust=-10))+
        scale_y_continuous(limits=c(0,2200),expand = c(0, 0))+
        theme(plot.margin = margin(t = 0, r = 0, b = 0, l = 0, unit = "cm"))#+
        ),
  width_ratio=0.45,name="Cohort/DEG direction",
  labeller=as_labeller(c('COVID_up'='COVID up','COVID_dn'='COVID down','Flu_up'='Flu up','Flu_dn'="Flu down")),
  themes=upset_modify_themes(list('intersections_matrix'=theme(axis.text.y=element_text(size=12),axis.title.x=element_text(vjust=-1.5)))),
  set_sizes = upset_set_size(geom=geom_bar(width=0.45))+
        theme(
          plot.margin=margin(r=0),
          axis.ticks.x=element_line(),
          panel.background = element_blank(),
          panel.grid = element_blank(),
          axis.line.x=element_line(),
          axis.text.x=element_text(size=10),axis.title.x=element_text(size=12))+ 
        ylab('# of DEGs')+theme(axis.title.x=element_text(vjust=-1.5,size=12))  #+ theme(axis.title.y=element_text(hjust=10))
  )

  pdf(paste0(output_filename_start, "upset.pdf"), height=4, width=7)
  print(upset_plot)  # Needed to force plot inside pdf()
  dev.off()
}
getFluCovidTopPathways <-function(output_filename_start,up_df,dn_df){
  up_df$pthwy_label <- mapply(fixup_pthwy_labels,up_df$pathway,up_df$lib)
  dn_df$pthwy_label <- mapply(fixup_pthwy_labels,dn_df$pathway,dn_df$lib)

  up_df <- up_df %>% filter(pathway != 'Immune System')
  dn_df <- dn_df %>% filter(pathway != 'Immune System')

  up_df_top<-up_df %>% arrange(adjusted_p_value) %>% slice_head(n=10) %>% mutate(pthwy_label = factor(pthwy_label, levels = rev(pthwy_label)))
  dn_df_top<-dn_df %>% arrange(adjusted_p_value) %>% slice_head(n=10) %>% mutate(pthwy_label = factor(pthwy_label, levels = rev(pthwy_label)))

  tmp_df <- rbind(dn_df_top,up_df_top)
  tmp_df <- tmp_df %>% mutate(dir = factor(dir, levels=c("up","dn"),labels = c("Upregulated", "Downregulated")))


  t<-ggplot(tmp_df,aes(x=-log10(adjusted_p_value),y=pthwy_label, fill=dir))+
      geom_bar(stat = "identity", width = 0.6)+
      scale_fill_manual(values=c(Upregulated="#FB9937",Downregulated="#1432F6"))+
       labs(x="-log(FDR)",y="")+
       theme_pubr()+
         facet_wrap(~dir, ncol=1,scales="free") +
      theme(legend.position="none")+
    theme(strip.background=element_blank(),strip.text.x=element_text(size=46))+
    theme(axis.ticks.y=element_blank(),axis.line.y=element_blank(),axis.text.y=element_text(margin=margin(r=-10),size = 36),axis.text.x=element_text(size = 20),axis.title.x=element_text(size=20))
  ggsave(paste0(output_filename_start,"_upanddown.png"), t, width = 30, height = 15, dpi = 300)

}

makeVolcano <- function(res,compare_type_color1,compare_type_color2){
  #Convert Important columns to Numeric
  res$adj.P.Val <- as.numeric(as.character(res$adj.P.Val))
  res$logFC <- as.numeric(as.character(res$logFC))

  # Compute significance, with a maximum of 350 for the p-values set to 0 due to limitation of computation precision
  res$sig <- -log10(res$adj.P.Val)
  res[is.infinite(res$sig),"sig"] <- 350

  cols <- densCols(res$logFC, res$sig)
  cols[res$pvalue ==0] <- "purple"

  #only significant values get display
  cols[res$logFC < 0 & res$adj.P.Val < FDR_cut_off ] <- compare_type_color1
  cols[res$logFC > 0 & res$adj.P.Val < FDR_cut_off ] <- compare_type_color2
  cols[res$adj.P.Val >= FDR_cut_off ] <- "grey"

  p<-ggplot(res, aes(x = logFC, y = sig, label=Name)) +
    geom_point(color=cols, alpha=0.6,shape=19) + #Chose Colors and size for dots
    geom_text_repel(aes(label=ifelse((res$logFC < 0) & ((res$logFC<(-1.5) & res$adj.P.Val < FDR_cut_off) | (res$logFC>(-1.5) & res$adj.P.Val < .04)), as.character(res$Name),'')),size=4,force=25,segment.colour="grey",segment.alpha=0.5) +
    geom_text_repel(aes(label=ifelse((res$logFC > 0) & ((res$logFC>1.5 & res$adj.P.Val < FDR_cut_off) | (res$logFC<1.5 & res$adj.P.Val < .04)), as.character(res$Name),'')),size=4,force=25,segment.colour="grey",segment.alpha=0.5) +
    geom_hline(yintercept=-log10(FDR_cut_off), color="gray",linetype="dashed") +
    xlab(expression(log[2]~FC))+ 
    ylab(expression(log[10]~FDR))+ 
    theme(panel.background = element_blank(),
    panel.border=element_rect(fill=NA),
    axis.title = element_text(size=18),
    axis.text = element_text(size = 15),
    plot.title=element_text(size=23, face="bold"))
  return(p)
}


doEdgeRAnalysisandMakeVolcano<- function(metadata_df,mycounts_df,relabund_df,which_cohort,which_week){
  metadata_df <- metadata_df %>% filter(cohort==which_cohort,weekpostintub==which_week)
  rownames(metadata_df)<-metadata_df$Sample.ID
  #If starts with number add X so it can match with counts df
  rownames(metadata_df) <- sub("^([0-9])", "X\\1", rownames(metadata_df))

  #Make sure count df only contains samples in metadata_df
  rownames(mycounts_df) <- mycounts_df$X
  mycounts_df_filtered <- mycounts_df[,colnames(mycounts_df) %in% rownames(metadata_df)]
  #Prune on larger count files
  mycounts_df_filtered <- mycounts_df_filtered[,colSums(mycounts_df_filtered) >= 10000] 
  mycounts_df_filtered$count_ok <- apply(mycounts_df_filtered, 1, function(row) sum(row > 100))
  if(nrow(mycounts_df_filtered %>% filter(count_ok >= 10) )<10000){
    mycounts_df_filtered <- mycounts_df_filtered %>% filter(count_ok >= 5) 
  }else{
    mycounts_df_filtered <- mycounts_df_filtered %>% filter(count_ok >= 10) 
  }
  mycounts_df_filtered <- mycounts_df_filtered %>% dplyr::select(-c("count_ok"))
  rownames(relabund_df) <- relabund_df$X
  relabund_df_filtered <- relabund_df[rownames(relabund_df) %in% rownames(mycounts_df_filtered),]

  metadata_df$compare <- metadata_df[,'dead_or_alive']
  metadata_df$compare <- as.factor(metadata_df$compare)

  #Run EDGER (see https://bio-protocol.org/exchange/protocoldetail?id=4462&type=1)
  dgeFull <- DGEList(mycounts_df_filtered, group=metadata_df$compare) #First step is to create a DEGList object, which includes the count matrix and group information.
  dgeFull <- DGEList(dgeFull$counts[apply(dgeFull$counts, 1, sum) != 0, ],group=dgeFull$samples$group)

  dgeFull <- calcNormFactors(dgeFull, method="TMM") #Library size normalization method, trimmed mean of M-values (TMM). This method assumes that most genes are not differentially expressed, accounting for library size variation between samples.
  dgeFull <- estimateCommonDisp(dgeFull)
  dgeFull <- estimateTagwiseDisp(dgeFull)

  dgeTest <- exactTest(dgeFull, pair=c('Alive','Dead'))

  #Create Table
  resNoFilt <- topTags(dgeTest, n=nrow(dgeTest$table), adjust.method = "BH", sort.by = "PValue") # Benjamini-Hochberg (BH) adjustment
  res <- resNoFilt$table

  res <- res[!is.na(res$logFC),] #Remove Any Data without LOGFC data
  res$FDR <-   as.numeric(as.character(res$FDR))
  res$logFC <-       as.numeric(as.character(res$logFC))

  res<- res %>% dplyr::arrange(desc(FDR))   # arrange by FDR
  res<- res %>% dplyr::mutate(Gene.symbol = rownames(.))  #create gene symbol column

  checkifallzero<-res[res$FDR<FDR_cut_off,]
  if (dim(checkifallzero)[1] == 0) {
    print(paste0("no Taxa with FDR <",FDR_cut_off))
    # return(NULL)
  }

  #Get the ColData for Each Comparison
  coldata.1 <- metadata_df[metadata_df[["compare"]]=='Alive',]
  coldata.2 <- metadata_df[metadata_df[["compare"]]=='Dead',]


  relabund_df.1 <- relabund_df_filtered[,which(colnames(relabund_df_filtered) %in% rownames(coldata.1)),drop=FALSE]
  relabund_df.2 <- relabund_df_filtered[,which(colnames(relabund_df_filtered) %in% rownames(coldata.2)),drop=FALSE]

  #decide what otu to save 
  otu.to.save <-as.character(rownames(res))
  #from relative table we should get the mean across the row of the otu table
  relabund_df.1.meanRA <- rowMeans(relabund_df.1)
  relabund_df.2.meanRA <- rowMeans(relabund_df.2)
  #need to subset AND reorder just the otus that we have 
  relabund_df.1.meanRA.save <- relabund_df.1.meanRA[otu.to.save]
  relabund_df.2.meanRA.save <- relabund_df.2.meanRA[otu.to.save]
  #add the abundnace data for the res dataframe
  res$abundance.1 <- relabund_df.1.meanRA.save
  res$abundance.2 <- relabund_df.2.meanRA.save

  toprint_res <- setNames(cbind(rownames(res), res), c("Name","logFC", "logCPM", "pvalue", "adj.P.Val","Gene.symbol",paste0("abundance.",'Alive'),paste0("abundance.",'Dead'))) 
  toprint_res = toprint_res[order(toprint_res$adj.P.Val, na.last = TRUE), ]
  res <- setNames(cbind(rownames(res), res), c("Name","logFC", "logCPM", "pvalue", "adj.P.Val","Gene.symbol","abundance.1","abundance.2")) 

  #Convert Important columns to Numeric
  res$adj.P.Val <-   as.numeric(as.character(res$adj.P.Val))
  res$logFC <-       as.numeric(as.character(res$logFC))

  #Replace NA
  res <- res %>% dplyr::mutate(adj.P.Val = if_else(is.na(adj.P.Val), 0.9, adj.P.Val))
  rownames(res) <- res$Name
  rownames(tmp_w1) <- tmp_w1$Name
  rownames(tmp_w2) <- tmp_w2$Name
  pv1<-makeVolcano(res,"#776bcd","firebrick1")
  return(list(toprint_res,pv1))
}
getOverlappingDEAUpset <- function(dea_nyu, dea_valid, chosen_visit_categ,pvalue_touse,output_filename_start,ylimit_up_intersection,ylimit_up,ylimit_down,ylimit_down_intersection,ylimit_both_intersection,ylimit_both){
  dea_nyu <- dea_nyu %>% filter(visit_categ==chosen_visit_categ) #or v2
  dea_valid <- dea_valid %>% filter(visit_categ==chosen_visit_categ) #or v2

  rownames(dea_nyu) <- dea_nyu$Name
  rownames(dea_valid) <- dea_valid$Name

  edgeR.output_cb<-list()
  edgeR.output_cb[['NYU']]<-dea_nyu
  edgeR.output_cb[['External']]<-dea_valid

  up <- list()
  down <- list()
  both <- list() 

  for(i in c('NYU','External')){
    up[[i]] <- rownames(edgeR.output_cb[[i]])[edgeR.output_cb[[i]]$adj.P.Val < pvalue_touse & edgeR.output_cb[[i]]$logFC > 0]
    down[[i]] <- rownames(edgeR.output_cb[[i]])[edgeR.output_cb[[i]]$adj.P.Val < pvalue_touse & edgeR.output_cb[[i]]$logFC < 0]
    both[[i]] <- edgeR.output_cb[[i]]$Name[edgeR.output_cb[[i]]$adj.P.Val < pvalue_touse]
  }
  names(up) <- names(edgeR.output_cb)
  names(down) <- names(edgeR.output_cb)
  names(both)<-names(edgeR.output_cb)

  ### BOTH
  m1<-fromList(up[1:2])
  df1<-as.data.frame(m1)
  df1$upordown<-"up"
  m2<-fromList(down[1:2])
  df2<-as.data.frame(m2)
  df2$upordown<-"down"
  df_touse <- rbind(df1,df2)

  sets <- c('NYU','External')
  df_touse$IntersectionType <- apply(df_touse[sets], 1, function(row) {
    if (sum(row) == 1) {
      return('Individual')
    } else {
      return('Intersection')
    }
  })


   upset_plot <- ComplexUpset::upset(
      df_touse,
    intersect = c("External","NYU"),
        sort_sets=FALSE,
        intersections=list("External","NYU",c("External","NYU")),
        sort_intersections=FALSE,
          name = "",
      width_ratio = .45,height_ratio=0.55,
      base_annotations = list(
        'Intersection size' = intersection_size(counts=TRUE,bar_number_threshold=3000,mapping = aes(fill = upordown),width=0.6,text=list(vjust=-0.1,hjust=.05,angle=55,fontface="plain",size=6),text_mapping=list(fontface="plain")) +
        theme(panel.grid.minor=element_blank(),panel.grid.major=element_blank(),axis.ticks.y=element_line(),axis.line.y=element_line())+
        scale_fill_manual(values = c('up' = '#FB9937', 'down' = '#1432F6'), guide="none")+
        theme(axis.text.y=element_text(size=14),axis.title.y=element_text(size=16,vjust=-10))+
        ylim(0, ylimit_both_intersection)
      ),
      stripes=upset_stripes(),
      themes=upset_modify_themes(list('intersections_matrix'=theme(axis.text.y=element_text(size=16)))),
      set_sizes = upset_set_size(geom=geom_bar(width=0.45,aes(fill=upordown)))+ylim(ylimit_both,0)+
        scale_fill_manual(values = c('up' = '#FB9937', 'down' = '#1432F6'), guide="none")+

          theme(
            plot.margin=margin(r=0),
            axis.ticks.x=element_line(),
            panel.background = element_blank(),
              panel.grid = element_blank(),axis.text.x=element_text(size=14),axis.title.x=element_text(size=16)))+
       theme(legend.position = "none")+theme(text=element_text(size=20))

  pdf(paste0(output_filename_start, "_upset_both.pdf"), height=4, width=6)
  print(upset_plot)  # Needed to force plot inside pdf()
  dev.off()  
}

makeDotPlotForOverlappingModulesByWeek <- function(pathways_df, thisweek, height_touse,width_touse,output_filename_start){
  #We will focus only on significant NYU modules that have pathways, where validation also have pathways (but not necessarily significant)
  pathways_df_of_interest_w1 <- pathways_df %>% filter(cohort=='nyu',timepoint==thisweek,is_module_significant==1)
  pathways_df_of_interest_w1 <- pathways_df_of_interest_w1 %>% filter(module_id %in% (pathways_df %>% filter(cohort=='valid', timepoint==thisweek))$module_id)
  modules_of_interest_df <- pathways_df %>% filter(timepoint==thisweek,module_id %in% pathways_df_of_interest_w1$module_id) %>% select(module_id,cohort,module_padjust,hierarchy_str,is_module_significant,timepoint)%>%distinct()
  module_order <- modules_of_interest_df %>%  arrange(timepoint, module_id) %>%    pull(module_id) %>%  unique()
  modules_of_interest_df <- modules_of_interest_df %>%  mutate(module_id = factor(module_id, levels = rev(module_order)), cohort=factor(cohort,levels=c("nyu","valid"),labels=c("NYU","External")))
  ggsave(filename=paste0(output_filename_start,"overlapmodules_signyueithervalid_",thisweek".png"),
    ggplot(modules_of_interest_df, aes(x=cohort,y=module_id,color=module_padjust))+
      geom_point()+
      scale_color_gradient(name="Adjusted p-value")+
      theme_dose(12)+labs(y=NULL)+
      theme(axis.title = element_blank(),axis.title.y=element_text(size=14,face="bold")),
    height=height_touse,width=width_touse)
}

getSCSubtypeCountBoxplotsByMortality <- function(df, output_filename_start, week){
  output_filename = paste0(output_filename_start,"_",week)
  df <- df %>% filter(which_week==week)
  cell_types <- unique(df$monaco.broad)
  for(c in cell_types){
    df_tmp <- df %>% filter(monaco.broad == c)
    p1<-ggplot(df_tmp, aes(x=dead_or_alive, y=Percent_group, color=dead_or_alive, fill=dead_or_alive)) + 
        geom_boxplot(width=0.5,position=position_dodge(0.7),outlier.shape = NA,alpha=0.3)+
        geom_jitter(position=position_jitterdodge(dodge.width=0.5),size=0.8,alpha=0.8)+
        scale_color_manual(values=c("Alive"="#776bcd", "Dead"="firebrick1"))+ scale_fill_manual(values=c("Alive"="#776bcd", "Dead"="firebrick1"))+
        scale_y_continuous(trans="log10", breaks = trans_breaks('log10', function(x) 10^x), labels = trans_format('log10', math_format(10^.x))) +
        scale_x_discrete(limits = c("Alive", "Dead"),labels = c("Dead" = "Deceased", "Alive" = "Alive"))+
        labs(y="% Total Cells (Log10)")+
        theme_pubr()+theme(legend.position="none",plot.title=element_text(size=14,hjust=0.5,vjust=2.5),axis.ticks=element_line(size=0.3),plot.margin=margin(10,6,5.5,5.5,"pt"))+
        theme(axis.title.x=element_blank(),axis.line=element_line(size=0.2),axis.text.x=element_text(size=14,color="black"),axis.text.y=element_text(size=14,color="black"),axis.title.y=element_text(size=14,margin=margin(r=10),vjust=1.5))+
        theme(strip.background.x=element_blank(), strip.placement = "outside",panel.spacing=unit(0.5,"lines"),strip.text.x=element_text(size=14))
      stat.test <- df_tmp %>%wilcox_test(Percent_group ~ dead_or_alive) %>% add_significance()
      stat.test<- stat.test %>% add_xy_position(x = "dead_or_alive", y.trans = function(x){log10(x)+0.1})
      stat.test$p<-pvalr(stat.test$p, digits = 2)
      p1 <- p1 + stat_pvalue_manual(stat.test, label = "p", tip.length = 0.01, step.increase = 0.03,inherit.aes = F, size=4)
      ggsave(filename=paste0(output_filename,"_",gsub(" ", "", c),"_percentgrp.pdf"),p1,height = 5, width = 4)
  p2<-ggplot(df_tmp, aes(x=dead_or_alive, y=Cells_in_group, color=dead_or_alive, fill=dead_or_alive)) + 
        geom_boxplot(width=0.5,position=position_dodge(0.7),outlier.shape = NA,alpha=0.3)+
        geom_jitter(position=position_jitterdodge(dodge.width=0.5),size=0.8,alpha=0.8)+
        scale_color_manual(values=c("Alive"="#776bcd", "Dead"="firebrick1"))+ scale_fill_manual(values=c("Alive"="#776bcd", "Dead"="firebrick1"))+
        # scale_y_continuous(trans="log10", breaks = c(10, 100, 1000), labels = c("10", "100", "1000")) +
        scale_y_continuous(trans   = "log10",labels  = scales::label_comma(),breaks  = scales::breaks_log(n = 6))+
        scale_x_discrete(limits = c("Alive", "Dead"),labels = c("Dead" = "Deceased", "Alive" = "Alive"))+
        labs(y="Cell count (Log10)")+
        theme_pubr()+theme(legend.position="none",plot.title=element_text(size=14,hjust=0.5,vjust=2.5),axis.ticks=element_line(size=0.3),plot.margin=margin(10,6,5.5,5.5,"pt"))+
        theme(axis.title.x=element_blank(),axis.line=element_line(size=0.2),axis.text.x=element_text(size=14,color="black"),axis.text.y=element_text(size=14,color="black"),axis.title.y=element_text(size=14,margin=margin(r=10),vjust=1.5))+
        theme(strip.background.x=element_blank(), strip.placement = "outside",panel.spacing=unit(0.5,"lines"),strip.text.x=element_text(size=14))
      stat.test <- df_tmp %>%wilcox_test(Cells_in_group ~ dead_or_alive) %>% add_significance()
      stat.test<- stat.test %>% add_xy_position(x = "dead_or_alive", y.trans = function(x){log10(x)+0.1})
      stat.test$p<-pvalr(stat.test$p, digits = 2)
      p2 <- p2 + stat_pvalue_manual(stat.test, label = "p", tip.length = 0.01, step.increase = 0.03,inherit.aes = F, size=4)
      ggsave(filename=paste0(output_filename,"_",gsub(" ", "", c),"_cellsingrp.pdf"),p2,height = 5, width = 4)    
  }
}

getVolcanoPlotForSCByWeekandCellType <- function(res, output_filename_start, week, which_cell){
  res$adj.P.Val <- as.numeric(as.character(res$p_val_adj))
  res$logFC <- as.numeric(as.character(res$avg_log2FC))
  res$Name <- res$X

  compare_type_color1<-"#776bcd"
  compare_type_color2<-"firebrick1"

  # Compute significance, with a maximum of 350 for the p-values set to 0 due to limitation of computation precision
  res$sig <- -log10(res$adj.P.Val)
  res[is.infinite(res$sig),"sig"] <- 350

  cols <- densCols(res$logFC, res$sig)
  cols[res$pvalue ==0] <- "purple"

  #only significant values get display
  cols[res$logFC < 0 & res$adj.P.Val < 0.2 ] <- compare_type_color1
  cols[res$logFC > 0 & res$adj.P.Val < 0.2 ] <- compare_type_color2
  cols[res$adj.P.Val >= 0.2 ] <- "grey"

  p<-ggplot(res, aes(x = logFC, y = sig, label=Name)) +
    geom_point(color=cols, alpha=0.6,shape=19) + #Chose Colors and size for dots
    geom_text_repel(aes(label=ifelse((res$logFC < 0) & ((res$logFC<(-1.5) & res$adj.P.Val < 0.2) | (res$logFC>(-1.5) & res$adj.P.Val < .04)), as.character(res$Name),'')),size=2.5,force=1,segment.colour="grey",segment.alpha=0.5,force_pull = 0.7) +
    geom_text_repel(aes(label=ifelse((res$logFC > 0) & ((res$logFC>1.5 & res$adj.P.Val < 0.2) | (res$logFC<1.5 & res$adj.P.Val < .04)), as.character(res$Name),'')),size=2.5,force=1,segment.colour="grey",segment.alpha=0.5,force_pull = 0.7) +
    geom_hline(yintercept=-log10(0.2), color="gray",linetype="dashed") +
    xlab(expression(log[2]~FC))+ 
    ylab(expression(log[10]~FDR))+ 
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.2)))+
    theme(panel.background = element_blank(),
    panel.border=element_rect(fill=NA),
    axis.title = element_text(size=18),
    axis.text = element_text(size = 15),
    plot.title=element_text(size=23, face="bold"))

  ggsave(filename=paste0(output_filename_start,"_",week,"_",gsub(" ", "", which_cell),".pdf"),p,height = 6, width = 6)    
}



createGSEAFileByLibraryAndTimepoint <- function(rankedgenes_filename,which_week,which_geneset,outputfile_filename){
  significance_level <- 0.2 
  pAdjustMethod_touse <- "BH"
  gseoutput <- doGSEA(rankedgenes_filename,which_week,which_geneset,significance_level,outputfile_filename,pAdjustMethod_touse)
  gse <- gseoutput[[1]]
  gene_list <- gseoutput[[2]]
  organism<-gseoutput[[3]]

  #Save the file
  gse_r <- setReadable(gse,organism,'ENTREZID')
  gse_toprint <- as.data.frame(gse_r)
  write.csv(gse_toprint,file=paste0(outputfile_filename,"_resulttable.csv"), row.names = TRUE, quote=TRUE)
}


doGSEA <- function(rankedgenes_filename,which_week,which_geneset,significance_level,outputfile_filename,pAdjustMethod_touse){

    rankedgenes_df <- read.csv(rankedgenes_filename)
    rankedgenes_df$Name <- rankedgenes_df$Gene.symbol
    rankedgenes_df$pvalue <- rankedgenes_df$pvalue 

    rankedgenes_df <- rankedgenes_df %>% dplyr::filter(visit_categ==which_week)
    rankedgenes_df$ranking <- sign(rankedgenes_df$logFC)*(-log10(rankedgenes_df$pvalue))
    original_gene_list <- rankedgenes_df$ranking
    names(original_gene_list) <- rankedgenes_df$Name

    organism = "org.Hs.eg.db"
    library(organism, character.only = TRUE)

    # Convert gene IDs from symbol to entrez ID, We will lose some genes here because not all IDs will be converted
    ids1<-bitr(names(original_gene_list), fromType = "SYMBOL", toType = "ENTREZID", OrgDb=organism)
     # remove duplicate IDS (here I use "SYMBOL", but it should be whatever was selected as fromType)
    dedup_ids1 <- ids1[!duplicated(ids1[c("SYMBOL")]),]

    # Create a new dataframe which has only the genes which were successfully mapped using the bitr function above
    df1 = rankedgenes_df[rankedgenes_df$Name %in% dedup_ids1$SYMBOL,]

    # Create a new column in df with the corresponding ENTREZ IDs
    df1$Y = dedup_ids1$ENTREZID

    # Create a vector of the gene rank list
    original_gene_list <- df1$ranking #This ranking list (unlike when it was first created) only has genes that have mapped to entrezID

    # Name vector with ENTREZ ids
    names(original_gene_list) <- df1$Y

    # omit any NA values 
    original_gene_list<-na.omit(original_gene_list)

    # sort the list in decreasing order (required for clusterProfiler)
    original_gene_list = sort(original_gene_list, decreasing = TRUE)

    if(which_geneset=="hallmark"){
        H_t2g <- msigdbr(species = "Homo sapiens", category = "H") %>% dplyr::select(gs_name, entrez_gene)
        #Default pvalueCutoff 0.05, default pAdjustMethod BH could also say fdr
        gse <- GSEA(original_gene_list,TERM2GENE=H_t2g,pvalueCutoff=significance_level, pAdjustMethod = pAdjustMethod_touse,minGSSize=2,maxGSSize=1500)
    }else if(which_geneset == "GOALL"){
        gse <- gseGO(geneList=original_gene_list, 
                     ont ="ALL", 
                     keyType = "ENTREZID", 
                     nPerm = 10000, 
                     minGSSize = 2, 
                     maxGSSize = 1000, 
                     pvalueCutoff = significance_level, 
                     verbose = TRUE, 
                     OrgDb = organism, 
                     pAdjustMethod = pAdjustMethod_touse)  
    }
    else if(which_geneset == "GOBP"){
        gse <- gseGO(geneList=original_gene_list, 
                     ont ="BP", 
                     keyType = "ENTREZID", 
                     minGSSize = 2, 
                     maxGSSize = 1500, 
                     pvalueCutoff = .25, 
                     verbose = TRUE, 
                     OrgDb = organism, 
                     pAdjustMethod = pAdjustMethod_touse)  
    }else if(which_geneset == "reactome"){
        R_t2g <- msigdbr(species = "Homo sapiens", category = "C2", subcategory="CP:REACTOME") %>% dplyr::select(gs_name, entrez_gene)
        gse <- GSEA(original_gene_list,TERM2GENE=R_t2g,pvalueCutoff=significance_level, pAdjustMethod = pAdjustMethod_touse,minGSSize=2,maxGSSize=1500)
    }

    return(list(gse,original_gene_list,organism))
}

quantile_type <- function(df,v) {
  resp <- unname(quantile(as.numeric(df[,v]),na.rm=TRUE,probs=c(0.25,0.5,0.75)))
  return(paste0(round(resp[2],2)," [",round(resp[1],2),"-",round(resp[3],2),"]"))
}

getSCSubtypeCountStatsByMortality <- function(df, output_filename_start){
  table_df <- data.frame(which_week="Intubation week",which_cell="Cell type",total="Total",alive="Alive",dead="Deceased",p_value="p value",stringsAsFactors = FALSE)
  weeks <- unique(df$which_week)
  cell_types <- unique(df$monaco.broad)
  for(w in weeks){
    for(c in cell_types){
       df_tmp <- df %>% filter(which_week==w, monaco.broad==c)
      table_df <- rbind(table_df, c(w,c,quantile_type(df_tmp,'Cells_in_group'),quantile_type(df_tmp %>% filter(dead_or_alive=='Alive'), 'Cells_in_group'),quantile_type(df_tmp %>% filter(dead_or_alive=='Dead'), 'Cells_in_group'),round(wilcox.test(as.numeric(df_tmp[,'Cells_in_group']) ~ df_tmp[,'dead_or_alive'], data=df_tmp)$p.value,4)))
    }
  }
  write.table(table_df,file=paste0(output_filename_start,".csv"), sep=",", row.names = FALSE, quote=TRUE)
}


getGeneCountBoxPlotsByGeneSet <- function(metadata, mycounts,gene_set_touse,which_genes,which_week,which_cohort,output_filename_start){
  metadata <- metadata %>%mutate(yl_sample_id = ifelse(grepl("^[0-9]", yl_sample_id), paste0("X", yl_sample_id), yl_sample_id))
  mycounts_df_filtered <- mycounts[,colnames(mycounts) %in% metadata$yl_sample_id]


  mycounts_subset_df <- mycounts_df_filtered[rownames(mycounts_df_filtered) %in% gene_set_touse,]
  mycounts_subset_df<- as.data.frame(t(mycounts_subset_df))
  mycounts_subset_df$yl_sample_id <- rownames(mycounts_subset_df)


  relabund_counts_df <- apply(mycounts_df_filtered, 2, function(x){x/sum(x) * 1e6})
  relabund_counts_df <- relabund_counts_df[rownames(relabund_counts_df) %in% c(gene_set_touse),]
  relabund_counts_df<- as.data.frame(t(relabund_counts_df))
  relabund_counts_df$yl_sample_id <- rownames(relabund_counts_df)

  merged_df_cnt <- merge(mycounts_subset_df,metadata,on="yl_sample_id")
  merged_df_relcnt <- merge(relabund_counts_df,metadata,on="yl_sample_id")

  merged_df2_cnt <- merged_df_cnt %>% filter(post_intubation_week==which_week, cohort==which_cohort)
  merged_df2_relcnt <- merged_df_relcnt %>% filter(post_intubation_week==which_week, cohort==which_cohort)

  df_cnt <- merged_df2_cnt %>% dplyr::select("yl_sample_id","dead_or_alive",gene_set_touse)
  df_relcnt <- merged_df2_relcnt %>% dplyr::select("yl_sample_id","dead_or_alive",gene_set_touse)
  df_long_cnt <- df_cnt %>%pivot_longer(cols = gene_set_touse,names_to = "gene_type",values_to = "gene_count")
  df_long_relcnt <- df_relcnt %>%pivot_longer(cols = gene_set_touse,names_to = "gene_type",values_to = "gene_count")

  a<-ggplot(df_long_cnt, aes(x=gene_type, y=gene_count,color=factor(dead_or_alive)))+
     geom_boxplot(aes(fill=dead_or_alive,color=dead_or_alive), width=0.5,position=position_dodge(0.6),outlier.shape = NA,alpha=0.3)+
     geom_point(position=position_jitterdodge(dodge.width=0.5),size=0.8,alpha=0.8)+
     scale_y_log10(labels=trans_format('log10', math_format(10^.x)))+
      scale_color_manual(values=pal_deadoralive,name="")+scale_fill_manual(values=pal_deadoralive,name="")+
      theme_pubr()+theme(legend.position="none",plot.title=element_text(size=txt_size,hjust=0.5,vjust=2.5),axis.ticks=element_line(size=0.3),plot.margin=margin(10,1,5.5,5.5,"pt"),axis.title.x=element_blank(),axis.line=element_line(size=0.2),axis.text.x=element_text(angle = 45, hjust=1,size=txt_size,color="black"),axis.text.y=element_text(size=txt_size,,color="black"),axis.title.y=element_text(size=txt_size,margin=margin(r=10),vjust=1.5),axis.ticks.x=element_blank(),strip.background.x=element_blank(), strip.placement = "outside",strip.text.x=element_blank(),panel.spacing=unit(0.5,"lines"))+
      stat_compare_means(aes(label = after_stat(p.signif)))

  b<-ggplot(df_long_relcnt, aes(x=gene_type, y=gene_count,color=factor(dead_or_alive)))+
     geom_boxplot(aes(fill=dead_or_alive,color=dead_or_alive), width=0.5,position=position_dodge(0.6),outlier.shape = NA,alpha=0.3)+
     geom_point(position=position_jitterdodge(dodge.width=0.5),size=0.8,alpha=0.8)+
     scale_y_log10(labels=trans_format('log10', math_format(10^.x)))+
      scale_color_manual(values=pal_deadoralive,name="")+scale_fill_manual(values=pal_deadoralive,name="")+
      theme_pubr()+theme(legend.position="none",plot.title=element_text(size=txt_size,hjust=0.5,vjust=2.5),axis.ticks=element_line(size=0.3),plot.margin=margin(10,1,5.5,5.5,"pt"),axis.title.x=element_blank(),axis.line=element_line(size=0.2),axis.text.x=element_text(angle = 45, hjust=1,size=txt_size,color="black"),axis.text.y=element_text(size=txt_size,,color="black"),axis.title.y=element_text(size=txt_size,margin=margin(r=10),vjust=1.5),axis.ticks.x=element_blank(),strip.background.x=element_blank(), strip.placement = "outside",strip.text.x=element_blank(),panel.spacing=unit(0.5,"lines"))+
      stat_compare_means(aes(label = after_stat(p.signif)))

  c<-ggplot(df_long_cnt, aes(x=gene_type, y=gene_count,color=factor(dead_or_alive)))+
     geom_boxplot(aes(fill=dead_or_alive,color=dead_or_alive), width=0.5,position=position_dodge(0.6),outlier.shape = NA,alpha=0.3)+
     geom_point(position=position_jitterdodge(dodge.width=0.5),size=0.8,alpha=0.8)+
      scale_color_manual(values=pal_deadoralive,name="")+scale_fill_manual(values=pal_deadoralive,name="")+
      theme_pubr()+theme(legend.position="none",plot.title=element_text(size=txt_size,hjust=0.5,vjust=2.5),axis.ticks=element_line(size=0.3),plot.margin=margin(10,1,5.5,5.5,"pt"),axis.title.x=element_blank(),axis.line=element_line(size=0.2),axis.text.x=element_text(angle = 45, hjust=1,size=txt_size,color="black"),axis.text.y=element_text(size=txt_size,,color="black"),axis.title.y=element_text(size=txt_size,margin=margin(r=10),vjust=1.5),axis.ticks.x=element_blank(),strip.background.x=element_blank(), strip.placement = "outside",strip.text.x=element_blank(),panel.spacing=unit(0.5,"lines"))+
      stat_compare_means(aes(label = after_stat(p.signif)))
  
  d<-ggplot(df_long_relcnt, aes(x=gene_type, y=gene_count,color=factor(dead_or_alive)))+
     geom_boxplot(aes(fill=dead_or_alive,color=dead_or_alive), width=0.5,position=position_dodge(0.6),outlier.shape = NA,alpha=0.3)+
     geom_point(position=position_jitterdodge(dodge.width=0.5),size=0.8,alpha=0.8)+
      scale_color_manual(values=pal_deadoralive,name="")+scale_fill_manual(values=pal_deadoralive,name="")+
      theme_pubr()+theme(legend.position="none",plot.title=element_text(size=txt_size,hjust=0.5,vjust=2.5),axis.ticks=element_line(size=0.3),plot.margin=margin(10,1,5.5,5.5,"pt"),axis.title.x=element_blank(),axis.line=element_line(size=0.2),axis.text.x=element_text(angle = 45, hjust=1,size=txt_size,color="black"),axis.text.y=element_text(size=txt_size,,color="black"),axis.title.y=element_text(size=txt_size,margin=margin(r=10),vjust=1.5),axis.ticks.x=element_blank(),strip.background.x=element_blank(), strip.placement = "outside",strip.text.x=element_blank(),panel.spacing=unit(0.5,"lines"))+
      stat_compare_means(aes(label = after_stat(p.signif)))

  ggsave(filename=paste0(output_filename_start,which_genes,"_",which_cohort,"_",which_week,"_log10_rawcount.pdf"),a,width = 6, height = 4)    
  ggsave(filename=paste0(output_filename_start,which_genes,"_",which_cohort,"_",which_week,"_log10_relabund.pdf"),b,width = 6, height = 4)    
  ggsave(filename=paste0(output_filename_start,which_genes,"_",which_cohort,"_",which_week,"_notlog_rawcount.pdf"),c,width = 6, height = 4)    
  ggsave(filename=paste0(output_filename_start,which_genes,"_",which_cohort,"_",which_week,"_notlog_relabund.pdf"),d,width = 6, height = 4)    


}




###### ###### ###### ###### ###### ###### 
#Make leading edge plot
###### ###### ###### ###### ###### ###### 
# rankedgenes_df <- read.csv("nyucohort_week1and2_DEA.csv")
# validation_df <- read.csv("externalcohort_week1and2_DEA.csv")
# visit_categ_option<-"v1"
# geneSetID="GenesetDown"#GenesetUp#GenesetDown
# title="Downregulated genes"#Downregulated genes#Upregulated genes
# outputfile_filename<-paste0("gsearesult_nyuasrank_FDRlabel_",visit_categ_option)
# makeLeadingEdgePlot(rankedgenes_df,validation_df,outputfile_filename,visit_categ_option,geneSetID,title)

###### ###### ###### ###### ###### ###### 
#Differential expression analysis and Volcano plot
###### ###### ###### ###### ###### ###### 

# FDR_cut_off=0.2
# metadata_df = read.csv("metadata.csv")
# mycounts_df = read.csv("systemic_host_readcounts.csv")
# relabund_df = read.csv("systemic_host_relabundance.csv")
# which_cohort="NYU" #NYU or External
# which_week="week1" #week1 or week2
# p <- doEdgeRAnalysisandMakeVolcano(metadata_df,mycounts_df,relabund_df,which_cohort,which_week)
#p[[1]] will contain the DEA



###### ###### ###### ###### ###### ###### 
#GSEA with DEGs
###### ###### ###### ###### ###### ###### 
# rankedgenes_filename<- "nyucohort_week1and2_DEA.csv"
# outputfile_filename<-#whatever you want to call it
# which_week <- "v1"
# which_geneset<-"hallmark" #hallmark#GOBP#reactome
# createGSEAFileByLibraryAndTimepoint(rankedgenes_filename,which_week,which_geneset,outputfile_filename)

###### ###### ###### ###### ###### ###### 
#Pathways for different libraries in each cohort, by week
###### ###### ###### ###### ###### ###### 
# cohort <- "NYU" #External
# thisweek <- "week1" #week2
# file_ipa <- read.csv("IPA_byweekandcohort_FDR0.2.csv")%>%filter(cohort==which_cohort,which_week==thisweek)
# file_gsea <- read.csv("GSEA_byweekandcohort_FDR0.2.csv")%>%filter(cohort==which_cohort,which_week==thisweek)
# output_filename_start <- "nyu_ipaHallmarkGOBPReactome_adjBH_"
# output_filename_end <- "_d2to6"
# num_pathways_touse <- 5
# output_filename <- paste0(output_filename_start,"top",num_pathways_touse,"_rankbyzscore",output_filename_end)
# makeBarplotSingleCohortSingleWeekOneDirectionsAtATimeSeveralLibraries(file_ipa, file_gsea,output_filename,num_pathways_touse)

###### ###### ###### ###### ###### ###### 
#Module - show tip top pathway for top up/down modules
###### ###### ###### ###### ###### ###### 
# # # NYU Week 1
# pathways_df <- read.csv("gocp_pathways_pthwyfdr0.2_allmodules.csv")
# pathways_df_tmp <- pathways_df %>% filter(timepoint=='week1',cohort=='nyu')
# output_filename_start <- "nyu_w1"
# min_overlap_size<-3
# xaxistile_width<-5
# up_breaks<-c(10, 35, 70)
# down_breaks <- c(-12, -6, -3)
# getPlotForTopPathwayForTopModulesSingleCohort(pathways_df_tmp,min_overlap_size,output_filename_start,up_breaks,down_breaks,xaxistile_width)

# # NYU Week 2
# pathways_df <- read.csv("gocp_pathways_pthwyfdr0.2_allmodules.csv")
# pathways_df_tmp <- pathways_df %>% filter(timepoint=='week2',cohort=='nyu')
# output_filename_start <- "nyu_w2"
# min_overlap_size<-3
# xaxistile_width<-5
# up_breaks<-c(30,60,90)
# down_breaks<-c(-100,-70,-30)
# getPlotForTopPathwayForTopModulesSingleCohort(pathways_df_tmp,min_overlap_size,output_filename_start,up_breaks,down_breaks,xaxistile_width)


###### ###### ###### ###### ###### ###### 
#Module - show single module
###### ###### ###### ###### ###### ###### 
# ### NYU Week 1
# pathways_df <- read.csv("gocp_pathways_pthwyfdr0.2_allmodules.csv")
# pathways_df_tmp <- pathways_df %>% filter(timepoint=='week1',cohort=='nyu')
# output_filename_start <- "nyu_w1"
# min_overlap_size<-2
# breaks_list<-c(1e-7, 1e-5, 1e-3)
# getPlotForSingleModuleSingleCohort(pathways_df_tmp,output_filename_start,"M17",min_overlap_size,breaks_list) #NYU W1

# ### NYU Week 2
# pathways_df <- read.csv("gocp_pathways_pthwyfdr0.2_allmodules.csv")
# pathways_df_tmp <- pathways_df %>% filter(timepoint=='week2',cohort=='nyu')
# output_filename_start <- "nyu_w2"
# min_overlap_size<-2
# getPlotForSingleModuleSingleCohort(pathways_df_tmp,output_filename_start,"M250",min_overlap_size,breaks_list) #NYU W1

###### ###### ###### ###### ###### ###### 
#Show selected modules by week for individual cohort
###### ###### ###### ###### ###### ###### 

# pathways_df <- read.csv("gocp_pathways_pthwyfdr0.2_allmodules.csv")
# min_overlap_size<-2

# NYU Week 1
# modules_to_show <-c("M3","M17","M18","M21","M175","M585","M587","M35","M314","M7","M57","M376","M5")#NYUW1
# pathways_df_tmp <- pathways_df %>% filter(timepoint=='week1',cohort=='nyu')
# output_filename_start <- "nyu_w1"
# getPlotForTopPathwasyForSpecificModulesSingleCohortSingleWeek(pathways_df_tmp,output_filename_start,min_overlap_size,modules_to_show,"nyuw1")

# # NYU Week 2
# modules_to_show <-c("M172","M175","M18","M184","M3","M573","M585","M587","M248","M250")#NYUW2
# pathways_df_tmp <- pathways_df %>% filter(timepoint=='week2',cohort=='nyu')
# output_filename_start <- "nyu_w2"
# getPlotForTopPathwasyForSpecificModulesSingleCohortSingleWeek(pathways_df_tmp,output_filename_start,min_overlap_size,modules_to_show,"nyuw2")

# # External Week 1
# modules_to_show <-c("M172","M175","M18","M186","M25","M257","M259","M26","M5","M725")
# pathways_df_tmp <- pathways_df %>% filter(timepoint=='week1',cohort=='valid')
# output_filename_start <- "valid_w1"
# getPlotForTopPathwasyForSpecificModulesSingleCohortSingleWeek(pathways_df_tmp,output_filename_start,min_overlap_size,modules_to_show,"validw1")

# # External Week 2
# modules_to_show <-c("M17","M184","M3","M45","M56", "M6","M248","M25","M5","M725")
# pathways_df_tmp <- pathways_df %>% filter(timepoint=='week2',cohort=='valid')
# output_filename_start <- "valid_w2"
# getPlotForTopPathwasyForSpecificModulesSingleCohortSingleWeek(pathways_df_tmp,output_filename_start,min_overlap_size,modules_to_show,"validw2")


###### ###### ###### ###### ###### ###### 
# Get overlapping DEA by week for nyu/valid cohort
###### ###### ###### ###### ###### ###### 

#To run this, only import these libraries:
# library("ggplot2")
# library(dplyr)
# library(ComplexUpset)
# library(UpSetR)

#Adapted from ComplexUpset
# dea_nyu<- read.csv("nyucohort_week1and2_DEA.csv")
# dea_valid<-  read.csv("externalcohort_week1and2_DEA.csv")
# chosen_visit_categ <- "v1" #or "v2"
# which_week <- "week1" #or week2
# pvalue_touse<-0.2
# output_filename_start <- paste0("NYUvsValid_",which_week,"_upset_DEA_pvalue",pvalue_touse)
# # Week 1
#   ylimit_up_intersection<-600
#   ylimit_up<-1000
#   ylimit_down <- 1500 #Use for p 0.2
#   ylimit_down_intersection <- 1200
#   ylimit_both_intersection<-1600
#   ylimit_both<-1600
# # Week 2
#   # ylimit_up_intersection<-400
#   # ylimit_up<-400
#   # ylimit_down <- 210 #Use for p 0.2
#   # ylimit_down_intersection <- 210
#   # ylimit_both_intersection<-600
#   # ylimit_both<-500
# getOverlappingDEAUpset(dea_nyu, dea_valid, chosen_visit_categ,pvalue_touse,output_filename_start,ylimit_up_intersection,ylimit_up,ylimit_down,ylimit_down_intersection,ylimit_both_intersection,ylimit_both)


###### ###### ###### ###### ###### ###### 
# Overlapping pathways for specific week
###### ###### ###### ###### ###### ###### 
# output_filename_start <- "nyuvsvalidation"
# output_filename_end<-"_overlapping_allgsealibraries_BHp0.2"
# thisweek <- "week1" #week2
# output_filename <- paste0(output_filename_start,"_week",which_week,output_filename_end,"_dotplot.png")
# file_gsea <- read.csv("GSEA_byweekandcohort_FDR0.2.csv")%>%filter(which_week==thisweek)
# significant_level1<0.2
# makeDotPlotFOrOverlappingPathwaysByWeek(file_gsea, thisweek,output_filename,significant_level1)


###### ###### ###### ###### ###### ###### 
# Overlapping modules for specific week
###### ###### ###### ###### ###### ###### 

# output_filename_start <- "nyuandvalid_"
# thisweek<-"week1"#week22
# height_touse<-5 #W1
# # height_touse<-3 #W2
# width_touse<-3.5
# pathways_df <- read.csv("gocp_pathways_pthwyfdr0.2_allmodules.csv")
# makeDotPlotForOverlappingModulesByWeek(pathways_df,thisweek,height_touse,width_touse,output_filename_start)

###### ###### ###### ###### ###### ###### 
#Make influenza comparison figure - upset
###### ###### ###### ###### ###### ###### 

# output_filename_start <- "flucovid"
# df <- read.csv("COVID-flu_SuperExactTest_table.tsv", sep='\t')
# getFluCovidUpsetPlot(output_filename_start,df)

###### ###### ###### ###### ###### ###### 
#Make influenza comparison figure - Pathways
###### ###### ###### ###### ###### ###### 
# output_filename_start <- "flucovid"
# up_df1 <- read.csv("COVID_w1UP-fluUP_Reactome_Pathways_2024_table.txt", sep='\t')%>%mutate(lib='reactome') %>% select("pathway", "p_value", "adjusted_p_value", "lib")
# dn_df1 <- read.csv("COVID_w1DN-fluDN_Reactome_Pathways_2024_table.txt", sep='\t')%>%mutate(lib='reactome') %>% select("pathway", "p_value", "adjusted_p_value","lib")
# up_df2 <- read.csv("COVID_w1UP-fluUP_BioCarta_2016_table.txt", sep='\t')%>%mutate(lib='biocarta') %>% select("pathway", "p_value","adjusted_p_value", "lib")
# dn_df2 <- read.csv("COVID_v1DN-fluDN_BioCarta_2016_table.txt", sep='\t')%>%mutate(lib='biocarta') %>% select("pathway", "p_value", "adjusted_p_value","lib")
# dn_df3 <- read.csv("COVID_v1DN-fluDN_WikiPathways_2024_Human_table.txt", sep='\t')%>%mutate(lib='wikipathways') %>% select("pathway", "p_value", "adjusted_p_value","lib")
# up_df <- rbind(up_df1, up_df2)%>%mutate(dir="up")
# dn_df <- rbind(dn_df1, dn_df2, dn_df3)%>%mutate(dir="dn")
# getFluCovidTopPathways(output_filename_start,up_df,dn_df)


###### ###### ###### ###### ###### ###### 
#Make single cell Dead/Alive cell count files and figures
###### ###### ###### ###### ###### ###### 
# df <- read.csv("sc_week1and2_abds_woutcome.csv")
# output_filename_start <- "sc_cellcountbymortality_boxplot"
# week <- 'week2' #week2#week1
# getSCSubtypeCountBoxplotsByMortality(df, output_filename_start, week)
# output_filename_start <- "sc_cellcountbymortality_table"
# getSCSubtypeCountStatsByMortality(df, output_filename_start)

###### ###### ###### ###### ###### ###### 
#Make single cell cell-type specific volcano plots
###### ###### ###### ###### ###### ###### 

# which_cell <- 'Monocytes' #'Basophils','Bcells','CD4posTcells','CD8posTcells','Dendritic','Monocytes','Neutrophils','NKcells','Progenitors','Tcells'
# week <- 'wk2' #"wk1","wk2"
# df <- read.csv(paste0("260209_COVID_pbmc.",week,".wilcox.",which_cell,".csv"))
# output_filename_start <- "sc_figures_cb/sc_volcano_"
# getVolcanoPlotForSCByWeekandCellType(df, output_filename_start, week, which_cell)




