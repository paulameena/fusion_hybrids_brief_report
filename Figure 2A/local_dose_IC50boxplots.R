
#this script fits hill functions to raw drug response data to estimate IC50s, and saves the IC50 estimates in drug_IC50s.csv which is then plotted in separate jupyter notebook/python script

#define the hill-function form
local_ll4 <- function(param, viab, dose, return_loss=T){
  
  # b c d e
  alpha <- param[1]
  sigma <- param[2]
  nu <- param[3]
  theta <- param[4] #arda said theta is ic50?
  
  viab_pred <- alpha + sigma/(1.0+exp(-nu*(dose-theta))) #hill function equation
  loss = mean((viab - viab_pred)^2) #difference in pred and true value squared
  if(return_loss){
    return(loss)
  }else{
    viab_pred <- alpha + sigma/(1.0+exp(-nu*(seq(0, max(dose), 0.01)-theta)))
    return(viab_pred)
  }
}


dose_ft <- do.call('rbind', sapply(list.files(path = './drug_data2/', pattern = '.csv', full.names = TRUE), simplify = FALSE, function(local_f){
  df <- read.csv(local_f) 
  group_names <- df[, 1]
  df <- df[, -1] 
  
  local_dose <- as.numeric(gsub(pattern='^X', replacement = '', colnames(df)))
  local_dose_ft <- do.call('rbind', sapply(1:nrow(df), simplify = FALSE, function(i){
    return(data.frame('dose' = local_dose,
                      'viab'=as.numeric(df[i,]),
                      'group'=group_names[i]))
  }))
  local_dose_ft$drug <- gsub(pattern='.csv.*', perl = TRUE, replacement = '', basename(local_f))
  
  return(local_dose_ft)
}))


drug_res <- list()
drug_IC50s = data.frame(
    "drug" = character(),
    "cell_type" = character(),
    "IC50" = numeric(),
    stringsAsFactors = FALSE
  )


for(drug in unique(dose_ft$drug)){
  
  df_predictions <- list()
  
  local_dose_ft <- dose_ft[which(dose_ft$drug == drug),]
  plot_data <- list()
  
  
  
  for(local_g in unique(local_dose_ft$group)){
  
    local_local_dose_ft <- local_dose_ft[which(local_dose_ft$group == local_g),]
   
    require(drc)
    boot_res <- sapply(1:500, function(b){
      fit_res <- tryCatch({
          drm(viab~dose, data=local_local_dose_ft[sample(1:nrow(local_local_dose_ft),
                                                             size=nrow(local_local_dose_ft),
                                                             replace = TRUE),], fct=LL.4(), robust = TRUE)
        },
        error = function(e) {
          message("Error (suppressed): ", conditionMessage(e))
          return(NULL)  # Ensures it continues even on error
        })
      #print(coef(fit_res))
      if (is.null(fit_res) ) {
        return(c(as.numeric(NA), as.numeric(NA), as.numeric(NA), as.numeric(NA)))
      } else{
        #print(coef(fit_res))
        return(as.numeric(coef(fit_res))) }
    })
    
   

    clean_list <- boot_res[, !apply(boot_res, 2, anyNA)]
    
 
    # Combine all matrices into one matrix
    boot_res <- clean_list
    print(boot_res[4,])
    
  
    print(list(boot_res[4,]))
    
    for (i in boot_res[4,]) {
      drug_IC50s = rbind(drug_IC50s, data.frame("drug"=drug, "cell_type"=local_g, "IC50"=i))
    }
  
    drug_IC50s$cell_type <- factor(drug_IC50s$cell_type, levels = c("PC9_Parental", "PC9_Resistant", "PC9_Fused"))
    
    est_res <- apply(boot_res, 1, mean)
    est_se <- apply(boot_res, 1, sd)
    param_res <- data.frame('drug' = drug,
                            'group' = local_g,
                            'b' = est_res[1],
                            'c' = est_res[2],
                            'd'=est_res[3],
                            'e'=est_res[4],
                            'b.se' = est_se[1],
                            'c.se' = est_se[2],
                            'd.se'=est_se[3],
                            'e.se'=est_se[4])
    
    drug_res[[length(drug_res) + 1]] <- param_res
    
    # Plot #
    alpha <- param_res$c
    sigma <- param_res$d - param_res$c
    nu <- -1.0*param_res$b # For compatibility with DRDA
    theta <- param_res$e
    
    local_pred <- local_ll4(c(alpha, sigma, nu, log(theta)), 
                            viab = local_local_dose_ft$viab, 
                            log(local_local_dose_ft$dose + 1), 
                            return_loss = FALSE)
    
    
    require(ggplot2)
    plot_ft <- rbind(data.frame('logDose' = seq(0, max(log(local_local_dose_ft$dose+1)), 0.01),
                                'Viability' = local_pred,
                                'type'='fitted',
                                'group'=local_g),
                     data.frame('logDose'=log(local_local_dose_ft$dose+1),
                                'Viability'=local_local_dose_ft$viab,
                                'type'='observed',
                                'group'=local_g))
    
    plot_data[[length(plot_data) + 1]] <- plot_ft
  }
  
  plot_ft <- do.call('rbind', plot_data)
  group_colors <- c(
    "PC9_Parental" = "green",
    "PC9_Resistant" = "maroon",
    "PC9_Fused" = "orange"
  )
  p <- ggplot() +
    geom_point(data=subset(plot_ft, is.finite(plot_ft$logDose) & plot_ft$type == 'observed'), aes(x=logDose, y=Viability, color=group), position = position_jitter(width=0.1)) + scale_color_manual(values = group_colors) +
    geom_path(data=subset(plot_ft, plot_ft$type == 'fitted'), aes(x=logDose, y=Viability, color=group), linetype='dashed', lwd=1) +
    theme_classic() +
    xlab('log(Dose + 1.0)') +
    ylab('Viability') +
    ylim(0, 1.3) +
    ggtitle(sprintf('(%s)', toupper(drug))) +
    guides(color=guide_legend(title=''))
  
  filename <- paste0("~/OneDrive - case.edu/Scott Lab/Fusion pre-print 2024/cleaned_figures&data_for_publication/Figure 2A/drug_data2/", paste0(drug, ".png"))
  # Save
  ggsave(plot=p, filename = filename)
}

drug_res <- do.call('rbind', drug_res)


#use drug IC50 list to create box plot of IC50s with drug on the x axis, IC50s on th y axis, grouped by cell type
library(ggpubr)

str(drug_IC50s$IC50)
# Make sure IC50s is numeric
drug_IC50s$IC50 <- as.numeric(as.list(drug_IC50s$IC50))
drug_IC50s$cell_type <- factor(drug_IC50s$cell_type, levels = c("PC9_Resistant", "PC9_Parental", "PC9_Fused"))

print(drug_IC50s[is.na(drug_IC50s$IC50), ])
print(sum(is.na(drug_IC50s$cell_type)))
print(levels(drug_IC50s$cell_type))

desired_order = c('Crizotinib', 'Gemcitabine', 'Pemetrexed', 'Erlotinib', 'Gefitinib',
       'Osimertinib', 'Lapatinib', 'Ganetesipib', 'Trametinib', 'Cisplatin',
       'Paclitaxel', 'Topotecan')

q = ggplot(drug_IC50s, aes(y = factor(drug, levels=rev(desired_order)), x = log(IC50 + 1 ), fill = cell_type)) + 
geom_boxplot(position=position_dodge(), outlier.size = .5) + scale_fill_manual(values = group_colors)  + 
theme(axis.title.y = element_blank(),
      legend.title = element_blank(),
      legend.text=element_text(12),
      plot.title= element_text(hjust = .5),
      axis.text.y = element_text(size=12),
     axis.text.x = element_text(hjust = 1, size=13),
     panel.grid.major = element_line(color = "gray", size = 0.5),
     panel.grid.minor = element_line(color = "gray", size = 0.25),
     panel.background = element_rect(fill = "white")) +
     labs(title = "Distribution of IC50 Estimates", y = "log(IC50 + 1)")


filename2 <- "./IC50s_box.png"
ggsave(plot=q, filename = filename2)

setwd("./")
write.csv(drug_IC50s, "./drugIC50s.csv")
write.csv(drug_res, "./drug_res.csv")

