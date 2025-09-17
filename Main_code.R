library(microeco)
library(Maaslin2)
library(magrittr)
library(ggplot2)
library(aplot)
library(ropls)
####1.load data
mt <- microtable$new(sample_table = sample_info_16S,  #Load metadata
                     otu_table = otu_table_16S, #load otu/asv
                     tax_table = taxonomy_table_16S, #load tax
                     phylo_tree = phylo_tree_16S, #load tree if 16s
                     rep_fasta = fastaq_16S) #load fastaq if 16s
mt

#####2.alpha-diversity
mt$cal_alphadiv(PD=T)
t1 <- trans_alpha$new(dataset = mt,group="Group")
t1$data_stat
t1$cal_diff(method = "wilcox",
            measure = c("Shannon","Observed","PD")) #t.test #wilcox # KW
t1$res_diff
t1$plot_alpha(measure = "Observed", color_values = color_values,
                   add = "jitter",add_sig = T,
                   add_sig_label = "Significance",add_sig_label_num_dec = 3,
                   add_sig_text_size = 3,order_x_mean = T,
                   xtext_size = 10,ytitle_size = 12,xtext_angle = 45) #"jitter" "dotplot"

####3.Beta diversity####
t1 <- mt$cal_betadiv(method = "bray",unifrac=F)
t1 <- trans_beta$new(dataset = mt, 
                     group = group, 
                     measure = "bray")
t1$cal_ordination(method = "PCoA")
t1$plot_ordination(plot_color = group,
                   point_alpha = .5, 
                   plot_shape = group, color_values = color_values,
                   plot_type = c("point", "ellipse", "centroid"))

#PerMANOVA
t1 <- trans_beta$new(dataset = mt, 
                     group = group, 
                     measure = measure)
t1$cal_manova(manova_all = F)
t1$res_manova

#ANOSIM
t1 <- trans_beta$new(dataset = mt, 
                     group = group, 
                     measure = measure)
t1$cal_anosim(group = group,paired = F)
t1$res_anosim

####3.LEFSE####
t1 <- trans_diff$new(dataset = mt, 
                     method = "lefse", 
                     group = "Group",
                    # taxa_level = "Genus",
                     alpha = 0.05)

####4.MaAsLin2####
t1 <- trans_diff$new(dataset = mt, 
                     method = "maaslin2", 
                     fixed_effects = c("HEV_LF","Sex","Age_class","MCQ2","ALQ1","CLD"),
                     analysis_method="LM",
                     normalization = 'TSS',
                     transformation="Log",
                     standardize = F,
                     taxa_level = "Genus", 
                     correction="BH",
                     min_prevalence=0,
                     max_significance=0.05,
                     tmp_input_maaslin2 = "maaslin2_input_16Snew", 
                     tmp_output_maaslin2 = "maaslin2_output_16Snew")

####5.Correlation####
cor_result <- corr.test(micro_sub,clinical_sub,
                        method = "spearman",
                        adjust = "BH")
cor_matrix <- cor_result$r  # 相关性矩阵
pheatmap(cor_matrix)







