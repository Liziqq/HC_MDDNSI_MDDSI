#HC_MDDNSI_MDDSI
library(tidyverse)    
library(compositions) 
library(MASS)        
library(broom)       

abundance <- read.csv("relative_abundance.csv",header = T,row.names = 1,check.names = F)
group_info <- read.csv("sampleid.csv",header = T)
metadata <- read.csv("final_data.csv",header = T)

metadata <- metadata %>%
  mutate(across(
    .cols = where(is.numeric), 
    .fns = ~ if_else(
      is.na(.x), 
      mean(.x, na.rm = TRUE),  
      .x
    )
  ))

abundance_filtered <- abundance %>%
  filter(rowMeans(.) >= 0.001) 

clr_transform <- function(x) {
  x[x == 0] <- min(x[x > 0]) / 2  
  clr(x)                         
}
abundance_clr <- t(apply(abundance_filtered, 1, clr_transform)) %>%
  as.data.frame() %>%
  rownames_to_column("Species")

continuous_vars <- c("Age", "BMI", "Edu")
metadata[, continuous_vars] <- scale(metadata[, continuous_vars])


abundance_long <- abundance_clr %>%
  pivot_longer(cols = -Species, names_to = "SampleID", values_to = "clr_value") %>%
  pivot_wider(names_from = Species, values_from = clr_value)


combined_data <- group_info %>%  
  left_join(metadata, by = "SampleID") %>%  
  left_join(abundance_long, by = "SampleID") %>%
  mutate(Group = ordered(Group, levels = c("HC", "MDDNSI", "MDDSI"))) 


genera <- setdiff(colnames(combined_data), c("SampleID", "Group", colnames(metadata)))
metadata_clean <- metadata[, colnames(metadata) != "SampleID"]

library(broom)
results <- map_dfr(genera, ~{
  tryCatch({
    formula <- as.formula(paste("Group ~ `", .x, "` +", paste(colnames(metadata_clean), collapse = " + "), sep = ""))
    model <- polr(formula, data = na.omit(combined_data), Hess = TRUE)
    tidy(model) %>%
      mutate(p.value = 2 * (1 - pnorm(abs(statistic)))) %>% 
      filter(term == .x) %>%
      mutate(Species = .x, .before = 1)
  }, error = function(e) {
    message("Skipping ", .x, ": ", e$message)
    NULL
  })
})

results <- results %>%
  mutate(p.adj = p.adjust(p.value, method = "fdr"))


library(ggrepel)
ggplot(results, aes(x = estimate, y = -log10(p.value), color = p.value < 0.05)) +
  geom_point(alpha = 0.6) +
  geom_text_repel(
    data = results %>% filter(p.value < 0.05),  
    aes(label = Species),
    size = 3,
    max.overlaps = 20
  ) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(x = "Regression Coefficient", y = "-log10(p.value)", 
       title = "") +
  scale_color_manual(values = c("gray", "red")) +
  theme_bw()
ggsave("volcano_plot.png", width = 6, height = 4, dpi = 300)


ggplot(results, aes(x = estimate, y = -log10(p.value), 
                   color = case_when(
                     p.value < 0.05 & estimate > 0 ~ "Positive (p<0.05)",
                     p.value < 0.05 & estimate < 0 ~ "Negative (p<0.05)",
                     TRUE ~ "Not Significant"
                   ))) +
  geom_point(alpha = 0.8) +
  geom_text_repel(
    data = results %>% filter(p.value < 0.05),
    aes(label = Species),
    size = 3,
    max.overlaps = 20
  ) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(x = "Regression Coefficient", y = "-log10(p.value)",  
       title = "",
       color = "Significance") +  
  scale_color_manual(values = c("Positive (p<0.05)" = "#e66b3e", 
                                "Negative (p<0.05)" = "#0074b3", 
                                "Not Significant" = "gray"),
                     name = "Significance") +  
  theme_bw() +
  theme(legend.position = "right")  

#32ace0

ggsave("volcano_plot.png", width = 6, height = 6, dpi = 300)
