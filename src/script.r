library(ggplot2)
library(patchwork)

set.seed(123)
# Creating fake data
t_time <- 1:100
gene_exp <- runif(100) + seq(1,100)^2.5 / 10000
pvals <- p.adjust(pmin((runif(100) * seq(100, 1)^1.5  / 1000), 1), method = "fdr")
log10_pvals <- -log10(pvals)

# Build dummy dataframe
data <- data.frame(
  t_time = t_time,
  gene_XYZ = gene_exp,
  pvals = pvals,
  log10pvals = log10_pvals
)

# Note that the 2nd axis must be based on a one-to-one transformation of the primary axis
scaling_factor <- (max(data$pvals)/max(data$gene_XYZ)) * 1.1
scaling_factor2 <- (max(data$log10pvals)/max(data$gene_XYZ)) * 1.1

set_custom_theme <- theme(
  axis.title.y.left = element_text(color = "red", size=13, face="bold"),
  axis.text.y.left = element_text(color = "red"),
  axis.line.y.left = element_line(color = "red"),
  axis.ticks.y.left = element_line(color = "red"),
  axis.title.y.right = element_text(color = "orange", size=13,face="bold"),
  axis.line.y.right = element_line(color = "orange"),
  axis.text.y.right = element_text(color = "orange"),
  axis.ticks.y.right = element_line(color = "orange")
)

# note how I apply the scaling factors. this is because to create this sort of plot, we are
# still using the main yaxis(left side, red) as the point of reference, and just rescaling the
# 2nd line (here in orange) so that it *looks* like it is plotted following the secondary axis

plt_exp_pvals <-
  ggplot(data, aes(x = t_time)) +
  geom_line(aes(y = gene_XYZ), color="red", linewidth=1) + 
  geom_line(aes(y = pvals / scaling_factor), color = "orange", linewidth = 1) +
  scale_y_continuous(
    name = "XYZ gene expression",
    breaks = 0:10,
    # Here is where we define the secondary axis
    sec.axis = sec_axis(transform = (\(x){(x * scaling_factor)}), name="pvalues")
  ) +
  labs(x = "Time (Days)") +
  theme_classic(base_size = 16) +
  set_custom_theme

plt_exp_logpvals <-
  ggplot(data, aes(x = t_time)) +
  geom_line(aes(y = gene_XYZ), color="red", linewidth=1) + 
  geom_line(aes(y = log10pvals / scaling_factor2), color = "orange", linewidth = 1) +
  scale_y_continuous(
    name = "XYZ gene expression",
    breaks = 0:10,
    # Here is where we define the secondary axis
    sec.axis = sec_axis(transform = (\(x){(x * scaling_factor2)}), name="-log10( pvalues )")
  ) +
  theme_classic(base_size = 16) +
  labs(x = "Time (Days)") +
  set_custom_theme


plt_panel <- 
  wrap_plots(list(plt_exp_pvals, plt_exp_logpvals), nrow = 1) +
  plot_annotation(caption="XYZ gene expression and pvalue vs time",tag_levels = 'A')

plt_panel

ggsave(plot = plt_panel, filename = "example.png", width = 12, height = 6)

