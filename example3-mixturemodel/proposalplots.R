#Example 3 mixture
library(ggplot2)
library(tidyr)
library(mvtnorm)
library(cubature)

x_vals <- seq(-5, 15, length.out = 5000)

# Define densities
mix_density <- 0.5 * dnorm(x_vals, mean = 0, sd = 1) + 
  0.5 * dnorm(x_vals, mean = 10, sd = sqrt(2))

etasq <-function(f, g,theta) {
  (g - 2*cos(theta)*sqrt(f*g)*sqrt(cos(theta))+ cos(theta)^2*f )/sin(theta)^2
}
###sqrt(cos(theta)) term is due to marginalization wrt one variable
proposal1 <- function(f, g1, g2,eps) {
  theta1<-geommc:::bc(c(5,5),c(0,0),diag(c(2,2)),diag(2), T)[,2]
  theta2<-geommc:::bc(c(5,5),c(10,10),diag(c(2,2)),diag(c(2,2)),T)[,2]
  0.5*(cos(eps* theta1)^2 * f + sin(eps * theta1)^2*etasq(f,g1,theta1))+0.5*(cos(eps* theta2)^2 * f + sin(eps * theta2)^2*etasq(f,g2,theta2))
}

# means <- c(0, 10)
# sds <- c(1, sqrt(2))
# cate <- rbinom(n=10000, size = 1, prob = 0.5) + 1  # returns 1 or 2
# imp.samp <- rnorm(10000, mean = means[cate], sd = sds[cate])
# thetaest =mean(sqrt(dnorm(imp.samp, mean = 5, sd = sqrt(2))/(0.5 * dnorm(imp.samp, mean = 0, sd = 1) +
#                                                       0.5 * dnorm(imp.samp, mean = 10, sd = sqrt(2))
# )))
# Define component densities
mu_f <- c(0, 0)
mu_g <- c(10, 10)
Sigma_f <- diag(2)
Sigma_g <- 2 * diag(2)

# Define the integrand: sqrt(frw * (0.5f + 0.5g))
# integrand <- function(x) {
#   frw <- dmvnorm(x, mean = c(5,5), sigma = Sigma_g)
#   f1 <- dmvnorm(x, mean = mu_f, sigma = Sigma_f)
#   g1 <- dmvnorm(x, mean = mu_g, sigma = Sigma_g)
#   sqrt(frw * (0.5 * f1 + 0.5 * g1))
# }
# lower <- c(-10, -10)
# upper <- c(20, 20)
# res <- adaptIntegrate(integrand, lowerLimit = lower, upperLimit = upper)
# thetaest<-acos(pmin(pmax(res$integral,0),1.0))
# integrandonedim <- function(x) {
#   frw <- dnorm(x, mean = 5, sd = sqrt(2))
#   f1 <- dnorm(x, mean = mu_f[1], sd = 1)
#   g1 <- dnorm(x, mean = mu_g[1], sd = sqrt(2))
#   sqrt(frw * (0.5 * f1 + 0.5 * g1))
# }
# prodn<-integrate(integrandonedim, lower = lower[1], upper= upper[1])$value
# 
# etasqn <-function(f, g,theta,prod) {
#   (g - 2*cos(theta)*sqrt(f*g)*prod+ cos(theta)^2*f )/sin(theta)^2
# }
# 
# proposal2 <- function(f, g,eps) {
#   cos(eps* thetaest)^2 * f + sin(eps * thetaest)^2*etasqn(f,g,thetaest,prodn)
# }

proposal3 <- function(f, g,eps) {
  theta<-geommc:::bc(c(5,5),c(0,0),diag(c(2,2)),900*diag(2),T)[,2]
  cos(eps* theta)^2 * f + sin(eps * theta)^2*etasq(f,g,theta)
}


eps=0.5
norm_5_2_density <- dnorm(x_vals, mean = 5, sd = sqrt(2))
norm_0_1_density <- dnorm(x_vals, mean = 0, sd = 1)
norm_10_2_density <- dnorm(x_vals, mean = 10, sd = sqrt(2))
norm_0_900_density <- dnorm(x_vals, mean = 0, sd = 30)

# Create a data frame for ggplot
density_df <- data.frame(
  x = x_vals,
  psi = mix_density,
  N_5_2 = dnorm(x_vals, mean = 5, sd = sqrt(2)),
  prop1 = proposal1(norm_5_2_density,norm_0_1_density,norm_10_2_density,eps), 
  #prop2=proposal2(norm_5_2_density,mix_density,eps),
  prop3=proposal3(norm_5_2_density,norm_0_900_density,eps)
)

# Reshape to long format for ggplot
density_long <- pivot_longer(density_df, 
                             cols = -x, 
                             names_to = "Distribution", 
                             values_to = "Density")

# Plot with ggplot
p1 <- ggplot(density_long, aes(x = x, y = Density, 
                               color = Distribution, 
                               linetype = Distribution)) +
  geom_line(size = 0.6) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.4) +
  #geom_vline(xintercept = -5, color = "black", linewidth = 0.4) +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "none"   # <-- hides the legend
  ) +
  labs(
    title = "",
    x = expression(y[1]),
    y = ""
  ) +
  scale_color_manual(
    values = c(
      "psi" = "red", 
      "N_5_2" = "blue", 
      "prop1" = "darkgreen", 
   #   "prop2" = "orange",
      "prop3" = "purple"
    ),
    labels = c(
      psi = expression(psi),
      N_5_2 = expression(RW),
      prop1 = expression(GMC1),
    #  prop2 = expression(GMC2(RW)),
      prop3 = expression(GMC2)
    ),
    name = NULL   # <-- removes the legend title
  ) +
  scale_linetype_manual(
    values = c(
      "psi" = "solid",
      "N_5_2" = "dashed",
      "prop1" = "dotdash",
#      "prop2" = "dotted",
      "prop3" = "longdash"
    ),
    labels = c(
      psi = expression(psi),
      N_5_2 = expression(RW),
      prop1 = expression(GMC1),
      #prop2 = expression(GMC2(RW)),
      prop3 = expression(GMC2)
    ),
    name = NULL   # <-- removes the legend title
  ) 
#-------------------------
# integrand <- function(x) {
#   frw <- dmvnorm(x, mean = c(20,20), sigma = Sigma_g)
#   f1 <- dmvnorm(x, mean = mu_f, sigma = Sigma_f)
#   g1 <- dmvnorm(x, mean = mu_g, sigma = Sigma_g)
#   sqrt(frw * (0.5 * f1 + 0.5 * g1))
# }
# lower <- c(-10, -10)
# upper <- c(30, 30)
# res <- adaptIntegrate(integrand, lowerLimit = lower, upperLimit = upper)
# thetaest<-acos(pmin(pmax(res$integral,0),1.0))
# integrandonedim <- function(x) {
#   frw <- dnorm(x, mean = 20, sd = sqrt(2))
#   f1 <- dnorm(x, mean = mu_f[1], sd = 1)
#   g1 <- dnorm(x, mean = mu_g[1], sd = sqrt(2))
#   sqrt(frw * (0.5 * f1 + 0.5 * g1))
# }
# prodn<-integrate(integrandonedim, lower = lower[1], upper= upper[1])$value
# 
# etasqn <-function(f, g,theta,prod) {
#   (g - 2*cos(theta)*sqrt(f*g)*prod+ cos(theta)^2*f )/sin(theta)^2
# }

#proposal2 <- function(f, g,eps) {
 # cos(eps* thetaest)^2 * f + sin(eps * thetaest)^2*etasqn(f,g,thetaest,prodn)
#}

x_vals <- seq(-5, 25, length.out = 10000)

mix_density <- 0.5 * dnorm(x_vals, mean = 0, sd = 1) + 
  0.5 * dnorm(x_vals, mean = 10, sd = sqrt(2))

norm_20_2_density <- dnorm(x_vals, mean = 20, sd = sqrt(2))
norm_0_1_density <- dnorm(x_vals, mean = 0, sd = 1)
norm_10_2_density <- dnorm(x_vals, mean = 10, sd = sqrt(2))
norm_0_900_density <- dnorm(x_vals, mean = 0, sd = 30)
density_df <- data.frame(
  x = x_vals,
  psi = mix_density,
  N_20_2 = dnorm(x_vals, mean = 20, sd = sqrt(2)),
  prop1 = proposal1(norm_20_2_density,norm_0_1_density,norm_10_2_density,eps), 
#  prop2=proposal2(norm_20_2_density,mix_density,eps),
  prop3=proposal3(norm_20_2_density,norm_0_900_density,eps)
)

# Reshape to long format for ggplot
density_long <- pivot_longer(density_df, 
                             cols = -x, 
                             names_to = "Distribution", 
                             values_to = "Density")

# Plot with ggplot
p2 <- ggplot(density_long, aes(x = x, y = Density, 
                               color = Distribution, 
                               linetype = Distribution)) +
  geom_line(size = 0.6) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.4) +
  #geom_vline(xintercept = -5, color = "black", linewidth = 0.4) +
  theme(
    panel.background = element_rect(fill = "white", color = NA),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position = "none"
  ) +
  labs(
    title = "",
    x = expression(y[1]),
    y = ""
  ) +
  scale_color_manual(
    values = c(
      "psi" = "red", 
      "N_20_2" = "blue", 
      "prop1" = "darkgreen", 
 #     "prop2" = "orange",
      "prop3" = "purple"
    ),
    labels = c(
      psi = expression(psi),
      N_20_2 = expression(RW),
      prop1 = expression(GMC1),
  #    prop2 = expression(GMC2(RW)),
      prop3 = expression(GMC2)
    ),
    name = NULL   # <-- removes the legend title
  ) +
  scale_linetype_manual(
    values = c(
      "psi" = "solid",
      "N_20_2" = "dashed",
      "prop1" = "dotdash",
#      "prop2" = "dotted",
      "prop3" = "longdash"
    ),
    labels = c(
      psi = expression(psi),
      N_20_2 = expression(RW),
      prop1 = expression(GMC1),
 #     prop2 = expression(GMC2(RW)),
      prop3 = expression(GMC2)
    ),
    name = NULL   # <-- removes the legend title
  ) 
library(patchwork)

# Rename your plots to avoid overwriting
p1 <- p1 + theme(legend.position = "bottom")
p2 <- p2 + theme(legend.position = "bottom")

# Combine plots with a shared legend
combined_plot <- p1 + p2 + plot_layout(guides = "collect") & theme(legend.position = "bottom",
                                                                   legend.margin = margin(t = -6, b = 0),
                                                                   legend.box.margin = margin(t = -6),
                                                                   legend.spacing.y = unit(-0.3, "cm"),
                                                                   legend.title = element_blank())
# Save combined figure
ggsave("mixprop.pdf", combined_plot, width = 8, height = 2.8)
