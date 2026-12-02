##############################################################
### 0. LIBRERÍAS
##############################################################
# Descomenta la siguiente línea si necesitas instalar paquetes:
# install.packages(c("ridge", "pracma", "tidyr", "knitr", "writexl"))

library(MASS)
library(quantreg)
library(pracma)
library(ridge)
library(Matrix)
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)
library(knitr)

set.seed(12345) # Semilla para reproducibilidad científica

##############################################################
### 1. FUNCIONES AUXILIARES
##############################################################

rslash <- function(n, mu = 0, sigma = 1) {
  z <- rnorm(n)
  u <- runif(n)
  mu + sigma * z / pmax(u, 1e-8)
}

rlaplace <- function(n, mu = 0, b = 1) {
  mu + b * ifelse(runif(n) < 0.5, rexp(n), -rexp(n))
}

gen_x <- function(n, rho) {
  Sigma <- matrix(c(1, rho, rho, 1), 2, 2)
  mvrnorm(n, mu = c(0, 0), Sigma = Sigma)
}

gen_error <- function(n, type) {
  switch(type,
         normal  = rnorm(n, 0, 0.5),
         normalc = 0.9 * rnorm(n) + 0.1 * rnorm(n, 0, 5),
         slash   = rslash(n),
         laplace = rlaplace(n, 0, 2),
         cauchy  = rcauchy(n, 0, 2))
}

gen_data <- function(n, rho, err_type) {
  X <- gen_x(n, rho)
  e <- gen_error(n, err_type)
  y <- 3 + 4 * X[,1] + 5 * X[,2] + e
  data.frame(y = y, x1 = X[,1], x2 = X[,2])
}

##############################################################
### 2. FUNCIÓN DE ESTIMACIÓN (ECM Y SESGO)
##############################################################

estimate_all <- function(dat) {
  
  beta_true <- c("(Intercept)" = 3, "x1" = 4, "x2" = 5)
  X_full <- model.matrix(y ~ x1 + x2, data = dat)
  y <- dat$y
  
  ## --- 1. OLS (MC) ---
  beta_ols <- tryCatch({
    as.vector(solve(t(X_full) %*% X_full, t(X_full) %*% y))
  }, error = function(e) as.vector(MASS::ginv(X_full) %*% y))
  names(beta_ols) <- colnames(X_full)
  
  ## --- 2. Ridge ---
  fit_ridge <- linearRidge(y ~ x1 + x2, data = dat)
  beta_ridge <- coef(fit_ridge)[colnames(X_full)]
  
  ## --- 3. Weighted Ridge (RW) ---
  res_ols <- y - X_full %*% beta_ols
  kHKB <- fit_ridge$lambda[1]
  w <- sqrt(1 / pmax(abs(res_ols), 1e-4))
  W <- diag(as.numeric(w))
  
  beta_wridge <- tryCatch({
    as.vector(solve(t(X_full) %*% W %*% X_full + kHKB * diag(ncol(X_full))) %*%
                (t(X_full) %*% W %*% y))
  }, error = function(e) beta_ridge)
  names(beta_wridge) <- colnames(X_full)
  
  ## --- 4. LAV (LAD) ---
  lad <- rq(y ~ x1 + x2, data = dat, tau = 0.5)
  beta_lad <- coef(lad)[colnames(X_full)]
  
  ## --- 5. RLAV (LAD penalizado) ---
  beta_lad_ridge <- tryCatch({
    # Se incluyen los predictores con intercepto para estimar correctamente b0
    tmp <- rq.fit.lasso(x = X_full, y = y, lambda = c(0, kHKB, kHKB))
    b <- tmp$coef
    names(b) <- colnames(X_full)
    b
  }, error = function(e) beta_lad)
  
  # Agrupar estimaciones en una matriz
  betas <- rbind(
    MC    = beta_ols,
    Ridge = beta_ridge,
    RW    = beta_wridge,
    LAV   = beta_lad,
    RLAV  = beta_lad_ridge
  )
  
  # Cálculo de ECM (MSE) y Sesgo (Bias) por iteración
  diff_mat <- sweep(betas, 2, beta_true, "-")
  
  mse_vec      <- rowSums(diff_mat^2)          # Error Cuadrático Medio
  abs_bias_vec <- rowSums(abs(diff_mat))       # Sesgo Absoluto Total
  mean_bias_vec<- rowMeans(diff_mat)           # Sesgo Promedio (con signo)
  
  data.frame(
    metodo    = rownames(betas),
    mse       = mse_vec,
    abs_bias  = abs_bias_vec,
    mean_bias = mean_bias_vec,
    row.names = NULL
  )
}

##############################################################
### 3. SIMULACIÓN DE MONTE CARLO
##############################################################

sample_sizes <- c(50, 100, 200)
rhos         <- c(0.2, 0.5, 0.9)
errors       <- c("normal", "normalc", "slash", "laplace", "cauchy")
n_iter       <- 1000  # Recomendado: 1000 a 5000 para publicación

tabla_MC <- list()
index <- 1

for (n in sample_sizes) {
  for (r in rhos) {
    for (err in errors) {
      
      cat("Simulando → n =", n, "| rho =", r, "| error =", err, "\n")
      
      results <- replicate(n_iter, {
        dat <- gen_data(n, r, err)
        estimate_all(dat)
      }, simplify = FALSE)
      
      df_res <- bind_rows(results)
      
      # Se reporta Mediana (robusta a Cauchy/Slash) y Media
      df_summary <- df_res %>%
        group_by(metodo) %>%
        summarise(
          ECM_mediana   = median(mse, na.rm = TRUE),
          ECM_media     = mean(mse, na.rm = TRUE),
          Sesgo_Abs_med = median(abs_bias, na.rm = TRUE),
          Sesgo_Prom    = median(mean_bias, na.rm = TRUE),
          .groups = "drop"
        ) %>%
        mutate(
          n = n,
          rho = r,
          error = err
        )
      
      tabla_MC[[index]] <- df_summary
      index <- index + 1
    }
  }
}

tabla_MC <- bind_rows(tabla_MC)

# Ordenar factores con etiquetas limpias para tablas y gráficos
etiquetas_error <- c(
  "normal"  = "Normal",
  "normalc" = "Normal Contaminada",
  "slash"   = "Slash",
  "laplace" = "Laplace",
  "cauchy"  = "Cauchy"
)

tabla_MC$n      <- factor(tabla_MC$n, levels = c(50, 100, 200))
tabla_MC$error  <- factor(tabla_MC$error, levels = names(etiquetas_error), labels = etiquetas_error)
tabla_MC$metodo <- factor(tabla_MC$metodo, levels = c("MC", "Ridge", "RW", "LAV", "RLAV"))

##############################################################
### 4. TABLAS COMPLETAS PARA EL MANUSCRITO (COMENTARIO 1)
##############################################################

# Tabla 1: ECM (Mediana) formato ancho listo para publicar
tabla_ECM_ancha <- tabla_MC %>%
  select(error, n, rho, metodo, ECM_mediana) %>%
  mutate(ECM_mediana = round(ECM_mediana, 4)) %>%
  pivot_wider(names_from = metodo, values_from = ECM_mediana) %>%
  arrange(error, n, rho)

# Tabla 2: Sesgo Absoluto (Mediana) formato ancho listo para publicar
tabla_Sesgo_ancha <- tabla_MC %>%
  select(error, n, rho, metodo, Sesgo_Abs_med) %>%
  mutate(Sesgo_Abs_med = round(Sesgo_Abs_med, 4)) %>%
  pivot_wider(names_from = metodo, values_from = Sesgo_Abs_med) %>%
  arrange(error, n, rho)

print(kable(tabla_ECM_ancha, format = "markdown"))
print(kable(tabla_Sesgo_ancha, format = "markdown"))


##############################################################
### 5. FIGURA 1: GRÁFICO DE ECM RELATIVO (COMENTARIO 2)
##############################################################

tabla_MC_rel <- tabla_MC %>%
  group_by(n, error, rho) %>%
  mutate(mse_rel = ECM_mediana / min(ECM_mediana)) %>%
  ungroup()

line_types <- c(
  "MC"    = "solid",
  "Ridge" = "dashed",
  "RW"    = "dotted",
  "LAV"   = "dotdash",
  "RLAV"  = "twodash"
)

colors_methods <- c(
  "MC"    = "black",
  "Ridge" = "#d95f02",
  "RW"    = "#7570b3",
  "LAV"   = "#e7298a",
  "RLAV"  = "#66a61e"
)

figura_1 <- ggplot(tabla_MC_rel,
                   aes(x = factor(rho), y = mse_rel,
                       color = metodo, linetype = metodo, group = metodo)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.8) +
  scale_color_manual(values = colors_methods, name = "Estimador:") +
  scale_linetype_manual(values = line_types, name = "Estimador:") +
  facet_grid(n ~ error, scales = "free_y", 
             labeller = labeller(n = function(x) paste("n =", x))) +
  scale_y_log10() +
  labs(
    x = expression("Grado de multicolinealidad (" * rho * ")"),
    y = "ECM Relativo (escala logarítmica)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "top",
    axis.text.x = element_text(size = 9),
    strip.text = element_text(face = "bold", size = 9),
    panel.grid.minor = element_blank()
  )

print(figura_1)

