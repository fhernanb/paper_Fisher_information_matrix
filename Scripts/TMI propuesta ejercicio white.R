# ==========================================
#  Nivel EXACTO ~5% vía crítico empírico
#  (Size-correction para JB)
# ==========================================
set.seed(123)
library(ggplot2); library(dplyr); library(purrr)

# ----- JB clásico -----
skew_JB <- function(x){
    m  <- mean(x); m2 <- mean((x-m)^2); m3 <- mean((x-m)^3)
    m3 / (m2^(3/2))
}
kurt_JB <- function(x){
    m  <- mean(x); m2 <- mean((x-m)^2); m4 <- mean((x-m)^4)
    m4 / (m2^2)
}
JB_stat <- function(x){
    n <- length(x); S <- skew_JB(x); K <- kurt_JB(x)
    (n/6)*S^2 + (n/24)*(K-3)^2
}

# ----- Generadores -----
rH0 <- function(n) rnorm(n, 0, 1)
rAlt_t5 <- function(n) rt(n, df=5) / sqrt(5/3)  # var=1
rAlt_lognorm <- function(n){ scale(rlnorm(n,0,1), TRUE, TRUE) |> as.numeric() }

# ----- Crítico empírico (calibración por n) -----
critico_empirico <- function(n, alpha=0.05, Rcal=1e5){
    jb <- replicate(Rcal, JB_stat(rH0(n)))
    unname(quantile(jb, probs = 1-alpha, names = FALSE, type = 7))
}

# ----- Simulación usando crítico calibrado -----
sim_curvas_cal <- function(n_vec = c(30, 50, 100, 200, 400, 800, 2000, 5000),
                           R = 20000, alpha = 0.05, Rcal = 100000){
    # Calcula crítico por n
    crits <- setNames(map_dbl(n_vec, ~critico_empirico(.x, alpha, Rcal)), n_vec)
    
    map_df(n_vec, function(n){
        crit <- crits[[as.character(n)]]
        
        # Función de rechazo con crítico calibrado
        reject_cal <- function(x) as.integer(JB_stat(x) > crit)
        
        rej_H0 <- replicate(R, reject_cal(rH0(n)))
        rej_t5 <- replicate(R, reject_cal(rAlt_t5(n)))
        rej_lg <- replicate(R, reject_cal(rAlt_lognorm(n)))
        
        tibble(
            n = n,
            escenario = c("Tipo I (Normal)", "Potencia (t(5))", "Potencia (Lognormal)"),
            tasa = c(mean(rej_H0), mean(rej_t5), mean(rej_lg))
        )
    })
}

# ===== Ejecutar =====
alpha <- 0.05
Rcal  <- 100000   # calibración (grande para clavar el 5%)
R     <- 20000    # replicaciones para estimar tasas

n_grid <- c(30, 50, 100, 200, 400, 800, 2000, 5000)
res_cal <- sim_curvas_cal(n_vec = n_grid, R = R, alpha = alpha, Rcal = Rcal)

# ===== Gráficas =====
# (a) Tipo I con crítico calibrado (debe ≈ 0.05)
p1 <- res_cal %>%
    filter(escenario == "Tipo I (Normal)") %>%
    ggplot(aes(x = n, y = tasa)) +
    geom_line() +
    geom_point() +
    geom_hline(yintercept = alpha, linetype = 2) +
    labs(
        title = "Type I error rate",   # sin (a)
        x = "sample size (n)",
        y = "Rejection proportion under H0"
    ) +
    theme_minimal(base_size = 13) +
    theme(
        plot.title = element_text(hjust = 0.5) # centra el título
    )

# (b) Potencia con el mismo crítico
p2 <- res_cal %>%
    filter(escenario %in% c("Potencia (Lognormal)", "Potencia (t(5))")) %>%
    ggplot(aes(x = n, y = tasa, color = escenario)) +
    geom_line() +
    geom_point() +
    labs(
        title = "Power",
        x = "Sample size (n)",
        y = "Rejection proportion under H0",
        color = "Scenario"   # <--- cambia el nombre de la leyenda
    ) +
    scale_color_manual(
        values = c("Potencia (Lognormal)" = "red",
                   "Potencia (t(5))" = "cyan"),
        labels = c("Power (Lognormal)",   # <--- cambia el texto de cada categoría
                   "Power (t(5))")
    ) +
    theme_minimal(base_size = 13)

print(p1); print(p2)

# (opcional) mostrar tabla
res_cal
###################################################
############################EXEMPLE WRITE####
##################################################
## ===========================
## White (1982) - IM Example
## A(θ0), B(θ0) and A+B in R
## ===========================

set.seed(123)

# ----- Helpers: sample "population" moments (denominator = n) -----
moments_hat <- function(x){
    n  <- length(x)
    mu <- mean(x)
    m2 <- mean((x - mu)^2)         # σ0^2 (plug-in)
    m3 <- mean((x - mu)^3)
    m4 <- mean((x - mu)^4)
    gamma1 <- m3 / (m2^(3/2))      # √β1  (skewness)
    beta2  <- m4 / (m2^2)          # β2   (kurtosis, not excess)
    list(mu=mu, s2=m2, gamma1=gamma1, beta2=beta2)
}

# ----- Matrices A(μ0,σ0^2) and B(μ0,σ0^2) as in White (1982) -----
A_hat <- function(s2){
    matrix(c(-1/s2, 0,
             0,   -1/(2*s2^2)), nrow=2, byrow=TRUE)
}

B_hat <- function(s2, gamma1, beta2){
    matrix(c( 1/s2,                 gamma1/(2*s2^(3/2)),
              gamma1/(2*s2^(3/2)), (beta2 - 1)/(4*s2^2)), nrow=2, byrow=TRUE)
}

# Frobenius norm to quantify how close A+B is to 0
frobenius <- function(M) sqrt(sum(M^2))

# ----- One runner -----
compute_IM <- function(x, name=""){
    mm <- moments_hat(x)
    A  <- A_hat(mm$s2)
    B  <- B_hat(mm$s2, mm$gamma1, mm$beta2)
    S  <- A + B
    list(name=name, mu=mm$mu, s2=mm$s2, gamma1=mm$gamma1, beta2=mm$beta2,
         A=A, B=B, Sum=S, normF=frobenius(S))
}

# ===========================
#   Three scenarios (n=2000)
# ===========================
n <- 2000
x_norm <- rnorm(n, 0, 1)                       # H0: correct spec
x_t5   <- rt(n, df=5) / sqrt(5/3)              # heavy tails, var=1
x_lg   <- scale(rlnorm(n, 0, 1), TRUE, TRUE)   # skewed, mean 0, sd 1

outN <- compute_IM(x_norm, "Normal(0,1)")
outT <- compute_IM(x_t5,   "t(5) scaled")
outL <- compute_IM(x_lg,   "Lognormal scaled")

# ----- Print nicely -----
print_IM <- function(out){
    cat("\n=== ", out$name, " ===\n", sep="")
    cat(sprintf("mu=%.4f, s2=%.4f, skew=%.4f, kurt=%.4f\n",
                out$mu, out$s2, out$gamma1, out$beta2))
    cat("A =\n"); print(round(out$A, 6))
    cat("B =\n"); print(round(out$B, 6))
    cat("A + B =\n"); print(round(out$Sum, 6))
    cat(sprintf("||A+B||_F = %.6f\n", out$normF))
}

print_IM(outN)
print_IM(outT)
print_IM(outL)

###################################
# ==========================
#  TABLAS DE RESULTADOS
# ==========================
set.seed(123)
library(dplyr); library(ggplot2); library(purrr)
library(knitr); library(kableExtra)

# ---------- IM: A(θ0), B(θ0) y A+B ----------
moments_hat <- function(x){
    m  <- mean(x); m2 <- mean((x-m)^2); m3 <- mean((x-m)^3); m4 <- mean((x-m)^4)
    list(mu=m, s2=m2, gamma1 = m3/(m2^(3/2)), beta2 = m4/(m2^2))
}
A_hat <- function(s2) matrix(c(-1/s2,0, 0,-1/(2*s2^2)),2,byrow=TRUE)
B_hat <- function(s2,g1,b2) matrix(c(1/s2, g1/(2*s2^(3/2)), g1/(2*s2^(3/2)), (b2-1)/(4*s2^2)),2,byrow=TRUE)
compute_IM <- function(x, scen){
    mm <- moments_hat(x); A <- A_hat(mm$s2); B <- B_hat(mm$s2, mm$gamma1, mm$beta2); S <- A+B
    tibble(
        Escenario = scen, n = length(x),
        mu_hat = mm$mu, var_hat = mm$s2, skew_hat = mm$gamma1, kurt_hat = mm$beta2,
        `A+B[1,1]` = S[1,1], `A+B[1,2]=[2,1]` = S[1,2], `A+B[2,2]` = S[2,2],
        `||A+B||_F` = sqrt(sum(S^2))
    )
}

n_im <- 2000
x_norm <- rnorm(n_im,0,1)
x_t5   <- rt(n_im,df=5)/sqrt(5/3)
x_lg   <- scale(rlnorm(n_im,0,1), TRUE, TRUE) |> as.numeric()

tabla_IM <- bind_rows(
    compute_IM(x_norm, "Normal(0,1)"),
    compute_IM(x_t5,   "t(5) (var=1)"),
    compute_IM(x_lg,   "Lognormal (centrada/escalada)")
)

# ---- Mostrar tabla IM (y versión LaTeX) ----
tabla_IM %>%
    mutate(across(-c(Escenario,n), ~round(.x, 6))) %>%
    kable(format = "latex", booktabs = TRUE,
          caption = "Information Matrix check: sample moments and A(θ0)+B(θ0) by scenario.",
          align = "lrrrrrrrrr") %>%
    kable_styling(latex_options = c("hold_position"))

# ---------- JB: Tipo I y Potencia por n ----------
skew_JB <- function(x){ m<-mean(x); m2<-mean((x-m)^2); m3<-mean((x-m)^3); m3/(m2^(3/2)) }
kurt_JB <- function(x){ m<-mean(x); m2<-mean((x-m)^2); m4<-mean((x-m)^4); m4/(m2^2) }
JB_stat <- function(x){ n<-length(x); S<-skew_JB(x); K<-kurt_JB(x); (n/6)*S^2 + (n/24)*(K-3)^2 }
JB_reject <- function(x, alpha=0.05){ as.integer(JB_stat(x) > qchisq(1-alpha, df=2)) }

rH0 <- function(n) rnorm(n,0,1)
rAlt_t5 <- function(n) rt(n,5)/sqrt(5/3)
rAlt_lg <- function(n) scale(rlnorm(n,0,1), TRUE, TRUE) |> as.numeric()

sim_curvas <- function(n_vec, R=10000, alpha=0.05){
    map_df(n_vec, function(n){
        rej_H0 <- replicate(R, JB_reject(rH0(n), alpha))
        rej_t5 <- replicate(R, JB_reject(rAlt_t5(n), alpha))
        rej_lg <- replicate(R, JB_reject(rAlt_lg(n), alpha))
        tibble(
            n = n,
            Escenario = c("Type I (Normal)","Power (t(5))","Power (Lognormal)"),
            tasa = c(mean(rej_H0), mean(rej_t5), mean(rej_lg)),
            R = R
        )
    }) %>%
        mutate(se = sqrt(tasa*(1-tasa)/R),
               lo = pmax(0, tasa - 1.96*se),
               hi = pmin(1, tasa + 1.96*se))
}

n_grid <- c(30,50,100,200,400,800,2000,5000)
res <- sim_curvas(n_grid, R=10000, alpha=0.05)

# ---- Tabla de tasas con IC 95% MC ----
tabla_rates <- res %>%
    transmute(n, Escenario,
              `Rate` = round(tasa, 4),
              `MC 95% CI` = sprintf("[%.4f, %.4f]", lo, hi))

tabla_rates %>%
    kable(format="latex", booktabs=TRUE,
          caption="Rejection rates (Type I and Power) with 95% Monte Carlo CIs.",
          align="lllc") %>%
    kable_styling(latex_options = c("hold_position"))
